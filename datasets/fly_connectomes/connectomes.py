"""Uniform Polars loaders for the six adult Drosophila connectomes on disk.

Run directly to print neuron and edge counts across MaleCNS, BANC, FlyWire, MANC, FANC, and Hemibrain:
    python3 datasets/fly_connectomes/connectomes.py
"""

from __future__ import annotations

import os
import tarfile
from pathlib import Path

import polars as pl
import pyarrow as pa
import pyarrow.feather as pf
from pyarrow import ipc

RAW_DIR = Path(os.environ.get("FLY_RAW_DIR", str(Path(__file__).resolve().parent / "raw")))


def read_feather_polars(path: Path, columns: list[str] | None = None) -> pl.DataFrame:
    """Return a Polars DataFrame loaded from an Arrow Feather file via PyArrow."""
    table = pf.read_table(path, columns=columns)
    return pl.from_arrow(table)


def load_flywire_neurons(raw_dir: Path = RAW_DIR) -> pl.DataFrame:
    """Return the FlyWire v783 whole-female-brain neuron annotation table."""
    return pl.read_csv(
        raw_dir / "annotations.tsv",
        separator="\t",
        infer_schema_length=20000,
        ignore_errors=True,
    ).with_columns(pl.col("root_id").cast(pl.Int64, strict=False))


def load_flywire_edges(raw_dir: Path = RAW_DIR, min_synapses: int = 1) -> pl.DataFrame:
    """Return neuropil-summed directed edges for FlyWire v783."""
    df = read_feather_polars(
        raw_dir / "fafb.feather",
        columns=["pre_pt_root_id", "post_pt_root_id", "neuropil", "syn_count"],
    )
    edges = (
        df.group_by(["pre_pt_root_id", "post_pt_root_id"])
        .agg(pl.col("syn_count").sum().alias("weight"))
        .rename({"pre_pt_root_id": "pre_id", "post_pt_root_id": "post_id"})
    )
    if min_synapses > 1:
        edges = edges.filter(pl.col("weight") >= min_synapses)
    return edges


def load_flywire_neuropil_edges(raw_dir: Path = RAW_DIR) -> pl.DataFrame:
    """Return neuropil-resolved directed edges and neurotransmitter scores for FlyWire v783."""
    return read_feather_polars(raw_dir / "fafb.feather")


def load_banc_neurons(raw_dir: Path = RAW_DIR) -> pl.DataFrame:
    """Return the BANC v888 whole-female-CNS neuron annotation table."""
    return read_feather_polars(raw_dir / "banc.feather").with_columns(
        pl.col("root_id").cast(pl.Int64, strict=False)
    )


def load_banc_edges(raw_dir: Path = RAW_DIR, min_synapses: int = 3) -> pl.DataFrame:
    """Return directed neuron-to-neuron synapse counts for BANC v888."""
    edges = pl.read_parquet(
        raw_dir
        / "synapses_v3_human_readable_sizethresh3_connectioncounts_countthresh3.parquet"
    ).rename(
        {"pre_root_id": "pre_id", "post_root_id": "post_id", "num_synapses": "weight"}
    )
    edges = edges.filter((pl.col("pre_id") != 0) & (pl.col("post_id") != 0))
    if min_synapses > 3:
        edges = edges.filter(pl.col("weight") >= min_synapses)
    return edges


def load_manc_neurons(raw_dir: Path = RAW_DIR) -> pl.DataFrame:
    """Return the MANC v1.0 male ventral nerve cord neuron annotation table."""
    return read_feather_polars(raw_dir / "manc-v1.0-neuron-properties.feather")


def load_manc_edges(raw_dir: Path = RAW_DIR, min_synapses: int = 1) -> pl.DataFrame:
    """Return directed traced neuron-to-neuron synapse counts for MANC v1.0."""
    edges = pl.read_csv(raw_dir / "traced-connections.csv").rename(
        {"bodyId_pre": "pre_id", "bodyId_post": "post_id"}
    )
    if min_synapses > 1:
        edges = edges.filter(pl.col("weight") >= min_synapses)
    return edges


def load_malecns_neurons(
    raw_dir: Path = RAW_DIR, attach_nt: bool = True
) -> pl.DataFrame:
    """Return the MaleCNS v1.0 whole-male-CNS neuron annotation table with consensus neurotransmitter labels."""
    mc = read_feather_polars(
        raw_dir / "body-annotations-male-cns-v1.0-minconf-0.5.feather"
    )
    if not attach_nt:
        return mc

    fw = (
        load_flywire_neurons(raw_dir)
        .filter(pl.col("cell_type").is_not_null() & pl.col("top_nt").is_not_null())
        .group_by("cell_type")
        .agg(
            pl.col("top_nt").mode().first().alias("fw_nt"),
            (pl.col("top_nt") == pl.col("top_nt").mode().first())
            .mean()
            .alias("fw_nt_purity"),
        )
        .filter(pl.col("fw_nt_purity") >= 0.75)
    )
    mn = (
        load_manc_neurons(raw_dir)
        .filter(
            pl.col("type").is_not_null()
            & pl.col("predictedNt").is_not_null()
            & (pl.col("predictedNt") != "unknown")
        )
        .group_by("type")
        .agg(
            pl.col("predictedNt").mode().first().alias("manc_nt"),
            (pl.col("predictedNt") == pl.col("predictedNt").mode().first())
            .mean()
            .alias("manc_nt_purity"),
        )
        .filter(pl.col("manc_nt_purity") >= 0.75)
    )
    bc = (
        load_banc_neurons(raw_dir)
        .filter(
            pl.col("malecns_cell_type").is_not_null()
            & pl.col("neurotransmitter_predicted").is_not_null()
        )
        .group_by("malecns_cell_type")
        .agg(
            pl.col("neurotransmitter_predicted").mode().first().alias("banc_nt"),
            (
                pl.col("neurotransmitter_predicted")
                == pl.col("neurotransmitter_predicted").mode().first()
            )
            .mean()
            .alias("banc_nt_purity"),
        )
        .filter(pl.col("banc_nt_purity") >= 0.75)
    )

    mc = (
        mc.join(
            fw.select(["cell_type", "fw_nt"]),
            left_on="flywireType",
            right_on="cell_type",
            how="left",
        )
        .join(
            mn.select(["type", "manc_nt"]),
            left_on="mancType",
            right_on="type",
            how="left",
        )
        .join(
            bc.select(["malecns_cell_type", "banc_nt"]),
            left_on="type",
            right_on="malecns_cell_type",
            how="left",
        )
        .with_columns(
            pl.when(
                pl.col("superclass").is_in(
                    ["descending_neuron", "vnc_intrinsic", "vnc_motor", "vnc_efferent"]
                )
            )
            .then(pl.coalesce(["manc_nt", "banc_nt", "fw_nt"]))
            .otherwise(pl.coalesce(["fw_nt", "banc_nt", "manc_nt"]))
            .alias("consensus_nt")
        )
    )
    return mc


def load_malecns_edges(raw_dir: Path = RAW_DIR, min_synapses: int = 1) -> pl.DataFrame:
    """Return directed neuron-to-neuron synapse weights for MaleCNS v1.0."""
    edges = read_feather_polars(raw_dir / "weights.feather").rename(
        {"body_pre": "pre_id", "body_post": "post_id"}
    )
    if min_synapses > 1:
        edges = edges.filter(pl.col("weight") >= min_synapses)
    return edges


def iter_feather_batches(path: Path, batch_step: int = 64):
    """Yield consecutive multi-batch Polars DataFrames from a chunked Arrow IPC file."""
    with path.open("rb") as fh:
        reader = ipc.open_file(fh)
        total = reader.num_record_batches
        for start in range(0, total, batch_step):
            stop = min(total, start + batch_step)
            batches = [reader.get_batch(idx) for idx in range(start, stop)]
            yield pl.from_arrow(pa.Table.from_batches(batches))


def load_hemibrain_tables(raw_dir: Path = RAW_DIR) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Return (neurons, total_edges) extracted in memory from Hemibrain v1.2."""
    with tarfile.open(raw_dir / "hemi.tar.gz", "r:gz") as tf:
        n_member = tf.extractfile("exported-traced-adjacencies-v1.2/traced-neurons.csv")
        e_member = tf.extractfile(
            "exported-traced-adjacencies-v1.2/traced-total-connections.csv"
        )
        assert n_member is not None and e_member is not None
        neurons = pl.read_csv(n_member.read())
        edges = pl.read_csv(e_member.read()).rename(
            {"bodyId_pre": "pre_id", "bodyId_post": "post_id"}
        )
    return neurons, edges


def main() -> None:
    """Print summary neuron and edge totals across the connectomes on disk."""
    mc_n = load_malecns_neurons()
    bc_n = load_banc_neurons()
    fw_n = load_flywire_neurons()
    mn_n = load_manc_neurons()
    hb_n, hb_e = load_hemibrain_tables()
    print(
        f"MaleCNS neurons={mc_n.height:,} (with consensus_nt={mc_n['consensus_nt'].drop_nulls().len():,})"
    )
    print(f"BANC    neurons={bc_n.height:,}")
    print(f"FlyWire neurons={fw_n.height:,}")
    print(f"MANC    neurons={mn_n.height:,}")
    print(f"Hemibrain neurons={hb_n.height:,}, edges={hb_e.height:,}")


if __name__ == "__main__":
    main()
