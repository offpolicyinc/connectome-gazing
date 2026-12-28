"""Download and checksum-verify public adult Drosophila connectome tables for Findings 06–09.

Downloads pinned flat connectome, neuron-annotation, and synaptic-partner tables from Google Cloud Storage,
Zenodo, and GitHub into `datasets/fly_connectomes/raw/` (or `--out-dir`), resuming interrupted transfers via
`curl --continue-at -` and verifying publisher MD5 / CRC32C digests before renaming partial downloads.

Run from the repository root:
    python3 datasets/fly_connectomes/download_fly_connectomes.py
    python3 datasets/fly_connectomes/download_fly_connectomes.py --extended-sites
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import shutil
import subprocess
from pathlib import Path

import google_crc32c
import polars as pl
import pyarrow.parquet as pq

GCS = "https://storage.googleapis.com/"
MALE_BASE = GCS + "flyem-male-cns/v1.0/connectome-data/flat-connectome/"
BANC_BASE = GCS + "lee-lab_brain-and-nerve-cord-fly-connectome/"
MANC_BASE = GCS + "flyem-manc-exports/v1.0/"
FANC_BASE = GCS + "lee-lab_female-adult-nerve-cord/CAVE/v1816/"
FLYWIRE_GH = (
    "https://raw.githubusercontent.com/flyconnectome/flywire_annotations/"
    "a83b2776d60d5764cef36b927f5f9679c16c47a2/"
)

# Core tables required by all four primary Drosophila verify.py scripts (Findings 06–09; ~4.4 GB total)
CORE_SOURCES: list[tuple[str, str, str, str]] = [
    (
        "body-annotations-male-cns-v1.0-minconf-0.5.feather",
        MALE_BASE + "body-annotations-male-cns-v1.0-minconf-0.5.feather",
        "md5",
        "50a7718770c57220f160ba4f431ab89e",
    ),
    (
        "weights.feather",
        MALE_BASE + "connectome-weights-male-cns-v1.0-minconf-0.5-traced-only.feather",
        "md5",
        "6601d4ad0afa99fd03eb087965ef2423",
    ),
    (
        "sites.feather",
        MALE_BASE + "syn-partners-male-cns-v1.0-minconf-0.5-traced-only.feather",
        "md5",
        "f5bc1c5ce34a01b68956414b530edda8",
    ),
    (
        "banc.feather",
        BANC_BASE + "compiled_data/banc_888/banc_888_meta.feather",
        "md5",
        "623cab0026fcbfcaf627fdaaf9e9fb1d",
    ),
    (
        "synapses_v3_human_readable_sizethresh3_connectioncounts_countthresh3.parquet",
        BANC_BASE + "neuron_connectivity/v888/synapses_v3_human_readable_sizethresh3_connectioncounts_countthresh3.parquet",
        "md5",
        "6d241f99fc4a7c0f9e6684bec6f26aaf",
    ),
    (
        "fafb.feather",
        "https://zenodo.org/api/records/10676866/files/proofread_connections_783.feather/content",
        "md5",
        "f48f972d262323a102aed49af1396b8a",
    ),
    (
        "annotations.tsv",
        FLYWIRE_GH + "supplemental_files/Supplemental_file1_neuron_annotations.tsv",
        "md5",
        "fd4fcb205256ca2f80a2eca3a0cc5d87",
    ),
    (
        "manc-v1.0-neuron-properties.feather",
        MANC_BASE + "manc-v1.0-neuron-properties.feather",
        "md5",
        "f4673117559cc727e1befcb022b6a143",
    ),
    (
        "traced-connections.csv",
        MANC_BASE + "manc-traced-adjacencies-v1.0/traced-connections.csv",
        "md5",
        "c543dc9a0c367d9f7c88901d892d78a0",
    ),
    (
        "hemi.tar.gz",
        GCS + "hemibrain/v1.2/exported-traced-adjacencies-v1.2.tar.gz",
        "md5",
        "ec1e076d15442f368fa5978b00f4a61c",
    ),
]

# Extended tables used only by secondary cross-brain review/audit_controls.py scripts
EXTENDED_SOURCES: list[tuple[str, str, str, str]] = [
    (
        "fanc/neuron_information.parquet",
        FANC_BASE + "neuron_information.parquet",
        "md5",
        "00dde51f9d7a55b6277f49c231f9b83e",
    ),
    (
        "fanc/synapses_nov2022_human_readable_connectioncounts_countthresh3.parquet",
        FANC_BASE + "synapses_nov2022_human_readable_connectioncounts_countthresh3.parquet",
        "md5",
        "6975910e716593765ce8e620f38e424c",
    ),
    (
        "fanc/cell_ids_v2.parquet",
        FANC_BASE + "cell_ids_v2.parquet",
        "md5",
        "",
    ),
    (
        "fanc/peripheral_nerves.parquet",
        FANC_BASE + "peripheral_nerves.parquet",
        "md5",
        "",
    ),
    (
        "manc-sites.feather",
        MANC_BASE + "syn-partners-manc-v1.0-minconf-0.5-traced-only.feather",
        "md5",
        "87c4020636b976b8c8ce8446047c8e09",
    ),
    (
        "banc-sites/banc.parquet",
        BANC_BASE + "neuron_connectivity/v888/synapses_v3_human_readable_id_size_prerootid_postrootid_prex_prey_prez.parquet",
        "crc32c",
        "DwkkOg==",
    ),
    (
        "raw-783/fafb.parquet",
        BANC_BASE + "compiled_data/fafb_783/fafb_783_synapses.parquet",
        "md5",
        "a895309280f24192ada6ccaced0eff23",
    ),
]


def compute_digest(path: Path, scheme: str) -> str:
    """Return hex MD5 or base64 CRC32C digest of a file on disk."""
    if scheme == "crc32c":
        crc = google_crc32c.Checksum()
        with path.open("rb") as fh:
            while block := fh.read(8 << 20):
                crc.update(block)
        return base64.b64encode(crc.digest()).decode()
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "md5").hexdigest()


def fetch_verified(out_dir: Path, rel_name: str, url: str, scheme: str, expected: str) -> Path:
    """Download one file with curl resume support and verify its expected checksum."""
    target = out_dir / rel_name
    target.parent.mkdir(parents=True, exist_ok=True)
    work_path = target if target.exists() else target.with_name(target.name + ".partial")
    if work_path != target:
        print(f"[download] {rel_name} <- {url}", flush=True)
        subprocess.run(
            ["curl", "--fail", "--location", "--retry", "4", "--continue-at", "-", "--output", str(work_path), url],
            check=True,
        )
    if expected:
        actual = compute_digest(work_path, scheme)
        if actual != expected:
            raise ValueError(f"Checksum mismatch for {work_path}: expected {scheme}={expected}, got {actual}")
    if work_path != target:
        work_path.replace(target)
    print(f"[verified] {rel_name} ({target.stat().st_size / (1024**2):.1f} MB)", flush=True)
    return target


def compact_proofread_sites(raw_dir: Path) -> None:
    """Build compact indexed proofread.parquet tables for BANC v888 and FlyWire v783 3D synapse audits."""
    # BANC v888 compact proofread sites
    banc_raw = raw_dir / "banc-sites/banc.parquet"
    banc_proof = raw_dir / "banc-sites/proofread.parquet"
    if banc_raw.exists() and not banc_proof.exists():
        print("[compact] Building banc-sites/proofread.parquet ...", flush=True)
        ids_df = (
            pl.read_ipc(raw_dir / "banc.feather", columns=["root_888", "proofread"], memory_map=False)
            .filter(pl.col("proofread") == "TRUE")
            .select(pl.col("root_888").cast(pl.Int64).alias("id"))
            .unique()
            .sort("id")
            .with_row_index("idx")
        )
        ids_df.write_parquet(raw_dir / "banc-sites/ids.parquet")
        writer = None
        for batch in pq.ParquetFile(banc_raw).iter_batches(
            batch_size=600_000, columns=["pre_root_id", "post_root_id", "pre_x", "pre_y", "pre_z", "size"]
        ):
            t = (
                pl.from_arrow(batch)
                .join(ids_df, left_on="pre_root_id", right_on="id")
                .join(ids_df, left_on="post_root_id", right_on="id", suffix="_post")
            )
            arr = t.select(
                pl.col("idx").alias("i"),
                pl.col("idx_post").alias("j"),
                pl.col("pre_x", "pre_y", "pre_z", "size").cast(pl.UInt32),
            ).to_arrow()
            if writer is None:
                writer = pq.ParquetWriter(banc_proof, arr.schema, compression="zstd", compression_level=2)
            writer.write_table(arr)
        if writer is not None:
            writer.close()

    # FlyWire v783 compact proofread sites
    fw_raw = raw_dir / "raw-783/fafb.parquet"
    fw_proof = raw_dir / "raw-783/proofread.parquet"
    if fw_raw.exists() and not fw_proof.exists():
        print("[compact] Building raw-783/proofread.parquet ...", flush=True)
        ids_df = (
            pl.read_csv(raw_dir / "annotations.tsv", separator="\t", infer_schema_length=20000, ignore_errors=True)
            .select(pl.col("root_id").cast(pl.Int64, strict=False).alias("id"))
            .drop_nulls()
            .unique()
            .sort("id")
            .with_row_index("idx")
        )
        ids_df.write_parquet(raw_dir / "raw-783/ids.parquet")
        writer = None
        for batch in pq.ParquetFile(fw_raw).iter_batches(
            batch_size=600_000, columns=["pre_pt_root_id", "post_pt_root_id", "pre_x", "pre_y", "pre_z", "cleft_score"]
        ):
            t = (
                pl.from_arrow(batch)
                .join(ids_df, left_on="pre_pt_root_id", right_on="id")
                .join(ids_df, left_on="post_pt_root_id", right_on="id", suffix="_post")
            )
            arr = t.select(
                pl.col("idx").alias("i"),
                pl.col("idx_post").alias("j"),
                pl.col("pre_x", "pre_y", "pre_z").cast(pl.Int32),
                pl.col("cleft_score").cast(pl.Float32),
            ).to_arrow()
            if writer is None:
                writer = pq.ParquetWriter(fw_proof, arr.schema, compression="zstd", compression_level=2)
            writer.write_table(arr)
        if writer is not None:
            writer.close()


def main() -> None:
    """Parse CLI arguments and download verified Drosophila connectome tables."""
    default_out = Path(__file__).resolve().parent / "raw"
    parser = argparse.ArgumentParser(description="Download verified public adult Drosophila connectome tables.")
    parser.add_argument("--out-dir", type=Path, default=default_out, help="Target directory for raw connectome tables.")
    parser.add_argument(
        "--extended-sites",
        action="store_true",
        help="Also download extended FANC, MANC, BANC, and FlyWire 3D synapse-coordinate tables for review/audit_controls.py.",
    )
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    min_free_gb = 14.0 if args.extended_sites else 6.0
    free_gb = shutil.disk_usage(args.out_dir).free / (1024**3)
    if free_gb < min_free_gb:
        raise RuntimeError(f"Insufficient free disk space at {args.out_dir}: {free_gb:.1f} GiB < {min_free_gb:.1f} GiB")

    for rel_name, url, scheme, digest in CORE_SOURCES:
        fetch_verified(args.out_dir, rel_name, url, scheme, digest)

    if args.extended_sites:
        for rel_name, url, scheme, digest in EXTENDED_SOURCES:
            fetch_verified(args.out_dir, rel_name, url, scheme, digest)
        compact_proofread_sites(args.out_dir)

    print(f"[done] Verified Drosophila connectome tables ready in {args.out_dir}")


if __name__ == "__main__":
    main()
