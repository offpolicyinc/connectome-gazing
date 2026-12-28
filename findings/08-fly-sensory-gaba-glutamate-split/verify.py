"""Reproduce Finding 03 (The Sensory-Periphery Inhibitory Diode: GABA feedback vs Glutamate feedforward diode) across FlyWire, BANC, MANC, and MaleCNS.

Run from the repository root:
    python3 findings/08-fly-sensory-gaba-glutamate-split/verify.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "datasets" / "fly_connectomes"))
from connectomes import (
    load_banc_edges,
    load_banc_neurons,
    load_flywire_edges,
    load_flywire_neurons,
    load_flywire_neuropil_edges,
    load_malecns_edges,
    load_malecns_neurons,
    load_manc_edges,
    load_manc_neurons,
)


def main() -> None:
    """Verify modality-wide GABA monopoly on spiking sensory terminals and the first-order sensory-recipient diode law."""
    report: dict = {
        "within_neuropil_flywire": [],
        "banc_modalities": [],
        "first_order_diode": {},
    }

    # 1. FlyWire v783 strict within-neuropil comparison (Sensory Terminals vs Central Targets in exact same neuropil)
    fw_n = load_flywire_neurons().select(
        ["root_id", "super_class", "cell_class", "top_nt"]
    )
    fw_ne = load_flywire_neuropil_edges()
    fw_inh = fw_n.filter(
        pl.col("super_class").is_in(
            [
                "central",
                "ascending",
                "descending",
                "visual_projection",
                "visual_centrifugal",
            ]
        )
        & pl.col("top_nt").is_in(["gaba", "glutamate"])
    ).select(
        [pl.col("root_id").alias("pre_pt_root_id"), pl.col("top_nt").alias("nt_pre")]
    )
    fw_t = fw_n.select(
        [
            pl.col("root_id").alias("post_pt_root_id"),
            pl.col("super_class").alias("sc_post"),
            pl.col("cell_class").alias("cc_post"),
        ]
    )
    e_fw = (
        fw_ne.filter(pl.col("syn_count") >= 3)
        .join(fw_inh, on="pre_pt_root_id")
        .join(fw_t, on="post_pt_root_id")
    )

    major_sens_nps = ["GNG", "AL_L", "AL_R", "SAD", "AMMC_R", "AMMC_L"]
    np_df = (
        e_fw.filter(
            pl.col("neuropil").is_in(major_sens_nps)
            & ~pl.col("cc_post").fill_null("").is_in(["visual"])
        )
        .with_columns(
            pl.when(pl.col("sc_post") == "sensory")
            .then(pl.lit("sensory_terminal"))
            .otherwise(pl.lit("central_target"))
            .alias("kind")
        )
        .group_by(["neuropil", "kind", "nt_pre"])
        .agg(pl.col("syn_count").sum().alias("syn"))
        .pivot(on="nt_pre", index=["neuropil", "kind"], values="syn")
        .fill_null(0)
        .with_columns(
            (pl.col("gaba") / (pl.col("gaba") + pl.col("glutamate"))).alias(
                "gaba_share"
            )
        )
        .pivot(on="kind", index="neuropil", values=["gaba", "glutamate", "gaba_share"])
        .sort("gaba_sensory_terminal", descending=True)
    )
    print(
        "=== 1. FlyWire Within-Neuropil GABA vs Glutamate (Spiking Sensory Terminals vs Neighboring Central Targets) ==="
    )
    for row in np_df.to_dicts():
        report["within_neuropil_flywire"].append(row)
        print(
            f"  {row['neuropil']:8s}: Sensory GABA={row['gaba_sensory_terminal']:6,d} vs Glu={row['glutamate_sensory_terminal']:4,d} "
            f"({row['gaba_share_sensory_terminal'] * 100:6.2f}% GABA) | "
            f"Same-Neuropil Central GABA={row['gaba_central_target']:7,d} vs Glu={row['glutamate_central_target']:7,d} "
            f"({row['gaba_share_central_target'] * 100:5.1f}% GABA)"
        )

    # 2. BANC v888 whole-CNS sensory modality census (w >= 5)
    bc_n = load_banc_neurons().filter(pl.col("proofread") == "TRUE")
    bc_e5 = load_banc_edges(min_synapses=5)
    bc_inh = bc_n.filter(
        pl.col("super_class").is_in(
            [
                "central_brain_intrinsic",
                "ventral_nerve_cord_intrinsic",
                "ascending",
                "descending",
            ]
        )
        & pl.col("neurotransmitter_predicted").is_in(["gaba", "glutamate"])
    ).select(
        [
            pl.col("root_id").alias("pre_id"),
            pl.col("neurotransmitter_predicted").alias("nt_pre"),
        ]
    )
    bc_mod = (
        bc_e5.join(bc_inh, on="pre_id")
        .join(
            bc_n.filter(
                (pl.col("super_class") == "sensory")
                & (pl.col("cell_class").fill_null("") != "photoreceptor_neuron")
            ).select([pl.col("root_id").alias("post_id"), pl.col("cell_class")]),
            on="post_id",
        )
        .filter(pl.col("cell_class").is_not_null())
        .group_by(["cell_class", "nt_pre"])
        .agg(pl.col("weight").sum().alias("syn"))
        .pivot(on="nt_pre", index="cell_class", values="syn")
        .fill_null(0)
        .filter((pl.col("gaba") + pl.col("glutamate")) >= 500)
        .with_columns(
            (pl.col("gaba") / (pl.col("gaba") + pl.col("glutamate"))).alias(
                "gaba_share"
            )
        )
        .sort("gaba", descending=True)
    )
    print("\n=== 2. BANC Whole-CNS Spiking Sensory Modality Census (w >= 5) ===")
    for row in bc_mod.to_dicts():
        report["banc_modalities"].append(row)
        print(
            f"  {row['cell_class']:34s}: GABA={row['gaba']:6,d} | Glu={row['glutamate']:4,d} | GABA share={row['gaba_share'] * 100:6.2f}%"
        )

    # 3. First-Order Sensory-Recipient Interneuron Diode Test (Sensory -> Interneuron >= 15 direct 20-nm synapses!)
    print(
        "\n=== 3. First-Order Sensory-Recipient Interneuron Diode Test (Sensory->Neuron >= 15 syn, Out >= 30 syn) ==="
    )
    mc_n = load_malecns_neurons(attach_nt=True).filter(pl.col("status") == "Traced")
    mn_n = load_manc_neurons().filter(pl.col("status") == "Traced")

    diode_configs = [
        (
            "FlyWire_v783",
            fw_n,
            "root_id",
            set(
                fw_n.filter(
                    (pl.col("super_class") == "sensory")
                    & ~pl.col("cell_class").fill_null("").str.contains("visual|ocellar")
                )["root_id"].to_list()
            ),
            fw_n.filter(
                pl.col("super_class").is_in(["central", "ascending", "descending"])
                & pl.col("top_nt").is_in(["acetylcholine", "gaba", "glutamate"])
            ).select([pl.col("root_id").alias("cid"), pl.col("top_nt").alias("nt")]),
            load_flywire_edges(min_synapses=1),
        ),
        (
            "BANC_v888",
            bc_n,
            "root_id",
            set(
                bc_n.filter(
                    (pl.col("super_class") == "sensory")
                    & (pl.col("cell_class").fill_null("") != "photoreceptor_neuron")
                )["root_id"].to_list()
            ),
            bc_n.filter(
                pl.col("super_class").is_in(
                    [
                        "central_brain_intrinsic",
                        "ventral_nerve_cord_intrinsic",
                        "ascending",
                        "descending",
                    ]
                )
                & pl.col("neurotransmitter_predicted").is_in(
                    ["acetylcholine", "gaba", "glutamate"]
                )
            ).select(
                [
                    pl.col("root_id").alias("cid"),
                    pl.col("neurotransmitter_predicted").alias("nt"),
                ]
            ),
            load_banc_edges(min_synapses=3),
        ),
        (
            "MANC_v1.0",
            mn_n,
            "bodyId",
            set(mn_n.filter(pl.col("class") == "sensory neuron")["bodyId"].to_list()),
            mn_n.filter(
                pl.col("class").is_in(
                    ["intrinsic neuron", "ascending neuron", "descending neuron"]
                )
                & pl.col("predictedNt").is_in(["acetylcholine", "gaba", "glutamate"])
            ).select(
                [pl.col("bodyId").alias("cid"), pl.col("predictedNt").alias("nt")]
            ),
            load_manc_edges(min_synapses=1),
        ),
        (
            "MaleCNS_v1.0",
            mc_n,
            "bodyId",
            set(
                mc_n.filter(
                    pl.col("superclass").is_in(["cb_sensory", "vnc_sensory"])
                    & ~pl.col("type").fill_null("").str.contains("^(R[1-8]|OCG)")
                )["bodyId"].to_list()
            ),
            mc_n.filter(
                pl.col("superclass").is_in(
                    [
                        "cb_intrinsic",
                        "vnc_intrinsic",
                        "ascending_neuron",
                        "descending_neuron",
                    ]
                )
                & pl.col("consensus_nt").is_in(["acetylcholine", "gaba", "glutamate"])
            ).select(
                [pl.col("bodyId").alias("cid"), pl.col("consensus_nt").alias("nt")]
            ),
            load_malecns_edges(min_synapses=1),
        ),
    ]

    for ds_key, _, _, sens_set, cent_df, edf in diode_configs:
        c_set = set(cent_df["cid"].to_list())
        s_in = (
            edf.filter(
                pl.col("pre_id").is_in(sens_set) & pl.col("post_id").is_in(c_set)
            )
            .group_by("post_id")
            .agg(pl.col("weight").sum().alias("sens_in"))
        )
        c_out = (
            edf.filter(pl.col("pre_id").is_in(c_set))
            .with_columns(pl.col("post_id").is_in(sens_set).alias("is_s"))
            .group_by("pre_id")
            .agg(
                pl.col("weight").sum().alias("tot_out"),
                pl.when(pl.col("is_s"))
                .then(pl.col("weight"))
                .otherwise(0)
                .sum()
                .alias("sens_out"),
            )
        )
        res = (
            cent_df.join(s_in, left_on="cid", right_on="post_id")
            .join(c_out, left_on="cid", right_on="pre_id")
            .filter((pl.col("sens_in") >= 15) & (pl.col("tot_out") >= 30))
            .group_by("nt")
            .agg(
                pl.len().alias("n_neurons"),
                pl.col("sens_in").sum().alias("sens_to_neuron_syn"),
                pl.col("sens_out").sum().alias("neuron_to_sens_syn"),
                pl.col("tot_out").sum().alias("neuron_total_out_syn"),
                (pl.col("sens_out").sum() / pl.col("tot_out").sum()).alias(
                    "return_to_sens_frac"
                ),
                (1.0 - pl.col("sens_out").sum() / pl.col("tot_out").sum()).alias(
                    "feedforward_only_frac"
                ),
            )
            .sort("nt")
        )
        report["first_order_diode"][ds_key] = res.to_dicts()
        print(f"  [{ds_key}]")
        for r in res.to_dicts():
            print(
                f"    {r['nt']:14s}: n={r['n_neurons']:4,d} | Sens->Cell={r['sens_to_neuron_syn']:9,d} | "
                f"Cell->Sens={r['neuron_to_sens_syn']:7,d} / {r['neuron_total_out_syn']:9,d} "
                f"(return={r['return_to_sens_frac'] * 100:5.2f}%, forward={r['feedforward_only_frac'] * 100:6.2f}%)"
            )

    import argparse
    ap = argparse.ArgumentParser(description="Run Drosophila connectome verification.")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "verification_report.json")
    out_json = ap.parse_args().out
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Wrote {out_json}")


if __name__ == "__main__":
    main()
