"""Adversarial statistical, ground-truth neurotransmitter, per-cell-type, and FANC replication audit for Finding 03.

Run from the repository root:
    python3 findings/08-fly-sensory-gaba-glutamate-split/review/audit_controls.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "datasets" / "fly_connectomes"))
from connectomes import (
    RAW_DIR,
    load_banc_edges,
    load_banc_neurons,
    load_flywire_edges,
    load_flywire_neurons,
    load_malecns_edges,
    load_malecns_neurons,
    load_manc_edges,
    load_manc_neurons,
)

# Experimentally established postembryonic VNC intrinsic neurotransmitter identity (Lacin et al. 2019 eLife, FISH/immuno)
LACIN_GABA_HEMILINEAGES = {
    "00A",
    "0A",
    "01B",
    "1B",
    "05B",
    "5B",
    "06A",
    "6A",
    "06B",
    "6B",
    "09A",
    "9A",
    "11B",
    "12B",
    "13A",
    "13B",
    "19A",
}
LACIN_GLU_HEMILINEAGES = {
    "02A",
    "2A",
    "08A",
    "8A",
    "14A",
    "16B",
    "21A",
    "24B",
}
LACIN_ACH_HEMILINEAGES = {
    "01A",
    "1A",
    "03A",
    "3A",
    "04B",
    "4B",
    "07B",
    "7B",
    "08B",
    "8B",
    "10B",
    "11A",
    "12A",
    "17A",
    "18B",
    "19B",
    "20A.22A",
    "23B",
}


def bootstrap_mean_ci(
    arr: np.ndarray, n_boot: int = 4000, seed: int = 42
) -> list[float]:
    """Return [mean, ci_low, ci_high] from nonparametric percentile bootstrap."""
    if len(arr) == 0:
        return [float("nan"), float("nan"), float("nan")]
    rng = np.random.default_rng(seed)
    means = rng.choice(arr, size=(n_boot, len(arr)), replace=True).mean(axis=1)
    return [
        float(arr.mean()),
        float(np.percentile(means, 2.5)),
        float(np.percentile(means, 97.5)),
    ]


def parse_clean_known_nt(expr: pl.Expr) -> pl.Expr:
    """Map experimentally verified neurotransmitter strings to pure acetylcholine, gaba, or glutamate."""
    low = expr.fill_null("").str.to_lowercase()
    has_gaba = low.str.contains(r"\bgaba\b") & ~low.str.contains("gaba-negative")
    has_glu = low.str.contains(r"\bglutamate\b") & ~low.str.contains(
        "glutamate-negative"
    )
    has_ach = low.str.contains(r"\bacetylcholine\b") & ~low.str.contains(
        "acetylcholine-negative"
    )
    return (
        pl.when(has_gaba & ~has_glu & ~has_ach)
        .then(pl.lit("gaba"))
        .when(has_glu & ~has_gaba & ~has_ach)
        .then(pl.lit("glutamate"))
        .when(has_ach & ~has_gaba & ~has_glu)
        .then(pl.lit("acetylcholine"))
        .otherwise(None)
    )


def per_cell_and_type_diode(
    ds_name: str,
    cent_df: pl.DataFrame,
    sens_set: set[int],
    edf: pl.DataFrame,
    sens_in_min: int = 15,
) -> dict:
    """Compute synapse-pooled, equal-weight per-neuron, and equal-weight per-cell-type return fractions."""
    c_set = set(cent_df["cid"].to_list())
    s_in = (
        edf.filter(pl.col("pre_id").is_in(sens_set) & pl.col("post_id").is_in(c_set))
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
    df = (
        cent_df.join(s_in, left_on="cid", right_on="post_id")
        .join(c_out, left_on="cid", right_on="pre_id")
        .filter((pl.col("sens_in") >= sens_in_min) & (pl.col("tot_out") >= 30))
        .with_columns(
            (pl.col("sens_out") / pl.col("tot_out")).alias("ret_frac"),
            pl.when(pl.col("ctype").is_not_null() & (pl.col("ctype") != ""))
            .then(pl.col("ctype"))
            .otherwise(pl.lit("untyped_") + pl.col("cid").cast(pl.Utf8))
            .alias("type_cluster"),
        )
    )

    out: dict = {"dataset": ds_name, "by_nt": {}}
    print(f"\n--- {ds_name} (sens_in >= {sens_in_min}, tot_out >= 30) ---")
    type_arrays: dict[str, np.ndarray] = {}
    for nt in ["gaba", "glutamate", "acetylcholine"]:
        sub = df.filter(pl.col("nt") == nt)
        if sub.height == 0:
            continue
        cell_arr = sub["ret_frac"].to_numpy()
        by_type = sub.group_by("type_cluster").agg(
            pl.len().alias("n_cells"),
            pl.col("ret_frac").mean().alias("mean_ret_frac"),
            (pl.col("sens_out").sum() / pl.col("tot_out").sum()).alias(
                "pooled_type_ret"
            ),
            pl.col("sens_out").max().alias("max_sens_out"),
        )
        t_arr = by_type["mean_ret_frac"].to_numpy()
        type_arrays[nt] = t_arr
        ci_type = bootstrap_mean_ci(t_arr)
        pooled = float(sub["sens_out"].sum() / sub["tot_out"].sum())
        frac_cells_ge5 = float((sub["sens_out"] >= 5).mean())
        frac_types_ge5pct = float((t_arr >= 0.05).mean())
        out["by_nt"][nt] = {
            "n_neurons": int(sub.height),
            "n_unique_types": int(by_type.height),
            "pooled_return_frac": pooled,
            "per_neuron_mean": float(cell_arr.mean()),
            "per_neuron_median": float(np.median(cell_arr)),
            "frac_neurons_returning_ge5_syn": frac_cells_ge5,
            "per_type_mean_ci95": ci_type,
            "per_type_median": float(np.median(t_arr)),
            "frac_types_return_ge5pct": frac_types_ge5pct,
        }
        print(
            f"  {nt:14s}: cells={sub.height:4d} (types={by_type.height:4d}) | "
            f"pooled={pooled * 100:5.2f}% | type_mean={ci_type[0] * 100:5.2f}% [{ci_type[1] * 100:5.2f}, {ci_type[2] * 100:5.2f}]% | "
            f"cells>=5syn={frac_cells_ge5 * 100:5.1f}% | types>=5%ret={frac_types_ge5pct * 100:5.1f}%"
        )

    if "gaba" in type_arrays and "glutamate" in type_arrays:
        p_mwu = float(
            stats.mannwhitneyu(
                type_arrays["gaba"], type_arrays["glutamate"], alternative="greater"
            ).pvalue
        )
        out["p_type_gaba_gt_glu"] = p_mwu
        print(f"  Cluster-level MWU p(GABA types > Glutamate types) = {p_mwu:.3e}")
    return out


def main() -> None:
    """Run adversarial red-team controls on Finding 03."""
    audit: dict = {}

    # 1. Ground-Truth Verified Neurotransmitters (NO CNN PREDICTIONS)
    print(
        "=== 1. GROUND-TRUTH VERIFIED NT TESTS (RULING OUT ECKSTEIN CNN ARTIFACTS) ==="
    )
    fw_n = load_flywire_neurons().with_columns(
        parse_clean_known_nt(pl.col("known_nt")).alias("gt_nt")
    )
    fw_e = load_flywire_edges(min_synapses=3)
    fw_spiking_sens = set(
        fw_n.filter(
            (pl.col("super_class") == "sensory")
            & ~pl.col("cell_class").fill_null("").str.contains("visual|ocellar")
        )["root_id"].to_list()
    )
    fw_gt_cent = fw_n.filter(
        pl.col("super_class").is_in(["central", "ascending", "descending"])
        & pl.col("gt_nt").is_not_null()
    ).select(
        [
            pl.col("root_id").alias("cid"),
            pl.col("gt_nt").alias("nt"),
            pl.col("cell_type").alias("ctype"),
        ]
    )
    audit["flywire_ground_truth_known_nt"] = per_cell_and_type_diode(
        "FlyWire v783 (STRICT Ground-Truth known_nt ONLY)",
        fw_gt_cent,
        fw_spiking_sens,
        fw_e,
        sens_in_min=15,
    )

    # Direct incoming ground-truth synapses onto spiking sensory vs central in FlyWire
    gt_in_sens = (
        fw_e.filter(pl.col("post_id").is_in(fw_spiking_sens))
        .join(
            fw_gt_cent.filter(pl.col("nt").is_in(["gaba", "glutamate"])),
            left_on="pre_id",
            right_on="cid",
        )
        .group_by("nt")
        .agg(
            pl.col("weight").sum().alias("syn"),
            pl.col("pre_id").n_unique().alias("n_pre"),
        )
    )
    print("  FlyWire Ground-Truth known_nt -> Spiking Sensory:", gt_in_sens.to_dicts())
    audit["flywire_gt_onto_sensory"] = gt_in_sens.to_dicts()

    # BANC neurotransmitter_verified
    bc_n = (
        load_banc_neurons()
        .filter(pl.col("proofread") == "TRUE")
        .with_columns(
            parse_clean_known_nt(pl.col("neurotransmitter_verified")).alias("gt_nt")
        )
    )
    bc_e = load_banc_edges(min_synapses=5)
    bc_spiking_sens = set(
        bc_n.filter(
            (pl.col("super_class") == "sensory")
            & (pl.col("cell_class").fill_null("") != "photoreceptor_neuron")
        )["root_id"].to_list()
    )
    bc_gt_cent = bc_n.filter(
        pl.col("super_class").is_in(
            [
                "central_brain_intrinsic",
                "ventral_nerve_cord_intrinsic",
                "ascending",
                "descending",
            ]
        )
        & pl.col("gt_nt").is_not_null()
    ).select(
        [
            pl.col("root_id").alias("cid"),
            pl.col("gt_nt").alias("nt"),
            pl.col("cell_type").alias("ctype"),
        ]
    )
    audit["banc_ground_truth_verified_nt"] = per_cell_and_type_diode(
        "BANC v888 (STRICT neurotransmitter_verified ONLY)",
        bc_gt_cent,
        bc_spiking_sens,
        bc_e,
        sens_in_min=15,
    )

    # MANC Lacin (2019) Ground-Truth Developmental Hemilineages
    mn_n = (
        load_manc_neurons()
        .filter(pl.col("status") == "Traced")
        .with_columns(
            pl.when(pl.col("hemilineage").is_in(LACIN_GABA_HEMILINEAGES))
            .then(pl.lit("gaba"))
            .when(pl.col("hemilineage").is_in(LACIN_GLU_HEMILINEAGES))
            .then(pl.lit("glutamate"))
            .when(pl.col("hemilineage").is_in(LACIN_ACH_HEMILINEAGES))
            .then(pl.lit("acetylcholine"))
            .otherwise(None)
            .alias("lacin_nt")
        )
    )
    mn_e = load_manc_edges(min_synapses=3)
    mn_sens = set(mn_n.filter(pl.col("class") == "sensory neuron")["bodyId"].to_list())
    mn_lacin_cent = mn_n.filter(
        pl.col("class").is_in(["intrinsic neuron", "ascending neuron"])
        & pl.col("lacin_nt").is_not_null()
    ).select(
        [
            pl.col("bodyId").alias("cid"),
            pl.col("lacin_nt").alias("nt"),
            pl.col("type").alias("ctype"),
        ]
    )
    audit["manc_lacin_hemilineage_gt"] = per_cell_and_type_diode(
        "MANC v1.0 (STRICT Lacin 2019 FISH-Verified Hemilineages ONLY)",
        mn_lacin_cent,
        mn_sens,
        mn_e,
        sens_in_min=15,
    )

    # 5th Connectome Replication: FANC (Female Adult Nerve Cord, NO CNN USED - pure Lacin hemilineages!)
    fn_info = pl.read_parquet(RAW_DIR / "fanc" / "neuron_information.parquet").filter(
        pl.col("valid")
    )
    fn_e = (
        pl.read_parquet(
            RAW_DIR
            / "fanc"
            / "synapses_nov2022_human_readable_connectioncounts_countthresh3.parquet"
        ).rename(
            {
                "pre_pt_root_id": "pre_id",
                "post_pt_root_id": "post_id",
                "num_synapses": "weight",
            }
        )
        if "pre_pt_root_id"
        in pl.read_parquet(
            RAW_DIR
            / "fanc"
            / "synapses_nov2022_human_readable_connectioncounts_countthresh3.parquet",
            n_rows=2,
        ).columns
        else pl.read_parquet(
            RAW_DIR
            / "fanc"
            / "synapses_nov2022_human_readable_connectioncounts_countthresh3.parquet"
        ).rename(
            {
                "pre_root_id": "pre_id",
                "post_root_id": "post_id",
                "num_synapses": "weight",
            }
        )
    )
    fanc_sens = set(
        fn_info.filter(pl.col("tag") == "sensory neuron")["pt_root_id"].to_list()
    )
    fanc_motor = set(
        fn_info.filter(pl.col("tag") == "motor neuron")["pt_root_id"].to_list()
    )
    fanc_hl = (
        fn_info.filter(pl.col("tag2") == "hemilineage")
        .group_by("pt_root_id")
        .agg(pl.col("tag").first().alias("hl"))
        .filter(~pl.col("pt_root_id").is_in(fanc_sens | fanc_motor))
        .with_columns(
            pl.when(pl.col("hl").is_in(LACIN_GABA_HEMILINEAGES))
            .then(pl.lit("gaba"))
            .when(pl.col("hl").is_in(LACIN_GLU_HEMILINEAGES))
            .then(pl.lit("glutamate"))
            .when(pl.col("hl").is_in(LACIN_ACH_HEMILINEAGES))
            .then(pl.lit("acetylcholine"))
            .otherwise(None)
            .alias("nt"),
            pl.lit(None).cast(pl.Utf8).alias("ctype"),
        )
        .filter(pl.col("nt").is_not_null())
        .select([pl.col("pt_root_id").alias("cid"), "nt", "ctype"])
    )
    audit["fanc_5th_connectome_lacin_gt"] = per_cell_and_type_diode(
        "FANC (5th Connectome, Female VNC, Pure Lacin Hemilineage GT)",
        fanc_hl,
        fanc_sens,
        fn_e,
        sens_in_min=15,
    )
    fanc_onto_sens = (
        fn_e.filter(pl.col("post_id").is_in(fanc_sens) & (pl.col("weight") >= 5))
        .join(
            fanc_hl.filter(pl.col("nt").is_in(["gaba", "glutamate"])),
            left_on="pre_id",
            right_on="cid",
        )
        .group_by("nt")
        .agg(
            pl.col("weight").sum().alias("syn"),
            pl.col("pre_id").n_unique().alias("n_pre"),
        )
    )
    print("  FANC Lacin GT -> Sensory (w >= 5):", fanc_onto_sens.to_dicts())
    audit["fanc_lacin_onto_sensory_w5"] = fanc_onto_sens.to_dicts()

    # 2. Equal-weight Per-Cell-Type Cluster-Robust Tests Across Full 4 Connectomes
    print("\n=== 2. FULL CONNECTOME PER-CELL-TYPE CLUSTER-ROBUST TESTS ===")
    audit["full_per_type"] = {}
    audit["full_per_type"]["FlyWire_v783"] = per_cell_and_type_diode(
        "FlyWire v783 (All Central/Asc/Desc)",
        fw_n.filter(
            pl.col("super_class").is_in(["central", "ascending", "descending"])
            & pl.col("top_nt").is_in(["acetylcholine", "gaba", "glutamate"])
        ).select(
            [
                pl.col("root_id").alias("cid"),
                pl.col("top_nt").alias("nt"),
                pl.col("cell_type").alias("ctype"),
            ]
        ),
        fw_spiking_sens,
        load_flywire_edges(min_synapses=1),
    )
    audit["full_per_type"]["BANC_v888"] = per_cell_and_type_diode(
        "BANC v888 (All Central/VNC/Asc/Desc)",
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
                pl.coalesce(["cell_type", "fafb_cell_type", "manc_cell_type"]).alias(
                    "ctype"
                ),
            ]
        ),
        bc_spiking_sens,
        load_banc_edges(min_synapses=3),
    )
    audit["full_per_type"]["MANC_v1.0"] = per_cell_and_type_diode(
        "MANC v1.0 (All VNC/Asc/Desc)",
        mn_n.filter(
            pl.col("class").is_in(
                ["intrinsic neuron", "ascending neuron", "descending neuron"]
            )
            & pl.col("predictedNt").is_in(["acetylcholine", "gaba", "glutamate"])
        ).select(
            [
                pl.col("bodyId").alias("cid"),
                pl.col("predictedNt").alias("nt"),
                pl.col("type").alias("ctype"),
            ]
        ),
        mn_sens,
        load_manc_edges(min_synapses=1),
    )
    mc_n = load_malecns_neurons(attach_nt=True).filter(pl.col("status") == "Traced")
    mc_sens = set(
        mc_n.filter(
            pl.col("superclass").is_in(["cb_sensory", "vnc_sensory"])
            & ~pl.col("type").fill_null("").str.contains("^(R[1-8]|OCG)")
        )["bodyId"].to_list()
    )
    audit["full_per_type"]["MaleCNS_v1.0"] = per_cell_and_type_diode(
        "MaleCNS v1.0 (All Central/VNC/Asc/Desc)",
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
            [
                pl.col("bodyId").alias("cid"),
                pl.col("consensus_nt").alias("nt"),
                pl.col("type").alias("ctype"),
            ]
        ),
        mc_sens,
        load_malecns_edges(min_synapses=1),
    )

    # 3. Complete Unfiltered Sensory Modality Census (NO EXCLUSIONS: Photoreceptors, Thermosensors, Everything!)
    print("\n=== 3. UNFILTERED SENSORY SUBCLASS CENSUS (EXPOSING EVERY EXCEPTION) ===")
    bc_inh = bc_n.filter(
        pl.col("super_class").is_in(
            [
                "central_brain_intrinsic",
                "ventral_nerve_cord_intrinsic",
                "ascending",
                "descending",
                "optic_lobe_intrinsic",
            ]
        )
        & pl.col("neurotransmitter_predicted").is_in(["gaba", "glutamate"])
    ).select(
        [
            pl.col("root_id").alias("pre_id"),
            pl.col("neurotransmitter_predicted").alias("nt_pre"),
            pl.col("neurotransmitter_score").alias("nt_score"),
            pl.coalesce(["cell_type", "fafb_cell_type", "manc_cell_type"]).alias(
                "pre_type"
            ),
        ]
    )
    bc_all_sens = (
        bc_e.join(bc_inh, on="pre_id")
        .join(
            bc_n.filter(pl.col("super_class") == "sensory").select(
                [
                    pl.col("root_id").alias("post_id"),
                    pl.col("cell_class"),
                    pl.col("cell_sub_class"),
                ]
            ),
            on="post_id",
        )
        .group_by(["cell_class", "nt_pre"])
        .agg(pl.col("weight").sum().alias("syn"))
        .pivot(on="nt_pre", index="cell_class", values="syn")
        .fill_null(0)
        .with_columns(
            (pl.col("gaba") / (pl.col("gaba") + pl.col("glutamate"))).alias(
                "gaba_share"
            )
        )
        .sort("gaba", descending=True)
    )
    audit["banc_unfiltered_all_sensory_classes"] = bc_all_sens.to_dicts()
    print(
        "  [BANC v888 ALL sensory cell_classes, including optic_lobe_intrinsic -> photoreceptor_neuron]"
    )
    for r in bc_all_sens.to_dicts():
        print(
            f"    {r['cell_class']!s:36s}: GABA={r['gaba']:7,d} | Glu={r['glutamate']:7,d} | GABA%={r['gaba_share'] * 100:6.2f}%"
        )

    # Inspect exact glutamatergic neurons hitting thermosensory_receptor_neuron in BANC & FlyWire!
    thermo_glu = (
        bc_e.join(bc_inh.filter(pl.col("nt_pre") == "glutamate"), on="pre_id")
        .join(
            bc_n.filter(pl.col("cell_class") == "thermosensory_receptor_neuron").select(
                [
                    pl.col("root_id").alias("post_id"),
                    pl.col("cell_type").alias("post_type"),
                ]
            ),
            on="post_id",
        )
        .group_by(["pre_id", "pre_type", "nt_score", "post_type"])
        .agg(pl.col("weight").sum().alias("syn"))
        .sort("syn", descending=True)
    )
    print("\n  [BANC Glutamate -> thermosensory_receptor_neuron top edges]")
    print(thermo_glu.head(10))
    audit["banc_thermosensory_glu_inspect"] = thermo_glu.head(15).to_dicts()

    # FlyWire unfiltered sensory cell_class + cell_sub_class
    fw_inh_all = fw_n.filter(
        pl.col("super_class").is_in(
            [
                "central",
                "ascending",
                "descending",
                "optic",
                "visual_projection",
                "visual_centrifugal",
            ]
        )
        & pl.col("top_nt").is_in(["gaba", "glutamate"])
    ).select(
        [
            pl.col("root_id").alias("pre_id"),
            pl.col("top_nt").alias("nt_pre"),
            pl.col("cell_type").alias("pre_type"),
        ]
    )
    fw_all_sens = (
        load_flywire_edges(min_synapses=5)
        .join(fw_inh_all, on="pre_id")
        .join(
            fw_n.filter(pl.col("super_class") == "sensory").select(
                [
                    pl.col("root_id").alias("post_id"),
                    pl.coalesce(["cell_sub_class", "cell_class"]).alias("sens_group"),
                ]
            ),
            on="post_id",
        )
        .group_by(["sens_group", "nt_pre"])
        .agg(pl.col("weight").sum().alias("syn"))
        .pivot(on="nt_pre", index="sens_group", values="syn")
        .fill_null(0)
        .with_columns(
            (pl.col("gaba") / (pl.col("gaba") + pl.col("glutamate"))).alias(
                "gaba_share"
            )
        )
        .sort("gaba", descending=True)
    )
    audit["flywire_unfiltered_all_sensory_groups"] = fw_all_sens.to_dicts()
    print(
        "\n  [FlyWire v783 ALL sensory groups (including optic -> R1-R8 / ocellar), w >= 5]"
    )
    for r in fw_all_sens.to_dicts():
        print(
            f"    {r['sens_group']!s:36s}: GABA={r['gaba']:7,d} | Glu={r['glutamate']:7,d} | GABA%={r['gaba_share'] * 100:6.2f}%"
        )

    out_path = Path(__file__).resolve().parent / "critic_report.json"
    out_path.write_text(json.dumps(audit, indent=2) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
