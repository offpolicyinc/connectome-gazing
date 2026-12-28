"""Adversarial pseudoreplication (per-cell-type cluster test), FANC 4th-cord replication, 3D spatial intermingling null, and upstream circuit audit for Finding 04.

Run from the repository root:
    python3 findings/09-fly-descending-gaba-joint-clamp/review/audit_controls.py
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import polars as pl
from scipy import spatial, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "datasets" / "fly_connectomes"))
from connectomes import (
    RAW_DIR,
    iter_feather_batches,
    load_banc_edges,
    load_banc_neurons,
    load_flywire_neurons,
    load_malecns_edges,
    load_malecns_neurons,
    load_manc_edges,
    load_manc_neurons,
)

ANTAGONIST_JOINTS = [
    ("Tibia", "ti extensor|tibia extensor", "ti flexor|tibia flexor"),
    (
        "Trochanter",
        "tr extensor|tergotr|trochanter extensor",
        "tr flexor|trochanter flexor",
    ),
    ("Coxa", "anterior rotator|promotor", "posterior rotator|remotor"),
]

LACIN_GABA_HL = {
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
LACIN_GLU_HL = {"02A", "2A", "08A", "8A", "14A", "16B", "21A", "24B"}
LACIN_ACH_HL = {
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


def bootstrap_ci(arr: np.ndarray, n_boot: int = 4000, seed: int = 42) -> list[float]:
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


def cluster_audit_connectome(
    ds_name: str,
    mns_df: pl.DataFrame,
    id_col: str,
    seg_col: str,
    side_col: str,
    target_col: str,
    all_neurons: pl.DataFrame,
    role_col: str,
    dn_label: str,
    intr_label: str,
    nt_col: str,
    type_col: str,
    edges5: pl.DataFrame,
) -> tuple[dict, pl.DataFrame]:
    """Compute instance-level, per-neuron, and STRICT per-cell-type cluster-aggregated statistics."""
    nt_map = {}
    role_map = {}
    type_map = {}
    for uid, nt, rl, tp in all_neurons.select(
        [id_col, nt_col, role_col, type_col]
    ).iter_rows():
        u_i = int(uid)
        if nt in ("acetylcholine", "gaba", "glutamate"):
            nt_map[u_i] = str(nt)
        if rl is not None:
            role_map[u_i] = str(rl)
        type_map[u_i] = (
            str(tp) if (tp is not None and str(tp) != "") else f"untyped_{u_i}"
        )

    rows = []
    for jname, pat_a, pat_b in ANTAGONIST_JOINTS:
        for seg in ["T1", "T2", "T3"]:
            for side in sorted(
                x for x in mns_df[side_col].unique().to_list() if x is not None
            ):
                sm = mns_df.filter(
                    (pl.col(seg_col) == seg) & (pl.col(side_col) == side)
                )
                pool_a = set(
                    sm.filter(
                        pl.col(target_col).str.to_lowercase().str.contains(pat_a)
                    )[id_col].to_list()
                )
                pool_b = (
                    set(
                        sm.filter(
                            pl.col(target_col).str.to_lowercase().str.contains(pat_b)
                        )[id_col].to_list()
                    )
                    - pool_a
                )
                if not pool_a or not pool_b:
                    continue
                es = edges5.filter(pl.col("post_id").is_in(pool_a | pool_b))
                wa, wb = defaultdict(float), defaultdict(float)
                for u, v, w in es.select(["pre_id", "post_id", "weight"]).iter_rows():
                    if int(v) in pool_a:
                        wa[int(u)] += float(w)
                    else:
                        wb[int(u)] += float(w)
                for ui in set(wa) | set(wb):
                    tot = wa[ui] + wb[ui]
                    if tot < 15.0:
                        continue
                    ntu, rlu = nt_map.get(ui), role_map.get(ui)
                    if ntu and rlu in (dn_label, intr_label):
                        tag = "DN" if rlu == dn_label else "VNC_intrinsic"
                        rows.append(
                            {
                                "uid": ui,
                                "ctype": type_map[ui],
                                "joint": jname,
                                "seg": seg,
                                "side": str(side),
                                "group": f"{tag}|{ntu}",
                                "wa": wa[ui],
                                "wb": wb[ui],
                                "tot_syn": tot,
                                "hits_both": float(wa[ui] >= 5.0 and wb[ui] >= 5.0),
                                "co_index": 2.0 * min(wa[ui], wb[ui]) / tot,
                            }
                        )

    df = pl.DataFrame(rows)
    by_neuron = df.group_by(["group", "uid", "ctype"]).agg(
        pl.len().alias("n_joints"),
        pl.col("tot_syn").sum().alias("sum_motor_syn"),
        pl.col("tot_syn").max().alias("max_joint_syn"),
        pl.col("hits_both").mean().alias("neuron_hits_both"),
        pl.col("co_index").mean().alias("neuron_co_idx"),
        (pl.col("co_index") * pl.col("tot_syn"))
        .sum()
        .truediv(pl.col("tot_syn").sum())
        .alias("w_co_idx"),
    )
    by_type = by_neuron.group_by(["group", "ctype"]).agg(
        pl.len().alias("n_neurons"),
        pl.col("n_joints").sum().alias("total_joint_instances"),
        pl.col("sum_motor_syn").mean().alias("mean_motor_syn"),
        pl.col("max_joint_syn").max().alias("max_joint_syn"),
        pl.col("neuron_hits_both").mean().alias("type_hits_both"),
        pl.col("neuron_co_idx").mean().alias("type_co_idx"),
        pl.col("w_co_idx").mean().alias("type_weighted_co_idx"),
    )

    print(
        f"\n=== {ds_name} : STRICT PER-CELL-TYPE CLUSTER-AGGREGATED AUDIT (1 obs per unique cell type!) ==="
    )
    res: dict = {
        "per_type_summary": {},
        "high_weight_types_ge60": {},
        "all_dn_gaba_types": [],
    }
    type_vecs: dict[str, np.ndarray] = {}
    hw_vecs: dict[str, np.ndarray] = {}

    for grp in sorted(by_type["group"].unique().to_list()):
        sub = by_type.filter(pl.col("group") == grp)
        arr = sub["type_co_idx"].to_numpy()
        w_arr = sub["type_weighted_co_idx"].to_numpy()
        hb_arr = sub["type_hits_both"].to_numpy()
        type_vecs[grp] = arr
        ci = bootstrap_ci(arr)
        hw = sub.filter(pl.col("max_joint_syn") >= 60)
        hw_arr = hw["type_co_idx"].to_numpy()
        hw_vecs[grp] = hw_arr
        hw_ci = bootstrap_ci(hw_arr)
        res["per_type_summary"][grp] = {
            "n_unique_types": int(sub.height),
            "n_unique_neurons": int(sub["n_neurons"].sum()),
            "n_joint_instances": int(sub["total_joint_instances"].sum()),
            "type_mean_co_idx_ci95": ci,
            "type_weighted_co_idx_mean": float(w_arr.mean()),
            "type_mean_hits_both": float(hb_arr.mean()),
            "n_types_max_joint_ge60": int(hw.height),
            "ge60_type_mean_co_idx_ci95": hw_ci,
        }
        print(
            f"  {grp:24s}: types={sub.height:4d} (cells={sub['n_neurons'].sum():4d}, inst={sub['total_joint_instances'].sum():4d}) | "
            f"type_CoIdx={ci[0]:.3f} [{ci[1]:.3f}, {ci[2]:.3f}] | type_hitsBoth={hb_arr.mean() * 100:5.1f}% | "
            f"ge60_types={hw.height:3d} -> CoIdx={hw_ci[0]:.3f}"
        )

    if "DN|gaba" in type_vecs and "DN|acetylcholine" in type_vecs:
        p_t_ach = float(
            stats.mannwhitneyu(
                type_vecs["DN|gaba"],
                type_vecs["DN|acetylcholine"],
                alternative="greater",
            ).pvalue
        )
        p_t_intr = float(
            stats.mannwhitneyu(
                type_vecs["DN|gaba"],
                type_vecs["VNC_intrinsic|gaba"],
                alternative="greater",
            ).pvalue
        )
        res["p_per_type_dn_gaba_vs_dn_ach"] = p_t_ach
        res["p_per_type_dn_gaba_vs_vnc_gaba"] = p_t_intr
        print(
            f"  STRICT Per-Cell-Type MWU p(DN|gaba > DN|acetylcholine)  = {p_t_ach:.3e}"
        )
        print(
            f"  STRICT Per-Cell-Type MWU p(DN|gaba > VNC_intrinsic|gaba) = {p_t_intr:.3e}"
        )

        if (
            len(hw_vecs.get("DN|gaba", [])) >= 3
            and len(hw_vecs.get("DN|acetylcholine", [])) >= 3
        ):
            p_hw_ach = float(
                stats.mannwhitneyu(
                    hw_vecs["DN|gaba"],
                    hw_vecs["DN|acetylcholine"],
                    alternative="greater",
                ).pvalue
            )
            p_hw_intr = float(
                stats.mannwhitneyu(
                    hw_vecs["DN|gaba"],
                    hw_vecs["VNC_intrinsic|gaba"],
                    alternative="greater",
                ).pvalue
            )
            res["p_ge60_type_dn_gaba_vs_dn_ach"] = p_hw_ach
            res["p_ge60_type_dn_gaba_vs_vnc_gaba"] = p_hw_intr
            print(
                f"  STRICT >=60-syn Per-Cell-Type MWU p(DN|gaba > DN|ach)   = {p_hw_ach:.3e}"
            )
            print(
                f"  STRICT >=60-syn Per-Cell-Type MWU p(DN|gaba > VNC|gaba) = {p_hw_intr:.3e}"
            )

    # Full unedited roster of ALL DN|gaba cell types (no cherry-picking!)
    dn_gaba_roster = (
        by_type.filter(pl.col("group") == "DN|gaba")
        .sort("total_joint_instances", descending=True)
        .to_dicts()
    )
    res["all_dn_gaba_types"] = dn_gaba_roster
    print(f"  All {len(dn_gaba_roster)} unique DN|gaba cell types in {ds_name}:")
    for r in dn_gaba_roster:
        print(
            f"    {r['ctype']:18s}: cells={r['n_neurons']} | joints_hit={r['total_joint_instances']:2d} | "
            f"mean_motor_syn={r['mean_motor_syn']:6.1f} | hits_both={r['type_hits_both'] * 100:5.1f}% | CoIdx={r['type_co_idx']:.3f}"
        )
    return res, df


def main() -> None:
    """Execute complete adversarial red-team suite on Finding 04."""
    audit: dict = {}

    # 1. Per-Cell-Type Cluster Audit Across MANC, MaleCNS, BANC, AND FANC (4th VNC!)
    mn = load_manc_neurons().filter(pl.col("status") == "Traced")
    manc_mn_targets = (
        mn.filter(
            (pl.col("class") == "motor neuron")
            & pl.col("target").is_not_null()
            & pl.col("type").is_not_null()
        )
        .group_by("type")
        .agg(pl.col("target").mode().first().alias("muscle_target"))
    )
    mn_e5 = load_manc_edges(min_synapses=5)
    manc_mns = mn.filter(
        (pl.col("class") == "motor neuron")
        & pl.col("somaNeuromere").is_in(["T1", "T2", "T3"])
        & pl.col("somaSide").is_in(["LHS", "RHS"])
        & pl.col("target").is_not_null()
    )
    audit["MANC_v1.0"], manc_inst_df = cluster_audit_connectome(
        "MANC v1.0",
        manc_mns,
        "bodyId",
        "somaNeuromere",
        "somaSide",
        "target",
        mn,
        "class",
        "descending neuron",
        "intrinsic neuron",
        "predictedNt",
        "type",
        mn_e5,
    )

    mc = load_malecns_neurons(attach_nt=True).filter(pl.col("status") == "Traced")
    mc_mns = (
        mc.filter(
            (pl.col("superclass") == "vnc_motor")
            & pl.col("somaNeuromere").is_in(["T1", "T2", "T3"])
        )
        .with_columns(
            pl.col("rootSide").fill_null(pl.col("somaSide")).alias("lr"),
            pl.coalesce(["mancType", "type"]).alias("mt"),
        )
        .join(manc_mn_targets, left_on="mt", right_on="type")
        .filter(pl.col("lr").is_in(["L", "R"]))
    )
    audit["MaleCNS_v1.0"], _ = cluster_audit_connectome(
        "MaleCNS v1.0",
        mc_mns,
        "bodyId",
        "somaNeuromere",
        "lr",
        "muscle_target",
        mc.with_columns(
            pl.coalesce(["type", "mancType", "flywireType"]).alias("utype")
        ),
        "superclass",
        "descending_neuron",
        "vnc_intrinsic",
        "consensus_nt",
        "utype",
        load_malecns_edges(min_synapses=5),
    )

    bc = (
        load_banc_neurons()
        .filter(pl.col("proofread") == "TRUE")
        .with_columns(
            pl.when(pl.col("neuromere").fill_null("").is_in(["T1", "T2", "T3"]))
            .then(pl.col("neuromere"))
            .otherwise(None)
            .alias("tseg"),
            pl.coalesce(["cell_type", "manc_cell_type", "fafb_cell_type"]).alias(
                "utype"
            ),
        )
    )
    bc_mns = bc.filter(
        (pl.col("super_class") == "motor")
        & pl.col("tseg").is_not_null()
        & pl.col("side").is_in(["left", "right"])
    ).join(manc_mn_targets, left_on="manc_cell_type", right_on="type")
    audit["BANC_v888"], _ = cluster_audit_connectome(
        "BANC v888",
        bc_mns,
        "root_id",
        "tseg",
        "side",
        "muscle_target",
        bc,
        "super_class",
        "descending",
        "ventral_nerve_cord_intrinsic",
        "neurotransmitter_predicted",
        "utype",
        load_banc_edges(min_synapses=5),
    )

    # 4th Connectome Replication: FANC (Female Adult Nerve Cord, Azevedo/Lesser 2024 Nature)
    fn_info = pl.read_parquet(RAW_DIR / "fanc" / "neuron_information.parquet").filter(
        pl.col("valid")
    )
    fn_cids = (
        pl.read_parquet(RAW_DIR / "fanc" / "cell_ids_v2.parquet")
        .filter(pl.col("valid"))
        .select([pl.col("id").cast(pl.Utf8).alias("fanc_cid"), pl.col("pt_root_id")])
    )
    fn_e_raw = pl.read_parquet(
        RAW_DIR
        / "fanc"
        / "synapses_nov2022_human_readable_connectioncounts_countthresh3.parquet"
    )
    p_cols = fn_e_raw.columns
    fn_e5 = fn_e_raw.rename(
        {
            (
                "pre_pt_root_id" if "pre_pt_root_id" in p_cols else "pre_root_id"
            ): "pre_id",
            (
                "post_pt_root_id" if "post_pt_root_id" in p_cols else "post_root_id"
            ): "post_id",
            "num_synapses": "weight",
        }
    ).filter(pl.col("weight") >= 5)

    # Reconstruct FANC leg MNs with segment, side, and muscle innervated directly from FANC tags!
    fanc_mn_musc = (
        fn_info.filter(pl.col("tag2") == "muscle innervated")
        .group_by("pt_root_id")
        .agg(pl.col("tag").first().alias("muscle"))
    )
    fanc_mn_leg = (
        fn_info.filter(
            pl.col("tag").is_in(
                [
                    "innervates T1 leg",
                    "innervates T2 leg",
                    "innervates T3 leg",
                    "soma in T1",
                    "soma in T2",
                    "soma in T3",
                ]
            )
        )
        .with_columns(pl.col("tag").str.extract(r"(T[123])", 1).alias("seg"))
        .group_by("pt_root_id")
        .agg(pl.col("seg").first().alias("seg"))
    )
    fanc_side = (
        fn_info.filter(pl.col("tag").is_in(["left soma", "right soma"]))
        .group_by("pt_root_id")
        .agg(pl.col("tag").first().alias("side"))
    )
    # Also check peripheral_nerves for MNs whose soma side tag is missing
    fn_pn = pl.read_parquet(RAW_DIR / "fanc" / "peripheral_nerves.parquet").filter(
        pl.col("valid")
    )
    fanc_nerve_meta = (
        fn_pn.filter(pl.col("tag").str.contains("leg nerve"))
        .with_columns(
            pl.when(pl.col("tag").str.contains("left"))
            .then(pl.lit("left"))
            .otherwise(pl.lit("right"))
            .alias("nside"),
            pl.col("tag").str.extract(r"(T[123])", 1).alias("nseg"),
        )
        .group_by("pt_root_id")
        .agg(pl.col("nside").first(), pl.col("nseg").first())
    )
    fanc_mns = (
        fanc_mn_musc.join(fanc_mn_leg, on="pt_root_id", how="left")
        .join(fanc_side, on="pt_root_id", how="left")
        .join(fanc_nerve_meta, on="pt_root_id", how="left")
        .with_columns(
            pl.coalesce(["seg", "nseg"]).alias("fseg"),
            pl.when(pl.col("side") == "left soma")
            .then(pl.lit("left"))
            .when(pl.col("side") == "right soma")
            .then(pl.lit("right"))
            .otherwise(pl.col("nside"))
            .alias("fside"),
        )
        .filter(
            pl.col("fseg").is_in(["T1", "T2", "T3"])
            & pl.col("fside").is_in(["left", "right"])
        )
    )

    # FANC roles + NT: intrinsic neurons get PURE Lacin (2019) ground-truth hemilineage NT; DNs get homolog NT from BANC fanc_match or FANC neuron identity tag matched to MANC/FlyWire!
    fanc_dn_ids = set(
        fn_info.filter(pl.col("tag") == "descending")["pt_root_id"].to_list()
    )
    fanc_ident = (
        fn_info.filter(pl.col("tag2") == "neuron identity")
        .group_by("pt_root_id")
        .agg(pl.col("tag").first().alias("fanc_ident_tag"))
    )
    fanc_hl = (
        fn_info.filter(pl.col("tag2") == "hemilineage")
        .group_by("pt_root_id")
        .agg(pl.col("tag").first().alias("hl"))
    )
    banc_fanc_map = (
        load_banc_neurons()
        .filter(pl.col("fanc_match").is_not_null())
        .join(fn_cids, left_on="fanc_match", right_on="fanc_cid")
        .group_by("pt_root_id")
        .agg(
            pl.coalesce(["cell_type", "manc_cell_type", "fafb_cell_type"])
            .first()
            .alias("banc_homolog_type"),
            pl.col("neurotransmitter_predicted").first().alias("banc_homolog_nt"),
        )
    )
    manc_type_nt = (
        mn.filter(
            pl.col("type").is_not_null()
            & pl.col("predictedNt").is_in(["acetylcholine", "gaba", "glutamate"])
        )
        .group_by("type")
        .agg(pl.col("predictedNt").mode().first().alias("manc_homolog_nt"))
    )
    fw_type_nt = (
        load_flywire_neurons()
        .filter(
            pl.col("cell_type").is_not_null()
            & pl.col("top_nt").is_in(["acetylcholine", "gaba", "glutamate"])
        )
        .group_by("cell_type")
        .agg(pl.col("top_nt").mode().first().alias("fw_homolog_nt"))
    )

    all_fanc_roots = (
        fn_info.select("pt_root_id")
        .unique()
        .join(fanc_ident, on="pt_root_id", how="left")
        .join(fanc_hl, on="pt_root_id", how="left")
        .join(banc_fanc_map, on="pt_root_id", how="left")
        .join(manc_type_nt, left_on="fanc_ident_tag", right_on="type", how="left")
        .join(fw_type_nt, left_on="fanc_ident_tag", right_on="cell_type", how="left")
        .with_columns(
            pl.when(pl.col("pt_root_id").is_in(fanc_dn_ids))
            .then(pl.lit("descending"))
            .when(pl.col("hl").is_not_null())
            .then(pl.lit("intrinsic"))
            .otherwise(None)
            .alias("frole"),
            pl.when(pl.col("pt_root_id").is_in(fanc_dn_ids))
            .then(pl.coalesce(["manc_homolog_nt", "banc_homolog_nt", "fw_homolog_nt"]))
            .when(pl.col("hl").is_in(LACIN_GABA_HL))
            .then(pl.lit("gaba"))
            .when(pl.col("hl").is_in(LACIN_GLU_HL))
            .then(pl.lit("glutamate"))
            .when(pl.col("hl").is_in(LACIN_ACH_HL))
            .then(pl.lit("acetylcholine"))
            .otherwise(None)
            .alias("fnt"),
            pl.coalesce(["banc_homolog_type", "fanc_ident_tag"]).alias("ftype"),
        )
    )
    audit["FANC_4th_connectome"], _ = cluster_audit_connectome(
        "FANC (4th VNC Connectome, Female, Lacin GT Intrinsics + Homolog-Matched DNs)",
        fanc_mns,
        "pt_root_id",
        "fseg",
        "fside",
        "muscle",
        all_fanc_roots,
        "frole",
        "descending",
        "intrinsic",
        "fnt",
        "ftype",
        fn_e5,
    )

    # 2. 3D Spatial Intermingling & Arbor Volume Null in MANC (8 nm voxels -> um!)
    print(
        "\n=== 2. 3D SPATIAL INTERMINGLING & ARBOR BOUNDING-BOX VOLUME NULL (MANC 8nm SITES) ==="
    )
    mn_ids_set = set(manc_mns["bodyId"].to_list())
    # Stream manc-sites.feather keeping ONLY synapses onto leg motor neurons!
    mn_site_chunks = []
    for batch_df in iter_feather_batches(RAW_DIR / "manc-sites.feather", batch_step=64):
        sub = batch_df.filter(pl.col("body_post").is_in(mn_ids_set)).select(
            ["body_pre", "body_post", "x_pre", "y_pre", "z_pre"]
        )
        if sub.height > 0:
            mn_site_chunks.append(sub)
    mn_sites = pl.concat(mn_site_chunks).with_columns(
        (pl.col("x_pre") * 0.008).alias("x_um"),
        (pl.col("y_pre") * 0.008).alias("y_um"),
        (pl.col("z_pre") * 0.008).alias("z_um"),
    )
    print(f"  Loaded {mn_sites.height:,} 3D motor-dendrite postsynaptic sites in MANC")

    # Test A: How closely do Flexor and Extensor motor neuron dendrites intermingle in 3D space inside each joint?
    nn_dists = []
    for jname, pat_a, pat_b in ANTAGONIST_JOINTS:
        for seg in ["T1", "T2", "T3"]:
            for side in ["LHS", "RHS"]:
                sm = manc_mns.filter(
                    (pl.col("somaNeuromere") == seg) & (pl.col("somaSide") == side)
                )
                pool_a = set(
                    sm.filter(pl.col("target").str.to_lowercase().str.contains(pat_a))[
                        "bodyId"
                    ].to_list()
                )
                pool_b = (
                    set(
                        sm.filter(
                            pl.col("target").str.to_lowercase().str.contains(pat_b)
                        )["bodyId"].to_list()
                    )
                    - pool_a
                )
                pts_a = (
                    mn_sites.filter(pl.col("body_post").is_in(pool_a))
                    .select(["x_um", "y_um", "z_um"])
                    .to_numpy()
                )
                pts_b = (
                    mn_sites.filter(pl.col("body_post").is_in(pool_b))
                    .select(["x_um", "y_um", "z_um"])
                    .to_numpy()
                )
                if len(pts_a) >= 20 and len(pts_b) >= 20:
                    d_ab, _ = spatial.cKDTree(pts_b).query(pts_a, k=1)
                    d_ba, _ = spatial.cKDTree(pts_a).query(pts_b, k=1)
                    nn_dists.append(
                        {
                            "joint": jname,
                            "seg": seg,
                            "side": side,
                            "median_flex_to_ext_um": float(
                                np.median(np.concatenate([d_ab, d_ba]))
                            ),
                            "frac_within_3um": float(
                                (np.concatenate([d_ab, d_ba]) <= 3.0).mean()
                            ),
                            "frac_within_5um": float(
                                (np.concatenate([d_ab, d_ba]) <= 5.0).mean()
                            ),
                        }
                    )
    nn_df = pl.DataFrame(nn_dists)
    print(
        f"  3D Antagonist Dendrite Intermingling across {nn_df.height} joint-neuromeres: "
        f"median nearest-antagonist synapse = {nn_df['median_flex_to_ext_um'].median():.2f} um | "
        f"within <= 3 um = {nn_df['frac_within_3um'].mean() * 100:.1f}% | within <= 5 um = {nn_df['frac_within_5um'].mean() * 100:.1f}%"
    )
    audit["manc_3d_antagonist_dendrite_intermingling"] = {
        "n_joint_neuromeres": int(nn_df.height),
        "median_nearest_antagonist_cleft_um": float(
            nn_df["median_flex_to_ext_um"].median()
        ),
        "mean_frac_within_3um": float(nn_df["frac_within_3um"].mean()),
        "mean_frac_within_5um": float(nn_df["frac_within_5um"].mean()),
    }

    # Test B: Compare 3D motor-synapse spatial volume (80% span dX*dY*dZ in um^3) AND local 5-um proximity to the UNCHOSEN antagonist
    # for high-weight (>= 60 joint synapses) DN|gaba vs DN|acetylcholine vs VNC_intrinsic|gaba!
    hw_inst = manc_inst_df.filter(pl.col("tot_syn") >= 60)
    spatial_rows = []
    for row in hw_inst.to_dicts():
        uid, jname, seg, side, grp = (
            row["uid"],
            row["joint"],
            row["seg"],
            row["side"],
            row["group"],
        )
        pat_a, pat_b = next((pa, pb) for jn, pa, pb in ANTAGONIST_JOINTS if jn == jname)
        sm = manc_mns.filter(
            (pl.col("somaNeuromere") == seg) & (pl.col("somaSide") == side)
        )
        pool_a = set(
            sm.filter(pl.col("target").str.to_lowercase().str.contains(pat_a))[
                "bodyId"
            ].to_list()
        )
        pool_b = (
            set(
                sm.filter(pl.col("target").str.to_lowercase().str.contains(pat_b))[
                    "bodyId"
                ].to_list()
            )
            - pool_a
        )
        u_pts = (
            mn_sites.filter(
                (pl.col("body_pre") == uid) & pl.col("body_post").is_in(pool_a | pool_b)
            )
            .select(["x_um", "y_um", "z_um"])
            .to_numpy()
        )
        if len(u_pts) < 20:
            continue
        span80 = np.percentile(u_pts, 90, axis=0) - np.percentile(u_pts, 10, axis=0)
        vol80 = float(np.prod(np.maximum(span80, 1.0)))
        # Measure distance from neuron's actual motor release sites to BOTH antagonist dendrite clouds!
        pts_a = (
            mn_sites.filter(pl.col("body_post").is_in(pool_a))
            .select(["x_um", "y_um", "z_um"])
            .to_numpy()
        )
        pts_b = (
            mn_sites.filter(pl.col("body_post").is_in(pool_b))
            .select(["x_um", "y_um", "z_um"])
            .to_numpy()
        )
        da, _ = spatial.cKDTree(pts_a).query(u_pts, k=1)
        db, _ = spatial.cKDTree(pts_b).query(u_pts, k=1)
        # How close does the axon pass to the LESS-targeted antagonist pool?
        dist_to_minor_pool = float(
            np.percentile(db if row["wa"] >= row["wb"] else da, 10)
        )
        frac_boutons_within_3um_of_minor = float(
            ((db if row["wa"] >= row["wb"] else da) <= 3.0).mean()
        )
        spatial_rows.append(
            {
                "group": grp,
                "uid": uid,
                "ctype": row["ctype"],
                "co_index": row["co_index"],
                "vol80_um3": vol80,
                "p10_dist_to_minor_pool_um": dist_to_minor_pool,
                "frac_boutons_within_3um_of_minor_pool": frac_boutons_within_3um_of_minor,
            }
        )
    sp_df = (
        pl.DataFrame(spatial_rows)
        .group_by("group")
        .agg(
            pl.len().alias("n_hw_instances"),
            pl.col("co_index").mean().alias("mean_co_index"),
            pl.col("vol80_um3").median().alias("median_80pct_arbor_vol_um3"),
            pl.col("p10_dist_to_minor_pool_um")
            .median()
            .alias("median_p10_dist_to_minor_antagonist_um"),
            pl.col("frac_boutons_within_3um_of_minor_pool")
            .mean()
            .alias("mean_frac_boutons_within_3um_of_minor_pool"),
        )
        .sort("group")
    )
    print(
        "  [3D Spatial Arbor Volume & Proximity to Minor Antagonist at >= 60 Joint Synapses]"
    )
    for r in sp_df.to_dicts():
        print(
            f"    {r['group']:24s}: n={r['n_hw_instances']:3d} | CoIdx={r['mean_co_index']:.3f} | "
            f"med_Vol80={r['median_80pct_arbor_vol_um3']:8.0f} um^3 | "
            f"med_p10_dist_to_minor={r['median_p10_dist_to_minor_antagonist_um']:4.2f} um | "
            f"boutons<=3um_from_minor={r['mean_frac_boutons_within_3um_of_minor_pool'] * 100:5.1f}%"
        )
    audit["manc_3d_spatial_null_ge60"] = sp_df.to_dicts()

    # 3. NT Confidence & Upstream Brain Drivers of the Clamping GABA DNs
    print("\n=== 3. NT CONFIDENCE & UPSTREAM BRAIN DRIVERS OF CLAMPING GABA DNs ===")
    clamp_types = [
        "DNg105",
        "DNxl055",
        "DNg93",
        "DNxl046",
        "DNg74_a",
        "DNg74_b",
        "DNg74",
        "DNxl040",
        "DNxl041",
        "DNge079",
        "DNxl080",
        "DNxl048",
    ]
    manc_nt_scores = (
        mn.filter(pl.col("type").is_in(clamp_types))
        .select(
            [
                "bodyId",
                "type",
                "predictedNt",
                "predictedNtProb",
                "ntGabaProb",
                "ntAcetylcholineProb",
                "ntGlutamateProb",
            ]
        )
        .sort("type")
    )
    print("  MANC NT probabilities for clamping GABA DNs:")
    print(manc_nt_scores)
    audit["manc_clamp_dn_nt_probs"] = manc_nt_scores.to_dicts()

    banc_nt_scores = (
        load_banc_neurons()
        .filter(
            pl.col("cell_type").is_in(clamp_types)
            | pl.col("manc_cell_type").is_in(clamp_types)
        )
        .select(
            [
                "root_id",
                "cell_type",
                "manc_cell_type",
                "neurotransmitter_predicted",
                "neurotransmitter_score",
                "neurotransmitter_verified",
            ]
        )
        .sort("cell_type")
    )
    print("  BANC NT scores & verified status for clamping GABA DNs:")
    print(banc_nt_scores)
    audit["banc_clamp_dn_nt_scores"] = banc_nt_scores.to_dicts()

    # Upstream inputs in BANC to clamping GABA DNs
    bc_all = load_banc_neurons()
    clamp_bc_ids = set(banc_nt_scores["root_id"].to_list())
    bc_up = (
        load_banc_edges(min_synapses=10)
        .filter(pl.col("post_id").is_in(clamp_bc_ids))
        .join(
            bc_all.select(
                [
                    pl.col("root_id").alias("pre_id"),
                    pl.col("super_class").alias("pre_sc"),
                    pl.col("cell_class").alias("pre_cc"),
                    pl.coalesce(
                        ["cell_type", "fafb_cell_type", "manc_cell_type"]
                    ).alias("pre_type"),
                    pl.col("neurotransmitter_predicted").alias("pre_nt"),
                ]
            ),
            on="pre_id",
        )
        .group_by(["pre_sc", "pre_cc", "pre_type", "pre_nt"])
        .agg(
            pl.col("weight").sum().alias("syn"),
            pl.col("post_id").n_unique().alias("n_dn_targets"),
        )
        .sort("syn", descending=True)
        .head(20)
    )
    print("  Top upstream drivers of clamping GABA DNs in BANC (w >= 10):")
    print(bc_up)
    audit["banc_upstream_drivers_of_clamp_dns"] = bc_up.to_dicts()

    out_path = Path(__file__).resolve().parent / "critic_report.json"
    out_path.write_text(json.dumps(audit, indent=2) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
