"""Reproduce Finding 04 (Direct GABAergic Descending Neurons simultaneously clamp antagonist leg motor pools) across MANC, MaleCNS, and BANC.

Run from the repository root:
    python3 findings/09-fly-descending-gaba-joint-clamp/verify.py
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import polars as pl
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "datasets" / "fly_connectomes"))
from connectomes import (
    load_banc_edges,
    load_banc_neurons,
    load_malecns_edges,
    load_malecns_neurons,
    load_manc_edges,
    load_manc_neurons,
)

ANTAGONIST_JOINTS = [
    ("Tibia", "ti extensor", "ti flexor"),
    ("Trochanter", "tr extensor|tergotr", "tr flexor"),
    ("Coxa", "anterior rotator|promotor", "posterior rotator|remotor"),
]


def evaluate_connectome(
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
    edges5: pl.DataFrame,
) -> dict:
    """Return summary and weight-matched statistics for antagonist leg motor co-innervation."""
    nt_map = {
        int(b): str(nt)
        for b, nt in all_neurons.select([id_col, nt_col]).iter_rows()
        if nt in ("acetylcholine", "gaba", "glutamate")
    }
    role_map = {
        int(b): str(r)
        for b, r in all_neurons.select([id_col, role_col]).iter_rows()
        if r is not None
    }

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
                                "joint": jname,
                                "seg": seg,
                                "side": str(side),
                                "group": f"{tag}|{ntu}",
                                "tot_syn": tot,
                                "hits_both": int(wa[ui] >= 5.0 and wb[ui] >= 5.0),
                                "co_index": 2.0 * min(wa[ui], wb[ui]) / tot,
                            }
                        )

    df = pl.DataFrame(rows).with_columns(
        pl.when(pl.col("tot_syn") < 30)
        .then(pl.lit("15-29"))
        .when(pl.col("tot_syn") < 60)
        .then(pl.lit("30-59"))
        .when(pl.col("tot_syn") < 120)
        .then(pl.lit("60-119"))
        .otherwise(pl.lit("120+"))
        .alias("weight_bin")
    )

    summary = (
        df.group_by("group")
        .agg(
            pl.len().alias("n_joint_instances"),
            pl.col("uid").n_unique().alias("n_unique_neurons"),
            pl.col("tot_syn").median().alias("median_joint_synapses"),
            pl.col("hits_both").mean().alias("frac_hitting_both_antagonists"),
            pl.col("co_index").mean().alias("mean_co_innervation_index"),
        )
        .sort("group")
    )
    wb = (
        df.group_by(["group", "weight_bin"])
        .agg(pl.col("co_index").mean().alias("mean_co_idx"))
        .pivot(on="weight_bin", index="group", values="mean_co_idx")
        .sort("group")
    )

    dn_gaba = df.filter(pl.col("group") == "DN|gaba")["co_index"].to_numpy()
    dn_ach = df.filter(pl.col("group") == "DN|acetylcholine")["co_index"].to_numpy()
    in_gaba = df.filter(pl.col("group") == "VNC_intrinsic|gaba")["co_index"].to_numpy()
    p_vs_dn_ach = float(stats.mannwhitneyu(dn_gaba, dn_ach).pvalue)
    p_vs_in_gaba = float(stats.mannwhitneyu(dn_gaba, in_gaba).pvalue)

    print(f"\n=== {ds_name} ===")
    for r in summary.to_dicts():
        print(
            f"  {r['group']:28s}: instances={r['n_joint_instances']:4d} (cells={r['n_unique_neurons']:4d}) | "
            f"hits_BOTH={r['frac_hitting_both_antagonists'] * 100:5.1f}% | Co-Index={r['mean_co_innervation_index']:.3f}"
        )
    print(f"  MWU p(DN|gaba vs DN|acetylcholine) = {p_vs_dn_ach:.2e}")
    print(f"  MWU p(DN|gaba vs VNC_intrinsic|gaba) = {p_vs_in_gaba:.2e}")

    return {
        "summary": summary.to_dicts(),
        "weight_bin_matched": wb.to_dicts(),
        "p_dn_gaba_vs_dn_ach": p_vs_dn_ach,
        "p_dn_gaba_vs_vnc_gaba": p_vs_in_gaba,
    }


def main() -> None:
    """Run antagonist leg joint co-innervation verification across MANC, MaleCNS, and BANC."""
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

    report = {}
    report["MANC_v1.0"] = evaluate_connectome(
        "MANC v1.0 (Male Adult Nerve Cord)",
        mn.filter(
            (pl.col("class") == "motor neuron")
            & pl.col("somaNeuromere").is_in(["T1", "T2", "T3"])
            & pl.col("somaSide").is_in(["LHS", "RHS"])
            & pl.col("target").is_not_null()
        ),
        "bodyId",
        "somaNeuromere",
        "somaSide",
        "target",
        mn,
        "class",
        "descending neuron",
        "intrinsic neuron",
        "predictedNt",
        load_manc_edges(min_synapses=5),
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
    report["MaleCNS_v1.0"] = evaluate_connectome(
        "MaleCNS v1.0 (Whole Male Brain + VNC)",
        mc_mns,
        "bodyId",
        "somaNeuromere",
        "lr",
        "muscle_target",
        mc,
        "superclass",
        "descending_neuron",
        "vnc_intrinsic",
        "consensus_nt",
        load_malecns_edges(min_synapses=5),
    )

    bc = (
        load_banc_neurons()
        .filter(pl.col("proofread") == "TRUE")
        .with_columns(
            pl.when(pl.col("neuromere").fill_null("").is_in(["T1", "T2", "T3"]))
            .then(pl.col("neuromere"))
            .otherwise(None)
            .alias("tseg")
        )
    )
    bc_mns = bc.filter(
        (pl.col("super_class") == "motor")
        & pl.col("tseg").is_not_null()
        & pl.col("side").is_in(["left", "right"])
    ).join(manc_mn_targets, left_on="manc_cell_type", right_on="type")
    report["BANC_v888"] = evaluate_connectome(
        "BANC v888 (Whole Female Brain + VNC)",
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
        load_banc_edges(min_synapses=5),
    )

    import argparse
    ap = argparse.ArgumentParser(description="Run Drosophila connectome verification.")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "verification_report.json")
    out_json = ap.parse_args().out
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Wrote {out_json}")


if __name__ == "__main__":
    main()
