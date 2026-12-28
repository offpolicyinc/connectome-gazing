"""Verify distal input-impedance anti-democracy and Martinotti shunt amplification.

Run from the repository root with:
`VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
uv run --with numpy --with scipy --with pandas --with pyarrow \
python3 neuro/conjectures/03-cortical-connectome/explorers/dendritic_logic/\
candidates/cand_02_distal_impedance_antidemocracy_shunt/verify_claim.py \
--data-dir datasets/mouse_connectomes/cache/discovery \
--out neuro/conjectures/03-cortical-connectome/explorers/dendritic_logic/\
cache/cand_02_discovery_report.json`
"""

from __future__ import annotations

import argparse
import gc
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

DEND_COMPARTMENTS = {"basal", "apical_trunk", "apical_oblique", "apical_tuft"}
POST_EXC_TYPES = {"23P", "4P", "5P-IT", "5P-ET", "5P-NP", "6P-IT", "6P-CT"}


def benjamini_hochberg_fdr(p_values: list[float]) -> list[float]:
    """Return Benjamini-Hochberg FDR q-values for a list of raw p-values."""
    p = np.asarray(p_values, dtype=np.float64)
    n = len(p)
    if n == 0:
        return []
    order = np.argsort(p)
    ranked_p = p[order]
    ranks = np.arange(1, n + 1, dtype=np.float64)
    q_sorted = np.minimum.accumulate((ranked_p * n / ranks)[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0.0, 1.0)
    q_out = np.empty(n, dtype=np.float64)
    q_out[order] = q_sorted
    return [float(x) for x in q_out]


def summarize_replicates(
    unit_effects: dict[str, float], expected_sign: int = 1
) -> dict[str, Any]:
    """Return replicate sign consistency, t-test, and leave-one-out max p-value."""
    clean = {
        str(k): float(v) for k, v in sorted(unit_effects.items()) if np.isfinite(v)
    }
    n_units = len(clean)
    if n_units < 4:
        return {"passed": False, "n_units": n_units}
    vals = np.asarray(list(clean.values()), dtype=np.float64)
    matches = int(np.sum(np.sign(vals) == np.sign(expected_sign)))
    sign_frac = matches / n_units
    t_res = stats.ttest_1samp(vals, popmean=0.0)
    p_t = float(t_res.pvalue)
    loo_max_p = 0.0
    for idx in range(n_units):
        sub = np.delete(vals, idx)
        loo_max_p = max(loo_max_p, float(stats.ttest_1samp(sub, popmean=0.0).pvalue))
    passed = bool(
        (np.sign(np.mean(vals)) == np.sign(expected_sign))
        and (sign_frac >= 0.80)
        and (p_t < 0.01)
        and (loo_max_p < 0.025)
    )
    return {
        "passed": passed,
        "n_units": n_units,
        "mean_effect": round(float(np.mean(vals)), 6),
        "sem_effect": round(float(stats.sem(vals)), 6),
        "sign_consistent_count": matches,
        "sign_consistent_fraction": round(sign_frac, 4),
        "t_stat": round(float(t_res.statistic), 4),
        "p_two_sided": p_t,
        "leave_one_out_max_p": loo_max_p,
        "unit_effects": {k: round(v, 6) for k, v in clean.items()},
    }


def intra_branchlet_order_permutation(
    branch_uids: np.ndarray,
    positions: np.ndarray,
    values: np.ndarray,
    n_perm: int = 2000,
    seed: int = 20261226,
) -> dict[str, Any]:
    """Return within-branchlet standardized r and exact permutation p-value."""
    mask = np.isfinite(positions) & np.isfinite(values)
    b = branch_uids[mask]
    d = positions[mask].astype(np.float64)
    f = values[mask].astype(np.float64)
    order = np.argsort(b, kind="mergesort")
    b_s, d_s, f_s = b[order], d[order], f[order]
    splits = np.split(np.arange(len(d_s)), np.flatnonzero(np.diff(b_s)) + 1)
    valid = [
        sl
        for sl in splits
        if len(sl) >= 2 and np.std(d_s[sl]) > 1e-9 and np.std(f_s[sl]) > 1e-9
    ]
    if len(valid) < 10:
        return {"n_valid_branchlets": len(valid), "p_two_sided": 1.0}

    d_norm = np.concatenate(
        [(d_s[sl] - np.mean(d_s[sl])) / np.std(d_s[sl]) for sl in valid]
    )
    f_chunks = [(f_s[sl] - np.mean(f_s[sl])) / np.std(f_s[sl]) for sl in valid]
    f_norm = np.concatenate(f_chunks)
    n_tot = len(d_norm)
    obs_r = float(np.dot(d_norm, f_norm) / n_tot)

    rng = np.random.default_rng(seed)
    null_r = np.empty(n_perm, dtype=np.float64)
    lengths = [len(c) for c in f_chunks]
    offsets = np.cumsum([0, *lengths[:-1]])
    buf = f_norm.copy()
    for k in range(n_perm):
        for off, chunk in zip(offsets, f_chunks):
            buf[off : off + len(chunk)] = rng.permutation(chunk)
        null_r[k] = float(np.dot(d_norm, buf) / n_tot)

    null_mean = float(np.mean(null_r))
    null_sd = float(np.std(null_r, ddof=1))
    z_val = (obs_r - null_mean) / max(null_sd, 1e-12)
    p_emp = float(
        (1 + int(np.sum(np.abs(null_r - null_mean) >= abs(obs_r - null_mean))))
        / (n_perm + 1)
    )
    return {
        "n_valid_branchlets": int(len(valid)),
        "n_synapses_tested": int(n_tot),
        "obs_within_branchlet_r": round(obs_r, 6),
        "null_mean": round(null_mean, 6),
        "null_sd": round(null_sd, 6),
        "z_null": round(z_val, 4),
        "p_two_sided": p_emp,
    }


def paired_neuron_zone_shift(
    df_sub: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Return per-neuron distal minus proximal log10(cleft_size) table and summary."""
    zsub = df_sub[df_sub["rad_zone"].isin(["prox", "dist"])]
    piv = (
        zsub.groupby(
            ["post_nuc_id", "post_cell_type", "subcol8", "scan_tag", "rad_zone"]
        )["log_cleft"]
        .agg(["mean", "count"])
        .unstack("rad_zone")
    )
    if "prox" not in piv["count"].columns or "dist" not in piv["count"].columns:
        return pd.DataFrame(), {"n_paired_neurons": 0}
    valid = (piv["count"]["prox"] >= 2) & (piv["count"]["dist"] >= 2)
    pv = piv["mean"][valid].dropna().reset_index()
    pv["delta_log10"] = pv["dist"] - pv["prox"]
    arr = pv["delta_log10"].to_numpy(dtype=np.float64)
    t_res = stats.ttest_1samp(arr, 0.0)
    return pv, {
        "n_paired_neurons": int(len(arr)),
        "mean_prox_log10_cleft": round(float(pv["prox"].mean()), 5),
        "mean_dist_log10_cleft": round(float(pv["dist"].mean()), 5),
        "mean_delta_log10": round(float(np.mean(arr)), 5),
        "geometric_fold_dist_over_prox": round(float(10.0 ** np.mean(arr)), 4),
        "paired_t": round(float(t_res.statistic), 4),
        "p_two_sided": float(t_res.pvalue),
    }


def evaluate_v1dd_bridge(bridge_dir: Path) -> dict[str, Any]:
    """Return cross-brain replication metrics on Mouse V1DD proofread synapses."""
    v1dd_path = bridge_dir / "v1dd_synapses.parquet"
    if not v1dd_path.exists():
        return {"available": False}
    vs = pq.read_table(
        v1dd_path,
        columns=[
            "post_cell_id",
            "pre_broad_class",
            "post_broad_class",
            "pre_subclass",
            "pre_axon_proofread",
            "post_dendrite_proofread",
            "cleft_size",
            "soma_distance_um",
        ],
    ).to_pandas()
    vs_pr = vs[
        vs["pre_axon_proofread"]
        & vs["post_dendrite_proofread"]
        & (vs["post_broad_class"] == "excitatory")
        & (vs["cleft_size"] > 0)
    ].copy()
    del vs
    gc.collect()

    vs_pr["log_cleft"] = np.log10(vs_pr["cleft_size"].to_numpy(dtype=np.float64))
    vs_pr["d_zone"] = np.where(
        (vs_pr["soma_distance_um"] >= 35.0) & (vs_pr["soma_distance_um"] <= 80.0),
        "prox",
        np.where(vs_pr["soma_distance_um"] >= 130.0, "dist", "mid"),
    )
    out_v: dict[str, Any] = {"available": True}
    pivs: dict[str, pd.DataFrame] = {}
    for label, sub in [
        (
            "doubly_proofread_Exc_onto_Exc",
            vs_pr[vs_pr["pre_broad_class"] == "excitatory"],
        ),
        ("doubly_proofread_Sst_MC_onto_Exc", vs_pr[vs_pr["pre_subclass"] == "Sst_MC"]),
        (
            "doubly_proofread_Pvalb_BC_onto_Exc",
            vs_pr[vs_pr["pre_subclass"] == "Pvalb_BC_ChC"],
        ),
    ]:
        vz = sub[sub["d_zone"].isin(["prox", "dist"])]
        vp = (
            vz.groupby(["post_cell_id", "d_zone"])["log_cleft"]
            .mean()
            .unstack("d_zone")
            .dropna()
        )
        pivs[label] = vp
        vd = (vp["dist"] - vp["prox"]).to_numpy(dtype=np.float64)
        vtr = stats.ttest_1samp(vd, 0.0)
        out_v[label] = {
            "n_paired_neurons": int(len(vd)),
            "prox_median_cleft_vx": float(
                sub.loc[sub["d_zone"] == "prox", "cleft_size"].median()
            ),
            "dist_median_cleft_vx": float(
                sub.loc[sub["d_zone"] == "dist", "cleft_size"].median()
            ),
            "geometric_fold_dist_over_prox": round(float(10.0 ** np.mean(vd)), 4),
            "paired_t": round(float(vtr.statistic), 4),
            "p_two_sided": float(vtr.pvalue),
        }
    both_v = pd.merge(
        pivs["doubly_proofread_Sst_MC_onto_Exc"],
        pivs["doubly_proofread_Exc_onto_Exc"],
        left_index=True,
        right_index=True,
        suffixes=("_mc", "_exc"),
    )
    ie_v = (
        (both_v["dist_mc"] - both_v["prox_mc"])
        - (both_v["dist_exc"] - both_v["prox_exc"])
    ).to_numpy()
    t_iev = stats.ttest_1samp(ie_v, 0.0)
    out_v["paired_neuron_Sst_MC_over_Exc_distal_gain"] = {
        "n_paired_neurons": int(len(ie_v)),
        "geometric_fold_IE_gain": round(float(10.0 ** np.mean(ie_v)), 4),
        "paired_t": round(float(t_iev.statistic), 4),
        "p_two_sided": float(t_iev.pvalue),
    }
    return out_v


def evaluate_dataset(
    data_dir: Path,
    bridge_dir: Path | None = None,
    n_perm: int = 2000,
    seed: int = 20261226,
) -> dict[str, Any]:
    """Return distal excitatory PSD taper and Martinotti I/E shunt metrics."""
    neurons = pq.read_table(
        data_dir / "neurons.parquet",
        columns=[
            "nuc_id",
            "cell_type",
            "em_x_um",
            "em_z_um",
            "scan_session",
            "scan_idx",
        ],
    ).to_pandas()
    exc_n = neurons[neurons["cell_type"].isin(POST_EXC_TYPES)].copy()
    qx = np.quantile(exc_n["em_x_um"].to_numpy(dtype=np.float64), [0.25, 0.50, 0.75])
    qz = float(np.median(exc_n["em_z_um"].to_numpy(dtype=np.float64)))
    xb = np.digitize(neurons["em_x_um"].to_numpy(dtype=np.float64), qx)
    zb = (neurons["em_z_um"].to_numpy(dtype=np.float64) > qz).astype(int)
    neurons["subcol8"] = [f"col_x{xi}_z{zi}" for xi, zi in zip(xb, zb)]
    neurons["scan_tag"] = [
        f"ses{int(s)}_scan{int(k)}" if int(s) > 0 and int(k) > 0 else "unscanned"
        for s, k in zip(neurons["scan_session"], neurons["scan_idx"])
    ]
    sc_map = dict(zip(neurons["nuc_id"].astype(int), neurons["subcol8"]))
    scan_map = dict(zip(neurons["nuc_id"].astype(int), neurons["scan_tag"]))

    branches = pq.read_table(
        data_dir / "branches.parquet",
        columns=[
            "post_nuc_id",
            "branch_id",
            "compartment",
            "is_terminal_branch",
            "branch_length_um",
        ],
    ).to_pandas()

    syn = pq.read_table(
        data_dir / "synapses.parquet",
        columns=[
            "pre_nuc_id",
            "post_nuc_id",
            "pre_broad_type",
            "pre_cell_type",
            "pre_axon_proofread",
            "post_cell_type",
            "branch_id",
            "compartment",
            "spine_vs_shaft",
            "ssa_detail",
            "cleft_size",
            "soma_distance_um",
            "local_radius_nm",
            "syn_depth_y_um",
            "branch_pos_um",
            "branch_length_um",
        ],
    ).to_pandas()
    syn["subcol8"] = syn["post_nuc_id"].map(sc_map)
    syn["scan_tag"] = syn["post_nuc_id"].map(scan_map)

    ed = syn[
        syn["post_cell_type"].isin(POST_EXC_TYPES)
        & syn["compartment"].isin(DEND_COMPARTMENTS)
        & (syn["cleft_size"] > 0)
    ].copy()
    del syn
    gc.collect()

    ed["log_cleft"] = np.log10(ed["cleft_size"].to_numpy(dtype=np.float64))
    ed["rad_zone"] = np.where(
        (ed["soma_distance_um"] >= 30.0) & (ed["soma_distance_um"] <= 75.0),
        "prox",
        np.where(ed["soma_distance_um"] >= 110.0, "dist", "mid"),
    )

    # 1. Within-neuron distal (>= 110 um) vs proximal (30..75 um) paired comparisons
    pv_exc_all, st_exc_all = paired_neuron_zone_shift(
        ed[
            (ed["pre_nuc_id"] > 0)
            & (ed["pre_broad_type"] == "excitatory")
            & (ed["spine_vs_shaft"] == "spine")
        ]
    )
    pv_exc_pr, st_exc_pr = paired_neuron_zone_shift(
        ed[
            ed["pre_axon_proofread"]
            & (ed["pre_broad_type"] == "excitatory")
            & (ed["spine_vs_shaft"] == "spine")
        ]
    )
    pv_mc_all, st_mc_all = paired_neuron_zone_shift(
        ed[(ed["pre_nuc_id"] > 0) & (ed["pre_cell_type"] == "MC")]
    )
    pv_mc_pr, st_mc_pr = paired_neuron_zone_shift(
        ed[ed["pre_axon_proofread"] & (ed["pre_cell_type"] == "MC")]
    )
    _, st_bc_pr = paired_neuron_zone_shift(
        ed[ed["pre_axon_proofread"] & (ed["pre_cell_type"] == "BC")]
    )
    ed_basal = ed.loc[ed["compartment"] == "basal"].copy()
    ed_basal["rad_zone"] = np.where(
        (ed_basal["soma_distance_um"] >= 30.0) & (ed_basal["soma_distance_um"] <= 75.0),
        "prox",
        np.where(ed_basal["soma_distance_um"] >= 100.0, "dist", "mid"),
    )
    pv_b_exc_pr, st_b_exc_pr = paired_neuron_zone_shift(
        ed_basal[
            ed_basal["pre_axon_proofread"]
            & (ed_basal["pre_broad_type"] == "excitatory")
            & (ed_basal["spine_vs_shaft"] == "spine")
        ]
    )
    pv_b_mc_pr, st_b_mc_pr = paired_neuron_zone_shift(
        ed_basal[ed_basal["pre_axon_proofread"] & (ed_basal["pre_cell_type"] == "MC")]
    )
    both_b_pr = pv_b_mc_pr[["post_nuc_id", "delta_log10"]].merge(
        pv_b_exc_pr[["post_nuc_id", "delta_log10"]],
        on="post_nuc_id",
        suffixes=("_mc", "_exc"),
    )
    b_ie_arr = (both_b_pr["delta_log10_mc"] - both_b_pr["delta_log10_exc"]).to_numpy()
    t_b_ie = stats.ttest_1samp(b_ie_arr, 0.0)

    b_rad_sub = ed_basal[
        ed_basal["pre_axon_proofread"]
        & (ed_basal["pre_broad_type"] == "excitatory")
        & (ed_basal["spine_vs_shaft"] == "spine")
        & np.isfinite(ed_basal["local_radius_nm"])
        & (ed_basal["local_radius_nm"] > 0)
    ].copy()
    x_rad = np.column_stack(
        [
            np.ones(len(b_rad_sub)),
            np.log10(b_rad_sub["local_radius_nm"].to_numpy(dtype=np.float64)),
            b_rad_sub["syn_depth_y_um"].to_numpy(dtype=np.float64),
        ]
    )
    beta_rad, _, _, _ = np.linalg.lstsq(
        x_rad, b_rad_sub["log_cleft"].to_numpy(), rcond=None
    )
    b_rad_sub["resid_log_cleft"] = b_rad_sub["log_cleft"].to_numpy() - x_rad @ beta_rad
    piv_rad = (
        b_rad_sub[b_rad_sub["rad_zone"].isin(["prox", "dist"])]
        .groupby(["post_nuc_id", "rad_zone"])["resid_log_cleft"]
        .mean()
        .unstack("rad_zone")
        .dropna()
    )
    diff_rad = (piv_rad["dist"] - piv_rad["prox"]).to_numpy(dtype=np.float64)
    t_rad = stats.ttest_1samp(diff_rad, 0.0)

    both_all = pv_mc_all[
        ["post_nuc_id", "post_cell_type", "subcol8", "scan_tag", "delta_log10"]
    ].merge(
        pv_exc_all[["post_nuc_id", "delta_log10"]],
        on="post_nuc_id",
        suffixes=("_mc", "_exc"),
    )
    both_all["ie_gain_log10"] = both_all["delta_log10_mc"] - both_all["delta_log10_exc"]
    t_ie_all = stats.ttest_1samp(both_all["ie_gain_log10"].to_numpy(), 0.0)

    both_pr = pv_mc_pr[
        ["post_nuc_id", "post_cell_type", "subcol8", "scan_tag", "delta_log10"]
    ].merge(
        pv_exc_pr[["post_nuc_id", "delta_log10"]],
        on="post_nuc_id",
        suffixes=("_mc", "_exc"),
    )
    both_pr["ie_gain_log10"] = both_pr["delta_log10_mc"] - both_pr["delta_log10_exc"]
    t_ie_pr = stats.ttest_1samp(both_pr["ie_gain_log10"].to_numpy(), 0.0)

    # 2. Gate 1a: 2,000-draw intra-branchlet order null on >= 40 um terminal branches
    term_b = branches[
        branches["is_terminal_branch"].astype(bool)
        & branches["compartment"].isin(DEND_COMPARTMENTS)
        & (branches["branch_length_um"] >= 40.0)
    ][["post_nuc_id", "branch_id"]]
    ts_ssa = ed[
        (ed["ssa_detail"] != "geometric") & (ed["spine_vs_shaft"] == "spine")
    ].merge(term_b, on=["post_nuc_id", "branch_id"], how="inner")
    ts_ssa["b_uid"] = ts_ssa["post_nuc_id"].astype(np.int64) * 100000 + ts_ssa[
        "branch_id"
    ].astype(np.int64)
    ts_ssa["u_rel"] = np.clip(
        ts_ssa["branch_pos_um"] / ts_ssa["branch_length_um"], 0.0, 1.0
    )
    perm_ssa_term = intra_branchlet_order_permutation(
        ts_ssa["b_uid"].to_numpy(),
        ts_ssa["u_rel"].to_numpy(),
        ts_ssa["log_cleft"].to_numpy(),
        n_perm=n_perm,
        seed=seed,
    )

    ts_nuc_e = ed[
        (ed["pre_nuc_id"] > 0)
        & (ed["pre_broad_type"] == "excitatory")
        & (ed["spine_vs_shaft"] == "spine")
    ].merge(term_b, on=["post_nuc_id", "branch_id"], how="inner")
    ts_nuc_e["b_uid"] = ts_nuc_e["post_nuc_id"].astype(np.int64) * 100000 + ts_nuc_e[
        "branch_id"
    ].astype(np.int64)
    ts_nuc_e["u_rel"] = np.clip(
        ts_nuc_e["branch_pos_um"] / ts_nuc_e["branch_length_um"], 0.0, 1.0
    )
    perm_nuc_term = intra_branchlet_order_permutation(
        ts_nuc_e["b_uid"].to_numpy(),
        ts_nuc_e["u_rel"].to_numpy(),
        ts_nuc_e["log_cleft"].to_numpy(),
        n_perm=n_perm,
        seed=seed + 1,
    )

    # Gate 1b: 2,000-draw within-neuron sign-flip null on paired I/E distal gain
    rng = np.random.default_rng(seed + 2)
    ie_arr = both_all["ie_gain_log10"].to_numpy(dtype=np.float64)
    obs_ie_gain = float(np.mean(ie_arr))
    signs = rng.choice([-1.0, 1.0], size=(n_perm, len(ie_arr)))
    null_ie = np.mean(signs * ie_arr[None, :], axis=1)
    z_ie_perm = (obs_ie_gain - float(np.mean(null_ie))) / max(
        float(np.std(null_ie, ddof=1)), 1e-12
    )
    p_ie_perm = float(
        (
            1
            + int(
                np.sum(
                    np.abs(null_ie - np.mean(null_ie))
                    >= abs(obs_ie_gain - np.mean(null_ie))
                )
            )
        )
        / (n_perm + 1)
    )

    q_vals = benjamini_hochberg_fdr(
        [perm_ssa_term["p_two_sided"], perm_nuc_term["p_two_sided"], p_ie_perm]
    )

    # 3. Gate 2: Proofreading invariance on distal MC/Exc conductance ratio gain
    obs_ie_pr = float(both_pr["ie_gain_log10"].mean())
    p_ie_pr = float(t_ie_pr.pvalue)
    retention_ie = abs(obs_ie_pr) / max(abs(obs_ie_gain), 1e-12)
    gate2_passed = bool(
        (obs_ie_gain > 0)
        and (obs_ie_pr > 0)
        and (retention_ie >= 0.65)
        and (p_ie_pr < 0.01)
    )

    # 4. Gate 3: Spatial sub-column & living 2P scan replication
    sc_ie = {
        str(sc): float(g["ie_gain_log10"].mean())
        for sc, g in both_all.groupby("subcol8")
        if len(g) >= 8
    }
    sc_exc = {
        str(sc): float(g["delta_log10"].mean())
        for sc, g in pv_exc_all.groupby("subcol8")
        if len(g) >= 10
    }
    scan_ie = {
        str(st): float(g["ie_gain_log10"].mean())
        for st, g in both_all[both_all["scan_tag"] != "unscanned"].groupby("scan_tag")
        if len(g) >= 8
    }
    rep_subcol_ie = summarize_replicates(sc_ie, expected_sign=1)
    rep_subcol_exc = summarize_replicates(sc_exc, expected_sign=-1)
    rep_scans_ie = summarize_replicates(scan_ie, expected_sign=1)

    v1dd_preview = (
        evaluate_v1dd_bridge(bridge_dir)
        if bridge_dir is not None
        else {"available": False}
    )

    overall_passed = bool(
        (perm_nuc_term["p_two_sided"] < 0.001)
        and (p_ie_perm < 0.001)
        and (max(q_vals) < 0.005)
        and gate2_passed
        and rep_subcol_ie["passed"]
        and rep_subcol_exc["passed"]
    )

    return {
        "candidate_id": "cand_02_distal_impedance_antidemocracy_shunt",
        "data_dir": str(data_dir),
        "overall_passed": overall_passed,
        "primary_metrics": {
            "excitatory_spine_distal_vs_proximal_all_nucleated": st_exc_all,
            "excitatory_spine_distal_vs_proximal_doubly_proofread": st_exc_pr,
            "martinotti_MC_distal_vs_proximal_all_nucleated": st_mc_all,
            "martinotti_MC_distal_vs_proximal_doubly_proofread": st_mc_pr,
            "basket_BC_distal_vs_proximal_doubly_proofread": st_bc_pr,
            "within_neuron_MC_over_Exc_distal_shunt_gain_all": {
                "n_paired_neurons": int(len(both_all)),
                "mean_log10_gain": round(obs_ie_gain, 5),
                "geometric_fold_IE_gain": round(float(10.0**obs_ie_gain), 4),
                "paired_t": round(float(t_ie_all.statistic), 4),
                "p_two_sided": float(t_ie_all.pvalue),
            },
            "basal_only_doubly_proofread_laminar_control": {
                "excitatory_spine_distal_ge100um_vs_proximal": st_b_exc_pr,
                "martinotti_MC_distal_ge100um_vs_proximal": st_b_mc_pr,
                "paired_MC_over_Exc_n_neurons": int(len(b_ie_arr)),
                "paired_MC_over_Exc_geometric_fold": round(
                    float(10.0 ** np.mean(b_ie_arr)), 4
                ),
                "paired_MC_over_Exc_t": round(float(t_b_ie.statistic), 4),
                "paired_MC_over_Exc_p_two_sided": float(t_b_ie.pvalue),
                "radius_and_pial_depth_partialed_n_neurons": int(len(diff_rad)),
                "radius_and_pial_depth_partialed_fold": round(
                    float(10.0 ** np.mean(diff_rad)), 4
                ),
                "radius_and_pial_depth_partialed_t": round(float(t_rad.statistic), 4),
                "radius_and_pial_depth_partialed_p_two_sided": float(t_rad.pvalue),
            },
        },
        "gate_1_intrabranchlet_and_zone_geometry_nulls": {
            "passed": bool(
                (perm_nuc_term["p_two_sided"] < 0.001)
                and (p_ie_perm < 0.001)
                and (max(q_vals) < 0.005)
            ),
            "terminal_branchlet_40um_nucleated_exc_order_null": {
                **perm_nuc_term,
                "bh_fdr_q": q_vals[1],
            },
            "terminal_branchlet_40um_SSA_spine_order_null": {
                **perm_ssa_term,
                "bh_fdr_q": q_vals[0],
            },
            "within_neuron_IE_distal_gain_perm_null": {
                "n_permutations": n_perm,
                "obs_mean_log10_gain": round(obs_ie_gain, 6),
                "z_null": round(z_ie_perm, 4),
                "p_two_sided": p_ie_perm,
                "bh_fdr_q": q_vals[2],
            },
        },
        "gate_2_proofreading_completeness": {
            "passed": gate2_passed,
            "n_doubly_proofread_paired_neurons": int(len(both_pr)),
            "ie_gain_log10_all": round(obs_ie_gain, 6),
            "ie_gain_log10_doubly_proofread": round(obs_ie_pr, 6),
            "doubly_proofread_fold_IE_gain": round(float(10.0**obs_ie_pr), 4),
            "magnitude_retention_ratio": round(retention_ie, 4),
            "p_doubly_proofread_two_sided": p_ie_pr,
            "excitatory_taper_doubly_proofread_p": st_exc_pr["p_two_sided"],
        },
        "gate_3_subcolumn_and_scan_replication": {
            "spatial_subcolumns_8_IE_distal_gain": rep_subcol_ie,
            "spatial_subcolumns_8_Exc_distal_taper": rep_subcol_exc,
            "living_2p_scans_IE_distal_gain": rep_scans_ie,
        },
        "cross_brain_bridge_preview_V1DD": v1dd_preview,
    }


def main() -> None:
    """Parse CLI arguments, run verification on --data-dir, and write --out."""
    default_root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(
        description=(
            "Verify distal input-impedance anti-democracy and "
            "Martinotti shunt amplification."
        )
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=default_root / "datasets" / "mouse_connectomes" / "cache" / "discovery",
        help="Path to discovery or holdout_vault connectome directory.",
    )
    parser.add_argument(
        "--bridge-dir",
        type=Path,
        default=default_root / "datasets" / "mouse_connectomes" / "bridge" / "cache",
        help="Optional path to bridge cache for independent Mouse V1DD preview.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent / "verification_report.json",
        help="Output JSON report path.",
    )
    parser.add_argument(
        "--n-perm", type=int, default=2000, help="Number of permutation null draws."
    )
    args = parser.parse_args()

    report = evaluate_dataset(
        args.data_dir, bridge_dir=args.bridge_dir, n_perm=args.n_perm
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    pm = report["primary_metrics"]
    ef = pm["excitatory_spine_distal_vs_proximal_all_nucleated"][
        "geometric_fold_dist_over_prox"
    ]
    ig = pm["within_neuron_MC_over_Exc_distal_shunt_gain_all"]["geometric_fold_IE_gain"]
    print(
        f"[cand_02] overall_passed={report['overall_passed']} "
        f"exc_fold={ef:.4f} ie_gain_fold={ig:.4f}"
    )


if __name__ == "__main__":
    main()
