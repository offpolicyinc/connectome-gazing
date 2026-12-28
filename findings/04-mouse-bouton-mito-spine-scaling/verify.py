"""Verify target-class bifurcation of presynaptic mitochondrial synaptic cleft amplification.

Tests whether an anchored presynaptic bouton mitochondrion (`<= 1.5 um` 3D bounding-box distance
versus `> 2.5 um` mitochondria-free sibling boutons on axons carrying `>= 2` reconstructed
mitochondria) amplifies postsynaptic cleft volume (`cleft_vx`) nearly threefold more strongly
onto spiny excitatory pyramidal dendrites than onto aspiny inhibitory interneuron dendrites
along divergent cortical axons in `MICrONS` Layer 2/3 (`Pinky` `v185`), evaluates 3D spine-volume
mediation (`spine_vol_um3`), runs within-axon mitochondrial permutation nulls, Cameron-Gelbach-Miller
two-way crossed `(sender x receiver)` clustering, crossed pigeonhole bootstrap, spatial sub-column
replication, and tests the resulting within-axon `N = 1` singleton cleft-dispersion prediction across
two independent cortical connectomes (`MICrONS` `minnie65` `v1412` and `Allen V1DD` `v742`).

Supports `--shuffle-seed <int>` to permute presynaptic mitochondrial state within each presynaptic
axon as a clean-room counterfactual null check.

Run from the repository root with:
`VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 findings/04-mouse-bouton-mito-spine-scaling/verify.py --data-dir datasets/mouse_organelles/cache/discovery --out /tmp/t07_f01_check.json`
"""

from __future__ import annotations

import argparse
import gc
import json
import resource
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
TRACK_ROOT = REPO_ROOT / "datasets" / "mouse_organelles"
sys.path.insert(0, str(TRACK_ROOT))

import subcellular_nulls as snull  # noqa: E402

CUMULATIVE_HYPOTHESES_TESTED = 12


def get_peak_rss_mb() -> float:
    """Return peak resident set size of the current process in megabytes."""
    usage = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return (
        float(usage / (1024.0 * 1024.0))
        if sys.platform == "darwin"
        else float(usage / 1024.0)
    )


def resolve_companion_dirs(
    data_dir: Path,
    track03_dir_arg: Path | None,
    bridge_dir_arg: Path | None,
) -> tuple[Path, Path]:
    """Return split-aligned Track 03 connectome directory and V1DD/H01 bridge directory without data leakage."""
    manifest_path = data_dir / "manifest.json"
    t3_dir: Path | None = track03_dir_arg
    br_dir: Path | None = bridge_dir_arg
    if manifest_path.exists():
        meta = json.loads(manifest_path.read_text(encoding="utf-8"))
        if t3_dir is None and "track03_readonly_split_dir" in meta:
            t3_dir = Path(meta["track03_readonly_split_dir"])
        if br_dir is None and "track03_readonly_bridge_dir" in meta:
            br_dir = Path(meta["track03_readonly_bridge_dir"])
    split_role = "holdout" if "holdout" in data_dir.name else "discovery"
    if t3_dir is None or not t3_dir.exists():
        t3_dir = REPO_ROOT / "datasets" / "mouse_connectomes" / "cache" / split_role
    if br_dir is None or not br_dir.exists():
        br_dir = REPO_ROOT / "datasets" / "mouse_connectomes" / "bridge" / "cache"
    return t3_dir, br_dir


def apply_within_axon_mito_shuffle(df: pd.DataFrame, shuffle_seed: int) -> pd.DataFrame:
    """Return counterfactual DataFrame with `mito_state` permuted within `(pre_root_id, post_broad_type)` (and within `post_broad_type` for singletons)."""
    rng = np.random.default_rng(shuffle_seed)
    out = df.copy()
    k_all = out["pre_root_id"].astype(str) + "_" + out["post_broad_type"].astype(str)
    _, inv_a = np.unique(k_all.to_numpy(), return_inverse=True)
    cnt_a = np.bincount(inv_a)
    grp_shuf = np.where(
        cnt_a[inv_a] >= 2, k_all.to_numpy(), out["post_broad_type"].to_numpy()
    )
    _, g_inv = np.unique(grp_shuf, return_inverse=True)
    order = np.argsort(g_inv, kind="mergesort")
    starts = np.concatenate(([0], np.flatnonzero(np.diff(g_inv[order])) + 1))
    ends = np.concatenate((starts[1:], [len(order)]))
    m_vals = out["mito_state"].to_numpy().copy()
    m_shuf = m_vals.copy()
    for s, e in zip(starts, ends):
        idx = order[s:e]
        if e - s > 1:
            m_shuf[idx] = rng.permutation(m_vals[idx])
    out["mito_state"] = m_shuf
    return out


def evaluate_within_axon_target_fe_2x2(df_sub: pd.DataFrame) -> dict[str, Any]:
    """Return exact `(pre_root_id x post_broad_type)` fixed-effects demeaned two-way clustered 2x2 interaction."""
    ck = df_sub["pre_root_id"].astype(str) + "_" + df_sub["post_broad_type"].astype(str)
    _, ck_inv = np.unique(ck.to_numpy(), return_inverse=True)
    ck_cnt = np.bincount(ck_inv)
    mb = df_sub.iloc[ck_cnt[ck_inv] >= 2].copy()
    if len(mb) < 100:
        return {"n_synapses": int(len(mb)), "sufficient_data": False}

    ck2 = mb["pre_root_id"].astype(str) + "_" + mb["post_broad_type"].astype(str)
    _, m_inv = np.unique(ck2.to_numpy(), return_inverse=True)
    m_cnt = np.bincount(m_inv).astype(np.float64)

    def _dm(vec: np.ndarray) -> np.ndarray:
        return vec - (np.bincount(m_inv, weights=vec) / m_cnt)[m_inv]

    is_e = (mb["post_broad_type"] == "excitatory").to_numpy(dtype=np.float64)
    is_m = mb["mito_state"].to_numpy(dtype=np.float64)
    dist_z = (mb["post_soma_euclid_um"].to_numpy(dtype=np.float64) - 50.0) / 30.0

    y_dm = _dm(mb["log10_cleft"].to_numpy(dtype=np.float64))
    x_dm = np.column_stack([_dm(is_e * is_m), _dm(is_m), _dm(dist_z)])
    res = snull.two_way_clustered_ols(
        y_dm,
        x_dm,
        mb["pre_root_id"].to_numpy(),
        mb["post_root_id"].to_numpy(),
        target_coef_idx=0,
    )
    # Within-(axon x target) slope separately on E and I
    mb_e = mb[mb["post_broad_type"] == "excitatory"]
    mb_i = mb[mb["post_broad_type"] == "inhibitory"]
    _, ie_inv = np.unique(mb_e["pre_root_id"].to_numpy(), return_inverse=True)
    ie_cnt = np.bincount(ie_inv).astype(np.float64)
    ye_dm = mb_e["log10_cleft"].to_numpy() - (np.bincount(ie_inv, weights=mb_e["log10_cleft"].to_numpy()) / ie_cnt)[ie_inv]
    me_dm = mb_e["mito_state"].to_numpy(dtype=np.float64) - (np.bincount(ie_inv, weights=mb_e["mito_state"].to_numpy(dtype=np.float64)) / ie_cnt)[ie_inv]
    slope_e = float(np.dot(me_dm, ye_dm) / max(float(np.dot(me_dm, me_dm)), 1e-12))

    _, ii_inv = np.unique(mb_i["pre_root_id"].to_numpy(), return_inverse=True)
    ii_cnt = np.bincount(ii_inv).astype(np.float64)
    yi_dm = mb_i["log10_cleft"].to_numpy() - (np.bincount(ii_inv, weights=mb_i["log10_cleft"].to_numpy()) / ii_cnt)[ii_inv]
    mi_dm = mb_i["mito_state"].to_numpy(dtype=np.float64) - (np.bincount(ii_inv, weights=mb_i["mito_state"].to_numpy(dtype=np.float64)) / ii_cnt)[ii_inv]
    slope_i = float(np.dot(mi_dm, yi_dm) / max(float(np.dot(mi_dm, mi_dm)), 1e-12))

    return {
        "sufficient_data": True,
        "n_multi_contact_cell_synapses": int(len(mb)),
        "n_axon_x_target_groups": int(m_cnt.size),
        "n_presynaptic_axons": res["n_clusters_a"],
        "n_postsynaptic_neurons": res["n_clusters_b"],
        "within_axon_fe_geom_fold_on_excitatory": round(float(10.0**slope_e), 4),
        "within_axon_fe_geom_fold_on_inhibitory": round(float(10.0**slope_i), 4),
        "within_axon_fe_relative_ratio_e_over_i": round(float(10.0 ** res["beta"]), 4),
        "beta_within_axon_fe_interaction_log10": res["beta"],
        "se_two_way_clustered": res["se_two_way"],
        "t_two_way_clustered": res["t_two_way"],
        "df_min_cluster": res["df_min_cluster"],
        "p_two_way_clustered": res["p_two_sided"],
    }


def evaluate_2x2_subset(df_sub: pd.DataFrame, label: str) -> dict[str, Any]:
    """Return two-way crossed `(pre_root_id x post_root_id)` clustered 2x2 interaction plus geometric and linear folds."""
    e1 = df_sub[(df_sub["post_broad_type"] == "excitatory") & (df_sub["mito_state"] == 1)]
    e0 = df_sub[(df_sub["post_broad_type"] == "excitatory") & (df_sub["mito_state"] == 0)]
    i1 = df_sub[(df_sub["post_broad_type"] == "inhibitory") & (df_sub["mito_state"] == 1)]
    i0 = df_sub[(df_sub["post_broad_type"] == "inhibitory") & (df_sub["mito_state"] == 0)]

    if min(len(e1), len(e0), len(i1), len(i0)) < 10:
        return {"label": label, "n_synapses": int(len(df_sub)), "sufficient_data": False}

    jmp_e = float(e1["log10_cleft"].mean() - e0["log10_cleft"].mean())
    jmp_i = float(i1["log10_cleft"].mean() - i0["log10_cleft"].mean())
    lin_e = float(e1["cleft_vx"].mean() / max(float(e0["cleft_vx"].mean()), 1e-9))
    lin_i = float(i1["cleft_vx"].mean() / max(float(i0["cleft_vx"].mean()), 1e-9))

    is_e = (df_sub["post_broad_type"] == "excitatory").to_numpy(dtype=np.float64)
    is_m = df_sub["mito_state"].to_numpy(dtype=np.float64)
    inter = is_e * is_m
    dist_z = (df_sub["post_soma_euclid_um"].to_numpy(dtype=np.float64) - 50.0) / 30.0
    xm = np.column_stack([np.ones(len(df_sub)), inter, is_e, is_m, dist_z])

    ols_2w = snull.two_way_clustered_ols(
        df_sub["log10_cleft"].to_numpy(dtype=np.float64),
        xm,
        df_sub["pre_root_id"].to_numpy(),
        df_sub["post_root_id"].to_numpy(),
        target_coef_idx=1,
    )
    return {
        "label": label,
        "sufficient_data": True,
        "n_synapses": int(len(df_sub)),
        "n_presynaptic_axons": ols_2w["n_clusters_a"],
        "n_postsynaptic_neurons": ols_2w["n_clusters_b"],
        "counts_e_mito0_mito1": [int(len(e0)), int(len(e1))],
        "counts_i_mito0_mito1": [int(len(i0)), int(len(i1))],
        "bouton_mito_occupancy_on_e": round(float(len(e1) / (len(e0) + len(e1))), 5),
        "bouton_mito_occupancy_on_i": round(float(len(i1) / (len(i0) + len(i1))), 5),
        "geom_fold_on_excitatory": round(float(10.0**jmp_e), 4),
        "geom_fold_on_inhibitory": round(float(10.0**jmp_i), 4),
        "relative_geom_ratio_e_over_i": round(float(10.0 ** (jmp_e - jmp_i)), 4),
        "unlogged_arith_fold_on_excitatory": round(lin_e, 4),
        "unlogged_arith_fold_on_inhibitory": round(lin_i, 4),
        "unlogged_relative_ratio_e_over_i": round(lin_e / max(lin_i, 1e-9), 4),
        "jump_e_log10": round(jmp_e, 5),
        "jump_i_log10": round(jmp_i, 5),
        "raw_diff_of_jumps_log10": round(jmp_e - jmp_i, 5),
        "beta_interaction_log10": ols_2w["beta"],
        "se_two_way_clustered": ols_2w["se_two_way"],
        "t_two_way_clustered": ols_2w["t_two_way"],
        "df_min_cluster": ols_2w["df_min_cluster"],
        "p_two_way_clustered": ols_2w["p_two_sided"],
    }


def run_crossed_pigeonhole_bootstrap(
    df_sub: pd.DataFrame, n_boot: int = 2000, seed: int = 20261227
) -> dict[str, Any]:
    """Return crossed sender-by-receiver pigeonhole bootstrap confidence interval on `(jump_E - jump_I)`."""
    u_pre, pre_inv = np.unique(df_sub["pre_root_id"].to_numpy(), return_inverse=True)
    u_post, post_inv = np.unique(df_sub["post_root_id"].to_numpy(), return_inverse=True)
    is_e = (df_sub["post_broad_type"] == "excitatory").to_numpy(dtype=bool)
    is_m = (df_sub["mito_state"] == 1).to_numpy(dtype=bool)
    y_arr = df_sub["log10_cleft"].to_numpy(dtype=np.float64)

    m_e1, m_e0 = is_e & is_m, is_e & (~is_m)
    m_i1, m_i0 = (~is_e) & is_m, (~is_e) & (~is_m)

    rng = np.random.default_rng(seed)
    draws = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        w_pre = np.bincount(
            rng.integers(0, len(u_pre), size=len(u_pre)), minlength=len(u_pre)
        )[pre_inv]
        w_post = np.bincount(
            rng.integers(0, len(u_post), size=len(u_post)), minlength=len(u_post)
        )[post_inv]
        w = (w_pre * w_post).astype(np.float64)
        if np.sum(w[m_i1]) <= 0 or np.sum(w[m_i0]) <= 0 or np.sum(w[m_e1]) <= 0 or np.sum(w[m_e0]) <= 0:
            draws[b] = np.nan
            continue
        je = np.sum(w[m_e1] * y_arr[m_e1]) / np.sum(w[m_e1]) - np.sum(
            w[m_e0] * y_arr[m_e0]
        ) / np.sum(w[m_e0])
        ji = np.sum(w[m_i1] * y_arr[m_i1]) / np.sum(w[m_i1]) - np.sum(
            w[m_i0] * y_arr[m_i0]
        ) / np.sum(w[m_i0])
        draws[b] = je - ji

    valid = draws[np.isfinite(draws)]
    if len(valid) < 50:
        return {"n_valid_draws": int(len(valid)), "ci95_excludes_zero": False}
    lo, hi = float(np.quantile(valid, 0.025)), float(np.quantile(valid, 0.975))
    p_nonpos = float((int(np.sum(valid <= 0.0)) + 1) / (len(valid) + 1))
    return {
        "n_valid_draws": int(len(valid)),
        "boot_mean_diff_log10": round(float(np.mean(valid)), 5),
        "boot_sd_diff_log10": round(float(np.std(valid, ddof=1)), 5),
        "ci95_log10": [round(lo, 5), round(hi, 5)],
        "ci95_geom_ratio": [round(float(10.0**lo), 4), round(float(10.0**hi), 4)],
        "ci95_excludes_zero": bool(lo > 0.0),
        "p_one_sided_nonpositive": p_nonpos,
    }


def run_within_axon_permutation_null(
    df_sub: pd.DataFrame, n_perm: int = 2000, seed: int = 20261227
) -> dict[str, Any]:
    """Return exact empirical p-value permuting `mito_state` strictly across boutons within each presynaptic axon."""
    pre_ids = df_sub["pre_root_id"].to_numpy(dtype=np.int64)
    _, u_inv = np.unique(pre_ids, return_inverse=True)
    u_cnt = np.bincount(u_inv)
    # Restrict to multi-bouton axons hitting >= 2 synapses so within-axon permutation is nontrivial
    keep = u_cnt[u_inv] >= 2
    work = df_sub.iloc[keep].copy()
    if len(work) < 100:
        return {"n_synapses": int(len(work)), "p_empirical_two_sided": 1.0}

    _, a_inv = np.unique(work["pre_root_id"].to_numpy(dtype=np.int64), return_inverse=True)
    order = np.argsort(a_inv, kind="mergesort")
    a_sorted = a_inv[order]
    is_e_s = (work["post_broad_type"].to_numpy()[order] == "excitatory")
    m_s = (work["mito_state"].to_numpy()[order] == 1)
    y_s = work["log10_cleft"].to_numpy(dtype=np.float64)[order]

    def _calc_dd(m_flag: np.ndarray) -> float:
        e1 = y_s[is_e_s & m_flag]
        e0 = y_s[is_e_s & (~m_flag)]
        i1 = y_s[(~is_e_s) & m_flag]
        i0 = y_s[(~is_e_s) & (~m_flag)]
        return float((np.mean(e1) - np.mean(e0)) - (np.mean(i1) - np.mean(i0)))

    obs_dd = _calc_dd(m_s)
    rng = np.random.default_rng(seed)
    null_dd = np.empty(n_perm, dtype=np.float64)
    n_obs = len(y_s)
    offsets = a_sorted.astype(np.float64) * 2.0
    block = 32
    for start in range(0, n_perm, block):
        cur = min(block, n_perm - start)
        keys = offsets[None, :] + rng.random((cur, n_obs))
        p_idx = np.argsort(keys, axis=1)
        for j in range(cur):
            null_dd[start + j] = _calc_dd(m_s[p_idx[j]])

    null_mu = float(np.mean(null_dd))
    null_sd = float(np.std(null_dd, ddof=1))
    z_val = (obs_dd - null_mu) / max(null_sd, 1e-12)
    exceed = int(np.sum(np.abs(null_dd - null_mu) >= abs(obs_dd - null_mu)))
    p_emp = float((exceed + 1) / (n_perm + 1))
    return {
        "n_multi_bouton_synapses": int(n_obs),
        "n_multi_bouton_axons": int(a_sorted[-1] + 1),
        "obs_diff_of_jumps_log10": round(obs_dd, 6),
        "null_mean": round(null_mu, 6),
        "null_sd": round(null_sd, 6),
        "z_null": round(z_val, 4),
        "p_empirical_two_sided": p_emp,
        "n_perm": int(n_perm),
    }


def evaluate_within_single_4quadrant_axons(df_sub: pd.DataFrame) -> dict[str, Any]:
    """Return paired within-single-axon 4-quadrant contrast across single axons hitting all 4 (E/I x Mito+/Mito-) states."""
    piv = df_sub.pivot_table(
        index="pre_root_id",
        columns=["post_broad_type", "mito_state"],
        values="log10_cleft",
        aggfunc="mean",
    ).dropna()
    needed = [("excitatory", 0), ("excitatory", 1), ("inhibitory", 0), ("inhibitory", 1)]
    if not all(c in piv.columns for c in needed) or len(piv) < 5:
        return {"n_4quadrant_axons": int(len(piv)), "passed": False}

    jmp_e = (piv[("excitatory", 1)] - piv[("excitatory", 0)]).to_numpy(dtype=np.float64)
    jmp_i = (piv[("inhibitory", 1)] - piv[("inhibitory", 0)]).to_numpy(dtype=np.float64)
    dd = jmp_e - jmp_i
    t_res = stats.ttest_1samp(dd, popmean=0.0)
    w_res = stats.wilcoxon(dd)
    return {
        "n_4quadrant_axons": int(len(dd)),
        "within_axon_geom_fold_on_e": round(float(10.0 ** np.mean(jmp_e)), 4),
        "within_axon_geom_fold_on_i": round(float(10.0 ** np.mean(jmp_i)), 4),
        "within_axon_mean_delta_delta_log10": round(float(np.mean(dd)), 5),
        "within_axon_sem_log10": round(float(stats.sem(dd)), 5),
        "fraction_positive_axons": round(float(np.mean(dd > 0.0)), 4),
        "paired_t_stat": round(float(t_res.statistic), 4),
        "paired_p_two_sided": float(t_res.pvalue),
        "wilcoxon_p_two_sided": float(w_res.pvalue),
    }


def evaluate_equal_weighted_receivers(df_sub: pd.DataFrame) -> dict[str, Any]:
    """Return equal-weighted postsynaptic neuron mitochondrial amplification contrast across individual E vs I receivers."""
    piv = df_sub.pivot_table(
        index=["post_root_id", "post_broad_type", "post_subtype"],
        columns="mito_state",
        values="log10_cleft",
        aggfunc=["mean", "count"],
    ).dropna()
    piv.columns = [f"{a}_{b}" for a, b in piv.columns]
    piv = piv[(piv["count_0"] >= 10) & (piv["count_1"] >= 10)].reset_index()
    piv["jump_log10"] = piv["mean_1"] - piv["mean_0"]
    piv["fold"] = 10.0 ** piv["jump_log10"]

    rec_e = piv[piv["post_broad_type"] == "excitatory"]
    rec_i = piv[piv["post_broad_type"] == "inhibitory"]
    if len(rec_e) < 5 or len(rec_i) < 3:
        return {"n_exc_receivers": int(len(rec_e)), "n_inh_receivers": int(len(rec_i))}

    t_res = stats.ttest_ind(rec_e["jump_log10"], rec_i["jump_log10"], equal_var=False)
    u_res = stats.mannwhitneyu(
        rec_e["jump_log10"], rec_i["jump_log10"], alternative="two-sided"
    )
    return {
        "n_exc_receivers": int(len(rec_e)),
        "n_inh_receivers": int(len(rec_i)),
        "exc_receiver_mean_geom_fold": round(float(10.0 ** rec_e["jump_log10"].mean()), 4),
        "exc_receiver_median_fold": round(float(rec_e["fold"].median()), 4),
        "exc_receiver_iqr_fold": [
            round(float(rec_e["fold"].quantile(0.25)), 4),
            round(float(rec_e["fold"].quantile(0.75)), 4),
        ],
        "inh_receiver_mean_geom_fold": round(float(10.0 ** rec_i["jump_log10"].mean()), 4),
        "inh_receiver_median_fold": round(float(rec_i["fold"].median()), 4),
        "inh_receiver_iqr_fold": [
            round(float(rec_i["fold"].quantile(0.25)), 4),
            round(float(rec_i["fold"].quantile(0.75)), 4),
        ],
        "inh_receiver_max_fold": round(float(rec_i["fold"].max()), 4),
        "welch_t_stat": round(float(t_res.statistic), 4),
        "welch_p_two_sided": float(t_res.pvalue),
        "mann_whitney_p_two_sided": float(u_res.pvalue),
    }


def evaluate_spine_volume_mediation(p_in: pd.DataFrame, shuffle_seed: int | None) -> dict[str, Any]:
    """Evaluate 3D postsynaptic spine-head volume mediation on segmented `PyC -> PyC` spines."""
    sp = p_in[
        p_in["spine_vol_um3"].notna()
        & (p_in["spine_vol_um3"] > 0)
        & (p_in["cleft_vx"] > 0)
        & (p_in["pre_segment_total_mitos"] >= 1)
    ].copy()
    sp["mito_state"] = np.where(
        sp["pre_mito_bbox_dist_um"] <= 1.5,
        1,
        np.where(sp["pre_mito_bbox_dist_um"] > 2.5, 0, -1),
    )
    sp = sp[sp["mito_state"] >= 0].copy()
    if shuffle_seed is not None:
        sp = apply_within_axon_mito_shuffle(sp, shuffle_seed + 17)
    if len(sp) < 30:
        return {"n_segmented_spines": int(len(sp))}

    sp["log10_cleft"] = np.log10(sp["cleft_vx"].to_numpy(dtype=np.float64))
    sp["log10_spine_vol"] = np.log10(sp["spine_vol_um3"].to_numpy(dtype=np.float64))
    m1 = sp[sp["mito_state"] == 1]
    m0 = sp[sp["mito_state"] == 0]
    if len(m1) < 10 or len(m0) < 10:
        return {"n_segmented_spines": int(len(sp))}

    raw_cleft_jmp = float(m1["log10_cleft"].mean() - m0["log10_cleft"].mean())
    raw_spvol_jmp = float(m1["log10_spine_vol"].mean() - m0["log10_spine_vol"].mean())

    xm_unadj = np.column_stack([np.ones(len(sp)), sp["mito_state"].to_numpy(dtype=np.float64)])
    res_unadj = snull.two_way_clustered_ols(
        sp["log10_cleft"].to_numpy(),
        xm_unadj,
        sp["pre_root_id"].to_numpy(),
        sp["post_root_id"].to_numpy(),
        target_coef_idx=1,
    )
    xm_adj = np.column_stack(
        [
            np.ones(len(sp)),
            sp["mito_state"].to_numpy(dtype=np.float64),
            sp["log10_spine_vol"].to_numpy(dtype=np.float64),
        ]
    )
    res_adj = snull.two_way_clustered_ols(
        sp["log10_cleft"].to_numpy(),
        xm_adj,
        sp["pre_root_id"].to_numpy(),
        sp["post_root_id"].to_numpy(),
        target_coef_idx=1,
    )
    mediated_frac = 1.0 - (res_adj["beta"] / max(abs(res_unadj["beta"]), 1e-9))
    return {
        "n_segmented_pyc_spines": int(len(sp)),
        "counts_mito0_mito1": [int(len(m0)), int(len(m1))],
        "cleft_geom_fold_mito_over_nomito": round(float(10.0**raw_cleft_jmp), 4),
        "spine_volume_geom_fold_mito_over_nomito": round(float(10.0**raw_spvol_jmp), 4),
        "beta_mito_unadjusted_log10": res_unadj["beta"],
        "p_mito_unadjusted_two_way": res_unadj["p_two_sided"],
        "beta_mito_controlling_spine_volume_log10": res_adj["beta"],
        "p_mito_controlling_spine_volume_two_way": res_adj["p_two_sided"],
        "spine_volume_mediated_fraction": round(float(mediated_frac), 4),
    }


def evaluate_cross_mouse_dispersion_bridge(
    t3_dir: Path, bridge_dir: Path, shuffle_seed: int | None
) -> dict[str, Any]:
    """Test parameter-free within-axon N=1 singleton cleft-dispersion prediction in MICrONS v1412 (Mouse 2) and V1DD (Mouse 3)."""
    out: dict[str, Any] = {}
    rng = np.random.default_rng(shuffle_seed if shuffle_seed is not None else 0)

    # Mouse 2: MICrONS minnie65 v1412 split-aligned discovery or holdout
    if (t3_dir / "synapses.parquet").exists() and (t3_dir / "neurons.parquet").exists():
        neu = pq.read_table(
            t3_dir / "neurons.parquet",
            columns=["nuc_id", "broad_type", "cell_type", "dendrite_proofread"],
        ).to_pandas()
        exc_p = set(
            neu.loc[
                neu["dendrite_proofread"]
                & (neu["broad_type"] == "excitatory")
                & neu["cell_type"].isin(["23P", "4P", "5P-IT", "5P-ET", "5P-NP", "6P-IT", "6P-CT"]),
                "nuc_id",
            ].astype(int)
        )
        inh_p = set(
            neu.loc[
                neu["dendrite_proofread"]
                & (neu["broad_type"] == "inhibitory")
                & neu["cell_type"].isin(["BC", "MC", "BPC", "NGC"]),
                "nuc_id",
            ].astype(int)
        )
        syn = pq.read_table(
            t3_dir / "synapses.parquet",
            columns=[
                "pre_nuc_id",
                "post_nuc_id",
                "pre_broad_type",
                "pre_cell_type",
                "pre_axon_proofread",
                "compartment",
                "spine_vs_shaft",
                "cleft_size",
                "soma_distance_um",
                "pair_synapse_count",
            ],
            filters=[("pre_axon_proofread", "==", True), ("cleft_size", ">", 0)],
        ).to_pandas()
        sm = syn[
            (syn["pre_broad_type"] == "excitatory")
            & syn["pre_cell_type"].isin(["23P", "4P", "5P-IT", "5P-ET", "6P-IT", "6P-CT"])
            & (~syn["compartment"].isin(["soma", "AIS", "ais"]))
            & (syn["soma_distance_um"] >= 25.0)
            & (syn["pair_synapse_count"] == 1)
        ].copy()
        sm["t_cls"] = np.where(
            sm["post_nuc_id"].isin(exc_p) & (sm["spine_vs_shaft"] == "spine"),
            "E",
            np.where(sm["post_nuc_id"].isin(inh_p), "I", "skip"),
        )
        sm = sm[sm["t_cls"].isin(["E", "I"])].copy()
        sm["log10_cleft"] = np.log10(sm["cleft_size"].to_numpy(dtype=np.float64))
        if shuffle_seed is not None:
            sm["t_cls"] = sm.groupby("pre_nuc_id")["t_cls"].transform(
                lambda s: rng.permutation(s.to_numpy())
            )
        piv_m = sm.groupby(["pre_nuc_id", "t_cls"])["log10_cleft"].agg(["std", "count"]).unstack()
        if ("count", "E") in piv_m.columns and ("count", "I") in piv_m.columns:
            piv_m = piv_m[(piv_m[("count", "E")] >= 5) & (piv_m[("count", "I")] >= 5)].dropna()
            if len(piv_m) >= 5:
                d_m = (piv_m[("std", "E")] - piv_m[("std", "I")]).to_numpy(dtype=np.float64)
                t_m = stats.ttest_1samp(d_m, popmean=0.0)
                out["microns_minnie65_v1412_singleton_dispersion"] = {
                    "n_doubly_proofread_divergent_axons": int(len(d_m)),
                    "mean_within_axon_log10_sd_on_e": round(float(piv_m[("std", "E")].mean()), 5),
                    "mean_within_axon_log10_sd_on_i": round(float(piv_m[("std", "I")].mean()), 5),
                    "mean_delta_sd_e_minus_i": round(float(np.mean(d_m)), 5),
                    "fraction_axons_e_wider_than_i": round(float(np.mean(d_m > 0.0)), 4),
                    "paired_t_stat": round(float(t_m.statistic), 4),
                    "paired_p_two_sided": float(t_m.pvalue),
                }
        del syn, sm

    # Mouse 3: Allen V1DD v742 independent brain
    if (bridge_dir / "v1dd_synapses.parquet").exists():
        vs = pq.read_table(
            bridge_dir / "v1dd_synapses.parquet",
            columns=[
                "pre_cell_id",
                "post_cell_id",
                "pre_broad_class",
                "post_broad_class",
                "pre_axon_proofread",
                "post_dendrite_proofread",
                "cleft_size",
                "soma_distance_um",
                "pair_synapse_count",
            ],
            filters=[
                ("pre_axon_proofread", "==", True),
                ("post_dendrite_proofread", "==", True),
                ("cleft_size", ">", 0),
            ],
        ).to_pandas()
        vse = vs[
            (vs["pre_broad_class"] == "excitatory")
            & vs["post_broad_class"].isin(["excitatory", "inhibitory"])
            & (vs["soma_distance_um"] >= 25.0)
            & (vs["pair_synapse_count"] == 1)
        ].copy()
        vse["log10_cleft"] = np.log10(vse["cleft_size"].to_numpy(dtype=np.float64))
        if shuffle_seed is not None:
            vse["post_broad_class"] = vse.groupby("pre_cell_id")[
                "post_broad_class"
            ].transform(lambda s: rng.permutation(s.to_numpy()))
        piv_v = (
            vse.groupby(["pre_cell_id", "post_broad_class"])["log10_cleft"]
            .agg(["std", "count"])
            .unstack()
        )
        if ("count", "excitatory") in piv_v.columns and ("count", "inhibitory") in piv_v.columns:
            piv_v = piv_v[
                (piv_v[("count", "excitatory")] >= 10)
                & (piv_v[("count", "inhibitory")] >= 10)
            ].dropna()
            if len(piv_v) >= 5:
                d_v = (
                    piv_v[("std", "excitatory")] - piv_v[("std", "inhibitory")]
                ).to_numpy(dtype=np.float64)
                t_v = stats.ttest_1samp(d_v, popmean=0.0)
                out["allen_v1dd_v742_singleton_dispersion"] = {
                    "n_doubly_proofread_divergent_axons": int(len(d_v)),
                    "mean_within_axon_log10_sd_on_e": round(
                        float(piv_v[("std", "excitatory")].mean()), 5
                    ),
                    "mean_within_axon_log10_sd_on_i": round(
                        float(piv_v[("std", "inhibitory")].mean()), 5
                    ),
                    "mean_delta_sd_e_minus_i": round(float(np.mean(d_v)), 5),
                    "fraction_axons_e_wider_than_i": round(float(np.mean(d_v > 0.0)), 4),
                    "paired_t_stat": round(float(t_v.statistic), 4),
                    "paired_p_two_sided": float(t_v.pvalue),
                }
        del vs, vse
    gc.collect()
    return out


def main() -> None:
    """Parse CLI arguments, execute all verification gates and controls, and write JSON report."""
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(
        description="Verify target-class bifurcation of presynaptic mitochondrial cleft amplification."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=REPO_ROOT / "datasets/mouse_organelles/cache/discovery",
        help="Path to organelle discovery or holdout cache directory.",
    )
    parser.add_argument(
        "--track03-dir",
        type=Path,
        default=None,
        help="Optional explicit Track 03 split directory override.",
    )
    parser.add_argument(
        "--bridge-dir",
        type=Path,
        default=None,
        help="Optional explicit V1DD/H01 bridge cache directory override.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent / "verification_report.json",
        help="Output JSON verification report path.",
    )
    parser.add_argument(
        "--shuffle-seed",
        type=int,
        default=None,
        help="Optional counterfactual seed permuting mitochondrial state within each presynaptic axon.",
    )
    parser.add_argument(
        "--n-perm",
        type=int,
        default=2000,
        help="Number of Monte Carlo draws for permutation and crossed bootstrap tests.",
    )
    args = parser.parse_args()

    t3_dir, br_dir = resolve_companion_dirs(args.data_dir, args.track03_dir, args.bridge_dir)
    p_neu = pq.read_table(args.data_dir / "pinky_neurons.parquet").to_pandas()
    p_in = pq.read_table(args.data_dir / "pinky_in_synapses.parquet").to_pandas()

    xmin, xmax = float(p_in["syn_x_um"].min()), float(p_in["syn_x_um"].max())
    ymin, ymax = float(p_in["syn_y_um"].min()), float(p_in["syn_y_um"].max())
    zmin, zmax = float(p_in["syn_z_um"].min()), float(p_in["syn_z_um"].max())

    # Identify putative non-perisomatic excitatory axons (< 3% somatic contacts onto PyCs)
    all_m2 = p_in[p_in["pre_segment_total_mitos"] >= 2].assign(
        _is_e=lambda d: d["post_broad_type"] == "excitatory",
        _is_peri_e=lambda d: (d["post_soma_euclid_um"] <= 12.5)
        & (d["post_broad_type"] == "excitatory"),
    )
    ax_st = all_m2.groupby("pre_root_id").agg(
        n_e=("_is_e", "sum"),
        n_peri=("_is_peri_e", "sum"),
        pre_bt=("pre_broad_type", "first"),
    )
    exc_axon_ids = set(
        ax_st.loc[
            (ax_st["pre_bt"] == "excitatory")
            | (
                (ax_st["pre_bt"] != "inhibitory")
                & (ax_st["n_peri"] / np.maximum(ax_st["n_e"], 1) < 0.03)
            ),
            :,
        ].index
    )
    del all_m2, ax_st

    base = p_in[
        (p_in["pre_segment_total_mitos"] >= 2)
        & (p_in["cleft_vx"] > 0)
        & (p_in["post_soma_euclid_um"] >= 20.0)
    ].copy()
    base["mito_state"] = np.where(
        base["pre_mito_bbox_dist_um"] <= 1.5,
        1,
        np.where(base["pre_mito_bbox_dist_um"] > 2.5, 0, -1),
    )
    base = base[base["mito_state"] >= 0].copy()
    base["log10_cleft"] = np.log10(base["cleft_vx"].to_numpy(dtype=np.float64))

    if args.shuffle_seed is not None:
        base = apply_within_axon_mito_shuffle(base, args.shuffle_seed)

    base["interior_8um"] = (
        (base["syn_x_um"] >= xmin + 8.0)
        & (base["syn_x_um"] <= xmax - 8.0)
        & (base["syn_y_um"] >= ymin + 8.0)
        & (base["syn_y_um"] <= ymax - 8.0)
        & (base["syn_z_um"] >= zmin + 6.0)
        & (base["syn_z_um"] <= zmax - 6.0)
    )
    exc_df = base[base["pre_root_id"].isin(exc_axon_ids)].copy()

    primary_fe_res = evaluate_within_axon_target_fe_2x2(exc_df)
    primary_res = evaluate_2x2_subset(exc_df, "pooled_putative_excitatory_axons_ge20um")
    all_axons_res = evaluate_2x2_subset(base, "all_axons_ge20um_pre_mitos_ge2")
    interior_res = evaluate_2x2_subset(
        exc_df[exc_df["interior_8um"]], "volume_interior_ge8um_from_borders"
    )
    singleton_res = evaluate_2x2_subset(
        exc_df[exc_df["pair_synapse_count"] == 1], "single_contact_N1_pairs_only"
    )
    rich_axons_res = evaluate_2x2_subset(
        exc_df[exc_df["pre_segment_total_mitos"] >= 5], "mitochondria_rich_axons_ge5_mitos"
    )

    within_4quad_exc = evaluate_within_single_4quadrant_axons(exc_df)
    within_4quad_all = evaluate_within_single_4quadrant_axons(base)
    receiver_res = evaluate_equal_weighted_receivers(exc_df)
    crossed_boot = run_crossed_pigeonhole_bootstrap(exc_df, n_boot=args.n_perm, seed=20261227)
    perm_within_axon = run_within_axon_permutation_null(
        exc_df, n_perm=args.n_perm, seed=20261227
    )
    spine_mediation = evaluate_spine_volume_mediation(p_in, args.shuffle_seed)

    # Spatial sub-column replication across 4 YxZ quadrants of the split's postsynaptic neurons
    # (Using Y x Z orthogonal to the X split hyperplane so both E and I cells populate sub-blocks)
    y_med = float(p_neu["soma_y_um"].median())
    z_med = float(p_neu["soma_z_um"].median())
    yz_map = {
        int(r.cellid): f"{'Y0' if float(r.soma_y_um) < y_med else 'Y1'}_{'Z0' if float(r.soma_z_um) < z_med else 'Z1'}"
        for r in p_neu.itertuples(index=False)
    }
    exc_df["yz_quad"] = exc_df["post_root_id"].map(yz_map)
    quad_effects: dict[str, float] = {}
    for qname, qgrp in exc_df.groupby("yz_quad"):
        qe1 = qgrp[(qgrp["post_broad_type"] == "excitatory") & (qgrp["mito_state"] == 1)]["log10_cleft"]
        qe0 = qgrp[(qgrp["post_broad_type"] == "excitatory") & (qgrp["mito_state"] == 0)]["log10_cleft"]
        qi1 = qgrp[(qgrp["post_broad_type"] == "inhibitory") & (qgrp["mito_state"] == 1)]["log10_cleft"]
        qi0 = qgrp[(qgrp["post_broad_type"] == "inhibitory") & (qgrp["mito_state"] == 0)]["log10_cleft"]
        if min(len(qe1), len(qe0), len(qi1), len(qi0)) >= 10:
            quad_effects[str(qname)] = round(
                float((qe1.mean() - qe0.mean()) - (qi1.mean() - qi0.mean())), 5
            )
    n_quads = len(quad_effects)
    quad_pos = sum(1 for v in quad_effects.values() if v > 0.0)

    # BH-FDR q-value against Track-07 cumulative hypotheses on strict (Axon x Target) FE primary statistic
    p_primary_fe = float(primary_fe_res.get("p_two_way_clustered", 1.0))
    p_primary_pooled = float(primary_res.get("p_two_way_clustered", 1.0))
    bh_q_primary = float(
        snull.benjamini_hochberg_fdr(
            np.concatenate([[p_primary_fe], np.ones(CUMULATIVE_HYPOTHESES_TESTED - 1)])
        )[0]
    )

    bridge_res = evaluate_cross_mouse_dispersion_bridge(t3_dir, br_dir, args.shuffle_seed)

    overall_passed = bool(
        primary_fe_res.get("sufficient_data", False)
        and primary_fe_res["beta_within_axon_fe_interaction_log10"] > 0.06
        and p_primary_fe < 0.001
        and p_primary_pooled < 0.001
        and bh_q_primary < 0.005
        and crossed_boot.get("ci95_excludes_zero", False)
        and perm_within_axon.get("p_empirical_two_sided", 1.0) < 0.001
        and interior_res.get("p_two_way_clustered", 1.0) < 0.001
        and singleton_res.get("p_two_way_clustered", 1.0) < 0.001
        and within_4quad_exc.get("paired_p_two_sided", 1.0) < 0.01
        and receiver_res.get("welch_p_two_sided", 1.0) < 0.001
        and n_quads >= 3
        and (quad_pos / max(n_quads, 1)) >= 0.75
    )

    elapsed = time.perf_counter() - t0
    peak_rss = get_peak_rss_mb()

    report = {
        "finding_id": "01-bouton-mitochondria-target-bifurcation",
        "title": "Presynaptic Bouton Mitochondria Amplify Postsynaptic Cleft Volume Nearly Threefold More Strongly Onto Spiny Pyramids Than Onto Aspiny Interneurons Along Divergent Axons",
        "data_dir": str(args.data_dir),
        "shuffle_seed": args.shuffle_seed,
        "pinky_voxel_calibration_nm": "3.58 x 3.58 x 40.0 nm^3",
        "cumulative_hypotheses_tested_track07": CUMULATIVE_HYPOTHESES_TESTED,
        "primary_within_axon_target_fixed_effects_2x2": primary_fe_res,
        "pooled_two_way_clustered_2x2": primary_res,
        "experiment_wide_bh_fdr_q_primary": bh_q_primary,
        "crossed_sender_x_receiver_pigeonhole_bootstrap": crossed_boot,
        "within_axon_mito_permutation_null": perm_within_axon,
        "within_single_4quadrant_divergent_axons_excitatory": within_4quad_exc,
        "within_single_4quadrant_divergent_axons_all": within_4quad_all,
        "equal_weighted_postsynaptic_receiver_cells": receiver_res,
        "confounder_and_truncation_controls": {
            "all_axons_ge20um": all_axons_res,
            "volume_interior_ge8um_from_borders": interior_res,
            "single_contact_N1_pairs_only": singleton_res,
            "mitochondria_rich_axons_ge5_mitos": rich_axons_res,
            "orthogonal_yz_subcolumn_quadrants": {
                "n_populated_quadrants": n_quads,
                "n_positive_quadrants": quad_pos,
                "quadrant_diff_of_jumps_log10": quad_effects,
            },
        },
        "postsynaptic_3d_spine_volume_mediation": spine_mediation,
        "three_mouse_cross_connectome_singleton_dispersion_bridge": bridge_res,
        "runtime_seconds": round(elapsed, 3),
        "peak_rss_mb": round(peak_rss, 2),
        "overall_passed": overall_passed,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"[01-bouton-mitochondria-target-bifurcation] overall_passed={overall_passed} | "
        f"shuffle_seed={args.shuffle_seed} | "
        f"AxonFE_E={primary_fe_res.get('within_axon_fe_geom_fold_on_excitatory')}x vs AxonFE_I={primary_fe_res.get('within_axon_fe_geom_fold_on_inhibitory')}x | "
        f"beta_FE_2way={primary_fe_res.get('beta_within_axon_fe_interaction_log10')} (p_FE_2way={p_primary_fe:.3e}) | "
        f"Pooled_E={primary_res.get('geom_fold_on_excitatory')}x vs Pooled_I={primary_res.get('geom_fold_on_inhibitory')}x | "
        f"runtime={elapsed:.2f}s | peak_rss={peak_rss:.1f}MB"
    )


if __name__ == "__main__":
    main()
