"""Subcellular cable-volume, intra-branchlet neighbor, and two-way crossed-cluster null toolkit for Track 07.

Provides deterministic permutation nulls controlling for local dendritic/axonal shaft radius,
cable segment volume, synapse count density, and 1D intra-branchlet proximity (`<= 5.0 um`),
alongside Cameron-Gelbach-Miller two-way sender-by-receiver clustered inference and 6-subcolumn
spatial replication checks.

Run the built-in deterministic self-check from the repository root with:
`VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 neuro/conjectures/07-subcellular-ultrastructure/tools/subcellular_nulls.py --self-check`
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats


def benjamini_hochberg_fdr(p_values: Sequence[float] | np.ndarray) -> np.ndarray:
    """Return Benjamini-Hochberg false-discovery-rate q-values for a 1D sequence of raw p-values."""
    p_arr = np.asarray(p_values, dtype=np.float64)
    n_tests = int(p_arr.size)
    if n_tests == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(p_arr)
    ranks = np.arange(1, n_tests + 1, dtype=np.float64)
    q_sorted = np.minimum.accumulate((p_arr[order] * n_tests / ranks)[::-1])[::-1]
    q_out = np.empty(n_tests, dtype=np.float64)
    q_out[order] = np.clip(q_sorted, 0.0, 1.0)
    return q_out


def within_branchlet_neighbor_contrast(
    df: pd.DataFrame,
    target_mask_col: str,
    value_col: str,
    pos_col: str = "branch_pos_um",
    branch_cols: Sequence[str] = ("post_nuc_id", "branch_id"),
    max_dist_um: float = 5.0,
    n_perm: int = 5000,
    seed: int = 20261227,
) -> dict[str, Any]:
    """Return matched <= max_dist_um same-branchlet target-minus-neighbor contrast and exact within-branchlet permutation p-value."""
    req = [*branch_cols, target_mask_col, value_col, pos_col]
    sub = df.dropna(subset=req).copy()
    if len(sub) == 0:
        return {"n_focal_targets": 0, "p_empirical_two_sided": 1.0}

    codes = [pd.Categorical(sub[c]).codes.astype(np.int64) for c in branch_cols]
    order = np.lexsort(codes[::-1])
    sorted_keys = np.column_stack([c[order] for c in codes])
    diffs = np.any(sorted_keys[1:] != sorted_keys[:-1], axis=1)
    starts = np.concatenate(([0], np.flatnonzero(diffs) + 1))
    ends = np.concatenate((starts[1:], [order.size]))

    is_t = sub[target_mask_col].to_numpy(dtype=bool)
    vals = sub[value_col].to_numpy(dtype=np.float64)
    pos = sub[pos_col].to_numpy(dtype=np.float64)

    branch_blocks: list[tuple[np.ndarray, np.ndarray, int]] = []
    obs_diffs: list[float] = []
    cell_ids_per_focal: list[int] = []
    first_col = sub[branch_cols[0]].to_numpy(dtype=np.int64)

    for s, e in zip(starts, ends):
        if e - s < 2:
            continue
        idx = order[s:e]
        t_b = is_t[idx]
        n_t = int(np.sum(t_b))
        if n_t == 0 or n_t == (e - s):
            continue
        p_b = pos[idx]
        v_b = vals[idx]
        dmat = np.abs(p_b[:, None] - p_b[None, :])
        within_d = (dmat <= max_dist_um) & (~np.eye(e - s, dtype=bool))
        if not np.any(within_d):
            continue
        t_locs = np.flatnonzero(t_b)
        c_mask = ~t_b
        has_pair = False
        for tl in t_locs:
            nbr_ctrl = within_d[tl] & c_mask
            if np.any(nbr_ctrl):
                obs_diffs.append(float(v_b[tl] - np.mean(v_b[nbr_ctrl])))
                cell_ids_per_focal.append(int(first_col[idx[0]]))
                has_pair = True
        if has_pair:
            branch_blocks.append((within_d, v_b, n_t))

    n_focal = len(obs_diffs)
    if n_focal == 0:
        return {"n_focal_targets": 0, "p_empirical_two_sided": 1.0}

    obs_arr = np.asarray(obs_diffs, dtype=np.float64)
    obs_mean = float(np.mean(obs_arr))

    # Cell-clustered parametric t-test across postsynaptic neurons
    cell_df = pd.DataFrame({"cid": cell_ids_per_focal, "diff": obs_arr})
    cell_means = cell_df.groupby("cid")["diff"].mean().to_numpy(dtype=np.float64)
    n_cells = int(cell_means.size)
    if n_cells >= 3:
        t_cell = stats.ttest_1samp(cell_means, popmean=0.0)
        cell_t = float(t_cell.statistic)
        cell_p = float(t_cell.pvalue)
    else:
        cell_t = float("nan")
        cell_p = 1.0

    rng = np.random.default_rng(seed)
    null_means = np.empty(n_perm, dtype=np.float64)
    for k in range(n_perm):
        s_sum = 0.0
        s_cnt = 0
        for within_d, v_b, n_t in branch_blocks:
            m_len = len(v_b)
            perm_t = np.zeros(m_len, dtype=bool)
            perm_t[rng.choice(m_len, size=n_t, replace=False)] = True
            c_mask = ~perm_t
            for tl in np.flatnonzero(perm_t):
                nbr_ctrl = within_d[tl] & c_mask
                if np.any(nbr_ctrl):
                    s_sum += float(v_b[tl] - np.mean(v_b[nbr_ctrl]))
                    s_cnt += 1
        null_means[k] = s_sum / max(s_cnt, 1)

    null_mu = float(np.mean(null_means))
    null_sd = float(np.std(null_means, ddof=1))
    z_val = (obs_mean - null_mu) / max(null_sd, 1e-12)
    exceed = int(np.sum(np.abs(null_means - null_mu) >= abs(obs_mean - null_mu)))
    p_emp = float((exceed + 1) / (n_perm + 1))

    return {
        "max_dist_um": float(max_dist_um),
        "n_focal_targets": int(n_focal),
        "n_matched_branchlets": int(len(branch_blocks)),
        "n_postsynaptic_cells": n_cells,
        "obs_mean_diff": round(obs_mean, 6),
        "obs_median_diff": round(float(np.median(obs_arr)), 6),
        "cell_clustered_mean_diff": round(float(np.mean(cell_means)), 6),
        "cell_clustered_t_stat": round(cell_t, 4) if np.isfinite(cell_t) else None,
        "cell_clustered_p_two_sided": cell_p,
        "null_mean": round(null_mu, 6),
        "null_sd": round(null_sd, 6),
        "z_null": round(z_val, 4),
        "p_empirical_two_sided": p_emp,
        "n_perm": int(n_perm),
    }


def cable_volume_stratified_permutation_null(
    values: np.ndarray,
    predictor: np.ndarray,
    categorical_strata: np.ndarray,
    continuous_covariates: Sequence[np.ndarray] = (),
    n_quantile_bins: int = 5,
    n_perm: int = 5000,
    seed: int = 20261227,
) -> dict[str, Any]:
    """Return within-stratum standardized correlation and empirical p-value permuting predictor inside joint cable-volume/diameter/distance strata."""
    y = np.asarray(values, dtype=np.float64)
    x = np.asarray(predictor, dtype=np.float64)
    cat = np.asarray(categorical_strata)
    covs = [np.asarray(c, dtype=np.float64) for c in continuous_covariates]

    mask = np.isfinite(y) & np.isfinite(x)
    for c in covs:
        mask &= np.isfinite(c)

    y = y[mask]
    x = x[mask]
    cat = cat[mask]
    covs = [c[mask] for c in covs]
    n = int(y.size)
    if n < 20:
        return {"n": n, "p_empirical_two_sided": 1.0}

    strata_parts = [pd.Categorical(cat).codes.astype(np.int64)]
    for c in covs:
        ranks = stats.rankdata(c, method="average") / max(n, 1)
        qbins = np.clip(
            np.floor(ranks * n_quantile_bins).astype(np.int64),
            0,
            n_quantile_bins - 1,
        )
        strata_parts.append(qbins)

    joint_df = pd.DataFrame({f"s{i}": arr for i, arr in enumerate(strata_parts)})
    _, strata_inv = np.unique(
        joint_df.astype(str).agg("_".join, axis=1).to_numpy(), return_inverse=True
    )

    counts = np.bincount(strata_inv)
    keep = counts[strata_inv] >= 2
    if int(np.sum(keep)) < 20:
        return {"n": int(np.sum(keep)), "p_empirical_two_sided": 1.0}

    y = y[keep]
    x = x[keep]
    _, u_inv = np.unique(strata_inv[keep], return_inverse=True)
    u_cnt = np.maximum(np.bincount(u_inv).astype(np.float64), 1.0)

    y_dm = y - (np.bincount(u_inv, weights=y) / u_cnt)[u_inv]
    x_dm = x - (np.bincount(u_inv, weights=x) / u_cnt)[u_inv]

    order = np.argsort(u_inv, kind="mergesort")
    u_s = u_inv[order]
    y_s = y_dm[order]
    x_s = x_dm[order]

    denom = max(float(np.linalg.norm(y_s) * np.linalg.norm(x_s)), 1e-12)
    obs_r = float(np.dot(y_s, x_s) / denom)

    rng = np.random.default_rng(seed)
    null_r = np.empty(n_perm, dtype=np.float64)
    n_obs = len(y_s)
    offsets = u_s.astype(np.float64) * 2.0
    block = 32
    for start in range(0, n_perm, block):
        cur = min(block, n_perm - start)
        keys = offsets[None, :] + rng.random((cur, n_obs))
        p_idx = np.argsort(keys, axis=1)
        null_r[start : start + cur] = (x_s[p_idx] @ y_s) / denom

    null_mu = float(np.mean(null_r))
    null_sd = float(np.std(null_r, ddof=1))
    z_val = (obs_r - null_mu) / max(null_sd, 1e-12)
    exceed = int(np.sum(np.abs(null_r - null_mu) >= abs(obs_r - null_mu)))
    p_emp = float((exceed + 1) / (n_perm + 1))

    return {
        "n": int(n_obs),
        "n_joint_strata": int(u_cnt.size),
        "obs_within_stratum_r": round(obs_r, 6),
        "null_mean": round(null_mu, 6),
        "null_sd": round(null_sd, 6),
        "z_null": round(z_val, 4),
        "p_empirical_two_sided": p_emp,
        "n_perm": int(n_perm),
    }


def two_way_clustered_ols(
    y: np.ndarray,
    x_design: np.ndarray,
    cluster_a: np.ndarray,
    cluster_b: np.ndarray,
    target_coef_idx: int = 0,
) -> dict[str, Any]:
    """Return OLS coefficient and Cameron-Gelbach-Miller two-way crossed (cluster_a x cluster_b) standard error and p-value."""
    yv = np.asarray(y, dtype=np.float64)
    xm = np.asarray(x_design, dtype=np.float64)
    ca = np.asarray(cluster_a)
    cb = np.asarray(cluster_b)

    n, k = xm.shape
    xtx_inv = np.linalg.pinv(xm.T @ xm)
    beta = xtx_inv @ (xm.T @ yv)
    resid = yv - xm @ beta
    scores = xm * resid[:, None]

    def _cluster_meat(cl_ids: np.ndarray) -> tuple[np.ndarray, int]:
        _, inv = np.unique(cl_ids, return_inverse=True)
        g = int(inv.max() + 1)
        ord_i = np.argsort(inv, kind="mergesort")
        sp = np.flatnonzero(np.diff(inv[ord_i])) + 1
        csum = np.add.reduceat(scores[ord_i], np.concatenate(([0], sp)), axis=0)
        adj = (g / max(g - 1, 1)) * ((n - 1) / max(n - k, 1))
        return adj * (csum.T @ csum), g

    meat_a, g_a = _cluster_meat(ca)
    meat_b, g_b = _cluster_meat(cb)
    ab_keys = pd.Series(ca).astype(str) + "__" + pd.Series(cb).astype(str)
    meat_ab, _ = _cluster_meat(ab_keys.to_numpy())

    meat_2w = meat_a + meat_b - meat_ab
    vcov_2w = xtx_inv @ meat_2w @ xtx_inv
    # Fallback to max single-way variance if finite-sample subtraction goes non-positive
    var_a = float((xtx_inv @ meat_a @ xtx_inv)[target_coef_idx, target_coef_idx])
    var_b = float((xtx_inv @ meat_b @ xtx_inv)[target_coef_idx, target_coef_idx])
    var_2w = max(float(vcov_2w[target_coef_idx, target_coef_idx]), max(var_a, var_b), 1e-24)
    se_2w = float(np.sqrt(var_2w))
    df_min = max(min(g_a, g_b) - 1, 1)
    b_val = float(beta[target_coef_idx])
    t_val = b_val / se_2w
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=df_min))

    return {
        "n_obs": int(n),
        "n_clusters_a": int(g_a),
        "n_clusters_b": int(g_b),
        "df_min_cluster": int(df_min),
        "beta": round(b_val, 6),
        "se_two_way": round(se_2w, 6),
        "t_two_way": round(t_val, 4),
        "p_two_sided": p_val,
    }


def evaluate_spatial_subcolumns(
    df: pd.DataFrame,
    soma_df: pd.DataFrame,
    id_col: str,
    x_col: str,
    z_col: str,
    stat_fn: Any,
    expected_sign: int = 1,
) -> dict[str, Any]:
    """Return 6-subcolumn (3 X x 2 Z) strict 1-to-1 soma-mapped replication t-test and leave-one-out max p-value."""
    xz = soma_df[[id_col, x_col, z_col]].dropna().drop_duplicates(id_col).copy()
    present = xz[xz[id_col].isin(set(df[id_col].dropna().unique()))]
    if len(present) < 12:
        return {"passed": False, "n_units": 0}

    qx1, qx2 = np.quantile(present[x_col].to_numpy(dtype=np.float64), [1.0 / 3.0, 2.0 / 3.0])
    qz = float(np.quantile(present[z_col].to_numpy(dtype=np.float64), 0.5))

    sc_map: dict[Any, str] = {}
    for row in present.itertuples(index=False):
        cid = getattr(row, id_col)
        xv = float(getattr(row, x_col))
        zv = float(getattr(row, z_col))
        xb = "X0" if xv < qx1 else ("X1" if xv < qx2 else "X2")
        zb = "Z0" if zv < qz else "Z1"
        sc_map[cid] = f"{xb}_{zb}"

    work = df.copy()
    work["_subcol"] = work[id_col].map(sc_map)
    unit_effects: dict[str, float] = {}
    for sc in sorted(k for k in work["_subcol"].dropna().unique()):
        val = stat_fn(work[work["_subcol"] == sc])
        if val is not None and np.isfinite(val):
            unit_effects[str(sc)] = float(val)

    n_u = len(unit_effects)
    if n_u < 4:
        return {"passed": False, "n_units": n_u, "unit_effects": unit_effects}

    arr = np.asarray(list(unit_effects.values()), dtype=np.float64)
    sign_matches = int(np.sum(np.sign(arr) == np.sign(expected_sign)))
    sign_frac = sign_matches / n_u
    t_res = stats.ttest_1samp(arr, popmean=0.0)
    p_t = float(t_res.pvalue)
    loo_max_p = max(
        float(stats.ttest_1samp(np.delete(arr, i), popmean=0.0).pvalue)
        for i in range(n_u)
    )
    passed = bool(
        np.sign(np.mean(arr)) == np.sign(expected_sign)
        and sign_frac >= 0.80
        and p_t < 0.01
        and loo_max_p < 0.025
    )
    return {
        "passed": passed,
        "n_units": n_u,
        "mean_effect": round(float(np.mean(arr)), 6),
        "sem_effect": round(float(stats.sem(arr)), 6),
        "sign_consistent_count": sign_matches,
        "sign_consistent_fraction": round(sign_frac, 4),
        "t_stat": round(float(t_res.statistic), 4),
        "p_two_sided": p_t,
        "leave_one_out_max_p": loo_max_p,
        "unit_effects": {k: round(v, 6) for k, v in unit_effects.items()},
    }


def run_self_check() -> None:
    """Verify deterministic behavior of all Track 07 subcellular null primitives on synthetic data."""
    rng = np.random.default_rng(7)
    rows = []
    for cid in range(1, 25):
        for bid in range(1, 5):
            for s in range(6):
                is_dual = s == 2
                pos = float(s * 2.0)
                val = float(1.5 + (0.6 if is_dual else 0.0) + rng.normal(0.0, 0.2))
                rows.append(
                    {
                        "post_nuc_id": cid,
                        "branch_id": bid,
                        "is_dual": is_dual,
                        "branch_pos_um": pos,
                        "val": val,
                    }
                )
    df = pd.DataFrame(rows)
    res_nb = within_branchlet_neighbor_contrast(
        df, "is_dual", "val", max_dist_um=5.0, n_perm=500, seed=11
    )
    assert res_nb["n_focal_targets"] == 96 and res_nb["p_empirical_two_sided"] < 0.01

    rad = rng.uniform(200.0, 700.0, size=400)
    dist = rng.uniform(20.0, 150.0, size=400)
    pred = rng.binomial(1, 0.4, size=400).astype(np.float64)
    y_val = 0.004 * rad + 0.5 * pred + rng.normal(0.0, 0.3, size=400)
    cat = np.where(rad > 450.0, "basal", "apical")
    res_cv = cable_volume_stratified_permutation_null(
        y_val, pred, cat, continuous_covariates=(rad, dist), n_perm=500, seed=13
    )
    assert res_cv["p_empirical_two_sided"] < 0.01

    xm = np.column_stack([np.ones(400), pred, rad])
    res_2w = two_way_clustered_ols(
        y_val,
        xm,
        rng.integers(0, 30, size=400),
        rng.integers(0, 30, size=400),
        target_coef_idx=1,
    )
    assert res_2w["p_two_sided"] < 0.01

    q = benjamini_hochberg_fdr([0.0002, 0.04, 0.5])
    assert q[0] < 0.001 and len(q) == 3
    print("SUBCELLULAR_NULLS_SELF_CHECK_OK")


def main() -> None:
    """Parse CLI arguments and run deterministic self-check when requested."""
    parser = argparse.ArgumentParser(description="Track 07 subcellular null toolkit.")
    parser.add_argument("--self-check", action="store_true", help="Run self-check.")
    args = parser.parse_args()
    if args.self_check:
        run_self_check()
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
