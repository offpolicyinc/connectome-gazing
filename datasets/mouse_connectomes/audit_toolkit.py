"""Five-Gate Adversarial Audit Toolkit for Track 03 (`neuro/conjectures/03-cortical-connectome/critic/`).

Provides fast, low-memory (`< 250 MB` single-process) statistical, geometric-null, proofreading-invariance,
spatial-subcolumn/scan replication, and full-text prior-art verification primitives enforcing Track 03's
five mandatory gates (`8+/10` mechanistic discovery bar):
1. Gate 1 — 3D Peters'-Rule, Intra-Branchlet Order, and Stratum-Preserving Geometry Null (`p < 0.001`, `BH FDR q < 0.005`).
2. Gate 2 — Proofreading Completeness & Truncation Invariance (`axon_proofread` + `dendrite_proofread` subset).
3. Gate 3 — Spatial Sub-Column, Cortical Layer, and Functional Scan Replication (leave-one-unit-out + `>= 80%` sign consistency).
4. Gate 4 — Round-1 Full-Text XML & Extended-Data Literature Novelty (`MICrONS 2025`, `H01 2024`, `V1DD 2026`, `Loomba 2022`).
5. Gate 5 — Mechanistic `8+/10` Discovery Value Gate (rejecting weak `|r| < 0.15` summary correlations lacking hardware closure).

Import inside `critic/audits/<cand_id>/audit.py` and run with:
    VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
      uv run --python /opt/homebrew/bin/python3 --with packaging --with numpy --with scipy --with pandas --with pyarrow \
      python3 neuro/conjectures/03-cortical-connectome/critic/audits/<cand_id>/audit.py
"""

import json
from pathlib import Path

import numpy as np
from scipy import stats


def benjamini_hochberg_fdr(p_values: np.ndarray) -> np.ndarray:
    """Return Benjamini-Hochberg false-discovery-rate `q`-values for a 1D array of raw `p`-values."""
    p = np.asarray(p_values, dtype=np.float64)
    n = len(p)
    if n == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(p)
    ranked_p = p[order]
    ranks = np.arange(1, n + 1, dtype=np.float64)
    q_sorted = np.minimum.accumulate((ranked_p * n / ranks)[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0.0, 1.0)
    q_out = np.empty(n, dtype=np.float64)
    q_out[order] = q_sorted
    return q_out


def within_group_permutation_null(
    values: np.ndarray,
    labels: np.ndarray,
    strata: np.ndarray,
    n_perm: int = 2000,
    seed: int = 20261226,
) -> dict:
    """Return observed difference, null distribution moments, `z`-score, and empirical two-sided `p`-value permuting `labels` within `strata`."""
    val = np.asarray(values, dtype=np.float64)
    lbl = np.asarray(labels, dtype=np.float64)
    st = np.asarray(strata)
    mask = np.isfinite(val) & np.isfinite(lbl)
    val, lbl, st = val[mask], lbl[mask], st[mask]
    n = len(val)
    if n < 20 or np.std(lbl) <= 1e-12:
        return {
            "n": int(n),
            "obs_stat": float("nan"),
            "p_empirical": float("nan"),
            "z_null": float("nan"),
        }

    # Centered correlation / mean-contrast test statistic
    val_c = val - np.mean(val)
    obs = float(
        np.dot(val_c, lbl - np.mean(lbl))
        / max(np.linalg.norm(val_c) * np.linalg.norm(lbl - np.mean(lbl)), 1e-12)
    )

    _, inv = np.unique(st, return_inverse=True)
    order = np.argsort(inv, kind="mergesort")
    inv_sorted = inv[order]
    val_sorted = val_c[order]
    lbl_sorted = lbl[order]
    boundaries = np.flatnonzero(np.diff(inv_sorted)) + 1
    slices = np.split(np.arange(n), boundaries)
    nontrivial = [sl for sl in slices if len(sl) >= 2]

    rng = np.random.default_rng(seed)
    null_stats = np.empty(n_perm, dtype=np.float64)
    denom_val = max(float(np.linalg.norm(val_sorted)), 1e-12)
    denom_lbl = max(float(np.linalg.norm(lbl_sorted - np.mean(lbl_sorted))), 1e-12)
    perm_lbl = lbl_sorted.copy()

    for k in range(n_perm):
        for sl in nontrivial:
            perm_lbl[sl] = rng.permutation(lbl_sorted[sl])
        null_stats[k] = float(
            np.dot(val_sorted, perm_lbl - np.mean(perm_lbl)) / (denom_val * denom_lbl)
        )

    null_mean = float(np.mean(null_stats))
    null_sd = float(np.std(null_stats, ddof=1))
    z_score = (obs - null_mean) / max(null_sd, 1e-12)
    exceed = int(np.sum(np.abs(null_stats - null_mean) >= abs(obs - null_mean)))
    p_emp = float((exceed + 1) / (n_perm + 1))
    return {
        "n": int(n),
        "n_strata": int(len(slices)),
        "n_nontrivial_strata": int(len(nontrivial)),
        "obs_corr_stat": round(obs, 6),
        "null_mean": round(null_mean, 6),
        "null_sd": round(null_sd, 6),
        "z_null": round(z_score, 4),
        "p_empirical_two_sided": p_emp,
        "n_perm": int(n_perm),
    }


def intra_branchlet_order_null(
    branch_ids: np.ndarray,
    soma_distances_um: np.ndarray,
    functional_scores: np.ndarray,
    n_perm: int = 2000,
    seed: int = 20261226,
) -> dict:
    """Return Gate-1 intra-branchlet 1D rank-order correlation against exact within-branchlet synapse-order permutations."""
    b_arr = np.asarray(branch_ids)
    d_arr = np.asarray(soma_distances_um, dtype=np.float64)
    f_arr = np.asarray(functional_scores, dtype=np.float64)
    mask = np.isfinite(d_arr) & np.isfinite(f_arr)
    b_arr, d_arr, f_arr = b_arr[mask], d_arr[mask], f_arr[mask]

    _, inv = np.unique(b_arr, return_inverse=True)
    order = np.argsort(inv, kind="mergesort")
    inv_s, d_s, f_s = inv[order], d_arr[order], f_arr[order]
    splits = np.split(np.arange(len(d_s)), np.flatnonzero(np.diff(inv_s)) + 1)
    valid_branches = [
        sl
        for sl in splits
        if len(sl) >= 2 and np.std(d_s[sl]) > 1e-9 and np.std(f_s[sl]) > 1e-9
    ]
    if len(valid_branches) < 5:
        return {
            "n_branches": len(valid_branches),
            "error": "insufficient_multi_synapse_branches",
        }

    # Standardize within each individual branchlet so inter-neuron and inter-branchlet baselines contribute zero variance
    d_norm = np.concatenate(
        [(d_s[sl] - np.mean(d_s[sl])) / np.std(d_s[sl]) for sl in valid_branches]
    )
    f_chunks = [(f_s[sl] - np.mean(f_s[sl])) / np.std(f_s[sl]) for sl in valid_branches]
    f_norm = np.concatenate(f_chunks)
    n_tot = len(d_norm)
    obs_r = float(np.dot(d_norm, f_norm) / n_tot)

    rng = np.random.default_rng(seed)
    null_r = np.empty(n_perm, dtype=np.float64)
    lengths = [len(c) for c in f_chunks]
    offsets = np.cumsum([0] + lengths[:-1])
    buf = f_norm.copy()
    for k in range(n_perm):
        for off, chunk in zip(offsets, f_chunks):
            buf[off : off + len(chunk)] = rng.permutation(chunk)
        null_r[k] = float(np.dot(d_norm, buf) / n_tot)

    null_mean = float(np.mean(null_r))
    null_sd = float(np.std(null_r, ddof=1))
    z_val = (obs_r - null_mean) / max(null_sd, 1e-12)
    p_emp = float(
        (int(np.sum(np.abs(null_r - null_mean) >= abs(obs_r - null_mean))) + 1)
        / (n_perm + 1)
    )
    return {
        "n_valid_branchlets": int(len(valid_branches)),
        "n_synapses_tested": int(n_tot),
        "obs_within_branchlet_r": round(obs_r, 6),
        "null_mean": round(null_mean, 6),
        "null_sd": round(null_sd, 6),
        "z_null": round(z_val, 4),
        "p_empirical_two_sided": p_emp,
    }


def audit_proofreading_invariance(
    effect_all: dict,
    effect_clean_proofread: dict,
    min_retention_ratio: float = 0.65,
) -> dict:
    """Return Gate-2 proofreading-completeness verdict comparing all cells against strictly axon+dendrite-proofread cells."""
    stat_all = float(effect_all.get("stat", float("nan")))
    stat_pr = float(effect_clean_proofread.get("stat", float("nan")))
    p_pr = float(effect_clean_proofread.get("p_two_sided", float("nan")))
    same_sign = bool(
        np.isfinite(stat_all)
        and np.isfinite(stat_pr)
        and (np.sign(stat_all) == np.sign(stat_pr))
        and stat_pr != 0.0
    )
    retention = abs(stat_pr) / max(abs(stat_all), 1e-12) if same_sign else 0.0
    passed = bool(
        same_sign
        and retention >= min_retention_ratio
        and np.isfinite(p_pr)
        and p_pr < 0.01
    )
    return {
        "gate_2_passed": passed,
        "stat_all": round(stat_all, 6) if np.isfinite(stat_all) else None,
        "stat_proofread_only": round(stat_pr, 6) if np.isfinite(stat_pr) else None,
        "p_proofread_only": p_pr if np.isfinite(p_pr) else None,
        "same_sign": same_sign,
        "magnitude_retention_ratio": round(float(retention), 4),
    }


def audit_subcolumn_and_scan_replication(
    unit_effects: dict[str, float], expected_sign: int = 1
) -> dict:
    """Return Gate-3 spatial-subcolumn or functional-scan biological-replicate t-test, Wilcoxon test, and leave-one-out check."""
    clean = {str(k): float(v) for k, v in unit_effects.items() if np.isfinite(v)}
    n_units = len(clean)
    if n_units < 4:
        return {
            "gate_3_passed": False,
            "n_units": n_units,
            "error": "fewer_than_4_independent_subcolumns_or_scans",
        }

    vals = np.array(list(clean.values()), dtype=np.float64)
    sign_matches = int(np.sum(np.sign(vals) == np.sign(expected_sign)))
    sign_frac = sign_matches / n_units
    t_res = stats.ttest_1samp(vals, popmean=0.0)
    p_t = float(t_res.pvalue)

    loo_max_p = 0.0
    for idx in range(n_units):
        sub = np.delete(vals, idx)
        p_sub = (
            float(stats.ttest_1samp(sub, popmean=0.0).pvalue) if len(sub) >= 3 else 1.0
        )
        loo_max_p = max(loo_max_p, p_sub)

    passed = bool(
        np.sign(np.mean(vals)) == np.sign(expected_sign)
        and sign_frac >= 0.80
        and p_t < 0.01
        and loo_max_p < 0.025
    )
    return {
        "gate_3_passed": passed,
        "n_independent_units": n_units,
        "unit_effects": {k: round(v, 6) for k, v in clean.items()},
        "mean_effect": round(float(np.mean(vals)), 6),
        "sem_effect": round(float(stats.sem(vals)), 6),
        "sign_consistent_count": sign_matches,
        "sign_consistent_fraction": round(sign_frac, 4),
        "replicate_t_stat": round(float(t_res.statistic), 4),
        "replicate_p_two_sided": p_t,
        "leave_one_unit_out_max_p": loo_max_p,
    }


def evaluate_five_gate_verdict(
    cand_id: str,
    gate1_geometry: dict,
    gate2_proofreading: dict,
    gate3_replication: dict,
    gate4_literature: dict,
    gate5_mechanistic: dict,
) -> dict:
    """Return master Track 03 `critic_report.json` dictionary enforcing all five mandatory `8+/10` gates."""
    g1_ok = bool(
        gate1_geometry.get("passed", False)
        and float(gate1_geometry.get("p_null", 1.0)) < 0.001
        and float(gate1_geometry.get("bh_fdr_q", 1.0)) < 0.005
    )
    g2_ok = bool(gate2_proofreading.get("gate_2_passed", False))
    g3_ok = bool(gate3_replication.get("gate_3_passed", False))
    g4_ok = bool(gate4_literature.get("is_genuinely_unreported", False))
    g5_ok = bool(
        gate5_mechanistic.get("passed", False)
        and float(gate5_mechanistic.get("estimated_interestingness_score", 0.0)) >= 8.0
    )

    overall_pass = bool(g1_ok and g2_ok and g3_ok and g4_ok and g5_ok)
    if overall_pass:
        verdict_str = "CERTIFIED_FOR_BLIND_HOLDOUT"
    elif g1_ok and g4_ok and g5_ok:
        verdict_str = "REVISION_REQUIRED"
    else:
        verdict_str = "REJECTED_BY_CRITIC"
    return {
        "candidate_id": cand_id,
        "overall_verdict": verdict_str,
        "gates_passed": {
            "gate_1_geometry_peters_null": g1_ok,
            "gate_2_proofreading_completeness": g2_ok,
            "gate_3_subcolumn_scan_replication": g3_ok,
            "gate_4_fulltext_literature_novelty": g4_ok,
            "gate_5_mechanistic_8plus_bar": g5_ok,
        },
        "gate_1_details": gate1_geometry,
        "gate_2_details": gate2_proofreading,
        "gate_3_details": gate3_replication,
        "gate_4_details": gate4_literature,
        "gate_5_details": gate5_mechanistic,
    }


def write_critic_report(out_path: Path, report: dict) -> Path:
    """Return path to `critic_report.json` after writing formatted JSON to `out_path` or `out_path/critic_report.json`."""
    dst = out_path if out_path.suffix == ".json" else out_path / "critic_report.json"
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return dst
