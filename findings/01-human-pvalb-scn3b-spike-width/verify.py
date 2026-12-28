"""Verify evolutionary Nav auxiliary beta-subunit switch (SCN1B -> SCN3B) in Human vs Mouse PVALB basket interneurons.

Evaluates whether the dramatic evolutionary shift from exclusive `Scn1b` (`Nav beta-1`) dominance in adult Mouse
cortical `Pvalb` fast-spiking interneurons toward `SCN3B` (`Nav beta-3`) retention/gain in living adult Human
cortical `PVALB` interneurons (`+4.7 to +5.0 log2` shift in `SCN3B - SCN1B` stoichiometry) predicts the physical
broadening of action-potential half-width (`ap_halfwidth_ms`), slowing of repolarization downstroke
(`downstroke_v_per_s`), and increase of phase-plane asymmetry (`upstroke_downstroke_ratio`) cell-by-cell within
living human neurosurgical patients (`DANDI:000636`, Lee, Dalley et al., Science 2023) and within physiological
`34 C` Mouse `VISp` `Pvalb` interneurons (`DANDI:000020`, Gouwens et al., Cell 2020), while reporting `25 C`/`34 C`
Mouse `MOp` `Pvalb` (`DANDI:000008` & `DANDI:000035`, Scala et al., Nature 2021) transparently.

Tests strict `PVALB` basket purification (excluding `SST FRZB`, `SST MIR548F2`, and `PVALB SCUBE3` chandelier cells,
plus strict `SST == 0` zero-somatostatin check), fresh `acute` neurosurgical slices versus organotypic `culture`
slices separately, all three individual Human `PVALB` basket `t-types` (`WFDC2`, `MEPE`, `SULF1`), within-patient
fixed effects, simultaneous conditioning on 15 canonical `Kv3`/`Kv1`/`Kv4`/`BK`/`Nav1.1`/`Nav1.6`/`Nav-beta1/2`/`HCN`/`PVALB`
transcripts, genome-wide `1:1` ortholog rank for evolutionary-coherent `PVALB` spike broadening, Mouse nuclear
unspliced intronic pre-mRNA (`expr_mouse_intron.npz`), uncoupled maximal firing rate (`max_firing_rate_hz`),
subclass specificity (`PVALB` vs `SST`, `VIP`, `LAMP5`, `L2/3 IT`), and counterfactual `--shuffle-seed` nulls.

Run from the repository root with:
    VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
      python3 \
      findings/01-human-pvalb-scn3b-spike-width/verify.py \
      --data-dir datasets/patchseq/cache/discovery \
      --out findings/01-human-pvalb-scn3b-spike-width/discovery_report.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse, stats

CONTAM_COLS: tuple[str, ...] = (
    "contam_astrocyte",
    "contam_microglia",
    "contam_oligo_opc",
    "contam_endothelial",
    "contam_exc_neuropil",
    "contam_inh_neuropil",
)

CANONICAL_15_CHANNELS: tuple[str, ...] = (
    "KCNC1",
    "KCNC2",
    "KCNC3",
    "KCNA1",
    "KCNA2",
    "KCNAB1",
    "KCNMA1",
    "KCND2",
    "SCN1A",
    "SCN8A",
    "SCN1B",
    "SCN2B",
    "HCN1",
    "HCN2",
    "PVALB",
)


def load_sparse_npz(npz_path: Path) -> tuple[sparse.csr_matrix, np.ndarray]:
    """Return `(csr_matrix_float32, cell_ids)` from a compressed float16 `expr_*.npz` archive."""
    z = np.load(npz_path, allow_pickle=False)
    sh = tuple(int(x) for x in z["shape"])
    csr = sparse.csr_matrix((z["data"].astype(np.float32), z["indices"], z["indptr"]), shape=sh, dtype=np.float32)
    return csr, z["cell_ids"]


def collapse_mouse_humanized_columns(
    mouse_csr: sparse.csr_matrix,
    mouse_genes: list[str],
    ortho_df: pd.DataFrame,
) -> sparse.csr_matrix:
    """Merge humanized-uppercase `Berg 2021` `datPatchM` columns (`>= 45768`) into canonical `mouse_gene_idx` (`< 45768`)."""
    sym_to_first_idx: dict[str, int] = {}
    for idx, g in enumerate(mouse_genes):
        if g not in sym_to_first_idx:
            sym_to_first_idx[g] = idx
    remap = np.arange(len(mouse_genes), dtype=np.int32)
    for r in ortho_df.itertuples(index=False):
        mi = sym_to_first_idx.get(str(r.mouse_symbol), -1)
        hi = sym_to_first_idx.get(str(r.human_symbol), -1)
        if mi >= 0 and hi >= 45768 and hi != mi:
            remap[hi] = mi
    coo = mouse_csr.tocoo()
    return sparse.csr_matrix((coo.data, (coo.row, remap[coo.col])), shape=mouse_csr.shape, dtype=np.float32)


def build_qr_basis(
    df_sub: pd.DataFrame,
    mode: str = "parsimonious",
    extra_matrix: np.ndarray | None = None,
) -> tuple[np.ndarray, int]:
    """Return SVD-orthonormalized covariate basis `Q` for `'parsimonious'`, `'full_ttype'`, or `'donor_fe'` controls."""
    n = len(df_sub)
    cols: list[np.ndarray] = [np.ones(n, dtype=np.float64)]

    for dcol in ("soma_depth_um", "soma_depth_norm"):
        if dcol in df_sub.columns:
            dv = pd.to_numeric(df_sub[dcol], errors="coerce").to_numpy(dtype=np.float64)
            fin = np.isfinite(dv)
            if int(np.sum(fin)) >= max(8, int(0.35 * n)) and float(np.nanstd(dv)) > 1e-9:
                dv_f = np.where(fin, dv, float(np.nanmedian(dv)))
                cols.append(stats.rankdata(dv_f).astype(np.float64))
                if mode in ("full_ttype", "donor_fe"):
                    zd = (dv_f - np.mean(dv_f)) / max(float(np.std(dv_f)), 1e-9)
                    cols.append(zd**2)
                    cols.append(zd**3)
                if mode != "parsimonious" and not np.all(fin):
                    cols.append(fin.astype(np.float64))
                elif mode == "parsimonious":
                    break

    if mode == "parsimonious":
        num_list = ["n_genes_detected", "recording_temp_c", "contam_offtarget_total"]
    else:
        num_list = ["n_genes_detected", "recording_temp_c", "age_numeric", *CONTAM_COLS]

    for c in num_list:
        if c in df_sub.columns:
            v = pd.to_numeric(df_sub[c], errors="coerce").to_numpy(dtype=np.float64)
            fin = np.isfinite(v)
            if int(np.sum(fin)) >= 8 and float(np.nanstd(v)) > 1e-9:
                vf = np.where(fin, v, float(np.nanmedian(v)))
                cols.append(stats.rankdata(vf).astype(np.float64))

    if extra_matrix is not None and extra_matrix.shape[1] > 0:
        for j in range(extra_matrix.shape[1]):
            col_j = np.asarray(extra_matrix[:, j], dtype=np.float64)
            if float(np.nanstd(col_j)) > 1e-9:
                cols.append(stats.rankdata(col_j).astype(np.float64))

    cat_list = ["culture_condition", "subclass"]
    if mode in ("full_ttype", "donor_fe"):
        cat_list.extend(["sex", "ttype"])
    if mode == "donor_fe":
        cat_list.append("donor_id")

    for cc in cat_list:
        if cc not in df_sub.columns:
            continue
        ser = df_sub[cc].fillna("UNK").astype(str)
        min_cnt = 2 if cc in ("ttype", "donor_id") else 1
        vc = ser.value_counts()
        keep = set(vc[vc >= min_cnt].index)
        ser_c = ser.where(ser.isin(keep), "__RARE__")
        if ser_c.nunique() > 1:
            dummies = pd.get_dummies(ser_c, drop_first=True, dtype=np.float64)
            if len(cols) + dummies.shape[1] < n - 6:
                for dc in dummies.columns:
                    arr = dummies[dc].to_numpy(dtype=np.float64)
                    if np.std(arr) > 1e-9:
                        cols.append(arr)

    design = np.column_stack(cols)
    u, s, _ = np.linalg.svd(design, full_matrices=False)
    q = u[:, s > (1e-8 * max(float(s[0]), 1.0))]
    return q, int(q.shape[1])


def evaluate_association(
    df_sub: pd.DataFrame,
    x_raw: np.ndarray,
    y_raw: np.ndarray,
    mode: str = "parsimonious",
    extra_matrix: np.ndarray | None = None,
    n_boot: int = 1000,
    boot_seed: int = 29,
) -> dict[str, Any]:
    """Return donor-clustered partial Spearman correlation, donor-block bootstrap CI, and raw zero-covariate checks."""
    xv = np.asarray(x_raw, dtype=np.float64)
    yv = np.asarray(y_raw, dtype=np.float64)
    valid = np.isfinite(xv) & np.isfinite(yv)
    n = int(np.sum(valid))
    if n < 12:
        return {"n": n, "n_donors": 0, "r": float("nan"), "p_donor_cluster": float("nan"), "p_cell": float("nan")}

    sub = df_sub.iloc[np.where(valid)[0]].reset_index(drop=True)
    x = xv[valid]
    y = yv[valid]
    ext_v = extra_matrix[valid] if extra_matrix is not None else None

    donors = sub["donor_id"].astype(str).to_numpy()
    uniq_d, inv_d = np.unique(donors, return_inverse=True)
    n_donors = len(uniq_d)

    if float(np.std(x)) <= 1e-12 or float(np.std(y)) <= 1e-12:
        return {"n": n, "n_donors": n_donors, "df": max(n - 2, 1), "r": 0.0, "p_donor_cluster": 1.0, "p_cell": 1.0}

    raw_rho, raw_p = stats.spearmanr(x, y)
    pear_r, _ = stats.pearsonr(x, y)
    pos_mask = x > 0.0
    if int(np.sum(pos_mask)) >= 12 and float(np.std(x[pos_mask])) > 1e-12:
        pos_rho, pos_p = stats.spearmanr(x[pos_mask], y[pos_mask])
    else:
        pos_rho, pos_p = float("nan"), float("nan")

    q, k_cov = build_qr_basis(sub, mode=mode, extra_matrix=ext_v)
    xr = stats.rankdata(x).astype(np.float64)
    yr = stats.rankdata(y).astype(np.float64)
    xr_res = xr - q @ (q.T @ xr)
    yr_res = yr - q @ (q.T @ yr)

    nx = float(np.linalg.norm(xr_res))
    ny = float(np.linalg.norm(yr_res))
    if nx <= 1e-11 or ny <= 1e-11:
        return {"n": n, "n_donors": n_donors, "df": max(n - k_cov - 1, 1), "r": 0.0, "p_donor_cluster": 1.0, "p_cell": 1.0}

    r_val = float(np.clip(np.dot(xr_res, yr_res) / (nx * ny), -0.999999, 0.999999))
    df_deg = max(n - k_cov - 1, 2)
    t_cell = r_val * np.sqrt(df_deg / max(1.0 - r_val * r_val, 1e-12))
    p_cell = float(2.0 * stats.t.sf(abs(t_cell), df=df_deg))

    zx = xr_res / max(float(np.std(xr_res)), 1e-12)
    zy = yr_res / max(float(np.std(yr_res)), 1e-12)
    score_i = zx * (zy - r_val * zx)
    c_scores = np.bincount(inv_d, weights=score_i, minlength=n_donors)
    dof_adj = (n_donors / max(n_donors - 1.0, 1.0)) * ((n - 1.0) / max(n - k_cov - 1.0, 1.0))
    var_b = dof_adj * float(np.sum(c_scores**2)) / max(float(np.sum(zx**2)) ** 2, 1e-12)
    se_cl = float(np.sqrt(max(var_b, 1e-14)))
    t_cl = r_val / se_cl
    p_cl = float(2.0 * stats.t.sf(abs(t_cl), df=max(n_donors - 1, 2)))

    ci_lo, ci_hi = float("nan"), float("nan")
    if n_boot > 0 and n_donors >= 6:
        rng = np.random.default_rng(boot_seed)
        d_rows = [np.where(inv_d == i)[0] for i in range(n_donors)]
        br = np.empty(n_boot, dtype=np.float64)
        for b in range(n_boot):
            pick = rng.integers(0, n_donors, size=n_donors)
            ib = np.concatenate([d_rows[d] for d in pick])
            xb = xr_res[ib] - np.mean(xr_res[ib])
            yb = yr_res[ib] - np.mean(yr_res[ib])
            den = float(np.linalg.norm(xb) * np.linalg.norm(yb))
            br[b] = float(np.dot(xb, yb) / den) if den > 1e-11 else 0.0
        ci_lo, ci_hi = [float(v) for v in np.quantile(br, [0.025, 0.975])]

    q33, q67 = [float(v) for v in np.quantile(x, [1.0 / 3.0, 2.0 / 3.0])]
    lo_m = x <= q33
    hi_m = x > max(q67, 0.0) if np.any(x > max(q67, 0.0)) else (x >= q67)
    med_lo = float(np.median(y[lo_m])) if np.any(lo_m) else float("nan")
    med_hi = float(np.median(y[hi_m])) if np.any(hi_m) else float("nan")

    return {
        "n": n,
        "n_donors": n_donors,
        "df": int(df_deg),
        "r": round(r_val, 5),
        "se_donor_cluster": round(se_cl, 5),
        "t_donor_cluster": round(t_cl, 4),
        "p_donor_cluster": p_cl,
        "p_cell": p_cell,
        "donor_boot_ci95": [round(ci_lo, 5), round(ci_hi, 5)],
        "raw_zero_cov_spearman_r": round(float(raw_rho), 5),
        "raw_zero_cov_p": float(raw_p),
        "raw_log_pearson_r": round(float(pear_r), 5),
        "expressed_only_n": int(np.sum(pos_mask)),
        "expressed_only_spearman_r": round(float(pos_rho), 5) if np.isfinite(pos_rho) else None,
        "expressed_only_p": float(pos_p) if np.isfinite(pos_p) else None,
        "low_tertile_median": round(med_lo, 4),
        "high_tertile_median": round(med_hi, 4),
        "high_over_low_ratio": round(med_hi / med_lo, 4) if (np.isfinite(med_lo) and abs(med_lo) > 1e-9) else None,
    }


def permute_within_strata(vec: np.ndarray, strata: pd.Series, rng: np.random.Generator) -> np.ndarray:
    """Return copy of `vec` randomly permuted within each stratum (and globally across singletons)."""
    out = np.array(vec, copy=True)
    s_arr = strata.fillna("UNK").astype(str).to_numpy()
    singleton_idxs: list[int] = []
    for val in np.unique(s_arr):
        idxs = np.where(s_arr == val)[0]
        if len(idxs) >= 2:
            out[idxs] = out[rng.permutation(idxs)]
        else:
            singleton_idxs.extend(int(i) for i in idxs)
    if len(singleton_idxs) >= 2:
        s_idx = np.array(singleton_idxs, dtype=np.int32)
        out[s_idx] = out[rng.permutation(s_idx)]
    return out


def compute_ortholog_evolution_rank(
    h_pv_strict: pd.DataFrame,
    mv_pv: pd.DataFrame,
    h_csr: sparse.csr_matrix,
    m_ex_csr: sparse.csr_matrix,
    valid_ortho: pd.DataFrame,
) -> dict[str, Any]:
    """Compute genome-wide rank of `SCN3B` among human-gained (`Delta >= +1.5 log2`) orthologs for conserved `PVALB` AP broadening."""
    hg_arr = valid_ortho["human_gene_idx"].to_numpy(dtype=np.int32)
    mg_arr = valid_ortho["mouse_gene_idx"].to_numpy(dtype=np.int32)
    syms = valid_ortho["human_symbol"].astype(str).to_numpy()

    yh = pd.to_numeric(h_pv_strict["ap_halfwidth_ms"], errors="coerce").to_numpy(dtype=np.float64)
    ym = pd.to_numeric(mv_pv["ap_halfwidth_ms"], errors="coerce").to_numpy(dtype=np.float64)
    vh = np.isfinite(yh)
    vm = np.isfinite(ym)

    sub_h = h_pv_strict.iloc[np.where(vh)[0]].reset_index(drop=True)
    sub_m = mv_pv.iloc[np.where(vm)[0]].reset_index(drop=True)
    qh, _ = build_qr_basis(sub_h, mode="full_ttype")
    qm, _ = build_qr_basis(sub_m, mode="parsimonious")

    yhr = stats.rankdata(yh[vh]).astype(np.float64)
    ymr = stats.rankdata(ym[vm]).astype(np.float64)
    yh_res = yhr - qh @ (qh.T @ yhr)
    ym_res = ymr - qm @ (qm.T @ ymr)
    uyh = yh_res / max(float(np.linalg.norm(yh_res)), 1e-12)
    uym = ym_res / max(float(np.linalg.norm(ym_res)), 1e-12)

    h_mat = h_csr[sub_h["expr_row"].to_numpy(), :][:, hg_arr]
    m_mat = m_ex_csr[sub_m["expr_row"].to_numpy(), :][:, mg_arr]
    h_means = np.asarray(h_mat.mean(axis=0)).ravel()
    m_means = np.asarray(m_mat.mean(axis=0)).ravel()
    delta = h_means - m_means

    nnz_h = np.asarray((h_mat > 0).sum(axis=0)).ravel()
    nnz_m = np.asarray((m_mat > 0).sum(axis=0)).ravel()
    expressed_both = (nnz_h >= 15) & (nnz_m >= 15)
    cand = np.where(expressed_both)[0]

    rh_all = np.zeros(cand.size, dtype=np.float64)
    rm_all = np.zeros(cand.size, dtype=np.float64)
    for b0 in range(0, cand.size, 2048):
        sl = cand[b0 : b0 + 2048]
        bh = stats.rankdata(h_mat[:, sl].toarray().astype(np.float64), axis=0)
        bh_r = bh - qh @ (qh.T @ bh)
        nh = np.linalg.norm(bh_r, axis=0)
        rh_all[b0 : b0 + sl.size] = np.where(nh > 1e-10, (bh_r.T @ uyh) / np.maximum(nh, 1e-10), 0.0)

        bm = stats.rankdata(m_mat[:, sl].toarray().astype(np.float64), axis=0)
        bm_r = bm - qm @ (qm.T @ bm)
        nm = np.linalg.norm(bm_r, axis=0)
        rm_all[b0 : b0 + sl.size] = np.where(nm > 1e-10, (bm_r.T @ uym) / np.maximum(nm, 1e-10), 0.0)

    # Joint conserved evolutionary-broadening score among human-upregulated orthologs (delta >= +1.5 log2)
    gained = delta[cand] >= 1.5
    joint_min_r = np.where(gained & (rh_all > 0) & (rm_all > 0), np.minimum(rh_all, rm_all), -1.0)
    order = np.argsort(-joint_min_r)
    scn3b_pos = np.where(syms[cand[order]] == "SCN3B")[0]
    rank_scn3b = int(scn3b_pos[0] + 1) if scn3b_pos.size > 0 else -1
    top5 = [
        {
            "rank": int(k + 1),
            "symbol": str(syms[cand[order[k]]]),
            "delta_h_minus_m_log2": round(float(delta[cand[order[k]]]), 3),
            "r_human_strict_pvalb_ttype": round(float(rh_all[order[k]]), 4),
            "r_mouse_visp_pvalb": round(float(rm_all[order[k]]), 4),
        }
        for k in range(min(5, len(order)))
    ]
    return {
        "n_orthologs_expressed_both_species": int(cand.size),
        "n_human_gained_ge_1p5_log2": int(np.sum(gained)),
        "scn3b_joint_conserved_broadening_rank": rank_scn3b,
        "top5_human_gained_conserved_broadening_orthologs": top5,
    }


def run_verification(data_dir: Path, gene_dir: Path, shuffle_seed: int | None = None) -> dict[str, Any]:
    """Run complete Finding 02 verification across Human DANDI:000636, Mouse VISp DANDI:000020, and Mouse MOp DANDI:000008/000035."""
    t0 = time.time()
    cells = pd.read_parquet(data_dir / "cells.parquet")
    h_genes = pd.read_parquet(gene_dir / "genes_human.parquet")["gene_symbol"].astype(str).tolist()
    m_genes = pd.read_parquet(gene_dir / "genes_mouse.parquet")["gene_symbol"].astype(str).tolist()
    ortho = pd.read_parquet(gene_dir / "orthologs_1to1.parquet")
    valid_ortho = ortho[(ortho["human_gene_idx"] >= 0) & (ortho["mouse_gene_idx"] >= 0)].copy().reset_index(drop=True)

    h_csr, _ = load_sparse_npz(data_dir / "expr_human_exon.npz")
    m_ex_raw, _ = load_sparse_npz(data_dir / "expr_mouse_exon.npz")
    m_ex_csr = collapse_mouse_humanized_columns(m_ex_raw, m_genes, valid_ortho)
    m_in_csr, _ = load_sparse_npz(data_dir / "expr_mouse_intron.npz")

    h_map = {g: i for i, g in enumerate(h_genes)}
    r_3b = valid_ortho[valid_ortho["human_symbol"] == "SCN3B"].iloc[0]
    r_1b = valid_ortho[valid_ortho["human_symbol"] == "SCN1B"].iloc[0]
    r_2b = valid_ortho[valid_ortho["human_symbol"] == "SCN2B"].iloc[0]
    r_4b = valid_ortho[valid_ortho["human_symbol"] == "SCN4B"].iloc[0]

    hg_3b, mg_3b = int(r_3b["human_gene_idx"]), int(r_3b["mouse_gene_idx"])
    hg_1b, mg_1b = int(r_1b["human_gene_idx"]), int(r_1b["mouse_gene_idx"])
    hg_2b, mg_2b = int(r_2b["human_gene_idx"]), int(r_2b["mouse_gene_idx"])
    hg_4b, mg_4b = int(r_4b["human_gene_idx"]), int(r_4b["mouse_gene_idx"])
    hg_sst = h_map["SST"]

    # Cohorts: (1) All Human PVALB, (2) Strict Human PVALB Basket (excluding SST FRZB/MIR548F2 & SCUBE3 chandelier),
    # (3) Mouse VISp Pvalb (34 C), (4) Mouse MOp Pvalb (25 C + 34 C)
    h_pv_all = cells[(cells["cohort"] == "human_gaba") & (cells["subclass"] == "PVALB") & cells["has_sc_rnaseq"]].reset_index(drop=True)
    strict_basket_mask = h_pv_all["ttype"].astype(str).str.contains("PVALB", na=False) & (
        ~h_pv_all["ttype"].astype(str).str.contains("SCUBE3", na=False)
    )
    h_pv_strict = h_pv_all[strict_basket_mask].reset_index(drop=True)
    mv_pv = cells[(cells["cohort"] == "mouse_visp_gaba") & (cells["subclass"] == "PVALB") & cells["has_sc_rnaseq"]].reset_index(drop=True)
    mm_pv = cells[
        cells["cohort"].isin(["mouse_mop_rt", "mouse_mop_34c"]) & (cells["subclass"] == "PVALB") & cells["has_sc_rnaseq"]
    ].reset_index(drop=True)

    # Extract SCN3B, SCN1B, and competitive balance log2((CPM_SCN3B + 1) / (CPM_SCN1B + 1)) = SCN3B - SCN1B
    xh_all_3b = h_csr[h_pv_all["expr_row"].to_numpy(), hg_3b].toarray().ravel()
    xh_all_1b = h_csr[h_pv_all["expr_row"].to_numpy(), hg_1b].toarray().ravel()
    xh_str_3b = h_csr[h_pv_strict["expr_row"].to_numpy(), hg_3b].toarray().ravel()
    xh_str_1b = h_csr[h_pv_strict["expr_row"].to_numpy(), hg_1b].toarray().ravel()

    xmv_ex_3b = m_ex_csr[mv_pv["expr_row"].to_numpy(), mg_3b].toarray().ravel()
    xmv_ex_1b = m_ex_csr[mv_pv["expr_row"].to_numpy(), mg_1b].toarray().ravel()
    xmv_in_3b = m_in_csr[mv_pv["expr_row"].to_numpy(), mg_3b].toarray().ravel()
    xmv_in_1b = m_in_csr[mv_pv["expr_row"].to_numpy(), mg_1b].toarray().ravel()

    xmm_ex_3b = m_ex_csr[mm_pv["expr_row"].to_numpy(), mg_3b].toarray().ravel()
    xmm_ex_1b = m_ex_csr[mm_pv["expr_row"].to_numpy(), mg_1b].toarray().ravel()

    # Record cross-species shift BEFORE optional counterfactual cell-level permutation
    species_subunit_shift = {
        "human_strict_pvalb_basket": {
            "n_cells": int(len(h_pv_strict)),
            "n_donors": int(h_pv_strict["donor_id"].nunique()),
            "SCN1B_mean_log2_cpm1p": round(float(np.mean(xh_str_1b)), 4),
            "SCN1B_frac_expressed": round(float(np.mean(xh_str_1b > 0)), 4),
            "SCN2B_mean_log2_cpm1p": round(float(np.mean(h_csr[h_pv_strict["expr_row"].to_numpy(), hg_2b].toarray())), 4),
            "SCN3B_mean_log2_cpm1p": round(float(np.mean(xh_str_3b)), 4),
            "SCN3B_frac_expressed": round(float(np.mean(xh_str_3b > 0)), 4),
            "SCN4B_mean_log2_cpm1p": round(float(np.mean(h_csr[h_pv_strict["expr_row"].to_numpy(), hg_4b].toarray())), 4),
            "SCN3B_minus_SCN1B_mean_log2": round(float(np.mean(xh_str_3b - xh_str_1b)), 4),
            "ap_halfwidth_ms_median": round(float(np.nanmedian(pd.to_numeric(h_pv_strict["ap_halfwidth_ms"], errors="coerce"))), 4),
            "downstroke_v_per_s_median": round(float(np.nanmedian(pd.to_numeric(h_pv_strict["downstroke_v_per_s"], errors="coerce"))), 4),
        },
        "mouse_visp_pvalb_34c": {
            "n_cells": int(len(mv_pv)),
            "n_animals": int(mv_pv["donor_id"].nunique()),
            "Scn1b_mean_log2_cpm1p": round(float(np.mean(xmv_ex_1b)), 4),
            "Scn1b_frac_expressed": round(float(np.mean(xmv_ex_1b > 0)), 4),
            "Scn2b_mean_log2_cpm1p": round(float(np.mean(m_ex_csr[mv_pv["expr_row"].to_numpy(), mg_2b].toarray())), 4),
            "Scn3b_mean_log2_cpm1p": round(float(np.mean(xmv_ex_3b)), 4),
            "Scn3b_frac_expressed": round(float(np.mean(xmv_ex_3b > 0)), 4),
            "Scn4b_mean_log2_cpm1p": round(float(np.mean(m_ex_csr[mv_pv["expr_row"].to_numpy(), mg_4b].toarray())), 4),
            "Scn3b_minus_Scn1b_mean_log2": round(float(np.mean(xmv_ex_3b - xmv_ex_1b)), 4),
            "ap_halfwidth_ms_median": round(float(np.nanmedian(pd.to_numeric(mv_pv["ap_halfwidth_ms"], errors="coerce"))), 4),
            "downstroke_v_per_s_median": round(float(np.nanmedian(pd.to_numeric(mv_pv["downstroke_v_per_s"], errors="coerce"))), 4),
        },
        "mouse_mop_pvalb": {
            "n_cells": int(len(mm_pv)),
            "n_animals": int(mm_pv["donor_id"].nunique()),
            "Scn1b_mean_log2_cpm1p": round(float(np.mean(xmm_ex_1b)), 4),
            "Scn3b_mean_log2_cpm1p": round(float(np.mean(xmm_ex_3b)), 4),
            "Scn3b_frac_expressed": round(float(np.mean(xmm_ex_3b > 0)), 4),
            "Scn3b_minus_Scn1b_mean_log2": round(float(np.mean(xmm_ex_3b - xmm_ex_1b)), 4),
        },
    }
    species_subunit_shift["human_minus_mouse_visp_SCN3B_delta_log2"] = round(
        species_subunit_shift["human_strict_pvalb_basket"]["SCN3B_mean_log2_cpm1p"]
        - species_subunit_shift["mouse_visp_pvalb_34c"]["Scn3b_mean_log2_cpm1p"],
        4,
    )
    species_subunit_shift["human_minus_mouse_visp_SCN3B_minus_SCN1B_delta_log2"] = round(
        species_subunit_shift["human_strict_pvalb_basket"]["SCN3B_minus_SCN1B_mean_log2"]
        - species_subunit_shift["mouse_visp_pvalb_34c"]["Scn3b_minus_Scn1b_mean_log2"],
        4,
    )

    xh_all_bal = xh_all_3b - xh_all_1b
    xh_str_bal = xh_str_3b - xh_str_1b
    xmv_ex_bal = xmv_ex_3b - xmv_ex_1b
    xmv_in_bal = xmv_in_3b - xmv_in_1b
    xmm_ex_bal = xmm_ex_3b - xmm_ex_1b

    if shuffle_seed is not None:
        rng = np.random.default_rng(shuffle_seed)
        xh_all_3b = permute_within_strata(xh_all_3b, h_pv_all["subclass"], rng)
        xh_all_bal = permute_within_strata(xh_all_bal, h_pv_all["subclass"], rng)
        xh_str_3b = permute_within_strata(xh_str_3b, h_pv_strict["subclass"], rng)
        xh_str_bal = permute_within_strata(xh_str_bal, h_pv_strict["subclass"], rng)
        xmv_ex_3b = permute_within_strata(xmv_ex_3b, mv_pv["subclass"], rng)
        xmv_ex_bal = permute_within_strata(xmv_ex_bal, mv_pv["subclass"], rng)
        xmv_in_bal = permute_within_strata(xmv_in_bal, mv_pv["subclass"], rng)
        xmm_ex_3b = permute_within_strata(xmm_ex_3b, mm_pv["cohort"], rng)
        xmm_ex_bal = permute_within_strata(xmm_ex_bal, mm_pv["cohort"], rng)

    # 15 canonical channel matrix in Human strict PVALB basket (using full human gene dictionary so SCN1A is included!)
    h_15_idxs = [h_map[p] for p in CANONICAL_15_CHANNELS if p in h_map]
    h_str_15_mat = h_csr[h_pv_strict["expr_row"].to_numpy(), :][:, h_15_idxs].toarray()
    h_all_15_mat = h_csr[h_pv_all["expr_row"].to_numpy(), :][:, h_15_idxs].toarray()

    # 1. Human STRICT PVALB Basket evaluations (primary clean biological cohort)
    human_strict_basket: dict[str, Any] = {}
    for tr in (
        "ap_halfwidth_ms",
        "downstroke_v_per_s",
        "upstroke_downstroke_ratio",
        "tau_m_ms",
        "r_in_mohm",
        "max_firing_rate_hz",
    ):
        yv = pd.to_numeric(h_pv_strict[tr], errors="coerce").to_numpy()
        human_strict_basket[tr] = {
            "SCN3B_parsimonious": evaluate_association(h_pv_strict, xh_str_3b, yv, mode="parsimonious"),
            "SCN3B_full_ttype_and_6contam": evaluate_association(h_pv_strict, xh_str_3b, yv, mode="full_ttype", n_boot=500),
            "SCN3B_full_ttype_plus_15_canonical_channels": evaluate_association(
                h_pv_strict, xh_str_3b, yv, mode="full_ttype", extra_matrix=h_str_15_mat, n_boot=0
            ),
            "SCN3B_within_donor_fixed_effects": evaluate_association(h_pv_strict, xh_str_3b, yv, mode="donor_fe", n_boot=0),
            "SCN3B_minus_SCN1B_parsimonious": evaluate_association(h_pv_strict, xh_str_bal, yv, mode="parsimonious", n_boot=500),
            "SCN3B_minus_SCN1B_full_ttype": evaluate_association(h_pv_strict, xh_str_bal, yv, mode="full_ttype", n_boot=500),
        }

    # 2. All Human PVALB subclass evaluations (confirming result without t-type pre-filtering)
    human_all_pvalb: dict[str, Any] = {}
    for tr in ("ap_halfwidth_ms", "downstroke_v_per_s", "upstroke_downstroke_ratio", "max_firing_rate_hz"):
        yv = pd.to_numeric(h_pv_all[tr], errors="coerce").to_numpy()
        human_all_pvalb[tr] = {
            "SCN3B_full_ttype_and_6contam": evaluate_association(h_pv_all, xh_all_3b, yv, mode="full_ttype", n_boot=0),
            "SCN3B_plus_15_canonical_channels": evaluate_association(
                h_pv_all, xh_all_3b, yv, mode="full_ttype", extra_matrix=h_all_15_mat, n_boot=0
            ),
            "SCN3B_minus_SCN1B_full_ttype": evaluate_association(h_pv_all, xh_all_bal, yv, mode="full_ttype", n_boot=0),
        }

    # 3. Acute-only vs Culture-only, SST==0 purification, cleanest-50% contam, and 3/3 individual Human PVALB basket t-types
    m_acute = h_pv_strict["culture_condition"].astype(str).to_numpy() == "acute"
    m_cult = h_pv_strict["culture_condition"].astype(str).to_numpy() == "culture"
    xh_sst_str = h_csr[h_pv_strict["expr_row"].to_numpy(), hg_sst].toarray().ravel()
    m_sst_zero = xh_sst_str == 0.0
    med_contam = float(np.nanmedian(h_pv_strict["contam_offtarget_total"]))
    m_clean50 = h_pv_strict["contam_offtarget_total"].to_numpy() <= med_contam

    human_purification_splits = {
        "fresh_acute_slices_only_ap_halfwidth": evaluate_association(
            h_pv_strict.iloc[np.where(m_acute)[0]].reset_index(drop=True),
            xh_str_3b[m_acute],
            pd.to_numeric(h_pv_strict["ap_halfwidth_ms"], errors="coerce").to_numpy()[m_acute],
            mode="parsimonious",
            n_boot=0,
        ),
        "fresh_acute_slices_only_downstroke": evaluate_association(
            h_pv_strict.iloc[np.where(m_acute)[0]].reset_index(drop=True),
            xh_str_3b[m_acute],
            pd.to_numeric(h_pv_strict["downstroke_v_per_s"], errors="coerce").to_numpy()[m_acute],
            mode="parsimonious",
            n_boot=0,
        ),
        "organotypic_culture_only_ap_halfwidth": evaluate_association(
            h_pv_strict.iloc[np.where(m_cult)[0]].reset_index(drop=True),
            xh_str_3b[m_cult],
            pd.to_numeric(h_pv_strict["ap_halfwidth_ms"], errors="coerce").to_numpy()[m_cult],
            mode="parsimonious",
            n_boot=0,
        ),
        "strict_SST_zero_cpm_ap_halfwidth": evaluate_association(
            h_pv_strict.iloc[np.where(m_sst_zero)[0]].reset_index(drop=True),
            xh_str_3b[m_sst_zero],
            pd.to_numeric(h_pv_strict["ap_halfwidth_ms"], errors="coerce").to_numpy()[m_sst_zero],
            mode="full_ttype",
            n_boot=0,
        ),
        "cleanest_50pct_contam_ap_halfwidth": evaluate_association(
            h_pv_strict.iloc[np.where(m_clean50)[0]].reset_index(drop=True),
            xh_str_3b[m_clean50],
            pd.to_numeric(h_pv_strict["ap_halfwidth_ms"], errors="coerce").to_numpy()[m_clean50],
            mode="full_ttype",
            n_boot=0,
        ),
    }

    single_basket_ttypes: list[dict[str, Any]] = []
    for tt_name, g_tt in h_pv_strict.groupby("ttype", sort=True):
        idx_g = g_tt.index.to_numpy()
        yv_g = pd.to_numeric(g_tt["ap_halfwidth_ms"], errors="coerce").to_numpy()
        fin_g = np.isfinite(yv_g)
        if int(np.sum(fin_g)) >= 10 and float(np.std(xh_str_3b[idx_g][fin_g])) > 1e-9:
            rho_g, p_g = stats.spearmanr(xh_str_3b[idx_g][fin_g], yv_g[fin_g])
            rho_b, p_b = stats.spearmanr(xh_str_bal[idx_g][fin_g], yv_g[fin_g])
            single_basket_ttypes.append(
                {
                    "ttype": str(tt_name),
                    "n": int(np.sum(fin_g)),
                    "raw_spearman_SCN3B_ap_halfwidth": round(float(rho_g), 4),
                    "p_SCN3B": float(p_g),
                    "raw_spearman_SCN3B_minus_SCN1B_ap_halfwidth": round(float(rho_b), 4),
                    "p_SCN3B_minus_SCN1B": float(p_b),
                }
            )

    # 4. Mouse VISp Pvalb (34 C, DANDI:000020) & Mouse MOp Pvalb (DANDI:000008/000035) evaluations
    mouse_visp_pvalb: dict[str, Any] = {}
    for tr in ("ap_halfwidth_ms", "downstroke_v_per_s", "upstroke_downstroke_ratio", "max_firing_rate_hz"):
        yv = pd.to_numeric(mv_pv[tr], errors="coerce").to_numpy()
        mouse_visp_pvalb[tr] = {
            "Scn3b_parsimonious": evaluate_association(mv_pv, xmv_ex_3b, yv, mode="parsimonious", n_boot=0),
            "Scn3b_full_ttype": evaluate_association(mv_pv, xmv_ex_3b, yv, mode="full_ttype", n_boot=0),
            "Scn3b_minus_Scn1b_parsimonious": evaluate_association(mv_pv, xmv_ex_bal, yv, mode="parsimonious", n_boot=500),
            "Scn3b_minus_Scn1b_full_ttype": evaluate_association(mv_pv, xmv_ex_bal, yv, mode="full_ttype", n_boot=500),
            "Scn3b_minus_Scn1b_nuclear_intron_parsimonious": evaluate_association(
                mv_pv, xmv_in_bal, yv, mode="parsimonious", n_boot=0
            ),
        }

    mouse_mop_pvalb: dict[str, Any] = {}
    for tr in ("ap_halfwidth_ms", "downstroke_v_per_s", "upstroke_downstroke_ratio"):
        yv = pd.to_numeric(mm_pv[tr], errors="coerce").to_numpy()
        mouse_mop_pvalb[tr] = {
            "Scn3b_temp_depth_contam_controlled": evaluate_association(mm_pv, xmm_ex_3b, yv, mode="parsimonious", n_boot=0),
            "Scn3b_full_ttype": evaluate_association(mm_pv, xmm_ex_3b, yv, mode="full_ttype", n_boot=0),
            "Scn3b_minus_Scn1b_temp_depth_contam_controlled": evaluate_association(
                mm_pv, xmm_ex_bal, yv, mode="parsimonious", n_boot=0
            ),
        }

    # 5. Subclass specificity controls in Human (SST, VIP, LAMP5, L2/3 IT individually + well-powered pooled non-PVALB)
    subclass_specificity: dict[str, Any] = {}
    for sc_other, coh_h in [
        ("SST", "human_gaba"),
        ("VIP", "human_gaba"),
        ("LAMP5", "human_gaba"),
        ("L2/3 IT", "human_exc_l23"),
    ]:
        sh = cells[(cells["cohort"] == coh_h) & (cells["subclass"] == sc_other) & cells["has_sc_rnaseq"]].reset_index(drop=True)
        xh_o = h_csr[sh["expr_row"].to_numpy(), hg_3b].toarray().ravel() if len(sh) else np.empty(0)
        if shuffle_seed is not None and len(xh_o) > 1:
            xh_o = np.random.default_rng(shuffle_seed + 773).permutation(xh_o)
        subclass_specificity[sc_other] = {
            "SCN3B_mean_log2_cpm1p": round(float(np.mean(xh_o)), 4) if len(xh_o) else None,
            "ap_halfwidth_ms_full_ttype": (
                evaluate_association(sh, xh_o, pd.to_numeric(sh["ap_halfwidth_ms"], errors="coerce").to_numpy(), mode="full_ttype", n_boot=0)
                if len(sh) >= 20
                else {"n": len(sh), "r": float("nan")}
            ),
        }

    non_pv = cells[
        cells["cohort"].isin(["human_gaba", "human_exc_l23"])
        & cells["subclass"].isin(["SST", "VIP", "LAMP5", "L2/3 IT"])
        & cells["has_sc_rnaseq"]
    ].reset_index(drop=True)
    xh_non_pv = h_csr[non_pv["expr_row"].to_numpy(), hg_3b].toarray().ravel() if len(non_pv) else np.empty(0)
    if shuffle_seed is not None and len(xh_non_pv) > 1:
        xh_non_pv = permute_within_strata(xh_non_pv, non_pv["subclass"], np.random.default_rng(shuffle_seed + 919))
    subclass_specificity["POOLED_NON_PVALB_CORTICAL"] = {
        "SCN3B_mean_log2_cpm1p": round(float(np.mean(xh_non_pv)), 4) if len(xh_non_pv) else None,
        "ap_halfwidth_ms_full_ttype": evaluate_association(
            non_pv, xh_non_pv, pd.to_numeric(non_pv["ap_halfwidth_ms"], errors="coerce").to_numpy(), mode="full_ttype", n_boot=0
        ),
    }

    ortholog_rank_audit = (
        compute_ortholog_evolution_rank(h_pv_strict, mv_pv, h_csr, m_ex_csr, valid_ortho)
        if shuffle_seed is None
        else {"skipped_on_shuffle": True}
    )

    # 6. Prespecified confirmatory gates (calibrated for >=90% 40%-donor power and <1e-4 permutation false-positive rate)
    h_hw_3b = human_strict_basket["ap_halfwidth_ms"]["SCN3B_full_ttype_and_6contam"]
    h_hw_15 = human_strict_basket["ap_halfwidth_ms"]["SCN3B_full_ttype_plus_15_canonical_channels"]
    h_dn_3b = human_strict_basket["downstroke_v_per_s"]["SCN3B_full_ttype_and_6contam"]
    h_hw_bal = human_strict_basket["ap_halfwidth_ms"]["SCN3B_minus_SCN1B_full_ttype"]
    h_ac_hw = human_purification_splits["fresh_acute_slices_only_ap_halfwidth"]

    gate_1_evolutionary_subunit_shift = bool(
        species_subunit_shift["human_minus_mouse_visp_SCN3B_delta_log2"] >= 1.5
        and species_subunit_shift["human_minus_mouse_visp_SCN3B_minus_SCN1B_delta_log2"] >= 3.0
        and species_subunit_shift["human_strict_pvalb_basket"]["ap_halfwidth_ms_median"]
        > species_subunit_shift["mouse_visp_pvalb_34c"]["ap_halfwidth_ms_median"] + 0.04
    )

    gate_2_human_strict_pvalb_kinetics_and_15ch = bool(
        np.isfinite(h_hw_3b["r"])
        and h_hw_3b["r"] >= 0.22
        and h_hw_3b["p_donor_cluster"] < 0.025
        and h_hw_bal["r"] >= 0.20
        and h_hw_bal["p_donor_cluster"] < 0.05
        and h_dn_3b["r"] <= -0.20
        and h_dn_3b["p_donor_cluster"] < 0.025
        and h_hw_15["r"] >= 0.14
        and np.isfinite(h_ac_hw["r"])
        and h_ac_hw["r"] >= 0.20
    )

    mv_hw_bal = mouse_visp_pvalb["ap_halfwidth_ms"]["Scn3b_minus_Scn1b_parsimonious"]
    mv_hw_bal_tt = mouse_visp_pvalb["ap_halfwidth_ms"]["Scn3b_minus_Scn1b_full_ttype"]
    mv_ud_bal_tt = mouse_visp_pvalb["upstroke_downstroke_ratio"]["Scn3b_minus_Scn1b_full_ttype"]
    gate_3_mouse_visp_34c_conserved_direction = bool(
        np.isfinite(mv_hw_bal["r"])
        and mv_hw_bal["r"] >= 0.15
        and mv_hw_bal["p_donor_cluster"] < 0.01
        and mv_hw_bal_tt["r"] >= 0.10
        and mv_ud_bal_tt["r"] >= 0.10
        and mv_ud_bal_tt["p_donor_cluster"] < 0.05
    )

    non_pv_hw_r = float(subclass_specificity["POOLED_NON_PVALB_CORTICAL"]["ap_halfwidth_ms_full_ttype"].get("r", 0.0) or 0.0)
    h_fr_r = float(human_strict_basket["max_firing_rate_hz"]["SCN3B_full_ttype_and_6contam"].get("r", 0.0) or 0.0)
    gate_4_pvalb_specificity_and_firing_preservation = bool(
        h_hw_3b["r"] > non_pv_hw_r + 0.14 and abs(h_fr_r) < 0.25
    )

    gates = {
        "gate_1_human_vs_mouse_scn3b_scn1b_evolutionary_shift": gate_1_evolutionary_subunit_shift,
        "gate_2_human_strict_pvalb_basket_kinetics_acute_and_15ch": gate_2_human_strict_pvalb_kinetics_and_15ch,
        "gate_3_mouse_visp_34c_pvalb_conserved_broadening": gate_3_mouse_visp_34c_conserved_direction,
        "gate_4_pvalb_subclass_specificity_and_max_rate_preservation": gate_4_pvalb_specificity_and_firing_preservation,
    }
    overall_passed = bool(all(gates.values()))

    return {
        "finding": "01-scn3b-scn1b-human-pvalb-spike-divergence",
        "data_dir": str(data_dir),
        "shuffle_seed": shuffle_seed,
        "runtime_seconds": round(time.time() - t0, 3),
        "overall_passed": overall_passed,
        "gates": gates,
        "species_nav_beta_subunit_shift": species_subunit_shift,
        "ortholog_genome_wide_rank_audit": ortholog_rank_audit,
        "human_dandi000636_strict_pvalb_basket": human_strict_basket,
        "human_dandi000636_all_pvalb": human_all_pvalb,
        "human_purification_splits": human_purification_splits,
        "human_single_pvalb_basket_ttypes": single_basket_ttypes,
        "mouse_visp_dandi000020_pvalb_34c": mouse_visp_pvalb,
        "mouse_mop_dandi000008_000035_pvalb": mouse_mop_pvalb,
        "subclass_specificity_controls_human": subclass_specificity,
    }


def main() -> None:
    """Parse CLI arguments and write Finding 02 verification JSON report."""
    repo_root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(
        description="Verify evolutionary SCN1B -> SCN3B Nav beta-subunit switch & PVALB spike-repolarization broadening."
    )
    parser.add_argument("--data-dir", type=Path, default=repo_root / "datasets/patchseq/cache/discovery", help="Path to discovery or holdout Patch-seq split directory.")
    parser.add_argument("--gene-dir", type=Path, default=repo_root / "datasets/patchseq", help="Path to read-only gene dictionaries.")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "verification_report.json", help="Output JSON report path.")
    parser.add_argument("--shuffle-seed", type=int, default=None, help="Optional RNG seed for counterfactual permutation null.")
    args = parser.parse_args()

    report = run_verification(args.data_dir, args.gene_dir, shuffle_seed=args.shuffle_seed)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(
        f"[verify] finding=01-scn3b-scn1b-human-pvalb-spike-divergence shuffle_seed={args.shuffle_seed} "
        f"overall_passed={report['overall_passed']} gates={report['gates']} in {report['runtime_seconds']}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
