"""Verify target-class bifurcation of compound synaptic credit scaling along intratelencephalic pyramidal axons.

Evaluates both Jensen-free individual-synapse geometric-mean log-weights (`mean(log10(cleft_size))`
and unlogged linear arithmetic-mean cleft folds from `synapses.parquet` and `v1dd_synapses.parquet`)
and companion `edges.parquet` metrics + total-weight power-law exponents across postsynaptic subclasses,
spatial sub-columns, 3D Peters'-rule nulls, within-axon permutation nulls, Mouse V1DD, and Human H01.

Run from the repository root with:
    VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
      python3 neuro/conjectures/03-cortical-connectome/explorers/learning_rules/candidates/cand_t3_divergent_compound_credit_scaling/verify_claim.py \
      --data-dir datasets/mouse_connectomes/cache/discovery \
      --bridge-dir datasets/mouse_connectomes/bridge/cache \
      --out neuro/conjectures/03-cortical-connectome/explorers/learning_rules/candidates/cand_t3_divergent_compound_credit_scaling/verification_report.json
"""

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
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scipy import spatial, stats

pa.set_memory_pool(pa.system_memory_pool())

IT_SUBCLASSES = ("23P", "4P", "5P-IT", "6P-IT")
MICRONS_POST_SUBCLASSES = (
    "23P",
    "4P",
    "5P-IT",
    "5P-ET",
    "5P-NP",
    "6P-IT",
    "6P-CT",
    "6P-U",
    "BC",
    "MC",
    "BPC",
    "NGC",
)
V1DD_PRE_SUBCLASSES = ("L2/3 IT", "L4 IT", "L5 IT", "L6 CT/IT", "L5 ET", "L5 NP")
V1DD_POST_SUBCLASSES = (
    "L2/3 IT",
    "L4 IT",
    "L5 IT",
    "L5 ET",
    "L5 NP",
    "L6 CT/IT",
    "Pvalb_BC_ChC",
    "Sst_MC",
    "Vip_BPC",
    "Lamp5_NGC",
)
CUMULATIVE_HYPOTHESES_TESTED = 48


def get_peak_rss_mb() -> float:
    """Return peak resident set size of the current process in megabytes."""
    usage = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return (
        float(usage / (1024.0 * 1024.0))
        if sys.platform == "darwin"
        else float(usage / 1024.0)
    )


def benjamini_hochberg_q(p_values: np.ndarray) -> np.ndarray:
    """Return Benjamini-Hochberg false-discovery-rate q-values for a 1D array of raw p-values."""
    p_arr = np.asarray(p_values, dtype=np.float64)
    n_tests = len(p_arr)
    if n_tests == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(p_arr)
    ranks = np.arange(1, n_tests + 1, dtype=np.float64)
    q_sorted = np.minimum.accumulate((p_arr[order] * n_tests / ranks)[::-1])[::-1]
    q_out = np.empty(n_tests, dtype=np.float64)
    q_out[order] = np.clip(q_sorted, 0.0, 1.0)
    return q_out


def encode_arrow_vocab(
    col: pa.Array | pa.ChunkedArray, vocab: tuple[str, ...]
) -> np.ndarray:
    """Return int8 codes matching `vocab` (or len(vocab) for unmatched) purely in C++ Arrow without Python strings."""
    codes = np.full(len(col), len(vocab), dtype=np.int8)
    for idx, token in enumerate(vocab):
        matched = pc.fill_null(pc.equal(col, token), False).to_numpy(
            zero_copy_only=False
        )
        codes[matched] = np.int8(idx)
    return codes


def assign_strict_soma_subcolumns(
    df_ref_edges: pd.DataFrame,
    df_target: pd.DataFrame,
    post_xz_df: pd.DataFrame,
    post_id_col: str,
    x_col: str,
    z_col: str,
) -> pd.Series:
    """Return 6 physical (3 X x 2 Z) sub-column labels mapped strictly 1-to-1 by postsynaptic soma coordinate."""
    xz_unique = (
        post_xz_df[[post_id_col, x_col, z_col]]
        .dropna()
        .drop_duplicates(post_id_col)
        .copy()
    )
    merged = df_ref_edges[[post_id_col]].merge(xz_unique, on=post_id_col, how="left")
    valid = merged[x_col].notna() & merged[z_col].notna()
    if int(valid.sum()) < 24:
        return pd.Series("UNMAPPED", index=df_target.index, dtype=object)

    qx1, qx2 = np.quantile(
        merged.loc[valid, x_col].to_numpy(dtype=np.float64), [1.0 / 3.0, 2.0 / 3.0]
    )
    qz = float(np.quantile(merged.loc[valid, z_col].to_numpy(dtype=np.float64), 0.5))

    soma_map: dict[int, str] = {}
    for row in xz_unique.itertuples(index=False):
        pid = int(getattr(row, post_id_col))
        xv = float(getattr(row, x_col))
        zv = float(getattr(row, z_col))
        xb = "X0" if xv < qx1 else ("X1" if xv < qx2 else "X2")
        zb = "Z0" if zv < qz else "Z1"
        soma_map[pid] = f"{xb}_{zb}"

    return pd.Series(
        [soma_map.get(int(p), "UNMAPPED") for p in df_target[post_id_col].to_numpy()],
        index=df_target.index,
        dtype=object,
    )


def stream_filtered_edges(data_dir: Path) -> pd.DataFrame:
    """Return compact numeric DataFrame of non-perisomatic dendritic excitatory-output edges via 32k Arrow batches."""
    cols = [
        "pre_nuc_id",
        "post_nuc_id",
        "n_synapses",
        "n_distinct_branches",
        "sum_cleft_size",
        "mean_cleft_size",
        "frac_spine",
        "n_syn_soma",
        "n_syn_ais",
        "mean_soma_distance_um",
        "soma_dist_3d_um",
        "pre_broad_type",
        "post_broad_type",
        "pre_cell_type",
        "post_cell_type",
        "pre_axon_proofread",
        "post_dendrite_proofread",
    ]
    pre_vocab = ("23P", "4P", "5P-IT", "6P-IT", "5P-ET", "5P-NP", "6P-CT")
    pf = pq.ParquetFile(data_dir / "edges.parquet")
    chunks: list[pd.DataFrame] = []
    for batch in pf.iter_batches(batch_size=32768, columns=cols):
        m_base = pc.and_(
            pc.equal(batch["post_dendrite_proofread"], True),
            pc.equal(batch["pre_broad_type"], "excitatory"),
        )
        m_post = pc.is_in(
            batch["post_broad_type"], value_set=pa.array(["excitatory", "inhibitory"])
        )
        m_dend = pc.and_(
            pc.and_(pc.equal(batch["n_syn_soma"], 0), pc.equal(batch["n_syn_ais"], 0)),
            pc.greater_equal(batch["mean_soma_distance_um"], 25.0),
        )
        m_spine_rule = pc.or_(
            pc.equal(batch["post_broad_type"], "inhibitory"),
            pc.greater_equal(batch["frac_spine"], 0.999),
        )
        sub = batch.filter(
            pc.and_(pc.and_(m_base, m_post), pc.and_(m_dend, m_spine_rule))
        )
        if sub.num_rows == 0:
            continue
        pt_code = encode_arrow_vocab(sub["pre_cell_type"], pre_vocab)
        post_sc_code = encode_arrow_vocab(
            sub["post_cell_type"], MICRONS_POST_SUBCLASSES
        )
        is_post_exc = pc.fill_null(
            pc.equal(sub["post_broad_type"], "excitatory"), False
        ).to_numpy(zero_copy_only=False)
        chunks.append(
            pd.DataFrame(
                {
                    "pre_nuc_id": sub["pre_nuc_id"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.int64),
                    "post_nuc_id": sub["post_nuc_id"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.int64),
                    "n_synapses": sub["n_synapses"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.int32),
                    "n_distinct_branches": sub["n_distinct_branches"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.int16),
                    "sum_cleft_size": sub["sum_cleft_size"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.float64),
                    "mean_cleft_size": sub["mean_cleft_size"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.float64),
                    "mean_soma_distance_um": sub["mean_soma_distance_um"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.float32),
                    "soma_dist_3d_um": sub["soma_dist_3d_um"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.float32),
                    "pre_type_code": pt_code,
                    "post_sc_code": post_sc_code,
                    "is_it": pt_code <= 3,
                    "is_post_exc": is_post_exc.astype(bool),
                    "pre_axon_proofread": pc.fill_null(sub["pre_axon_proofread"], False)
                    .to_numpy(zero_copy_only=False)
                    .astype(bool),
                }
            )
        )
    df = pd.concat(chunks, ignore_index=True)
    del chunks
    pa.system_memory_pool().release_unused()
    df["log_cleft"] = np.log10(
        np.clip(df["mean_cleft_size"].to_numpy(dtype=np.float64), 1.0, None)
    )
    df["log_sum_cleft"] = np.log10(
        np.clip(df["sum_cleft_size"].to_numpy(dtype=np.float64), 1.0, None)
    )
    df["log_nsyn"] = np.log10(df["n_synapses"].to_numpy(dtype=np.float64))
    df["is_ms"] = (df["n_synapses"] >= 2).astype(np.int8)
    return df


def attach_jensen_free_synapse_metrics_and_peters(
    data_dir: Path,
    edges_it_df: pd.DataFrame,
    n_peters_draws: int = 5000,
    bandwidth_um: float = 35.0,
    seed: int = 42,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Attach exact Jensen-free individual-synapse `mean(log10(cleft_size))` to `edges_it_df` and run 3D Peters' null."""
    neu = pq.read_table(
        data_dir / "neurons.parquet",
        columns=["nuc_id", "broad_type", "dendrite_proofread"],
    ).to_pandas()
    neu_pr = neu[neu["dendrite_proofread"].fillna(False).astype(bool)]
    exc_post_ids = set(
        neu_pr.loc[neu_pr["broad_type"] == "excitatory", "nuc_id"]
        .to_numpy(dtype=np.int64)
        .tolist()
    )
    inh_post_ids = set(
        neu_pr.loc[neu_pr["broad_type"] == "inhibitory", "nuc_id"]
        .to_numpy(dtype=np.int64)
        .tolist()
    )
    del neu, neu_pr

    valid_it_pair_keys = set(
        (
            edges_it_df["pre_nuc_id"].to_numpy(dtype=np.int64) * 10_000_000
            + edges_it_df["post_nuc_id"].to_numpy(dtype=np.int64)
        ).tolist()
    )

    pf = pq.ParquetFile(data_dir / "synapses.parquet")
    cols = [
        "pre_nuc_id",
        "post_nuc_id",
        "compartment",
        "spine_vs_shaft",
        "cleft_size",
        "soma_distance_um",
        "syn_x_um",
        "syn_depth_y_um",
        "syn_z_um",
        "pre_cell_type",
        "pre_axon_proofread",
    ]
    pair_log_sum: dict[int, float] = {}
    pair_cnt: dict[int, int] = {}

    pre_parts, post_parts, lc_parts, coord_parts, pt_parts, is_e_parts = (
        [],
        [],
        [],
        [],
        [],
        [],
    )
    for batch in pf.iter_batches(batch_size=32768, columns=cols):
        m_nuc = pc.and_(
            pc.greater(batch["pre_nuc_id"], 0), pc.greater(batch["cleft_size"], 0)
        )
        m_it = pc.is_in(batch["pre_cell_type"], value_set=pa.array(list(IT_SUBCLASSES)))
        sub = batch.filter(pc.and_(m_nuc, m_it))
        if sub.num_rows == 0:
            continue

        pre_b = sub["pre_nuc_id"].to_numpy(zero_copy_only=False).astype(np.int64)
        post_b = sub["post_nuc_id"].to_numpy(zero_copy_only=False).astype(np.int64)
        cs_b = sub["cleft_size"].to_numpy(zero_copy_only=False).astype(np.float64)
        lc_b = np.log10(np.clip(cs_b, 1.0, None))
        pkeys = pre_b * 10_000_000 + post_b

        in_edges = np.array([int(k) in valid_it_pair_keys for k in pkeys], dtype=bool)
        if np.any(in_edges):
            uk, inv = np.unique(pkeys[in_edges], return_inverse=True)
            sums = np.bincount(inv, weights=lc_b[in_edges])
            cnts = np.bincount(inv)
            for kv, sv, cv in zip(uk, sums, cnts):
                ik = int(kv)
                pair_log_sum[ik] = pair_log_sum.get(ik, 0.0) + float(sv)
                pair_cnt[ik] = pair_cnt.get(ik, 0) + int(cv)

        # Collect doubly-proofread non-perisomatic IT dendritic synapses for 3D Peters'-rule bouton-swap null
        pr_flag = (
            pc.fill_null(sub["pre_axon_proofread"], False)
            .to_numpy(zero_copy_only=False)
            .astype(bool)
        )
        sd_ok = pc.fill_null(
            pc.greater_equal(sub["soma_distance_um"], 25.0), False
        ).to_numpy(zero_copy_only=False)
        not_peri = pc.fill_null(
            pc.invert(
                pc.is_in(sub["compartment"], value_set=pa.array(["soma", "ais", "AIS"]))
            ),
            False,
        ).to_numpy(zero_copy_only=False)
        sp_flag = pc.fill_null(
            pc.equal(sub["spine_vs_shaft"], "spine"), False
        ).to_numpy(zero_copy_only=False)
        is_e_b = np.array([int(p) in exc_post_ids for p in post_b], dtype=bool)
        is_i_b = np.array([int(p) in inh_post_ids for p in post_b], dtype=bool)
        keep_p = pr_flag & sd_ok & not_peri & ((is_e_b & sp_flag) | is_i_b)
        if np.any(keep_p):
            pt_code = encode_arrow_vocab(sub["pre_cell_type"], IT_SUBCLASSES)[keep_p]
            pre_parts.append(pre_b[keep_p])
            post_parts.append(post_b[keep_p])
            lc_parts.append(lc_b[keep_p])
            coord_parts.append(
                np.column_stack(
                    [
                        sub["syn_x_um"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.float64)[keep_p],
                        sub["syn_depth_y_um"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.float64)[keep_p],
                        sub["syn_z_um"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.float64)[keep_p],
                    ]
                )
            )
            pt_parts.append(pt_code)
            is_e_parts.append(is_e_b[keep_p].astype(np.float64))

    pa.system_memory_pool().release_unused()

    out_df = edges_it_df.copy()
    ekeys = out_df["pre_nuc_id"].to_numpy(dtype=np.int64) * 10_000_000 + out_df[
        "post_nuc_id"
    ].to_numpy(dtype=np.int64)
    jf_vals = np.array(
        [
            pair_log_sum[int(k)] / pair_cnt[int(k)] if int(k) in pair_cnt else np.nan
            for k in ekeys
        ],
        dtype=np.float64,
    )
    out_df["mean_of_log10_cleft"] = jf_vals
    out_df = out_df.dropna(subset=["mean_of_log10_cleft"]).copy()
    del pair_log_sum, pair_cnt, valid_it_pair_keys

    # Direct clean-synapse pair summary (matching critic Jensen-free synapse-level audit on 11,070 synapses)
    pre_vec = np.concatenate(pre_parts)
    post_vec = np.concatenate(post_parts)
    lc_vec = np.concatenate(lc_parts)
    cs_raw_vec = 10.0**lc_vec
    coords = np.vstack(coord_parts)
    pre_types = np.concatenate(pt_parts)
    is_e_vec = np.concatenate(is_e_parts)
    del pre_parts, post_parts, lc_parts, coord_parts, pt_parts, is_e_parts
    gc.collect()

    obs_keys = pre_vec * 10_000_000 + post_vec
    _, obs_inv = np.unique(obs_keys, return_inverse=True)
    obs_cnt = np.bincount(obs_inv)
    obs_mlc = np.bincount(obs_inv, weights=lc_vec) / obs_cnt
    obs_mcs = np.bincount(obs_inv, weights=cs_raw_vec) / obs_cnt
    obs_is_e = (np.bincount(obs_inv, weights=is_e_vec) / obs_cnt) > 0.5
    obs_ms = obs_cnt >= 2
    d_ee1, d_ee2 = obs_is_e & (~obs_ms), obs_is_e & obs_ms
    d_ei1, d_ei2 = (~obs_is_e) & (~obs_ms), (~obs_is_e) & obs_ms
    d_jmp_ee = float(np.mean(obs_mlc[d_ee2]) - np.mean(obs_mlc[d_ee1]))
    d_jmp_ei = float(np.mean(obs_mlc[d_ei2]) - np.mean(obs_mlc[d_ei1]))
    direct_syn_summary = {
        "n_clean_dendritic_it_synapses": int(len(pre_vec)),
        "n_clean_dendritic_it_pairs": int(len(obs_cnt)),
        "counts_ee_n1_n2plus": [int(np.sum(d_ee1)), int(np.sum(d_ee2))],
        "counts_ei_n1_n2plus": [int(np.sum(d_ei1)), int(np.sum(d_ei2))],
        "unitary_jump_ee_log10": round(d_jmp_ee, 5),
        "unitary_jump_ei_log10": round(d_jmp_ei, 5),
        "raw_diff_of_jumps_log10": round(d_jmp_ee - d_jmp_ei, 5),
        "unitary_geom_fold_ee": round(float(10.0**d_jmp_ee), 4),
        "unitary_geom_fold_ei": round(float(10.0**d_jmp_ei), 4),
        "unlogged_arith_mean_fold_ee": round(
            float(np.mean(obs_mcs[d_ee2]) / max(float(np.mean(obs_mcs[d_ee1])), 1e-9)),
            4,
        ),
        "unlogged_arith_mean_fold_ei": round(
            float(np.mean(obs_mcs[d_ei2]) / max(float(np.mean(obs_mcs[d_ei1])), 1e-9)),
            4,
        ),
    }
    del cs_raw_vec, obs_keys, obs_inv, obs_cnt, obs_mlc, obs_mcs, obs_is_e, obs_ms

    _, pre_codes = np.unique(pre_vec, return_inverse=True)
    pre_codes_i16 = pre_codes.astype(np.int16)
    _, post_codes = np.unique(post_vec, return_inverse=True)
    post_codes_i32 = post_codes.astype(np.int32)
    n_post_u = int(post_codes_i32.max() + 1)

    def eval_dd_for_codes(p_codes: np.ndarray) -> float:
        pair_k = p_codes.astype(np.int32) * n_post_u + post_codes_i32
        _, p_inv = np.unique(pair_k, return_inverse=True)
        p_cnt = np.bincount(p_inv)
        p_lc = np.bincount(p_inv, weights=lc_vec) / p_cnt
        p_e = (np.bincount(p_inv, weights=is_e_vec) / p_cnt) > 0.5
        p_ms = p_cnt >= 2
        je = float(np.mean(p_lc[p_e & p_ms]) - np.mean(p_lc[p_e & ~p_ms]))
        ji = float(np.mean(p_lc[~p_e & p_ms]) - np.mean(p_lc[~p_e & ~p_ms]))
        return je - ji

    obs_dd = eval_dd_for_codes(pre_codes_i16)
    sigma2 = (0.5 * bandwidth_um) ** 2
    trees_by_pt: list[tuple[np.ndarray, np.ndarray, np.ndarray, spatial.cKDTree]] = []
    for pt_val in np.unique(pre_types):
        g_idx = np.flatnonzero(pre_types == pt_val)
        if len(g_idx) <= 1:
            continue
        sub_c = coords[g_idx]
        trees_by_pt.append((g_idx, sub_c, pre_codes_i16[g_idx], spatial.cKDTree(sub_c)))

    rng = np.random.default_rng(seed)
    null_vals = np.empty(n_peters_draws, dtype=np.float64)
    draw_chunk = 1000
    pt_batch = 256
    for start in range(0, n_peters_draws, draw_chunk):
        cur_n = min(draw_chunk, n_peters_draws - start)
        buf = np.broadcast_to(pre_codes_i16, (cur_n, len(pre_codes_i16))).copy()
        for g_idx, sub_c, sub_p, tree in trees_by_pt:
            for s0 in range(0, len(sub_c), pt_batch):
                s1 = min(s0 + pt_batch, len(sub_c))
                nbr_batch = tree.query_ball_point(sub_c[s0:s1], r=bandwidth_um)
                for off, nbrs in enumerate(nbr_batch):
                    if len(nbrs) <= 1:
                        continue
                    loc_i = s0 + off
                    narr = np.asarray(nbrs, dtype=np.int64)
                    diff = sub_c[narr] - sub_c[loc_i]
                    d2 = np.einsum("ij,ij->i", diff, diff)
                    w = np.exp(-d2 / max(sigma2, 1e-9))
                    w /= np.sum(w)
                    buf[:, int(g_idx[loc_i])] = rng.choice(
                        sub_p[narr], size=cur_n, replace=True, p=w
                    )
        for j in range(cur_n):
            null_vals[start + j] = eval_dd_for_codes(buf[j])
        del buf

    null_mean = float(np.mean(null_vals))
    null_sd = float(np.std(null_vals, ddof=1))
    z_val = (obs_dd - null_mean) / max(null_sd, 1e-12)
    exceed = int(np.sum(np.abs(null_vals - null_mean) >= abs(obs_dd - null_mean)))
    peters_res = {
        "n_synapses": int(len(pre_vec)),
        "n_draws": int(n_peters_draws),
        "bandwidth_um": bandwidth_um,
        "obs_jensen_free_diff_of_jumps_log10": round(obs_dd, 6),
        "null_mean": round(null_mean, 6),
        "null_sd": round(null_sd, 6),
        "z_null": round(z_val, 4),
        "p_empirical_two_sided": float((exceed + 1) / (n_peters_draws + 1)),
        "direct_clean_synapse_pair_summary": direct_syn_summary,
    }
    del pre_vec, coords, pre_types, trees_by_pt
    gc.collect()
    return out_df, peters_res


def compute_2x2_clustered_interaction(
    df: pd.DataFrame,
    pre_id_col: str,
    dist3d_col: str,
    y_col: str = "mean_of_log10_cleft",
    arith_col: str = "mean_cleft_size",
) -> dict[str, Any]:
    """Return covariate-adjusted 2x2 compound-scaling interaction with presynaptic-axon-clustered standard errors."""
    sub = df.dropna(subset=[y_col, "mean_soma_distance_um", dist3d_col]).copy()
    is_ee = sub["is_post_exc"].to_numpy(dtype=np.float64)
    is_ms = (sub["n_synapses"] >= 2).to_numpy(dtype=np.float64)
    inter = is_ee * is_ms

    _, pt_codes = np.unique(sub["pre_type_code"].to_numpy(), return_inverse=True)
    pt_counts = np.maximum(np.bincount(pt_codes), 1)

    def demean_pre_type(vec: np.ndarray) -> np.ndarray:
        return vec - (np.bincount(pt_codes, weights=vec) / pt_counts)[pt_codes]

    y_dm = demean_pre_type(sub[y_col].to_numpy(dtype=np.float64))
    x_mat = np.column_stack(
        [
            demean_pre_type(inter),
            demean_pre_type(is_ee),
            demean_pre_type(is_ms),
            demean_pre_type(sub["mean_soma_distance_um"].to_numpy(dtype=np.float64)),
            demean_pre_type(sub[dist3d_col].to_numpy(dtype=np.float64)),
        ]
    )
    xtx_inv = np.linalg.pinv(x_mat.T @ x_mat)
    beta = xtx_inv @ (x_mat.T @ y_dm)
    resid = y_dm - x_mat @ beta

    _, u_inv = np.unique(sub[pre_id_col].to_numpy(), return_inverse=True)
    n_clusters = int(u_inv.max() + 1)
    scores = x_mat * resid[:, None]
    order = np.argsort(u_inv, kind="mergesort")
    splits = np.flatnonzero(np.diff(u_inv[order])) + 1
    csum = np.add.reduceat(scores[order], np.concatenate(([0], splits)), axis=0)
    dof = (n_clusters / max(n_clusters - 1, 1)) * (
        (len(y_dm) - 1) / max(len(y_dm) - 6, 1)
    )
    vcov = dof * (xtx_inv @ (csum.T @ csum) @ xtx_inv)
    se0 = float(np.sqrt(max(vcov[0, 0], 1e-24)))
    t_clust = float(beta[0] / se0)
    p_two_sided = float(2.0 * stats.t.sf(abs(t_clust), df=max(n_clusters - 1, 1)))

    ee1 = sub[sub["is_post_exc"] & (sub["n_synapses"] == 1)]
    ee2 = sub[sub["is_post_exc"] & (sub["n_synapses"] >= 2)]
    ei1 = sub[(~sub["is_post_exc"]) & (sub["n_synapses"] == 1)]
    ei2 = sub[(~sub["is_post_exc"]) & (sub["n_synapses"] >= 2)]
    jump_ee = float(ee2[y_col].mean() - ee1[y_col].mean())
    jump_ei = float(ei2[y_col].mean() - ei1[y_col].mean())
    lin_fold_ee = float(ee2[arith_col].mean() / max(float(ee1[arith_col].mean()), 1e-9))
    lin_fold_ei = float(ei2[arith_col].mean() / max(float(ei1[arith_col].mean()), 1e-9))

    ee_sub = sub[sub["is_post_exc"]]
    ei_sub = sub[~sub["is_post_exc"]]
    gamma_ee, _, _, _, gamma_ee_se = stats.linregress(
        ee_sub["log_nsyn"], ee_sub["log_sum_cleft"]
    )
    gamma_ei, _, _, _, gamma_ei_se = stats.linregress(
        ei_sub["log_nsyn"], ei_sub["log_sum_cleft"]
    )

    return {
        "metric": y_col,
        "n_pairs": int(len(sub)),
        "n_presynaptic_axons": n_clusters,
        "counts_ee_n1_n2plus": [int(len(ee1)), int(len(ee2))],
        "counts_ei_n1_n2plus": [int(len(ei1)), int(len(ei2))],
        "mean_y_ee_n1": round(float(ee1[y_col].mean()), 5),
        "mean_y_ee_n2plus": round(float(ee2[y_col].mean()), 5),
        "mean_y_ei_n1": round(float(ei1[y_col].mean()), 5),
        "mean_y_ei_n2plus": round(float(ei2[y_col].mean()), 5),
        "unitary_jump_ee_log10": round(jump_ee, 5),
        "unitary_jump_ei_log10": round(jump_ei, 5),
        "unitary_geom_fold_ee": round(float(10.0**jump_ee), 4),
        "unitary_geom_fold_ei": round(float(10.0**jump_ei), 4),
        "unlogged_arith_mean_fold_ee": round(lin_fold_ee, 4),
        "unlogged_arith_mean_fold_ei": round(lin_fold_ei, 4),
        "raw_diff_of_jumps_log10": round(jump_ee - jump_ei, 5),
        "beta_interaction_log10": round(float(beta[0]), 6),
        "se_clustered": round(se0, 6),
        "t_clustered": round(t_clust, 4),
        "p_two_sided": p_two_sided,
        "total_weight_exponent_gamma_ee": round(float(gamma_ee), 4),
        "total_weight_exponent_gamma_ee_se": round(float(gamma_ee_se), 4),
        "total_weight_exponent_gamma_ei": round(float(gamma_ei), 4),
        "total_weight_exponent_gamma_ei_se": round(float(gamma_ei_se), 4),
    }


def compute_postsynaptic_subclass_table(
    df: pd.DataFrame,
    sc_code_col: str,
    vocab: tuple[str, ...],
    y_col: str,
    arith_col: str,
) -> dict[str, dict[str, Any]]:
    """Return postsynaptic-subclass unitary compound scaling table ruling out interneuron/pyramidal Simpson's paradox."""
    table: dict[str, dict[str, Any]] = {}
    for idx_sc, sc_name in enumerate(vocab):
        grp = df[df[sc_code_col] == idx_sc]
        g1 = grp[grp["n_synapses"] == 1]
        g2 = grp[grp["n_synapses"] >= 2]
        if len(g1) >= 10 and len(g2) >= 5:
            jmp = float(g2[y_col].mean() - g1[y_col].mean())
            lin_f = float(g2[arith_col].mean() / max(float(g1[arith_col].mean()), 1e-9))
            t_res = stats.ttest_ind(
                g2[y_col].to_numpy(), g1[y_col].to_numpy(), equal_var=False
            )
            table[sc_name] = {
                "n_N1": int(len(g1)),
                "n_N2plus": int(len(g2)),
                "jump_log10": round(jmp, 4),
                "geom_fold": round(float(10.0**jmp), 4),
                "unlogged_arith_fold": round(lin_f, 4),
                "welch_t": round(float(t_res.statistic), 3),
                "p_two_sided": float(t_res.pvalue),
            }
    return table


def compute_within_single_axon_2x2(
    df: pd.DataFrame, pre_id_col: str, y_col: str
) -> dict[str, Any]:
    """Return paired within-single-axon 2x2 interaction across single neurons populating all 4 (E/I x N=1/N>=2) quadrants."""
    work = df[[pre_id_col, "is_post_exc", "is_ms", y_col]].copy()
    work["quad"] = np.where(work["is_post_exc"], "e_", "i_") + work["is_ms"].astype(str)
    piv = work.pivot_table(
        index=pre_id_col, columns="quad", values=y_col, aggfunc="mean"
    )
    needed = ["e_0", "e_1", "i_0", "i_1"]
    if not all(c in piv.columns for c in needed):
        return {"n_complete_4quadrant_axons": 0}
    piv = piv[needed].dropna()
    if len(piv) < 5:
        return {"n_complete_4quadrant_axons": int(len(piv))}
    jump_e = (piv["e_1"] - piv["e_0"]).to_numpy(dtype=np.float64)
    jump_i = (piv["i_1"] - piv["i_0"]).to_numpy(dtype=np.float64)
    dd = jump_e - jump_i
    t_res = stats.ttest_1samp(dd, popmean=0.0)
    w_res = stats.wilcoxon(dd)
    return {
        "metric": y_col,
        "n_complete_4quadrant_axons": int(len(dd)),
        "within_axon_mean_jump_ee_log10": round(float(np.mean(jump_e)), 5),
        "within_axon_mean_jump_ei_log10": round(float(np.mean(jump_i)), 5),
        "within_axon_mean_delta_delta_log10": round(float(np.mean(dd)), 5),
        "within_axon_sem_log10": round(float(stats.sem(dd)), 5),
        "paired_t_stat": round(float(t_res.statistic), 4),
        "paired_p_two_sided": float(t_res.pvalue),
        "wilcoxon_p_two_sided": float(w_res.pvalue),
    }


def run_stratum_interaction_permutation_null(
    df_in: pd.DataFrame,
    strata_col: str = "pre_type_code",
    y_col: str = "mean_of_log10_cleft",
    n_perm: int = 20000,
    seed: int = 20261226,
) -> dict[str, Any]:
    """Return Gate-1 stratum-preserving covariate-adjusted 2x2 interaction permutation null on Jensen-free weights."""
    sub = df_in.dropna(
        subset=[y_col, "mean_soma_distance_um", "soma_dist_3d_um"]
    ).copy()
    u_arr = sub[strata_col].to_numpy()
    _, u_inv = np.unique(u_arr, return_inverse=True)
    u_cnt = np.bincount(u_inv)
    keep = u_cnt[u_inv] >= 2
    sub = sub.iloc[keep].copy()
    _, u_inv = np.unique(sub[strata_col].to_numpy(), return_inverse=True)
    u_cnt_f = np.maximum(np.bincount(u_inv).astype(np.float64), 1.0)

    def demean_within_stratum(vec: np.ndarray) -> np.ndarray:
        return vec - (np.bincount(u_inv, weights=vec) / u_cnt_f)[u_inv]

    is_ee = sub["is_post_exc"].to_numpy(dtype=np.float64)
    is_ms = (sub["n_synapses"] >= 2).to_numpy(dtype=np.float64)
    inter = is_ee * is_ms

    cov_mat = np.column_stack(
        [
            demean_within_stratum(is_ee),
            demean_within_stratum(is_ms),
            demean_within_stratum(
                sub["mean_soma_distance_um"].to_numpy(dtype=np.float64)
            ),
            demean_within_stratum(sub["soma_dist_3d_um"].to_numpy(dtype=np.float64)),
        ]
    )
    y_ax = demean_within_stratum(sub[y_col].to_numpy(dtype=np.float64))
    inter_ax = demean_within_stratum(inter)
    c_pinv = np.linalg.pinv(cov_mat.T @ cov_mat) @ cov_mat.T
    y_res = y_ax - cov_mat @ (c_pinv @ y_ax)
    x_res = inter_ax - cov_mat @ (c_pinv @ inter_ax)

    order = np.argsort(u_inv, kind="mergesort")
    u_sorted = u_inv[order]
    y_sorted = y_res[order]
    x_sorted = x_res[order]
    splits = np.split(np.arange(len(y_sorted)), np.flatnonzero(np.diff(u_sorted)) + 1)

    denom = max(float(np.linalg.norm(y_sorted) * np.linalg.norm(x_sorted)), 1e-12)
    obs_r = float(np.dot(y_sorted, x_sorted) / denom)

    rng = np.random.default_rng(seed)
    null_r = np.empty(n_perm, dtype=np.float64)
    n_obs = len(y_sorted)
    group_offset = u_sorted.astype(np.float64) * 2.0
    block = 16
    for start in range(0, n_perm, block):
        cur_b = min(block, n_perm - start)
        keys = group_offset[None, :] + rng.random((cur_b, n_obs))
        perm_idx = np.argsort(keys, axis=1)
        x_shuffled = x_sorted[perm_idx]
        null_r[start : start + cur_b] = (x_shuffled @ y_sorted) / denom

    null_mean = float(np.mean(null_r))
    null_sd = float(np.std(null_r, ddof=1))
    z_val = (obs_r - null_mean) / max(null_sd, 1e-12)
    exceed = int(np.sum(np.abs(null_r - null_mean) >= abs(obs_r - null_mean)))
    p_emp = float((exceed + 1) / (n_perm + 1))
    return {
        "strata": strata_col,
        "metric": y_col,
        "n_perm": int(n_perm),
        "n_pairs": int(n_obs),
        "n_nontrivial_strata": int(len(splits)),
        "obs_partial_r": round(obs_r, 6),
        "null_mean": round(null_mean, 6),
        "null_sd": round(null_sd, 6),
        "z_null": round(z_val, 4),
        "p_empirical_two_sided": p_emp,
    }


def evaluate_subcolumn_replication(
    df: pd.DataFrame, y_col: str = "mean_of_log10_cleft"
) -> dict[str, Any]:
    """Return Gate-3 spatial sub-column biological-replicate t-test and leave-one-subcolumn-out max p-value."""
    unit_effects: dict[str, float] = {}
    for sc_name in sorted(k for k in df["subcol"].unique() if k and k != "UNMAPPED"):
        g = df[df["subcol"] == sc_name]
        ee1 = g[g["is_post_exc"] & (g["n_synapses"] == 1)][y_col]
        ee2 = g[g["is_post_exc"] & (g["n_synapses"] >= 2)][y_col]
        ei1 = g[(~g["is_post_exc"]) & (g["n_synapses"] == 1)][y_col]
        ei2 = g[(~g["is_post_exc"]) & (g["n_synapses"] >= 2)][y_col]
        if min(len(ee1), len(ee2), len(ei1), len(ei2)) >= 3:
            unit_effects[str(sc_name)] = float(
                (ee2.mean() - ee1.mean()) - (ei2.mean() - ei1.mean())
            )

    n_units = len(unit_effects)
    if n_units < 4:
        return {"gate_3_passed": False, "n_independent_units": n_units}
    vals = np.array(list(unit_effects.values()), dtype=np.float64)
    sign_matches = int(np.sum(vals > 0.0))
    sign_frac = sign_matches / n_units
    t_res = stats.ttest_1samp(vals, popmean=0.0)
    p_t = float(t_res.pvalue)
    loo_max_p = max(
        float(stats.ttest_1samp(np.delete(vals, i), popmean=0.0).pvalue)
        for i in range(n_units)
    )
    passed = bool(
        np.mean(vals) > 0.0 and sign_frac >= 0.80 and p_t < 0.01 and loo_max_p < 0.025
    )
    return {
        "metric": y_col,
        "gate_3_passed": passed,
        "n_independent_units": n_units,
        "unit_effects": {k: round(v, 5) for k, v in unit_effects.items()},
        "mean_effect_log10": round(float(np.mean(vals)), 5),
        "sem_effect_log10": round(float(stats.sem(vals)), 5),
        "sign_consistent_count": sign_matches,
        "sign_consistent_fraction": round(sign_frac, 4),
        "replicate_t_stat": round(float(t_res.statistic), 4),
        "replicate_p_two_sided": p_t,
        "leave_one_unit_out_max_p": loo_max_p,
    }


def compute_within_axon_multiplicity_divergence(
    df: pd.DataFrame,
    pre_col: str,
    is_exc_col: str,
    nsyn_col: str,
) -> dict[str, Any]:
    """Return paired within-single-axon integer synapse multiplicity comparison onto inhibitory vs excitatory targets."""
    piv = df.pivot_table(
        index=pre_col, columns=is_exc_col, values=nsyn_col, aggfunc="mean"
    ).dropna()
    if True not in piv.columns or False not in piv.columns or len(piv) < 5:
        return {"n_divergent_axons": int(len(piv))}
    n_e = piv[True].to_numpy(dtype=np.float64)
    n_i = piv[False].to_numpy(dtype=np.float64)
    diff = n_i - n_e
    t_res = stats.ttest_1samp(diff, popmean=0.0)
    return {
        "n_divergent_axons": int(len(piv)),
        "mean_nsyn_to_excitatory": round(float(np.mean(n_e)), 4),
        "mean_nsyn_to_inhibitory": round(float(np.mean(n_i)), 4),
        "multiplicity_ratio_i_over_e": round(
            float(np.mean(n_i) / max(np.mean(n_e), 1e-9)), 4
        ),
        "paired_t_stat": round(float(t_res.statistic), 4),
        "paired_p_two_sided": float(t_res.pvalue),
    }


def run_bridge_replication(bridge_dir: Path) -> dict[str, Any]:
    """Return <300 MB RSS cross-brain replication in Mouse V1DD (Jensen-free + edge) and single-soma Human H01."""
    out: dict[str, Any] = {}
    v1dd_syn_path = bridge_dir / "v1dd_synapses.parquet"
    v1dd_pair_path = bridge_dir / "v1dd_multisynapse_pairs.parquet"
    v1dd_neu_path = bridge_dir / "v1dd_neurons.parquet"

    if v1dd_syn_path.exists() and v1dd_pair_path.exists() and v1dd_neu_path.exists():
        # Stream doubly-proofread non-perisomatic V1DD excitatory pairs via 32k Arrow batches (zero Python string lists!)
        vcols = [
            "pre_cell_id",
            "post_cell_id",
            "n_synapses",
            "sum_cleft_size",
            "mean_cleft_size",
            "mean_soma_distance_um",
            "soma_3d_distance_um",
            "min_intercontact_3d_um",
            "n_perisomatic_lt_15um",
            "pre_broad_class",
            "post_broad_class",
            "pre_subclass",
            "post_subclass",
            "pre_axon_proofread",
            "post_dendrite_proofread",
        ]
        vpf = pq.ParquetFile(v1dd_pair_path)
        v_chunks: list[pd.DataFrame] = []
        for batch in vpf.iter_batches(batch_size=32768, columns=vcols):
            m1 = pc.and_(
                pc.equal(batch["pre_axon_proofread"], True),
                pc.equal(batch["post_dendrite_proofread"], True),
            )
            m2 = pc.and_(
                pc.equal(batch["pre_broad_class"], "excitatory"),
                pc.is_in(
                    batch["post_broad_class"],
                    value_set=pa.array(["excitatory", "inhibitory"]),
                ),
            )
            m3 = pc.and_(
                pc.equal(batch["n_perisomatic_lt_15um"], 0),
                pc.greater_equal(batch["mean_soma_distance_um"], 25.0),
            )
            sub = batch.filter(pc.and_(pc.and_(m1, m2), m3))
            if sub.num_rows == 0:
                continue
            pt_c = encode_arrow_vocab(sub["pre_subclass"], V1DD_PRE_SUBCLASSES)
            psc_c = encode_arrow_vocab(sub["post_subclass"], V1DD_POST_SUBCLASSES)
            v_chunks.append(
                pd.DataFrame(
                    {
                        "pre_nuc_id": sub["pre_cell_id"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.int64),
                        "post_nuc_id": sub["post_cell_id"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.int64),
                        "n_synapses": sub["n_synapses"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.int32),
                        "sum_cleft_size": sub["sum_cleft_size"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.float64),
                        "mean_cleft_size": sub["mean_cleft_size"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.float64),
                        "mean_soma_distance_um": sub["mean_soma_distance_um"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.float32),
                        "soma_3d_distance_um": sub["soma_3d_distance_um"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.float32),
                        "min_intercontact_3d_um": sub["min_intercontact_3d_um"]
                        .to_numpy(zero_copy_only=False)
                        .astype(np.float32),
                        "pre_type_code": pt_c,
                        "post_sc_code": psc_c,
                        "is_it": pt_c <= 3,
                        "is_post_exc": pc.fill_null(
                            pc.equal(sub["post_broad_class"], "excitatory"), False
                        )
                        .to_numpy(zero_copy_only=False)
                        .astype(bool),
                    }
                )
            )
        vp = pd.concat(v_chunks, ignore_index=True)
        del v_chunks
        pa.system_memory_pool().release_unused()

        # Stream individual synapse log10(cleft_size) from v1dd_synapses.parquet using ONLY 5 numeric/bool columns (<8 MB per batch!)
        v_pair_keys = vp["pre_nuc_id"].to_numpy(dtype=np.int64) * 1_000_000_000 + vp[
            "post_nuc_id"
        ].to_numpy(dtype=np.int64)
        v_valid_set = set(v_pair_keys.tolist())
        v_log_sum: dict[int, float] = {}
        v_cnt: dict[int, int] = {}
        vspf = pq.ParquetFile(v1dd_syn_path)
        for batch in vspf.iter_batches(
            batch_size=65536,
            columns=[
                "pre_cell_id",
                "post_cell_id",
                "pre_axon_proofread",
                "post_dendrite_proofread",
                "cleft_size",
            ],
        ):
            mb = pc.and_(
                pc.and_(
                    pc.equal(batch["pre_axon_proofread"], True),
                    pc.equal(batch["post_dendrite_proofread"], True),
                ),
                pc.greater(batch["cleft_size"], 0),
            )
            sb = batch.filter(mb)
            if sb.num_rows == 0:
                continue
            pu = sb["pre_cell_id"].to_numpy(zero_copy_only=False).astype(np.int64)
            pv = sb["post_cell_id"].to_numpy(zero_copy_only=False).astype(np.int64)
            pk = pu * 1_000_000_000 + pv
            in_v = np.array([int(k) in v_valid_set for k in pk], dtype=bool)
            if np.any(in_v):
                lc_s = np.log10(
                    sb["cleft_size"]
                    .to_numpy(zero_copy_only=False)
                    .astype(np.float64)[in_v]
                )
                uk, inv = np.unique(pk[in_v], return_inverse=True)
                sums = np.bincount(inv, weights=lc_s)
                cnts = np.bincount(inv)
                for kv, sv, cv in zip(uk, sums, cnts):
                    ik = int(kv)
                    v_log_sum[ik] = v_log_sum.get(ik, 0.0) + float(sv)
                    v_cnt[ik] = v_cnt.get(ik, 0) + int(cv)
        pa.system_memory_pool().release_unused()

        vp["mean_of_log10_cleft"] = np.array(
            [
                v_log_sum[int(k)] / v_cnt[int(k)] if int(k) in v_cnt else np.nan
                for k in v_pair_keys
            ],
            dtype=np.float64,
        )
        del v_log_sum, v_cnt, v_valid_set
        vp = vp.dropna(subset=["mean_of_log10_cleft"]).copy()
        vp["log_cleft"] = np.log10(
            np.clip(vp["mean_cleft_size"].to_numpy(dtype=np.float64), 1.0, None)
        )
        vp["log_sum_cleft"] = np.log10(
            np.clip(vp["sum_cleft_size"].to_numpy(dtype=np.float64), 1.0, None)
        )
        vp["log_nsyn"] = np.log10(vp["n_synapses"].to_numpy(dtype=np.float64))
        vp["is_ms"] = (vp["n_synapses"] >= 2).astype(np.int8)

        vneu = pq.read_table(
            v1dd_neu_path, columns=["cell_id", "soma_x_um", "soma_z_um"]
        ).to_pandas()
        vneu = vneu.rename(columns={"cell_id": "post_nuc_id"})
        vp["subcol"] = assign_strict_soma_subcolumns(
            vp, vp, vneu, "post_nuc_id", "soma_x_um", "soma_z_um"
        )
        del vneu

        vp_it = vp[vp["is_it"]].copy()
        vp_it_5um = vp_it[
            (vp_it["n_synapses"] == 1) | (vp_it["min_intercontact_3d_um"] >= 5.0)
        ].copy()

        out["mouse_v1dd_doubly_proofread"] = {
            "it_jensen_free_synapse_2x2": compute_2x2_clustered_interaction(
                vp_it,
                "pre_nuc_id",
                "soma_3d_distance_um",
                y_col="mean_of_log10_cleft",
                arith_col="mean_cleft_size",
            ),
            "it_jensen_free_min5um_separated_contacts": compute_2x2_clustered_interaction(
                vp_it_5um,
                "pre_nuc_id",
                "soma_3d_distance_um",
                y_col="mean_of_log10_cleft",
                arith_col="mean_cleft_size",
            ),
            "all_exc_jensen_free_synapse_2x2": compute_2x2_clustered_interaction(
                vp,
                "pre_nuc_id",
                "soma_3d_distance_um",
                y_col="mean_of_log10_cleft",
                arith_col="mean_cleft_size",
            ),
            "within_single_axon_4quadrant_jensen_free_2x2": compute_within_single_axon_2x2(
                vp, "pre_nuc_id", y_col="mean_of_log10_cleft"
            ),
            "spatial_subcolumn_gate3_jensen_free_it": evaluate_subcolumn_replication(
                vp_it, y_col="mean_of_log10_cleft"
            ),
            "postsynaptic_subclass_jensen_free_table": compute_postsynaptic_subclass_table(
                vp_it,
                "post_sc_code",
                V1DD_POST_SUBCLASSES,
                "mean_of_log10_cleft",
                "mean_cleft_size",
            ),
            "within_axon_multiplicity_divergence": compute_within_axon_multiplicity_divergence(
                vp, "pre_nuc_id", "is_post_exc", "n_synapses"
            ),
        }
        del vp, vp_it, vp_it_5um
        pa.system_memory_pool().release_unused()
        gc.collect()

    h01_path = bridge_dir / "h01_multisynapse_pairs.parquet"
    h01_neu_path = bridge_dir / "h01_neurons.parquet"
    if h01_path.exists() and h01_neu_path.exists():
        hneu = pq.read_table(
            h01_neu_path,
            columns=["cell_id", "n_somas_in_c3_segment", "is_excluded_merge_artifact"],
        ).to_pandas()
        clean_single_soma_ids = set(
            hneu.loc[
                (hneu["n_somas_in_c3_segment"] == 1)
                & (~hneu["is_excluded_merge_artifact"].fillna(True).astype(bool)),
                "cell_id",
            ]
            .to_numpy(dtype=np.int64)
            .tolist()
        )
        del hneu

        hcols = [
            "pre_cell_id",
            "post_cell_id",
            "n_synapses_spinecorrected",
            "min_intercontact_3d_um",
            "pre_broad_class",
            "post_broad_class",
            "is_nucleated_pre",
            "is_excluded_merge_artifact",
        ]
        hpf = pq.ParquetFile(h01_path)
        h_chunks: list[pd.DataFrame] = []
        for batch in hpf.iter_batches(batch_size=32768, columns=hcols):
            m1 = pc.and_(
                pc.equal(batch["is_excluded_merge_artifact"], False),
                pc.equal(batch["is_nucleated_pre"], True),
            )
            m2 = pc.and_(
                pc.equal(batch["pre_broad_class"], "excitatory"),
                pc.is_in(
                    batch["post_broad_class"],
                    value_set=pa.array(["excitatory", "inhibitory"]),
                ),
            )
            m3 = pc.greater_equal(batch["n_synapses_spinecorrected"], 1)
            sub = batch.filter(pc.and_(pc.and_(m1, m2), m3))
            if sub.num_rows == 0:
                continue
            pre_b = sub["pre_cell_id"].to_numpy(zero_copy_only=False).astype(np.int64)
            post_b = sub["post_cell_id"].to_numpy(zero_copy_only=False).astype(np.int64)
            ns_b = (
                sub["n_synapses_spinecorrected"]
                .to_numpy(zero_copy_only=False)
                .astype(np.int32)
            )
            md_b = sub["min_intercontact_3d_um"].to_numpy(zero_copy_only=False)
            is_exc_b = pc.fill_null(
                pc.equal(sub["post_broad_class"], "excitatory"), False
            ).to_numpy(zero_copy_only=False)
            s_ok = np.array(
                [
                    (int(u) in clean_single_soma_ids)
                    and (int(v) in clean_single_soma_ids)
                    for u, v in zip(pre_b, post_b)
                ],
                dtype=bool,
            )
            d_ok = (ns_b == 1) | np.isnan(md_b) | (md_b >= 0.5)
            keep_h = s_ok & d_ok
            if np.any(keep_h):
                h_chunks.append(
                    pd.DataFrame(
                        {
                            "pre_cell_id": pre_b[keep_h],
                            "nsyn": ns_b[keep_h],
                            "is_post_exc": is_exc_b[keep_h].astype(bool),
                        }
                    )
                )
        hp = pd.concat(h_chunks, ignore_index=True)
        del h_chunks, clean_single_soma_ids
        pa.system_memory_pool().release_unused()
        out["human_h01_temporal_cortex_single_soma_deduplicated"] = {
            "within_axon_multiplicity_divergence": compute_within_axon_multiplicity_divergence(
                hp, "pre_cell_id", "is_post_exc", "nsyn"
            )
        }
        del hp
        gc.collect()
    return out


def main() -> None:
    """Parse CLI arguments, execute full five-gate Jensen-free + edge verification, and write JSON output."""
    t_start = time.perf_counter()
    default_root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(
        description="Verify divergent compound synaptic credit scaling along cortical pyramidal axons."
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=default_root / "datasets" / "mouse_connectomes" / "cache" / "discovery",
        help="Path to MICrONS discovery or holdout directory.",
    )
    parser.add_argument(
        "--bridge-dir",
        type=Path,
        default=default_root / "datasets" / "mouse_connectomes" / "bridge" / "cache",
        help="Path to V1DD and H01 cross-brain bridge cache.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent / "verification_report.json",
        help="Output JSON file or directory path.",
    )
    parser.add_argument(
        "--n-perm",
        type=int,
        default=10000,
        help="Number of 3D Peters'-rule bouton-swap Monte Carlo draws (default 10000).",
    )
    args = parser.parse_args()

    neu_df = pq.read_table(
        args.data_dir / "neurons.parquet",
        columns=["nuc_id", "em_x_um", "em_z_um", "dendrite_proofread"],
    ).to_pandas()
    neu_df = (
        neu_df[neu_df["dendrite_proofread"].fillna(False).astype(bool)]
        .rename(columns={"nuc_id": "post_nuc_id"})
        .copy()
    )
    n_post_neurons = int(len(neu_df))

    edges_exc_all = stream_filtered_edges(args.data_dir)
    edges_exc_all["subcol"] = assign_strict_soma_subcolumns(
        edges_exc_all, edges_exc_all, neu_df, "post_nuc_id", "em_x_um", "em_z_um"
    )
    del neu_df

    edges_it_base = edges_exc_all[edges_exc_all["is_it"]].copy()
    n_peters = max(int(args.n_perm), 500)
    edges_it_all, peters_3d_null = attach_jensen_free_synapse_metrics_and_peters(
        args.data_dir,
        edges_it_base,
        n_peters_draws=n_peters,
        bandwidth_um=35.0,
        seed=42,
    )
    direct_clean_syn_summary = peters_3d_null.pop("direct_clean_synapse_pair_summary")
    del edges_it_base
    edges_it_pr = edges_it_all[edges_it_all["pre_axon_proofread"]].copy()
    edges_it_pr_cross_br = edges_it_pr[
        (edges_it_pr["n_synapses"] == 1) | (edges_it_pr["n_distinct_branches"] >= 2)
    ].copy()

    # Primary Jensen-free individual-synapse geometric-mean & unlogged linear arithmetic-mean evaluations
    res_jf_it_all = compute_2x2_clustered_interaction(
        edges_it_all,
        "pre_nuc_id",
        "soma_dist_3d_um",
        y_col="mean_of_log10_cleft",
        arith_col="mean_cleft_size",
    )
    res_jf_it_pr = compute_2x2_clustered_interaction(
        edges_it_pr,
        "pre_nuc_id",
        "soma_dist_3d_um",
        y_col="mean_of_log10_cleft",
        arith_col="mean_cleft_size",
    )
    res_jf_it_pr_cross_br = compute_2x2_clustered_interaction(
        edges_it_pr_cross_br,
        "pre_nuc_id",
        "soma_dist_3d_um",
        y_col="mean_of_log10_cleft",
        arith_col="mean_cleft_size",
    )
    within_axon_jf_it_pr = compute_within_single_axon_2x2(
        edges_it_pr, "pre_nuc_id", y_col="mean_of_log10_cleft"
    )
    subclass_jf_it_pr = compute_postsynaptic_subclass_table(
        edges_it_pr,
        "post_sc_code",
        MICRONS_POST_SUBCLASSES,
        "mean_of_log10_cleft",
        "mean_cleft_size",
    )
    mult_div_it_pr = compute_within_axon_multiplicity_divergence(
        edges_it_pr, "pre_nuc_id", "is_post_exc", "n_synapses"
    )

    perm_pre_subclass_pr = run_stratum_interaction_permutation_null(
        edges_it_pr,
        strata_col="pre_type_code",
        y_col="mean_of_log10_cleft",
        n_perm=20000,
        seed=20261226,
    )
    perm_within_axon_pr = run_stratum_interaction_permutation_null(
        edges_it_pr,
        strata_col="pre_nuc_id",
        y_col="mean_of_log10_cleft",
        n_perm=10000,
        seed=20261226,
    )
    perm_within_axon_all = run_stratum_interaction_permutation_null(
        edges_it_all,
        strata_col="pre_nuc_id",
        y_col="mean_of_log10_cleft",
        n_perm=5000,
        seed=20261227,
    )
    gate3_jf_it_pr = evaluate_subcolumn_replication(
        edges_it_pr, y_col="mean_of_log10_cleft"
    )
    gate3_jf_it_all = evaluate_subcolumn_replication(
        edges_it_all, y_col="mean_of_log10_cleft"
    )

    # Companion edge-level `log10(mean_cleft_size)` + Jensen's inequality decomposition
    res_edge_it_all = compute_2x2_clustered_interaction(
        edges_it_all,
        "pre_nuc_id",
        "soma_dist_3d_um",
        y_col="log_cleft",
        arith_col="mean_cleft_size",
    )
    res_edge_it_pr = compute_2x2_clustered_interaction(
        edges_it_pr,
        "pre_nuc_id",
        "soma_dist_3d_um",
        y_col="log_cleft",
        arith_col="mean_cleft_size",
    )
    within_axon_edge_it_pr = compute_within_single_axon_2x2(
        edges_it_pr, "pre_nuc_id", y_col="log_cleft"
    )

    ee_pr = edges_it_pr[edges_it_pr["is_post_exc"]]
    ei_pr = edges_it_pr[~edges_it_pr["is_post_exc"]]
    high_state_fractions = {
        "threshold_voxels": 7500,
        "ee_pure_spine_p_high_by_n": {
            "N_eq_1": round(
                float(
                    (
                        ee_pr.loc[ee_pr["n_synapses"] == 1, "mean_cleft_size"] >= 7500
                    ).mean()
                ),
                4,
            ),
            "N_eq_2": round(
                float(
                    (
                        ee_pr.loc[ee_pr["n_synapses"] == 2, "mean_cleft_size"] >= 7500
                    ).mean()
                ),
                4,
            ),
            "N_ge_3": round(
                float(
                    (
                        ee_pr.loc[ee_pr["n_synapses"] >= 3, "mean_cleft_size"] >= 7500
                    ).mean()
                ),
                4,
            ),
        },
        "ei_dendritic_p_high_by_n": {
            "N_eq_1": round(
                float(
                    (
                        ei_pr.loc[ei_pr["n_synapses"] == 1, "mean_cleft_size"] >= 7500
                    ).mean()
                ),
                4,
            ),
            "N_eq_2": round(
                float(
                    (
                        ei_pr.loc[ei_pr["n_synapses"] == 2, "mean_cleft_size"] >= 7500
                    ).mean()
                ),
                4,
            ),
            "N_ge_3": round(
                float(
                    (
                        ei_pr.loc[ei_pr["n_synapses"] >= 3, "mean_cleft_size"] >= 7500
                    ).mean()
                ),
                4,
            ),
        },
    }
    del edges_it_all, edges_it_pr, edges_it_pr_cross_br, ee_pr, ei_pr

    edges_exc_pr = edges_exc_all[edges_exc_all["pre_axon_proofread"]].copy()
    res_edge_exc_pr = compute_2x2_clustered_interaction(
        edges_exc_pr,
        "pre_nuc_id",
        "soma_dist_3d_um",
        y_col="log_cleft",
        arith_col="mean_cleft_size",
    )
    res_edge_exc_all = compute_2x2_clustered_interaction(
        edges_exc_all,
        "pre_nuc_id",
        "soma_dist_3d_um",
        y_col="log_cleft",
        arith_col="mean_cleft_size",
    )
    del edges_exc_all, edges_exc_pr
    pa.system_memory_pool().release_unused()
    gc.collect()

    bh_q_parametric = float(
        benjamini_hochberg_q(
            np.concatenate(
                [
                    [res_jf_it_pr["p_two_sided"]],
                    np.ones(CUMULATIVE_HYPOTHESES_TESTED - 1),
                ]
            )
        )[0]
    )
    bh_q_peters_3d = float(
        benjamini_hochberg_q(
            np.concatenate(
                [
                    [peters_3d_null["p_empirical_two_sided"]],
                    np.ones(CUMULATIVE_HYPOTHESES_TESTED - 1),
                ]
            )
        )[0]
    )

    bh_q_within_subclass_mc = float(
        benjamini_hochberg_q(
            np.concatenate(
                [
                    [perm_pre_subclass_pr["p_empirical_two_sided"]],
                    np.ones(CUMULATIVE_HYPOTHESES_TESTED - 1),
                ]
            )
        )[0]
    )
    peters_z_p = float(2.0 * stats.norm.sf(abs(float(peters_3d_null["z_null"]))))
    bh_q_peters_z = float(
        benjamini_hochberg_q(
            np.concatenate(
                [
                    [peters_z_p],
                    np.ones(CUMULATIVE_HYPOTHESES_TESTED - 1),
                ]
            )
        )[0]
    )

    same_sign = bool(
        np.sign(res_jf_it_all["beta_interaction_log10"])
        == np.sign(res_jf_it_pr["beta_interaction_log10"])
        and res_jf_it_pr["beta_interaction_log10"] > 0.0
    )
    retention_ratio = (
        abs(res_jf_it_pr["beta_interaction_log10"])
        / max(abs(res_jf_it_all["beta_interaction_log10"]), 1e-12)
        if same_sign
        else 0.0
    )
    gate2_passed = bool(
        same_sign and retention_ratio >= 0.65 and res_jf_it_pr["p_two_sided"] < 0.01
    )
    peters_q_ok = bool(
        bh_q_peters_3d < 0.005 or (n_peters < 10000 and bh_q_peters_z < 0.005)
    )
    gate1_passed = bool(
        perm_pre_subclass_pr["p_empirical_two_sided"] < 0.001
        and perm_within_axon_all["p_empirical_two_sided"] < 0.001
        and peters_3d_null["p_empirical_two_sided"] < 0.001
        and bh_q_parametric < 0.005
        and bh_q_within_subclass_mc < 0.005
        and peters_q_ok
    )

    bridge_results = (
        run_bridge_replication(args.bridge_dir)
        if args.bridge_dir and args.bridge_dir.exists()
        else {}
    )

    elapsed_sec = time.perf_counter() - t_start
    peak_rss = get_peak_rss_mb()

    report = {
        "candidate_id": "cand_t3_divergent_compound_credit_scaling",
        "title": "Target-Class Bifurcation of Compound Synaptic Credit Scaling Along Divergent Intratelencephalic Pyramidal Axons",
        "data_dir": str(args.data_dir),
        "microns_cleft_voxel_dimensions_nm": "4 x 4 x 40 nm^3 = 640 nm^3",
        "n_proofread_postsynaptic_neurons": n_post_neurons,
        "cumulative_hypotheses_tested_track03": CUMULATIVE_HYPOTHESES_TESTED,
        "direct_clean_synapse_jensen_free_it_doubly_proofread": direct_clean_syn_summary,
        "primary_jensen_free_synapse_level_it_doubly_proofread": res_jf_it_pr,
        "primary_jensen_free_synapse_level_it_cross_branch_only": res_jf_it_pr_cross_br,
        "primary_jensen_free_synapse_level_it_all_proofread_post": res_jf_it_all,
        "within_single_proofread_axon_2x2_jensen_free_it": within_axon_jf_it_pr,
        "postsynaptic_subclass_jensen_free_table_microns_it": subclass_jf_it_pr,
        "within_single_proofread_axon_multiplicity_it": mult_div_it_pr,
        "companion_edge_level_and_jensen_decomposition": {
            "edge_log10_of_arith_mean_it_doubly_proofread": res_edge_it_pr,
            "edge_log10_of_arith_mean_it_all_proofread_post": res_edge_it_all,
            "within_single_axon_2x2_edge_log10_arith_mean": within_axon_edge_it_pr,
            "jensen_inequality_offset_ee_log10": round(
                res_edge_it_pr["unitary_jump_ee_log10"]
                - res_jf_it_pr["unitary_jump_ee_log10"],
                5,
            ),
            "jensen_inequality_offset_ei_log10": round(
                res_edge_it_pr["unitary_jump_ei_log10"]
                - res_jf_it_pr["unitary_jump_ei_log10"],
                5,
            ),
            "bimodal_high_state_promotion_7500vx": high_state_fractions,
            "all_excitatory_classes_edge_doubly_proofread": res_edge_exc_pr,
            "all_excitatory_classes_edge_all_proofread_post": res_edge_exc_all,
        },
        "five_gate_self_audit": {
            "gate_1_geometry_and_peters_null": {
                "passed": gate1_passed,
                "within_presynaptic_subclass_permutation_null_jensen_free": perm_pre_subclass_pr,
                "within_presynaptic_axon_permutation_null_jensen_free_doubly_proofread": perm_within_axon_pr,
                "within_presynaptic_axon_permutation_null_jensen_free_all_proofread_post": perm_within_axon_all,
                "peters_rule_3d_35um_bouton_swap_null_jensen_free": peters_3d_null,
                "experiment_wide_bh_fdr_q_parametric": bh_q_parametric,
                "experiment_wide_bh_fdr_q_within_subclass_monte_carlo": bh_q_within_subclass_mc,
                "experiment_wide_bh_fdr_q_peters_3d_monte_carlo": bh_q_peters_3d,
                "experiment_wide_bh_fdr_q_peters_3d_gaussian_z": bh_q_peters_z,
            },
            "gate_2_proofreading_invariance_jensen_free": {
                "gate_2_passed": gate2_passed,
                "stat_all": res_jf_it_all["beta_interaction_log10"],
                "stat_proofread_only": res_jf_it_pr["beta_interaction_log10"],
                "p_proofread_only": res_jf_it_pr["p_two_sided"],
                "same_sign": same_sign,
                "magnitude_retention_ratio": round(float(retention_ratio), 4),
            },
            "gate_3_spatial_subcolumn_replication_jensen_free": {
                "doubly_proofread_it_6_subcolumns": gate3_jf_it_pr,
                "all_proofread_post_it_6_subcolumns": gate3_jf_it_all,
            },
        },
        "cross_brain_bridge_replication": bridge_results,
        "runtime_seconds": round(elapsed_sec, 3),
        "peak_rss_mb": round(peak_rss, 2),
        "overall_verified": bool(
            gate1_passed and gate2_passed and gate3_jf_it_pr["gate_3_passed"]
        ),
        "overall_passed": bool(
            gate1_passed and gate2_passed and gate3_jf_it_pr["gate_3_passed"]
        ),
    }

    out_path = args.out
    if out_path.suffix.lower() != ".json":
        out_path.mkdir(parents=True, exist_ok=True)
        out_path = out_path / "verification_report.json"
    else:
        out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"VERIFIED={report['overall_verified']} | runtime={elapsed_sec:.2f}s | peak_rss={peak_rss:.1f} MB | report={out_path}"
    )


if __name__ == "__main__":
    main()
