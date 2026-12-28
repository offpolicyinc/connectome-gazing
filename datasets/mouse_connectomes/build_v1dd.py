"""Build Independent Mouse V1DD (Allen V1 Deep Dive) nanoscale EM and 2P tuning Parquet tables.

Streams official public V1DD v742 structural Feather releases (`AllenInstitute/HebbsVision`),
Schneider-Mizell multi-feature spine/shaft cell-typing features (`v1dd_multifeature_cell_typing`),
and two-photon visual physiology tables (`AllenInstitute/allen_v1dd`) over IPv6 with peak RSS
under 350 MB, writing four ZSTD-compressed Parquet tables inside
`datasets/mouse_connectomes/bridge/cache/`:
  - `v1dd_neurons.parquet`
  - `v1dd_synapses.parquet`
  - `v1dd_multisynapse_pairs.parquet`
  - `v1dd_functional_tuning.parquet`

Run from the repository root with:
    VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
      uv run --with numpy --with pandas --with pyarrow --with requests \
      python3 datasets/mouse_connectomes/build_v1dd.py
"""

import gc
import io
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.feather as pf
import pyarrow.parquet as pq
from http_sqlite_utils import (
    configure_network,
    fetch_bytes,
    make_session,
    resolve_github_lfs_urls,
)
from pyarrow import ipc

CACHE_DIR = Path(__file__).resolve().parent / "bridge" / "cache"

HEBBS_REPO = "AllenInstitute/HebbsVision"
HEBBS_MEDIA_BASE = (
    "https://media.githubusercontent.com/media/AllenInstitute/HebbsVision/main"
)

CELL_ANNOS_240606_URL = f"{HEBBS_MEDIA_BASE}/data_files/v1dd/structural/742/modified_v1dd_cell_annos_240606.feather"
CELL_ANNOS_240705_URL = (
    f"{HEBBS_MEDIA_BASE}/data_files/v1dd/structural/742/v1dd_cell_annos_240705.feather"
)
PROOFREAD_ANNOS_URL = f"{HEBBS_MEDIA_BASE}/data_files/v1dd/structural/742/modified_v1dd_proofread_cell_annos_240606.feather"
COREG_URL = (
    f"{HEBBS_MEDIA_BASE}/data_files/v1dd/coregistration/coregistration_table.feather"
)

MULTIFEATURE_V1DD_URL = (
    "https://raw.githubusercontent.com/AllenInstitute/v1dd_multifeature_cell_typing/main/"
    "data/comparison/feat_df_spine_axon_prediction_july_update_v1dd.feather"
)
V1DD_METRICS_CSV_URL = "https://raw.githubusercontent.com/AllenInstitute/allen_v1dd/main/data_frames/v1dd_metrics.csv"

LFS_SYNAPSE_OBJECTS = [
    (
        "axonal_synapses",
        "4eceea92c39805cc24cdd554ad4fed4575be862f3791136ce698b44fc49e0e5b",
        263650370,
    ),
    (
        "synapses_742",
        "93cef3059d95b6f4ebdd05e3329fe18c490510fc539a3eefb773286c964dec81",
        1367771658,
    ),
]

LAYER_NORM = {
    "L1": "L1",
    "L23": "L2/3",
    "L4": "L4",
    "L5": "L5",
    "L6": "L6",
    "WM": "WM",
}


def map_v1dd_subclass(cell_type_v2: str, broad_class: str) -> str:
    """Return harmonized MICrONS / ABC cortical subclass ortholog label for a V1DD `cell_type_v2` call."""
    ct = str(cell_type_v2)
    if ct in ("2P", "3P"):
        return "L2/3 IT"
    if ct == "4P":
        return "L4 IT"
    if ct == "5P":
        return "L5 IT"
    if ct == "5P-ET":
        return "L5 ET"
    if ct == "5P-NP":
        return "L5 NP"
    if ct == "6P":
        return "L6 CT/IT"
    if ct.startswith("ProxTC"):
        return "Pvalb_BC_ChC"
    if ct.startswith("DistTC"):
        return "Sst_MC"
    if ct.startswith("InhTC"):
        return "Vip_BPC"
    if ct.startswith("SparTC"):
        return "Lamp5_NGC"
    return "excitatory_other" if broad_class == "excitatory" else "inhibitory_other"


def load_v1dd_neurons_and_tuning(session) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return `(v1dd_neurons_df, v1dd_functional_tuning_df)` joined across structural, morph, and 2P tables."""
    print(
        "[V1DD] Downloading cell annotations, Schneider-Mizell morph/spine table, coregistration, and 2P metrics..."
    )
    cells_06 = pf.read_feather(io.BytesIO(fetch_bytes(session, CELL_ANNOS_240606_URL)))
    cells_07 = pf.read_feather(io.BytesIO(fetch_bytes(session, CELL_ANNOS_240705_URL)))
    pr_cells = pf.read_feather(io.BytesIO(fetch_bytes(session, PROOFREAD_ANNOS_URL)))
    coreg_df = pf.read_feather(io.BytesIO(fetch_bytes(session, COREG_URL)))

    # Refresh cell_type_v2 from the July 2024 update where available while retaining all 8,819 root IDs.
    ct07_map = dict(
        zip(
            cells_07["pt_root_id"].astype(np.int64),
            cells_07["cell_type_v2"].astype(str),
            strict=False,
        )
    )
    del cells_07
    pr_set = set(pr_cells["pt_root_id"].astype(np.int64))
    del pr_cells

    df = pd.DataFrame(
        {
            "nucleus_id": cells_06["id"].astype(np.int64),
            "cell_id": cells_06["pt_root_id"].astype(np.int64),
            "broad_class": cells_06["classification_system"].astype(str),
            "cell_type": cells_06["cell_type"].astype(str),
            "cell_type_v2": [
                ct07_map.get(int(rid), str(ct2))
                for rid, ct2 in zip(
                    cells_06["pt_root_id"], cells_06["cell_type_v2"], strict=False
                )
            ],
            "cortical_layer": [
                LAYER_NORM.get(str(ly), str(ly)) for ly in cells_06["layer"]
            ],
            "status_axon": cells_06["status_axon"].astype(str),
            "axon_proofread": (cells_06["status_axon"].astype(str) == "extended")
            | cells_06["pt_root_id"].astype(np.int64).isin(pr_set),
            "dendrite_proofread": cells_06["full_dendrite"].astype(bool),
            "soma_x_um": (
                cells_06["pt_position_x_trafo"].astype(np.float64) * 1e-3
            ).astype(np.float32),
            "soma_y_um": (
                cells_06["pt_position_y_trafo"].astype(np.float64) * 1e-3
            ).astype(np.float32),
            "soma_z_um": (
                cells_06["pt_position_z_trafo"].astype(np.float64) * 1e-3
            ).astype(np.float32),
            "cortical_depth_um": (
                cells_06["dist_pia"].astype(np.float64) * 1e-3
            ).astype(np.float32),
            "dist_l1_l23_um": (cells_06["dist_1-23"].astype(np.float64) * 1e-3).astype(
                np.float32
            ),
            "dist_l23_l4_um": (cells_06["dist_23-4"].astype(np.float64) * 1e-3).astype(
                np.float32
            ),
            "dist_l4_l5_um": (cells_06["dist_4-5"].astype(np.float64) * 1e-3).astype(
                np.float32
            ),
            "dist_l5_l6_um": (cells_06["dist_5-6"].astype(np.float64) * 1e-3).astype(
                np.float32
            ),
            "dist_wm_um": (cells_06["dist_WM"].astype(np.float64) * 1e-3).astype(
                np.float32
            ),
        }
    )
    del cells_06
    df["microns_ortholog_subclass"] = [
        map_v1dd_subclass(ct2, bc)
        for ct2, bc in zip(df["cell_type_v2"], df["broad_class"], strict=False)
    ]

    # Join Schneider-Mizell spine/shaft & dendritic morphological summary features (`36.1 MB` Feather).
    morph_bytes = fetch_bytes(session, MULTIFEATURE_V1DD_URL, timeout=120)
    morph_full = pf.read_feather(io.BytesIO(morph_bytes))
    del morph_bytes

    morph_keep = {
        "root_id": "cell_id",
        "path_length_dendrite": "dendrite_path_length_um",
        "radial_extent_dendrite": "dendrite_radial_extent_um",
        "num_syn_soma": "morph_num_syn_soma",
        "num_syn_dendrite": "morph_num_syn_dendrite",
        "num_spine_syn_dendrite": "morph_num_spine_syn_dendrite",
        "num_shaft_syn_dendrite": "morph_num_shaft_syn_dendrite",
        "num_spine_syn_soma": "morph_num_spine_syn_soma",
        "frac_syn_spine_dendrite": "frac_syn_spine_dendrite",
        "syn_spine_shaft_ratio_dendrite": "syn_spine_shaft_ratio_dendrite",
        "syn_dist_distribution_dendrite_spine_p50": "median_spine_dist_um",
        "syn_dist_distribution_dendrite_shaft_p50": "median_shaft_dist_um",
        "syn_size_distribution_soma_p50": "median_cleft_size_soma",
        "syn_size_distribution_spine_dendrite_p50": "median_cleft_size_spine_dendrite",
        "syn_size_distribution_shaft_dendrite_p50": "median_cleft_size_shaft_dendrite",
        "syn_size_spine_dendrite_cv": "cv_cleft_size_spine_dendrite",
        "syn_size_shaft_dendrite_cv": "cv_cleft_size_shaft_dendrite",
        "syn_count_dist_binned_spine_0": "spine_syn_bin0_proximal",
        "syn_count_dist_binned_shaft_0": "shaft_syn_bin0_proximal",
        "syn_count_dist_binned_spine_1": "spine_syn_bin1",
        "syn_count_dist_binned_shaft_1": "shaft_syn_bin1",
        "syn_count_dist_binned_spine_2": "spine_syn_bin2",
        "syn_count_dist_binned_shaft_2": "shaft_syn_bin2",
        "syn_count_dist_binned_spine_3": "spine_syn_bin3",
        "syn_count_dist_binned_shaft_3": "shaft_syn_bin3",
        "syn_count_dist_binned_spine_4": "spine_syn_bin4_distal",
        "syn_count_dist_binned_shaft_4": "shaft_syn_bin4_distal",
    }
    morph_sub = (
        morph_full[list(morph_keep.keys())]
        .rename(columns=morph_keep)
        .drop_duplicates("cell_id")
    )
    del morph_full
    morph_sub["cell_id"] = morph_sub["cell_id"].astype(np.int64)
    for col in morph_sub.columns:
        if col != "cell_id" and morph_sub[col].dtype == np.float64:
            morph_sub[col] = morph_sub[col].astype(np.float32)

    df = df.merge(morph_sub, on="cell_id", how="left")
    df["has_morph_features"] = df["frac_syn_spine_dendrite"].notna()
    del morph_sub

    # Download V1DD 2P functional tuning table and join onto EM coregistration coordinates.
    metrics_bytes = fetch_bytes(session, V1DD_METRICS_CSV_URL, timeout=120)
    use_m_cols = [
        "mouse",
        "column",
        "volume",
        "plane",
        "roi",
        "is_valid",
        "is_ignored_duplicate",
        "depth",
        "dgf_pref_dir",
        "dgf_pref_ori",
        "dgf_pref_sf",
        "dgf_osi",
        "dgf_gosi",
        "dgf_dsi",
        "dgf_response_p",
        "dgf_frac_responsive_trials",
        "dgf_lifetime_sparseness",
        "dgw_pref_dir",
        "dgw_pref_ori",
        "dgw_osi",
        "dgw_gosi",
        "dgw_dsi",
        "dgw_response_p",
        "ssi",
        "ffsi",
        "spontaneous_event_mean",
        "spontaneous_event_std",
    ]
    m_df = pd.read_csv(
        io.BytesIO(metrics_bytes),
        usecols=use_m_cols,
        dtype={"volume": str},
    )
    del metrics_bytes

    m_df = m_df.rename(
        columns={
            "column": "session",
            "volume": "scan_idx",
            "plane": "field",
            "roi": "unit_id",
            "depth": "imaging_depth_um",
        }
    )
    # In the 2P metrics table, volume can be alphanumeric or integer scan index; coerce numeric where possible.
    m_df["scan_idx_int"] = (
        pd.to_numeric(m_df["scan_idx"], errors="coerce").fillna(-1).astype(np.int32)
    )
    m_df["scan_idx"] = m_df["scan_idx"].astype(str)
    m_df["is_valid"] = m_df["is_valid"].fillna(False).astype(bool)
    m_df["is_ignored_duplicate"] = (
        m_df["is_ignored_duplicate"].fillna(False).astype(bool)
    )
    coreg_clean = coreg_df.rename(columns={"pt_root_id": "cell_id"}).drop_duplicates(
        "cell_id"
    )
    coreg_clean["cell_id"] = coreg_clean["cell_id"].astype(np.int64)
    coreg_clean["scan_idx"] = coreg_clean["scan_idx"].astype(np.int32)

    tuning_df = m_df[m_df["is_valid"] & (~m_df["is_ignored_duplicate"])].copy()
    tuning_df = tuning_df.merge(
        coreg_clean[
            ["cell_id", "target_id", "session", "scan_idx", "field", "unit_id"]
        ],
        left_on=["session", "scan_idx_int", "field", "unit_id"],
        right_on=["session", "scan_idx", "field", "unit_id"],
        how="left",
        suffixes=("", "_em"),
    )
    tuning_df["cell_id"] = tuning_df["cell_id"].fillna(0).astype(np.int64)
    tuning_df["is_em_coregistered"] = tuning_df["cell_id"] > 0
    for fcol in tuning_df.select_dtypes(include=["float64"]).columns:
        tuning_df[fcol] = tuning_df[fcol].astype(np.float32)

    # Join coregistration & summary tuning onto `v1dd_neurons`.
    coreg_tuning = coreg_clean.merge(
        m_df[
            [
                "session",
                "scan_idx_int",
                "field",
                "unit_id",
                "dgf_pref_ori",
                "dgf_pref_dir",
                "dgf_osi",
                "dgf_gosi",
                "dgf_dsi",
                "dgw_gosi",
                "ssi",
                "spontaneous_event_mean",
            ]
        ],
        left_on=["session", "scan_idx", "field", "unit_id"],
        right_on=["session", "scan_idx_int", "field", "unit_id"],
        how="left",
    ).drop_duplicates("cell_id")
    df = df.merge(
        coreg_tuning[
            [
                "cell_id",
                "session",
                "scan_idx",
                "field",
                "unit_id",
                "dgf_pref_ori",
                "dgf_pref_dir",
                "dgf_osi",
                "dgf_gosi",
                "dgf_dsi",
                "dgw_gosi",
                "ssi",
                "spontaneous_event_mean",
            ]
        ],
        on="cell_id",
        how="left",
    )
    df["has_2p_coregistration"] = df["unit_id"].notna()
    for fcol in [
        "dgf_pref_ori",
        "dgf_pref_dir",
        "dgf_osi",
        "dgf_gosi",
        "dgf_dsi",
        "dgw_gosi",
        "ssi",
        "spontaneous_event_mean",
    ]:
        df[fcol] = df[fcol].astype(np.float32)

    del m_df, coreg_df, coreg_clean, coreg_tuning
    gc.collect()
    return df, tuning_df


def stream_v1dd_synapses(
    session,
    neurons_df: pd.DataFrame,
) -> tuple[Path, pd.DataFrame]:
    """Stream V1DD v742 nucleated neuron-to-neuron synapses into Parquet and return multisynapse pairs DataFrame."""
    lfs_map = resolve_github_lfs_urls(session, HEBBS_REPO, LFS_SYNAPSE_OBJECTS)

    # Step 1: Stream proofread axonal synapse likelihood table (263.6 MB) to capture per-synapse trajectory
    # log-likelihood scores (`log_likelihood_relative`, `log_likelihood_absolute`) keyed by `synapse_id`.
    ax_url, ax_hdrs = lfs_map["axonal_synapses"]
    print(
        "[V1DD] Streaming axonal_synapses_log_likelihoods.feather (263.6 MB) in 64K-row batches..."
    )
    t0 = time.time()
    ll_id_chunks: list[np.ndarray] = []
    ll_rel_chunks: list[np.ndarray] = []
    ll_abs_chunks: list[np.ndarray] = []
    with session.get(ax_url, headers=ax_hdrs, stream=True, timeout=180) as resp:
        resp.raise_for_status()
        magic = resp.raw.read(8)
        if magic[:6] != b"ARROW1":
            raise RuntimeError(
                f"Unexpected Feather header on axonal_synapses: {magic!r}"
            )
        reader = ipc.open_stream(resp.raw)
        for batch in reader:
            ll_id_chunks.append(
                batch.column("id").to_numpy(zero_copy_only=False).astype(np.int64)
            )
            ll_rel_chunks.append(
                batch.column("log_likelihood_relative")
                .to_numpy(zero_copy_only=False)
                .astype(np.float32)
            )
            ll_abs_chunks.append(
                batch.column("log_likelihood_absolute")
                .to_numpy(zero_copy_only=False)
                .astype(np.float32)
            )
    ll_ids_sorted = np.concatenate(ll_id_chunks)
    ll_rel_sorted = np.concatenate(ll_rel_chunks)
    ll_abs_sorted = np.concatenate(ll_abs_chunks)
    del ll_id_chunks, ll_rel_chunks, ll_abs_chunks
    order_ll = np.argsort(ll_ids_sorted)
    ll_ids_sorted = ll_ids_sorted[order_ll]
    ll_rel_sorted = ll_rel_sorted[order_ll]
    ll_abs_sorted = ll_abs_sorted[order_ll]
    del order_ll
    print(
        f"[V1DD] Indexed {len(ll_ids_sorted):,} proofread axonal synapse log-likelihoods in {time.time() - t0:.1f}s."
    )

    # Lookup arrays/maps for all 8,819 nucleated V1DD neurons.
    cell_meta: dict[
        int, tuple[str, str, str, str, bool, bool, float, float, float, float]
    ] = {}
    for _, r in neurons_df.iterrows():
        ori = float(r["dgf_pref_ori"]) if pd.notna(r["dgf_pref_ori"]) else float("nan")
        cell_meta[int(r["cell_id"])] = (
            str(r["broad_class"]),
            str(r["cell_type_v2"]),
            str(r["microns_ortholog_subclass"]),
            str(r["cortical_layer"]),
            bool(r["axon_proofread"]),
            bool(r["dendrite_proofread"]),
            float(r["soma_x_um"]),
            float(r["soma_y_um"]),
            float(r["soma_z_um"]),
            ori,
        )
    valid_ids_arr = np.asarray(sorted(cell_meta.keys()), dtype=np.int64)

    # Step 2: Stream the full v742 synapse release (1.37 GB) RecordBatch-by-RecordBatch,
    # keeping ONLY nucleated neuron-to-neuron synapses (`pre_pt_root_id` in valid_ids & `post_pt_root_id` in valid_ids)!
    syn_url, syn_hdrs = lfs_map["synapses_742"]
    print(
        "[V1DD] Streaming synapses_v1dd_742_combined_incl_trafo_240524.feather (1.37 GB) under <250 MB RSS..."
    )
    t1 = time.time()

    kept_id_chunks: list[np.ndarray] = []
    kept_pre_chunks: list[np.ndarray] = []
    kept_post_chunks: list[np.ndarray] = []
    kept_size_chunks: list[np.ndarray] = []
    kept_x_chunks: list[np.ndarray] = []
    kept_y_chunks: list[np.ndarray] = []
    kept_z_chunks: list[np.ndarray] = []
    total_scanned = 0

    with session.get(syn_url, headers=syn_hdrs, stream=True, timeout=180) as resp:
        resp.raise_for_status()
        magic = resp.raw.read(8)
        if magic[:6] != b"ARROW1":
            raise RuntimeError(f"Unexpected Feather header on synapses_742: {magic!r}")
        reader = ipc.open_stream(resp.raw)
        for batch_idx, batch in enumerate(reader):
            total_scanned += batch.num_rows
            pre_col = batch.column("pre_pt_root_id").to_numpy(zero_copy_only=False)
            post_col = batch.column("post_pt_root_id").to_numpy(zero_copy_only=False)
            mask = (
                np.isin(pre_col, valid_ids_arr)
                & np.isin(post_col, valid_ids_arr)
                & (pre_col != post_col)
            )
            if np.any(mask):
                kept_id_chunks.append(
                    batch.column("id")
                    .to_numpy(zero_copy_only=False)[mask]
                    .astype(np.int64)
                )
                kept_pre_chunks.append(pre_col[mask].astype(np.int64))
                kept_post_chunks.append(post_col[mask].astype(np.int64))
                kept_size_chunks.append(
                    batch.column("size")
                    .to_numpy(zero_copy_only=False)[mask]
                    .astype(np.int32)
                )
                kept_x_chunks.append(
                    (
                        batch.column("pt_position_x_trafo").to_numpy(
                            zero_copy_only=False
                        )[mask]
                        * 1e-3
                    ).astype(np.float32)
                )
                kept_y_chunks.append(
                    (
                        batch.column("pt_position_y_trafo").to_numpy(
                            zero_copy_only=False
                        )[mask]
                        * 1e-3
                    ).astype(np.float32)
                )
                kept_z_chunks.append(
                    (
                        batch.column("pt_position_z_trafo").to_numpy(
                            zero_copy_only=False
                        )[mask]
                        * 1e-3
                    ).astype(np.float32)
                )
            if (batch_idx + 1) % 60 == 0:
                n_kept_so_far = sum(len(c) for c in kept_id_chunks)
                print(
                    f"  [V1DD] scanned {total_scanned:,} raw synapses -> kept {n_kept_so_far:,} n2n synapses "
                    f"({time.time() - t1:.1f}s)"
                )

    syn_ids = np.concatenate(kept_id_chunks)
    pre_ids = np.concatenate(kept_pre_chunks)
    post_ids = np.concatenate(kept_post_chunks)
    cleft_sizes = np.concatenate(kept_size_chunks)
    x_um = np.concatenate(kept_x_chunks)
    y_um = np.concatenate(kept_y_chunks)
    z_um = np.concatenate(kept_z_chunks)
    del (
        kept_id_chunks,
        kept_pre_chunks,
        kept_post_chunks,
        kept_size_chunks,
        kept_x_chunks,
        kept_y_chunks,
        kept_z_chunks,
    )
    gc.collect()
    print(
        f"[V1DD] Finished streaming {total_scanned:,} raw synapses -> {len(syn_ids):,} nucleated n2n synapses ({time.time() - t1:.1f}s)."
    )

    # Deduplicate on synapse_id if any overlap exists.
    _, uniq_idx = np.unique(syn_ids, return_index=True)
    uniq_idx.sort()
    if len(uniq_idx) < len(syn_ids):
        syn_ids = syn_ids[uniq_idx]
        pre_ids = pre_ids[uniq_idx]
        post_ids = post_ids[uniq_idx]
        cleft_sizes = cleft_sizes[uniq_idx]
        x_um = x_um[uniq_idx]
        y_um = y_um[uniq_idx]
        z_um = z_um[uniq_idx]

    n_syn = len(syn_ids)
    pre_bc = []
    pre_ct = []
    pre_sub = []
    pre_lay = []
    pre_pr = np.empty(n_syn, dtype=bool)
    post_bc = []
    post_ct = []
    post_sub = []
    post_lay = []
    post_pr = np.empty(n_syn, dtype=bool)
    post_sx = np.empty(n_syn, dtype=np.float32)
    post_sy = np.empty(n_syn, dtype=np.float32)
    post_sz = np.empty(n_syn, dtype=np.float32)
    ll_rel_arr = np.full(n_syn, np.nan, dtype=np.float32)
    ll_abs_arr = np.full(n_syn, np.nan, dtype=np.float32)

    for i in range(n_syn):
        m_pre = cell_meta[int(pre_ids[i])]
        m_post = cell_meta[int(post_ids[i])]
        pre_bc.append(m_pre[0])
        pre_ct.append(m_pre[1])
        pre_sub.append(m_pre[2])
        pre_lay.append(m_pre[3])
        pre_pr[i] = m_pre[4]

        post_bc.append(m_post[0])
        post_ct.append(m_post[1])
        post_sub.append(m_post[2])
        post_lay.append(m_post[3])
        post_pr[i] = m_post[5]
        post_sx[i] = m_post[6]
        post_sy[i] = m_post[7]
        post_sz[i] = m_post[8]

    pos_ll = np.searchsorted(ll_ids_sorted, syn_ids)
    in_bounds = pos_ll < len(ll_ids_sorted)
    safe_pos = np.where(in_bounds, pos_ll, 0)
    matched_ll = in_bounds & (ll_ids_sorted[safe_pos] == syn_ids)
    ll_rel_arr[matched_ll] = ll_rel_sorted[safe_pos[matched_ll]]
    ll_abs_arr[matched_ll] = ll_abs_sorted[safe_pos[matched_ll]]
    del ll_ids_sorted, ll_rel_sorted, ll_abs_sorted, pos_ll, safe_pos, matched_ll

    soma_dist_um = np.sqrt(
        (x_um - post_sx) ** 2 + (y_um - post_sy) ** 2 + (z_um - post_sz) ** 2
    ).astype(np.float32)
    # In V1DD pia-aligned trafo space, +y is cortical depth from pia (`y_um < post_sy` is superficial/apical toward pia!).
    delta_depth_um = (y_um - post_sy).astype(np.float32)

    zones = []
    for sd, dy, qbc in zip(soma_dist_um, delta_depth_um, post_bc, strict=False):
        if sd < 15.0:
            zones.append("perisomatic_lt_15um")
        elif sd < 50.0:
            zones.append("proximal_15_50um")
        elif qbc == "excitatory" and dy < -50.0:
            zones.append("apical_superficial_gt_50um")
        elif sd < 150.0:
            zones.append("basal_or_intermediate_50_150um")
        else:
            zones.append("distal_gt_150um")

    # Pairwise counts & multisynapse group assignment.
    pair_indices: dict[tuple[int, int], list[int]] = defaultdict(list)
    for idx in range(n_syn):
        pair_indices[(int(pre_ids[idx]), int(post_ids[idx]))].append(idx)

    pair_cnt_arr = np.empty(n_syn, dtype=np.int32)
    ms_grp_arr = np.full(n_syn, -1, dtype=np.int32)
    next_ms_id = 0
    for idxs in pair_indices.values():
        c = len(idxs)
        gid = next_ms_id if c >= 2 else -1
        if c >= 2:
            next_ms_id += 1
        for ix in idxs:
            pair_cnt_arr[ix] = c
            ms_grp_arr[ix] = gid

    syn_df = pd.DataFrame(
        {
            "synapse_id": syn_ids,
            "pre_cell_id": pre_ids,
            "post_cell_id": post_ids,
            "pre_broad_class": pre_bc,
            "post_broad_class": post_bc,
            "pre_cell_type": pre_ct,
            "post_cell_type": post_ct,
            "pre_subclass": pre_sub,
            "post_subclass": post_sub,
            "pre_layer": pre_lay,
            "post_layer": post_lay,
            "synapse_type": [
                "excitatory_asymmetric"
                if bc == "excitatory"
                else "inhibitory_symmetric"
                for bc in pre_bc
            ],
            "pre_axon_proofread": pre_pr,
            "post_dendrite_proofread": post_pr,
            "cleft_size": cleft_sizes,
            "x_um": x_um,
            "y_um": y_um,
            "z_um": z_um,
            "synapse_depth_um": y_um,
            "soma_distance_um": soma_dist_um,
            "delta_depth_from_post_soma_um": delta_depth_um,
            "post_compartment_zone": zones,
            "pair_synapse_count": pair_cnt_arr,
            "multisynapse_group": ms_grp_arr,
            "axon_log_likelihood_relative": ll_rel_arr,
            "axon_log_likelihood_absolute": ll_abs_arr,
        }
    )
    syn_path = CACHE_DIR / "v1dd_synapses.parquet"
    pq.write_table(
        pa.Table.from_pandas(syn_df, preserve_index=False), syn_path, compression="zstd"
    )
    del syn_df
    gc.collect()

    # Build multisynapse pair summary table directly from `pair_indices` & compact arrays.
    n_pairs = len(pair_indices)
    p_pre = np.empty(n_pairs, dtype=np.int64)
    p_post = np.empty(n_pairs, dtype=np.int64)
    p_nsyn = np.empty(n_pairs, dtype=np.int32)
    p_pre_pr = np.empty(n_pairs, dtype=bool)
    p_post_pr = np.empty(n_pairs, dtype=bool)
    p_soma_3d = np.empty(n_pairs, dtype=np.float32)
    p_lat_dist = np.empty(n_pairs, dtype=np.float32)
    p_vert_delta = np.empty(n_pairs, dtype=np.float32)
    p_sum_sz = np.empty(n_pairs, dtype=np.int64)
    p_mean_sz = np.empty(n_pairs, dtype=np.float32)
    p_min_sz = np.empty(n_pairs, dtype=np.int32)
    p_max_sz = np.empty(n_pairs, dtype=np.int32)
    p_cv_sz = np.full(n_pairs, np.nan, dtype=np.float32)
    p_mean_sd = np.empty(n_pairs, dtype=np.float32)
    p_std_sd = np.full(n_pairs, np.nan, dtype=np.float32)
    p_min_ic = np.full(n_pairs, np.nan, dtype=np.float32)
    p_max_ic = np.full(n_pairs, np.nan, dtype=np.float32)
    p_mean_ic = np.full(n_pairs, np.nan, dtype=np.float32)
    p_n_peri = np.empty(n_pairs, dtype=np.int32)
    p_n_apical = np.empty(n_pairs, dtype=np.int32)
    p_both_2p = np.empty(n_pairs, dtype=bool)
    p_dori = np.full(n_pairs, np.nan, dtype=np.float32)

    p_pre_bc = []
    p_post_bc = []
    p_pre_ct = []
    p_post_ct = []
    p_pre_sub = []
    p_post_sub = []
    p_pre_lay = []
    p_post_lay = []

    for idx_p, ((pre_id, post_id), idxs) in enumerate(pair_indices.items()):
        ix = np.asarray(idxs, dtype=np.int64)
        c = len(ix)
        p_pre[idx_p] = pre_id
        p_post[idx_p] = post_id
        p_nsyn[idx_p] = c

        mp1 = cell_meta[pre_id]
        mp2 = cell_meta[post_id]
        p_pre_bc.append(mp1[0])
        p_pre_ct.append(mp1[1])
        p_pre_sub.append(mp1[2])
        p_pre_lay.append(mp1[3])
        p_pre_pr[idx_p] = mp1[4]

        p_post_bc.append(mp2[0])
        p_post_ct.append(mp2[1])
        p_post_sub.append(mp2[2])
        p_post_lay.append(mp2[3])
        p_post_pr[idx_p] = mp2[5]

        dx = mp2[6] - mp1[6]
        dy = mp2[7] - mp1[7]
        dz = mp2[8] - mp1[8]
        p_soma_3d[idx_p] = float(np.sqrt(dx * dx + dy * dy + dz * dz))
        p_lat_dist[idx_p] = float(np.hypot(dx, dz))
        p_vert_delta[idx_p] = float(dy)

        szs = cleft_sizes[ix]
        p_sum_sz[idx_p] = int(szs.sum())
        msz = float(szs.mean())
        p_mean_sz[idx_p] = msz
        p_min_sz[idx_p] = int(szs.min())
        p_max_sz[idx_p] = int(szs.max())
        if c >= 2 and msz > 0:
            p_cv_sz[idx_p] = float(szs.std(ddof=1) / msz)

        sds = soma_dist_um[ix]
        p_mean_sd[idx_p] = float(sds.mean())
        if c >= 2:
            p_std_sd[idx_p] = float(sds.std(ddof=1))
            pts = np.column_stack([x_um[ix], y_um[ix], z_um[ix]])
            diff = pts[:, None, :] - pts[None, :, :]
            dmat = np.sqrt(np.sum(diff * diff, axis=-1))
            iu = np.triu_indices(c, k=1)
            ic_d = dmat[iu]
            p_min_ic[idx_p] = float(ic_d.min())
            p_max_ic[idx_p] = float(ic_d.max())
            p_mean_ic[idx_p] = float(ic_d.mean())

        p_n_peri[idx_p] = int(np.sum(sds < 15.0))
        p_n_apical[idx_p] = int(
            np.sum((mp2[0] == "excitatory") & (delta_depth_um[ix] < -50.0))
        )

        ori1 = mp1[9]
        ori2 = mp2[9]
        if np.isfinite(ori1) and np.isfinite(ori2):
            p_both_2p[idx_p] = True
            # Orientation is periodic modulo 180 deg (or radians if <= pi; check scale dynamically).
            period = 180.0 if (max(abs(ori1), abs(ori2)) > 3.2) else float(np.pi)
            raw_d = abs(ori1 - ori2) % period
            d_ori = min(raw_d, period - raw_d)
            if period < 4.0:
                d_ori = float(np.degrees(d_ori))
            p_dori[idx_p] = float(d_ori)
        else:
            p_both_2p[idx_p] = False

    pairs_df = pd.DataFrame(
        {
            "pre_cell_id": p_pre,
            "post_cell_id": p_post,
            "n_synapses": p_nsyn,
            "is_multisynaptic": p_nsyn >= 2,
            "pre_broad_class": p_pre_bc,
            "post_broad_class": p_post_bc,
            "pre_cell_type": p_pre_ct,
            "post_cell_type": p_post_ct,
            "pre_subclass": p_pre_sub,
            "post_subclass": p_post_sub,
            "pre_layer": p_pre_lay,
            "post_layer": p_post_lay,
            "pre_axon_proofread": p_pre_pr,
            "post_dendrite_proofread": p_post_pr,
            "soma_3d_distance_um": p_soma_3d,
            "lateral_distance_um": p_lat_dist,
            "vertical_layer_delta_um": p_vert_delta,
            "sum_cleft_size": p_sum_sz,
            "mean_cleft_size": p_mean_sz,
            "min_cleft_size": p_min_sz,
            "max_cleft_size": p_max_sz,
            "cv_cleft_size": p_cv_sz,
            "mean_soma_distance_um": p_mean_sd,
            "std_soma_distance_um": p_std_sd,
            "min_intercontact_3d_um": p_min_ic,
            "max_intercontact_3d_um": p_max_ic,
            "mean_intercontact_3d_um": p_mean_ic,
            "n_perisomatic_lt_15um": p_n_peri,
            "n_apical_superficial_gt_50um": p_n_apical,
            "both_2p_coregistered": p_both_2p,
            "delta_pref_ori_deg": p_dori,
        }
    )
    return syn_path, pairs_df


def run_build_v1dd() -> dict[str, object]:
    """Build all four Independent Mouse V1DD Parquet tables and return summary verification metrics."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    mode = configure_network()
    session = make_session(pool_size=16)
    print(f"[V1DD] Network mode: {mode}")

    neurons_df, tuning_df = load_v1dd_neurons_and_tuning(session)
    tuning_path = CACHE_DIR / "v1dd_functional_tuning.parquet"
    pq.write_table(
        pa.Table.from_pandas(tuning_df, preserve_index=False),
        tuning_path,
        compression="zstd",
    )
    n_tuning_rows = len(tuning_df)
    n_coreg_tuning = int(tuning_df["is_em_coregistered"].sum())
    del tuning_df
    gc.collect()

    syn_path, pairs_df = stream_v1dd_synapses(session, neurons_df)

    # Roll up n2n & proofread-axon degree statistics onto the neuron summary table.
    in_all = pairs_df.groupby("post_cell_id").agg(
        n2n_in_synapses=("n_synapses", "sum"),
        n2n_in_partners=("pre_cell_id", "count"),
    )
    out_all = pairs_df.groupby("pre_cell_id").agg(
        n2n_out_synapses=("n_synapses", "sum"),
        n2n_out_partners=("post_cell_id", "count"),
    )
    pr_pairs = pairs_df[pairs_df["pre_axon_proofread"]]
    in_pr = pr_pairs.groupby("post_cell_id").agg(
        proofread_axon_in_synapses=("n_synapses", "sum"),
        proofread_axon_in_partners=("pre_cell_id", "count"),
    )
    out_pr = pr_pairs.groupby("pre_cell_id").agg(
        proofread_axon_out_synapses=("n_synapses", "sum"),
        proofread_axon_out_partners=("post_cell_id", "count"),
    )

    neurons_df = (
        neurons_df.merge(in_all, left_on="cell_id", right_index=True, how="left")
        .merge(out_all, left_on="cell_id", right_index=True, how="left")
        .merge(in_pr, left_on="cell_id", right_index=True, how="left")
        .merge(out_pr, left_on="cell_id", right_index=True, how="left")
    )
    for col in [
        "n2n_in_synapses",
        "n2n_in_partners",
        "n2n_out_synapses",
        "n2n_out_partners",
        "proofread_axon_in_synapses",
        "proofread_axon_in_partners",
        "proofread_axon_out_synapses",
        "proofread_axon_out_partners",
    ]:
        neurons_df[col] = neurons_df[col].fillna(0).astype(np.int32)

    neurons_path = CACHE_DIR / "v1dd_neurons.parquet"
    pairs_path = CACHE_DIR / "v1dd_multisynapse_pairs.parquet"
    pq.write_table(
        pa.Table.from_pandas(neurons_df, preserve_index=False),
        neurons_path,
        compression="zstd",
    )
    pq.write_table(
        pa.Table.from_pandas(pairs_df, preserve_index=False),
        pairs_path,
        compression="zstd",
    )

    syn_meta = pq.read_metadata(syn_path)
    summary = {
        "v1dd_nucleated_neurons": len(neurons_df),
        "v1dd_axon_proofread_neurons": int(neurons_df["axon_proofread"].sum()),
        "v1dd_dendrite_proofread_neurons": int(neurons_df["dendrite_proofread"].sum()),
        "v1dd_neurons_with_morph_spine_shaft": int(
            neurons_df["has_morph_features"].sum()
        ),
        "v1dd_nucleated_n2n_synapses": int(syn_meta.num_rows),
        "v1dd_directed_n2n_pairs": len(pairs_df),
        "v1dd_proofread_axon_pairs": int(pairs_df["pre_axon_proofread"].sum()),
        "v1dd_doubly_proofread_pairs": int(
            (pairs_df["pre_axon_proofread"] & pairs_df["post_dendrite_proofread"]).sum()
        ),
        "v1dd_multisynapse_pairs_n_ge_2": int(pairs_df["is_multisynaptic"].sum()),
        "v1dd_valid_2p_tuning_rois": n_tuning_rows,
        "v1dd_coregistered_2p_em_units": n_coreg_tuning,
    }
    print("[V1DD] Completed all 4 Parquet tables:", json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    run_build_v1dd()
