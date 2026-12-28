"""Stream MICrONS v1412 3D skeletons, 1D branchlet synapses, and DANDI:000402 living 2P traces into clean-room splits.

Run from the repository root with:
`VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python datasets/mouse_connectomes/build_connectome_playground.py`
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gc
import gzip
import io
import json
import pickle
import shutil
import socket
import time
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd
import remfile
import requests
import urllib3.util.connection
from scipy.spatial.distance import cdist

urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET

GCS_V1412_BASE = (
    "https://storage.googleapis.com/mat_dbs/public/minnie65_phase3_v1/v1412/"
)
S3_BOSSDB_BASE = "https://bossdb-open-data.s3.amazonaws.com/"
S3_MESHWORKS_PREFIX = "iarpa_microns/minnie/minnie65/skeletons/v661/meshworks/"
S3_FUNC_BASE = (
    "https://bossdb-open-data.s3.amazonaws.com/iarpa_microns/minnie/functional_data/"
)
ZENODO_V1412_H5_URL = "https://zenodo.org/api/records/16744240/files/microns_mm3_connectome_v1412.h5/content"
DANDI_000402_ASSETS_URL = (
    "https://api.dandiarchive.org/api/dandisets/000402/versions/draft/assets/"
)

RAW_SPLIT_VEC = np.array([0.0, 0.144040, -0.989572], dtype=np.float64)
SPLIT_NORMAL = RAW_SPLIT_VEC / np.linalg.norm(RAW_SPLIT_VEC)
DISCOVERY_MAX_PROJ_UM = -792.45
HOLDOUT_MIN_PROJ_UM = -712.45
GUARD_BAND_UM = HOLDOUT_MIN_PROJ_UM - DISCOVERY_MAX_PROJ_UM
LIVE_SCANS: tuple[tuple[int, int], ...] = ((8, 5), (9, 3), (7, 4))


def _log(msg: str) -> None:
    """Print a timestamped progress line with immediate stdout flush."""
    stamp = time.strftime("%H:%M:%S")
    print(f"[{stamp}] {msg}", flush=True)


def _fetch_gzip_text(session: requests.Session, url: str, timeout: int = 60) -> str:
    """Return decompressed UTF-8 text from a remote .csv.gz endpoint handling transparent or raw gzip."""
    resp = session.get(url, timeout=timeout)
    resp.raise_for_status()
    raw = resp.content
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return raw.decode("utf-8", errors="replace")


def _infer_cortical_layer(cell_type: str, depth_y_um: float) -> str:
    """Return canonical cortical layer label ('L1', 'L2/3', 'L4', 'L5', 'L6', or 'WM') from cell subclass and soma depth."""
    if cell_type == "23P":
        return "L2/3"
    if cell_type == "4P":
        return "L4"
    if cell_type in ("5P-IT", "5P-ET", "5P-NP"):
        return "L5"
    if cell_type in ("6P-IT", "6P-CT", "6P-U"):
        return "L6"
    if cell_type == "WM-P":
        return "WM"
    if depth_y_um < 165.0:
        return "L1"
    if depth_y_um < 315.0:
        return "L2/3"
    if depth_y_um < 445.0:
        return "L4"
    if depth_y_um < 645.0:
        return "L5"
    if depth_y_um < 860.0:
        return "L6"
    return "WM"


def load_v1412_cell_catalog(
    session: requests.Session, readonly_microns_dir: Path
) -> pd.DataFrame:
    """Return master v1412 nucleated cell DataFrame with 3D coordinates, clean-room split assignment, and proofreading flags."""
    _log(
        "Stage 1/5: Streaming CAVE v1412 master cell catalog and proofreading tables..."
    )
    cols = [
        "nuc_id",
        "pt_root_id_v1412",
        "pt_supervoxel_id",
        "nuc_volume_um3",
        "broad_type",
        "broad_type_source",
        "cell_type",
        "cell_type_source",
        "mtype",
        "mtype_source",
        "dendrite_cleaned",
        "axon_cleaned",
        "dendrite_strategy",
        "axon_strategy",
        "visual_area",
        "pt_position_x",
        "pt_position_y",
        "pt_position_z",
    ]
    txt = _fetch_gzip_text(session, GCS_V1412_BASE + "aibs_cell_info_merged.csv.gz")
    df = pd.read_csv(io.StringIO(txt), names=cols, header=None)
    del txt

    baylor_txt = _fetch_gzip_text(
        session, GCS_V1412_BASE + "baylor_gnn_cell_type_fine_model_v2_merged.csv.gz"
    )
    baylor_rows = list(csv.reader(io.StringIO(baylor_txt)))
    baylor_map: dict[int, str] = {}
    for row in baylor_rows:
        if len(row) >= 4 and row[1].isdigit() and row[3]:
            baylor_map[int(row[1])] = row[3]
    del baylor_txt, baylor_rows

    df["nuc_id"] = df["nuc_id"].astype(np.int32)
    df["pt_root_id_v1412"] = df["pt_root_id_v1412"].astype(np.int64)
    df["em_x_um"] = (df["pt_position_x"].to_numpy(dtype=np.float64) * 0.004).astype(
        np.float32
    )
    df["em_depth_y_um"] = (
        df["pt_position_y"].to_numpy(dtype=np.float64) * 0.004
    ).astype(np.float32)
    df["em_z_um"] = (df["pt_position_z"].to_numpy(dtype=np.float64) * 0.040).astype(
        np.float32
    )
    df["nuc_volume_um3"] = df["nuc_volume_um3"].astype(np.float32)

    coords = np.column_stack(
        [
            df["em_x_um"].to_numpy(dtype=np.float64),
            df["em_depth_y_um"].to_numpy(dtype=np.float64),
            df["em_z_um"].to_numpy(dtype=np.float64),
        ]
    )
    proj = coords @ SPLIT_NORMAL
    df["split_proj_um"] = proj.astype(np.float32)
    df["split_role"] = np.where(
        proj <= DISCOVERY_MAX_PROJ_UM,
        "discovery",
        np.where(proj >= HOLDOUT_MIN_PROJ_UM, "holdout", "guard"),
    )

    df["dendrite_proofread"] = df["dendrite_cleaned"].astype(str) == "t"
    df["axon_proofread"] = df["axon_cleaned"].astype(str) == "t"
    df["broad_type"] = df["broad_type"].fillna("unknown").astype(str)
    df["cell_type"] = df["cell_type"].fillna("unknown").astype(str)
    df["mtype"] = df["mtype"].fillna("unknown").astype(str)
    df["visual_area"] = df["visual_area"].fillna("unknown").astype(str)
    df["dendrite_strategy"] = df["dendrite_strategy"].fillna("none").astype(str)
    df["axon_strategy"] = df["axon_strategy"].fillna("none").astype(str)
    df["baylor_fine_type"] = df["nuc_id"].map(baylor_map).fillna("unknown").astype(str)
    df["cortical_layer"] = [
        _infer_cortical_layer(ct, float(dy))
        for ct, dy in zip(df["cell_type"].tolist(), df["em_depth_y_um"].tolist())
    ]

    # Attach functional coregistration priority (manual v4 first, then lowest-residual auto v2)
    coreg_map: dict[int, tuple[int, int, int, int]] = {}
    auto_path = (
        readonly_microns_dir
        / "coregistration_auto_phase3_fwd_apl_vess_combined_v2_merged.csv.gz"
    )
    auto_src: Path | str = (
        auto_path
        if auto_path.exists()
        else f"{GCS_V1412_BASE}coregistration_auto_phase3_fwd_apl_vess_combined_v2_merged.csv.gz"
    )
    if True:
        auto_df = pd.read_csv(auto_src, header=None)
        auto_df = auto_df.sort_values(6, ascending=True).drop_duplicates(1)
        for row in auto_df.itertuples(index=False):
            coreg_map[int(row[1])] = (
                int(row[2]),
                int(row[3]),
                int(row[4]),
                int(row[5]),
            )
    man_path = readonly_microns_dir / "coregistration_manual_v4_merged.csv.gz"
    man_src: Path | str = (
        man_path
        if man_path.exists()
        else f"{GCS_V1412_BASE}coregistration_manual_v4_merged.csv.gz"
    )
    if True:
        man_df = pd.read_csv(man_src, header=None).drop_duplicates(1)
        for row in man_df.itertuples(index=False):
            coreg_map[int(row[1])] = (
                int(row[2]),
                int(row[3]),
                int(row[4]),
                int(row[5]),
            )

    df["scan_session"] = np.int16(-1)
    df["scan_idx"] = np.int16(-1)
    df["unit_id"] = np.int32(-1)
    df["scan_field"] = np.int16(-1)
    if coreg_map:
        ses_s = {k: v[0] for k, v in coreg_map.items()}
        scn_s = {k: v[1] for k, v in coreg_map.items()}
        uid_s = {k: v[2] for k, v in coreg_map.items()}
        fld_s = {k: v[3] for k, v in coreg_map.items()}
        df["scan_session"] = df["nuc_id"].map(ses_s).fillna(-1).astype(np.int16)
        df["scan_idx"] = df["nuc_id"].map(scn_s).fillna(-1).astype(np.int16)
        df["unit_id"] = df["nuc_id"].map(uid_s).fillna(-1).astype(np.int32)
        df["scan_field"] = df["nuc_id"].map(fld_s).fillna(-1).astype(np.int16)

    df = df.drop_duplicates("nuc_id", keep="first").reset_index(drop=True)
    proof_disc = df[(df["dendrite_proofread"]) & (df["split_role"] == "discovery")]
    proof_hold = df[(df["dendrite_proofread"]) & (df["split_role"] == "holdout")]
    _log(
        f"Catalog ready: {len(df)} total nuclei, proofread discovery={len(proof_disc)}, "
        f"proofread holdout={len(proof_hold)}."
    )
    return df


def load_functional_properties_and_movies(
    session: requests.Session,
    cells_df: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, Any], pd.DataFrame]:
    """Return enriched cells_df, shared movie response bundle, and Ding 2025 functional edge table."""
    _log(
        "Stage 2/5: Streaming Digital Twin v2 tuning, node_data_v1 shared movies, and edge_data_v1..."
    )
    r_ori = session.get(
        S3_FUNC_BASE + "digital_twin_properties/v2/ori_dir_tuning/units.csv", timeout=45
    )
    r_ori.raise_for_status()
    ori_df = pd.read_csv(io.BytesIO(r_ori.content))
    del r_ori

    r_perf = session.get(
        S3_FUNC_BASE + "digital_twin_properties/v2/performance/units.csv", timeout=45
    )
    r_perf.raise_for_status()
    perf_df = pd.read_csv(io.BytesIO(r_perf.content))
    del r_perf

    dt_df = ori_df.merge(perf_df, on=["session", "scan_idx", "unit_id"], how="outer")
    del ori_df, perf_df
    dt_df = dt_df.rename(
        columns={
            "session": "scan_session",
            "OSI": "osi_digital_twin",
            "DSI": "dsi_digital_twin",
            "gOSI": "gosi_digital_twin",
            "gDSI": "gdsi_digital_twin",
            "pref_ori": "pref_ori_digital_twin_deg",
            "pref_dir": "pref_dir_digital_twin_deg",
            "cc_abs": "oracle_cc_abs",
            "cc_max": "oracle_cc_max",
            "cc_norm": "oracle_cc_norm",
        }
    )
    dt_df["scan_session"] = dt_df["scan_session"].astype(np.int16)
    dt_df["scan_idx"] = dt_df["scan_idx"].astype(np.int16)
    dt_df["unit_id"] = dt_df["unit_id"].astype(np.int32)
    dt_df = dt_df.drop_duplicates(["scan_session", "scan_idx", "unit_id"])

    cells_df = cells_df.merge(
        dt_df, on=["scan_session", "scan_idx", "unit_id"], how="left"
    )
    del dt_df
    gc.collect()

    # Stream node_data_v1.pkl in memory once, extract tuning + float16 movie matrices, and free
    r_node = session.get(
        S3_FUNC_BASE
        + "functional_connectomics/node_and_edge_properties/v1/node_data_v1.pkl",
        timeout=90,
    )
    r_node.raise_for_status()
    node_df = pd.read_pickle(io.BytesIO(r_node.content))
    del r_node
    gc.collect()

    node_df = node_df.drop_duplicates("nucleus_id").reset_index(drop=True)
    n_func = len(node_df)
    func_nucs = node_df["nucleus_id"].to_numpy(dtype=np.int32)
    in_silico_mat = np.zeros((n_func, 4999), dtype=np.float16)
    first_iv = node_df["in_vivo_mean_resp"].dropna().iloc[0]
    n_iv = int(len(first_iv))
    in_vivo_mat = np.full((n_func, n_iv), np.nan, dtype=np.float16)

    rf_x_cvt = np.full(n_func, np.nan, dtype=np.float32)
    rf_y_cvt = np.full(n_func, np.nan, dtype=np.float32)
    rf_x_sta = np.full(n_func, np.nan, dtype=np.float32)
    rf_y_sta = np.full(n_func, np.nan, dtype=np.float32)

    for idx, row in enumerate(node_df.itertuples(index=False)):
        isr = getattr(row, "in_silico_resp", None)
        if isinstance(isr, np.ndarray) and isr.size == 4999:
            # Standardize per neuron before float16 cast so dot-products compute exact Pearson correlations
            v = isr.astype(np.float32)
            v_std = float(np.std(v))
            if v_std > 1e-8:
                v = (v - float(np.mean(v))) / v_std
            in_silico_mat[idx] = np.clip(v, -30.0, 30.0).astype(np.float16)
        ivr = getattr(row, "in_vivo_mean_resp", None)
        if isinstance(ivr, np.ndarray) and ivr.size == n_iv:
            in_vivo_mat[idx] = np.clip(ivr.astype(np.float32), -500.0, 500.0).astype(
                np.float16
            )
        p_cvt = getattr(row, "position_stim_cvt", None)
        if isinstance(p_cvt, np.ndarray) and p_cvt.size >= 2:
            rf_x_cvt[idx] = float(p_cvt[0])
            rf_y_cvt[idx] = float(p_cvt[1])
        p_sta = getattr(row, "sta_mu_comb", None)
        if isinstance(p_sta, np.ndarray) and p_sta.size >= 2:
            rf_x_sta[idx] = float(p_sta[0])
            rf_y_sta[idx] = float(p_sta[1])

    node_meta = pd.DataFrame(
        {
            "nuc_id": func_nucs,
            "node_layer": node_df["layer"]
            .astype(object)
            .fillna("")
            .astype(str)
            .to_numpy(),
            "node_ses": node_df["scan_session"].fillna(-1).to_numpy(dtype=np.int16),
            "node_scn": node_df["scan_idx"].fillna(-1).to_numpy(dtype=np.int16),
            "node_uid": node_df["unit_id"].fillna(-1).to_numpy(dtype=np.int32),
            "cc_norm_node": node_df["cc_norm_cvt"].to_numpy(dtype=np.float32),
            "cc_max_node": node_df["cc_max_cvt"].to_numpy(dtype=np.float32),
            "cc_abs_node": node_df["cc_abs_cvt"].to_numpy(dtype=np.float32),
            "osi_in_vivo": node_df["osi_iv"].to_numpy(dtype=np.float32),
            "gosi_in_vivo": node_df["gosi_iv"].to_numpy(dtype=np.float32),
            "pref_ori_in_vivo_deg": node_df["pref_ori_iv"].to_numpy(dtype=np.float32),
            "osi_cvt_node": node_df["osi_cvt_monet_full"].to_numpy(dtype=np.float32),
            "gosi_cvt_node": node_df["gosi_cvt_monet_full"].to_numpy(dtype=np.float32),
            "pref_ori_cvt_node": node_df["pref_ori_cvt_monet_full"].to_numpy(
                dtype=np.float32
            ),
            "rf_x_cvt": rf_x_cvt,
            "rf_y_cvt": rf_y_cvt,
            "rf_x_sta": rf_x_sta,
            "rf_y_sta": rf_y_sta,
            "global_movie_row": np.arange(n_func, dtype=np.int32),
        }
    )
    del node_df
    gc.collect()

    cells_df = cells_df.merge(node_meta, on="nuc_id", how="left")
    valid_layer = cells_df["node_layer"].fillna("") != ""
    cells_df.loc[valid_layer, "cortical_layer"] = cells_df.loc[
        valid_layer, "node_layer"
    ]

    need_ses = cells_df["scan_session"] < 0
    cells_df.loc[need_ses, "scan_session"] = (
        cells_df.loc[need_ses, "node_ses"].fillna(-1).astype(np.int16)
    )
    cells_df.loc[need_ses, "scan_idx"] = (
        cells_df.loc[need_ses, "node_scn"].fillna(-1).astype(np.int16)
    )
    cells_df.loc[need_ses, "unit_id"] = (
        cells_df.loc[need_ses, "node_uid"].fillna(-1).astype(np.int32)
    )

    for dst, fallback in [
        ("oracle_cc_norm", "cc_norm_node"),
        ("oracle_cc_max", "cc_max_node"),
        ("oracle_cc_abs", "cc_abs_node"),
        ("osi_digital_twin", "osi_cvt_node"),
        ("gosi_digital_twin", "gosi_cvt_node"),
        ("pref_ori_digital_twin_deg", "pref_ori_cvt_node"),
    ]:
        cells_df[dst] = cells_df[dst].fillna(cells_df[fallback]).astype(np.float32)

    for fcol in (
        "dsi_digital_twin",
        "gdsi_digital_twin",
        "pref_dir_digital_twin_deg",
        "osi_in_vivo",
        "gosi_in_vivo",
        "pref_ori_in_vivo_deg",
        "rf_x_cvt",
        "rf_y_cvt",
        "rf_x_sta",
        "rf_y_sta",
    ):
        cells_df[fcol] = cells_df[fcol].astype(np.float32)

    cells_df["global_movie_row"] = (
        cells_df["global_movie_row"].fillna(-1).astype(np.int32)
    )
    cells_df["has_2p_match"] = (cells_df["scan_session"] > 0) | (
        cells_df["global_movie_row"] >= 0
    )
    cells_df = cells_df.drop(
        columns=[
            "node_layer",
            "node_ses",
            "node_scn",
            "node_uid",
            "cc_norm_node",
            "cc_max_node",
            "cc_abs_node",
            "osi_cvt_node",
            "gosi_cvt_node",
            "pref_ori_cvt_node",
        ]
    )

    movie_bundle = {
        "func_nucs": func_nucs,
        "in_silico_z": in_silico_mat,
        "in_vivo_mean": in_vivo_mat,
        "dt_sec": np.float32(0.15868437),
    }

    # Stream edge_data_v1.pkl in memory once and keep compact float32 pairwise functional table
    r_edge = session.get(
        S3_FUNC_BASE
        + "functional_connectomics/node_and_edge_properties/v1/edge_data_v1.pkl",
        timeout=90,
    )
    r_edge.raise_for_status()
    edge_func_raw = pd.read_pickle(io.BytesIO(r_edge.content))
    del r_edge
    gc.collect()

    keep_cols = [
        "pre_nucleus_id",
        "post_nucleus_id",
        "in_vivo_sig_corr",
        "in_silico_sig_corr_cvt",
        "readout_similarity_cvt",
        "readout_location_distance_cvt",
        "readout_location_distance_sta",
        "delta_ori_cvt_monet_full",
        "delta_ori_iv",
    ]
    edge_func = edge_func_raw[keep_cols].copy()
    del edge_func_raw
    gc.collect()

    edge_func["pre_nuc_id"] = edge_func["pre_nucleus_id"].astype(np.int32)
    edge_func["post_nuc_id"] = edge_func["post_nucleus_id"].astype(np.int32)
    edge_func = edge_func.drop(columns=["pre_nucleus_id", "post_nucleus_id"])
    for c in edge_func.columns:
        if c not in ("pre_nuc_id", "post_nuc_id"):
            edge_func[c] = edge_func[c].astype(np.float32)
    edge_func = edge_func.drop_duplicates(["pre_nuc_id", "post_nuc_id"])
    _log(
        f"Functional bundle ready: {n_func} shared-movie units, {len(edge_func)} functional pair rows."
    )
    return cells_df, movie_bundle, edge_func


def extract_v1412_zenodo_connectome(
    session: requests.Session,
    cells_df: pd.DataFrame,
    tmp_dir: Path,
) -> tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    """Stream Zenodo v1412 HDF5 to temporary scratch, extract synapse->pre_nuc_id map and v1412 edges, then unlink."""
    _ = (session, tmp_dir)
    _log(
        "Stage 3/5: Streaming Zenodo 16744240 v1412 connectome directly over HTTP Range..."
    )

    proof_nucs = set(
        cells_df.loc[
            (cells_df["dendrite_proofread"])
            & (cells_df["split_role"].isin(["discovery", "holdout"])),
            "nuc_id",
        ].astype(int)
    )
    axon_proof_nucs = set(
        cells_df.loc[cells_df["axon_proofread"], "nuc_id"].astype(int)
    )
    split_neuronal_nucs = set(
        cells_df.loc[
            (cells_df["broad_type"].isin(["excitatory", "inhibitory"]))
            & (cells_df["split_role"].isin(["discovery", "holdout"])),
            "nuc_id",
        ].astype(int)
    )
    root_to_nuc = dict(
        zip(cells_df["pt_root_id_v1412"].astype(int), cells_df["nuc_id"].astype(int))
    )
    valid_nucs = set(cells_df["nuc_id"].astype(int))

    _ = tmp_dir
    t0 = time.time()
    rf = remfile.File(ZENODO_V1412_H5_URL)
    with h5py.File(rf, "r") as f:
        vp = f["connectivity/full/vertex_properties/table"][:]
        v_idx_raw = vp["index"].astype(np.int64)
        v_roots = vp["values_block_6"][:, 0].astype(np.int64)
        vertex_to_nuc = np.full(len(vp), -1, dtype=np.int32)
        for i in range(len(vp)):
            cand = int(v_idx_raw[i])
            if cand in valid_nucs:
                vertex_to_nuc[i] = cand
            else:
                vertex_to_nuc[i] = root_to_nuc.get(int(v_roots[i]), -1)
        del vp, v_idx_raw, v_roots

        raw0 = f["connectivity/full/edge_indices/block0_values"][0]
        unpickled_ei = pickle.loads(bytes(raw0))
        del raw0
        n_ei = int(unpickled_ei.shape[0])
        pre_nucs_all = np.empty(n_ei, dtype=np.int32)
        post_nucs_all = np.empty(n_ei, dtype=np.int32)
        for s_ei in range(0, n_ei, 1_000_000):
            e_ei = min(n_ei, s_ei + 1_000_000)
            chunk_ei = unpickled_ei[s_ei:e_ei].astype(np.int32)
            pre_nucs_all[s_ei:e_ei] = vertex_to_nuc[chunk_ei[:, 0]]
            post_nucs_all[s_ei:e_ei] = vertex_to_nuc[chunk_ei[:, 1]]
            del chunk_ei
        del unpickled_ei
        gc.collect()
        _log(
            f"Unpickled Zenodo v1412 edge_indices ({n_ei} synapses) in {time.time() - t0:.1f}s."
        )

        post_is_proof = np.isin(post_nucs_all, np.fromiter(proof_nucs, dtype=np.int32))
        pre_is_ax_proof = np.isin(
            pre_nucs_all, np.fromiter(axon_proof_nucs, dtype=np.int32)
        )
        post_in_splits = np.isin(
            post_nucs_all, np.fromiter(split_neuronal_nucs, dtype=np.int32)
        )

        edge_keep_mask = (pre_nucs_all > 0) & (
            post_is_proof | (pre_is_ax_proof & post_in_splits)
        )
        keep_idx = np.flatnonzero(edge_keep_mask)
        proof_idx = np.flatnonzero((pre_nucs_all > 0) & post_is_proof)

        eb0_ds = f["connectivity/full/edges/block0_values"]
        n_total_syn = int(eb0_ds.shape[0])
        eb0_offset = eb0_ds.id.get_offset()
        eb0_dtype = eb0_ds.dtype

    syn_ids_keep = np.empty(keep_idx.size, dtype=np.int64)
    sizes_keep = np.empty(keep_idx.size, dtype=np.int32)
    syn_ids_proof = np.empty(proof_idx.size, dtype=np.int64)
    pre_nucs_proof = pre_nucs_all[proof_idx].copy()

    step = 1_000_000
    ranges = [(s, min(n_total_syn, s + step)) for s in range(0, n_total_syn, step)]

    def _fetch_eb0_slab(bounds: tuple[int, int]) -> tuple[int, int, np.ndarray]:
        s_row, e_row = bounds
        assert eb0_offset is not None
        b_lo = int(eb0_offset) + s_row * 16
        b_hi = int(eb0_offset) + e_row * 16 - 1
        for attempt in range(3):
            try:
                r_sl = requests.get(
                    ZENODO_V1412_H5_URL,
                    headers={"Range": f"bytes={b_lo}-{b_hi}"},
                    timeout=90,
                )
                r_sl.raise_for_status()
                arr_sl = (
                    np.frombuffer(r_sl.content, dtype=eb0_dtype).reshape(-1, 2).copy()
                )
                return s_row, e_row, arr_sl
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(1.0 * (attempt + 1))
        return s_row, e_row, np.empty((0, 2), dtype=np.int64)

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for start, end, slab in pool.map(_fetch_eb0_slab, ranges):
            k_lo = int(np.searchsorted(keep_idx, start))
            k_hi = int(np.searchsorted(keep_idx, end))
            if k_hi > k_lo:
                local_k = keep_idx[k_lo:k_hi] - start
                syn_ids_keep[k_lo:k_hi] = slab[local_k, 0]
                sizes_keep[k_lo:k_hi] = slab[local_k, 1].astype(np.int32)

            p_lo = int(np.searchsorted(proof_idx, start))
            p_hi = int(np.searchsorted(proof_idx, end))
            if p_hi > p_lo:
                local_p = proof_idx[p_lo:p_hi] - start
                syn_ids_proof[p_lo:p_hi] = slab[local_p, 0]
            del slab

    pre_keep = pre_nucs_all[keep_idx].copy()
    post_keep = post_nucs_all[keep_idx].copy()
    del (
        pre_nucs_all,
        post_nucs_all,
        edge_keep_mask,
        post_is_proof,
        pre_is_ax_proof,
        post_in_splits,
        keep_idx,
        proof_idx,
    )
    gc.collect()

    sort_order = np.argsort(syn_ids_proof)
    syn_ids_sorted = syn_ids_proof[sort_order]
    pre_nucs_sorted = pre_nucs_proof[sort_order]
    del syn_ids_proof, pre_nucs_proof, sort_order

    raw_syn_edges = pd.DataFrame(
        {
            "pre_nuc_id": pre_keep,
            "post_nuc_id": post_keep,
            "cleft_size": sizes_keep.astype(np.int64),
        }
    )
    del pre_keep, post_keep, syn_ids_keep, sizes_keep
    gc.collect()

    agg_edges = raw_syn_edges.groupby(
        ["pre_nuc_id", "post_nuc_id"], as_index=False
    ).agg(
        n_synapses=("cleft_size", "count"),
        sum_cleft_size=("cleft_size", "sum"),
        mean_cleft_size=("cleft_size", "mean"),
        max_cleft_size=("cleft_size", "max"),
        std_cleft_size=("cleft_size", "std"),
    )
    del raw_syn_edges
    gc.collect()

    agg_edges["n_synapses"] = agg_edges["n_synapses"].astype(np.int32)
    agg_edges["sum_cleft_size"] = agg_edges["sum_cleft_size"].astype(np.int64)
    agg_edges["mean_cleft_size"] = agg_edges["mean_cleft_size"].astype(np.float32)
    agg_edges["max_cleft_size"] = agg_edges["max_cleft_size"].astype(np.int32)
    agg_edges["std_cleft_size"] = (
        agg_edges["std_cleft_size"].fillna(0.0).astype(np.float32)
    )
    _log(
        f"Zenodo v1412 extraction complete: {syn_ids_sorted.size} proofread-target nucleated synapses, "
        f"{len(agg_edges)} directed nucleated edges."
    )
    return syn_ids_sorted, pre_nucs_sorted, agg_edges


def list_s3_meshwork_keys(
    session: requests.Session,
) -> tuple[dict[int, tuple[int, str]], dict[int, int]]:
    """Return ({nuc_id: (v661_root_id, s3_key)}, {v661_root_id: nuc_id}) across all 76,982 v661 meshworks."""
    _log("Stage 4/5: Listing S3 v661 meshwork keys...")
    nuc_to_key: dict[int, tuple[int, str]] = {}
    root661_to_nuc: dict[int, int] = {}
    token: str | None = None
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    while True:
        params = {"list-type": "2", "prefix": S3_MESHWORKS_PREFIX, "max-keys": "1000"}
        if token is not None:
            params["continuation-token"] = token
        resp = session.get(S3_BOSSDB_BASE, params=params, timeout=30)
        resp.raise_for_status()
        root = ET.fromstring(resp.text)
        for item in root.findall("s3:Contents", ns):
            key_el = item.find("s3:Key", ns)
            if key_el is None or key_el.text is None or not key_el.text.endswith(".h5"):
                continue
            key = key_el.text
            stem = key.rsplit("/", 1)[-1][:-3]
            rid_s, nid_s = stem.split("_")
            rid = int(rid_s)
            nid = int(nid_s)
            nuc_to_key[nid] = (rid, key)
            root661_to_nuc[rid] = nid
        trunc = root.find("s3:IsTruncated", ns)
        if trunc is not None and trunc.text == "true":
            next_el = root.find("s3:NextContinuationToken", ns)
            token = next_el.text if next_el is not None else None
        else:
            break
    _log(f"Listed {len(nuc_to_key)} S3 meshwork files.")
    return nuc_to_key, root661_to_nuc


def _parse_single_neuron_meshwork(
    h5_bytes: bytes,
    post_nuc_id: int,
    post_cell_type: str,
    post_visual_area: str,
    post_broad_type: str,
    syn_ids_v1412: np.ndarray,
    pre_nucs_v1412: np.ndarray,
    root661_to_nuc: dict[int, int],
) -> tuple[dict[str, Any], list[dict[str, Any]], pd.DataFrame]:
    """Decompose one neuron's 3D skeleton into 1D branchlets and snap all dendritic, somatic, and AIS synapses."""
    with h5py.File(io.BytesIO(h5_bytes), "r") as f:
        sv = f["skeleton/vertices"][:].astype(np.float64)  # (V, 3) nm
        se = f["skeleton/edges"][:].astype(np.int64)
        sroot = int(f["skeleton/root"][()])
        m2s = f["skeleton/mesh_to_skel_map"][:].astype(np.int64)
        n_mesh = len(m2s)

        ps = pd.read_json(
            io.StringIO(bytes(f["annotations/post_syn/data"][()]).decode("utf-8"))
        )
        sp = pd.read_json(
            io.StringIO(
                bytes(f["annotations/segment_properties/data"][()]).decode("utf-8")
            )
        )

        def _mesh_set(ann_name: str) -> np.ndarray:
            if ann_name not in f["annotations"]:
                return np.zeros(n_mesh, dtype=bool)
            dfa = pd.read_json(
                io.StringIO(
                    bytes(f[f"annotations/{ann_name}/data"][()]).decode("utf-8")
                )
            )
            mask = np.zeros(n_mesh, dtype=bool)
            if len(dfa) > 0 and "mesh_index" in dfa.columns:
                idx = dfa["mesh_index"].to_numpy(dtype=np.int64)
                idx = idx[(idx >= 0) & (idx < n_mesh)]
                mask[idx] = True
            return mask

        apical_mesh = _mesh_set("apical_mesh_labels")
        axon_mesh = _mesh_set("is_all_axon") | _mesh_set("is_axon_class")

    v_count = len(sv)
    adj: list[list[int]] = [[] for _ in range(v_count)]
    for u, v in se:
        iu = int(u)
        iv = int(v)
        if 0 <= iu < v_count and 0 <= iv < v_count and iu != iv:
            adj[iu].append(iv)
            adj[iv].append(iu)

    parent = np.full(v_count, -1, dtype=np.int32)
    children: list[list[int]] = [[] for _ in range(v_count)]
    d_path_um = np.zeros(v_count, dtype=np.float64)
    edge_len_um = np.zeros(v_count, dtype=np.float64)
    bfs_order = [sroot]
    visited = np.zeros(v_count, dtype=bool)
    visited[sroot] = True
    for u in bfs_order:
        for w in adj[u]:
            if not visited[w]:
                visited[w] = True
                parent[w] = u
                children[u].append(w)
                elen = float(np.linalg.norm(sv[w] - sv[u])) * 0.001
                edge_len_um[w] = elen
                d_path_um[w] = d_path_um[u] + elen
                bfs_order.append(w)

    # Aggregate mesh-level properties onto skeleton vertices
    r_eff_mesh = np.zeros(n_mesh, dtype=np.float64)
    area_fac_mesh = np.ones(n_mesh, dtype=np.float64)
    if len(sp) > 0 and "mesh_ind" in sp.columns:
        mi = sp["mesh_ind"].to_numpy(dtype=np.int64)
        valid_m = (mi >= 0) & (mi < n_mesh)
        r_eff_mesh[mi[valid_m]] = np.nan_to_num(
            sp["r_eff"].to_numpy(dtype=np.float64)[valid_m], nan=350.0
        )
        area_fac_mesh[mi[valid_m]] = np.nan_to_num(
            sp["area_factor"].to_numpy(dtype=np.float64)[valid_m], nan=1.0
        )

    valid_m2s = (m2s >= 0) & (m2s < v_count)
    m_indices = np.flatnonzero(valid_m2s)
    sk_targets = m2s[m_indices]
    sk_counts = np.bincount(sk_targets, minlength=v_count).astype(np.float64)
    sk_apical_frac = np.bincount(
        sk_targets, weights=apical_mesh[m_indices].astype(np.float64), minlength=v_count
    ) / np.maximum(sk_counts, 1.0)
    sk_axon_frac = np.bincount(
        sk_targets, weights=axon_mesh[m_indices].astype(np.float64), minlength=v_count
    ) / np.maximum(sk_counts, 1.0)
    sk_r_eff = np.bincount(
        sk_targets, weights=r_eff_mesh[m_indices], minlength=v_count
    ) / np.maximum(sk_counts, 1.0)
    sk_r_eff = np.where(sk_counts > 0, sk_r_eff, 350.0)
    sk_area_fac = np.bincount(
        sk_targets, weights=area_fac_mesh[m_indices], minlength=v_count
    ) / np.maximum(sk_counts, 1.0)

    is_axon_sk = sk_axon_frac >= 0.5
    is_apical_sk = (
        (sk_apical_frac >= 0.5) & (~is_axon_sk) & (post_broad_type == "excitatory")
    )

    # Compute descendant apical cable length bottom-up to separate primary apical_trunk from apical_oblique and apical_tuft
    apical_desc_cable = np.zeros(v_count, dtype=np.float64)
    for u in reversed(bfs_order):
        own = edge_len_um[u] if is_apical_sk[u] else 0.0
        apical_desc_cable[u] = own + sum(apical_desc_cable[ch] for ch in children[u])
    total_apical_cable = float(apical_desc_cable[sroot])

    # Decompose skeleton tree into maximal unbranched 1D chains (branchlets)
    # A branchlet ends at any node with len(children) != 1 (root, bifurcation >=2, or tip 0)
    vert_branch_id = np.full(v_count, -1, dtype=np.int32)
    branches_raw: list[dict[str, Any]] = []

    def _build_branch(
        start_node: int, first_child: int, parent_bid: int, cent_order: int
    ) -> int:
        bid = len(branches_raw)
        branches_raw.append({})
        chain = [first_child]
        curr = first_child
        while len(children[curr]) == 1:
            nxt = children[curr][0]
            # Break branchlet if axon/apical compartment regime switches mid-chain
            if (
                is_axon_sk[nxt] != is_axon_sk[curr]
                or is_apical_sk[nxt] != is_apical_sk[curr]
            ):
                break
            chain.append(nxt)
            curr = nxt
        for node in chain:
            vert_branch_id[node] = bid

        start_d = float(d_path_um[start_node])
        end_d = float(d_path_um[curr])
        blen = max(1e-3, end_d - start_d)
        chain_arr = np.asarray(chain, dtype=np.int32)
        mid_node = int(chain_arr[len(chain_arr) // 2])

        ax_flag = bool(np.mean(is_axon_sk[chain_arr]) >= 0.5)
        ap_flag = bool(np.mean(is_apical_sk[chain_arr]) >= 0.5)
        mid_y_um = float(sv[mid_node, 1] * 0.001)
        end_y_um = float(sv[curr, 1] * 0.001)

        keep_branch = True
        if ax_flag:
            if start_d <= 50.0:
                comp = "AIS"
            else:
                comp = "axon_distal"
                keep_branch = False
        elif end_d <= 15.0:
            comp = "soma"
        elif ap_flag and total_apical_cable > 20.0:
            max_desc = float(apical_desc_cable[chain[0]])
            if mid_y_um <= 165.0 or end_y_um <= 155.0:
                comp = "apical_tuft"
            elif max_desc >= 0.30 * total_apical_cable:
                comp = "apical_trunk"
            else:
                comp = "apical_oblique"
        else:
            comp = "basal"

        child_bids: list[int] = []
        for ch in children[curr]:
            cbid = _build_branch(curr, ch, bid, cent_order + 1)
            child_bids.append(cbid)

        if not child_bids:
            strahler = 1
        else:
            ch_s = [int(branches_raw[cb]["strahler_order"]) for cb in child_bids]
            mx = max(ch_s)
            strahler = mx + 1 if ch_s.count(mx) >= 2 else mx

        branches_raw[bid] = {
            "post_nuc_id": np.int32(post_nuc_id),
            "raw_bid": bid,
            "raw_parent_bid": parent_bid,
            "keep": keep_branch,
            "compartment": comp,
            "strahler_order": np.int16(strahler),
            "centrifugal_order": np.int16(cent_order),
            "is_terminal_branch": len(child_bids) == 0,
            "start_soma_dist_um": np.float32(start_d),
            "end_soma_dist_um": np.float32(end_d),
            "branch_length_um": np.float32(blen),
            "mean_radius_nm": np.float32(np.mean(sk_r_eff[chain_arr])),
            "mean_area_factor": np.float32(np.mean(sk_area_fac[chain_arr])),
            "start_x_um": np.float32(sv[start_node, 0] * 0.001),
            "start_depth_y_um": np.float32(sv[start_node, 1] * 0.001),
            "start_z_um": np.float32(sv[start_node, 2] * 0.001),
            "mid_x_um": np.float32(sv[mid_node, 0] * 0.001),
            "mid_depth_y_um": np.float32(mid_y_um),
            "mid_z_um": np.float32(sv[mid_node, 2] * 0.001),
            "end_x_um": np.float32(sv[curr, 0] * 0.001),
            "end_depth_y_um": np.float32(end_y_um),
            "end_z_um": np.float32(sv[curr, 2] * 0.001),
        }
        return bid

    # Root vertex itself gets a synthetic branch 0 ("soma") so somatic synapses at sroot map cleanly
    branches_raw.append(
        {
            "post_nuc_id": np.int32(post_nuc_id),
            "raw_bid": 0,
            "raw_parent_bid": -1,
            "keep": True,
            "compartment": "soma",
            "strahler_order": np.int16(1),
            "centrifugal_order": np.int16(0),
            "is_terminal_branch": False,
            "start_soma_dist_um": np.float32(0.0),
            "end_soma_dist_um": np.float32(15.0),
            "branch_length_um": np.float32(15.0),
            "mean_radius_nm": np.float32(max(2500.0, float(sk_r_eff[sroot]))),
            "mean_area_factor": np.float32(1.0),
            "start_x_um": np.float32(sv[sroot, 0] * 0.001),
            "start_depth_y_um": np.float32(sv[sroot, 1] * 0.001),
            "start_z_um": np.float32(sv[sroot, 2] * 0.001),
            "mid_x_um": np.float32(sv[sroot, 0] * 0.001),
            "mid_depth_y_um": np.float32(sv[sroot, 1] * 0.001),
            "mid_z_um": np.float32(sv[sroot, 2] * 0.001),
            "end_x_um": np.float32(sv[sroot, 0] * 0.001),
            "end_depth_y_um": np.float32(sv[sroot, 1] * 0.001),
            "end_z_um": np.float32(sv[sroot, 2] * 0.001),
        }
    )
    vert_branch_id[sroot] = 0
    for ch in children[sroot]:
        _build_branch(sroot, ch, 0, 1)

    # Compact branch IDs to 0..B_kept-1 excluding distal axon branches
    old_to_new_bid = np.full(len(branches_raw), -1, dtype=np.int32)
    kept_branches: list[dict[str, Any]] = []
    for br in branches_raw:
        if br["keep"]:
            new_id = len(kept_branches)
            old_to_new_bid[br["raw_bid"]] = new_id
            kept_branches.append(br)
    for new_id, br in enumerate(kept_branches):
        raw_p = br["raw_parent_bid"]
        new_p = int(old_to_new_bid[raw_p]) if raw_p >= 0 else -1
        br["branch_id"] = np.int32(new_id)
        br["parent_branch_id"] = np.int32(new_p)
        del br["raw_bid"], br["raw_parent_bid"], br["keep"]

    apical_len = sum(
        float(b["branch_length_um"])
        for b in kept_branches
        if b["compartment"].startswith("apical_")
    )
    basal_len = sum(
        float(b["branch_length_um"])
        for b in kept_branches
        if b["compartment"] == "basal"
    )
    ais_len = sum(
        float(b["branch_length_um"]) for b in kept_branches if b["compartment"] == "AIS"
    )

    if len(ps) == 0:
        morph = {
            "n_branches": len(kept_branches),
            "total_dendritic_length_um": apical_len + basal_len,
            "apical_length_um": apical_len,
            "basal_length_um": basal_len,
            "ais_length_um": ais_len,
        }
        for b in kept_branches:
            for zcol in (
                "n_total_syn",
                "n_spine_syn",
                "n_shaft_syn",
                "n_fork5_spine_syn",
                "n_fork5_shaft_syn",
                "n_nucleated_exc_syn",
                "n_nucleated_inh_syn",
                "sum_cleft_size",
                "sum_shaft_cleft_size",
            ):
                b[zcol] = np.int64(0) if zcol.startswith("sum_") else np.int32(0)
        return morph, kept_branches, pd.DataFrame()

    p_mi = np.clip(ps["post_pt_mesh_ind"].to_numpy(dtype=np.int64), 0, n_mesh - 1)
    sk_v = np.clip(m2s[p_mi], 0, v_count - 1)
    raw_bids = vert_branch_id[sk_v]
    valid_syn_mask = (raw_bids >= 0) & (old_to_new_bid[np.maximum(raw_bids, 0)] >= 0)

    # Also filter out distal-axon post_syn > 50 um from soma
    not_distal_axon = ~(is_axon_sk[sk_v] & (d_path_um[sk_v] > 50.0))
    keep_syn = valid_syn_mask & not_distal_axon
    if not np.any(keep_syn):
        morph = {
            "n_branches": len(kept_branches),
            "total_dendritic_length_um": apical_len + basal_len,
            "apical_length_um": apical_len,
            "basal_length_um": basal_len,
            "ais_length_um": ais_len,
        }
        for b in kept_branches:
            for zcol in (
                "n_total_syn",
                "n_spine_syn",
                "n_shaft_syn",
                "n_fork5_spine_syn",
                "n_fork5_shaft_syn",
                "n_nucleated_exc_syn",
                "n_nucleated_inh_syn",
                "sum_cleft_size",
                "sum_shaft_cleft_size",
            ):
                b[zcol] = np.int64(0) if zcol.startswith("sum_") else np.int32(0)
        return morph, kept_branches, pd.DataFrame()

    ps = ps.loc[keep_syn].reset_index(drop=True)
    p_mi = p_mi[keep_syn]
    sk_v = sk_v[keep_syn]
    new_bids = old_to_new_bid[raw_bids[keep_syn]]

    # Project each synapse onto 3D line segment [sv[parent], sv[sk_v]] for continuous 1D branch position & perpendicular spine offset
    sk_p = np.where(parent[sk_v] >= 0, parent[sk_v], sk_v)
    pos_nm = np.asarray(ps["post_pt_position"].tolist(), dtype=np.float64) * np.array(
        [4.0, 4.0, 40.0]
    )
    ctr_nm = np.asarray(ps["ctr_pt_position"].tolist(), dtype=np.float64) * np.array(
        [4.0, 4.0, 40.0]
    )
    pt_a = sv[sk_p]
    pt_b = sv[sk_v]
    ab = pt_b - pt_a
    ab_len2 = np.einsum("ij,ij->i", ab, ab)
    t_seg = np.where(
        ab_len2 > 1e-6,
        np.clip(
            np.einsum("ij,ij->i", pos_nm - pt_a, ab) / np.maximum(ab_len2, 1e-6),
            0.0,
            1.0,
        ),
        1.0,
    )
    closest_pt = pt_a + t_seg[:, None] * ab
    perp_nm = np.linalg.norm(pos_nm - closest_pt, axis=1)
    local_r_nm = r_eff_mesh[p_mi]
    local_r_nm = np.where(local_r_nm > 10.0, local_r_nm, sk_r_eff[sk_v])
    perp_offset_nm = perp_nm - local_r_nm

    # Continuous geodesic soma distance along 1D cable
    soma_dist = d_path_um[sk_p] + t_seg * edge_len_um[sk_v]
    b_start_arr = np.array(
        [float(b["start_soma_dist_um"]) for b in kept_branches], dtype=np.float64
    )
    b_len_arr = np.array(
        [float(b["branch_length_um"]) for b in kept_branches], dtype=np.float64
    )
    b_comp_arr = np.array([str(b["compartment"]) for b in kept_branches], dtype=object)

    syn_b_start = b_start_arr[new_bids]
    syn_b_len = b_len_arr[new_bids]
    branch_pos = np.clip(soma_dist - syn_b_start, 0.0, syn_b_len)
    prox_fork = branch_pos
    dist_fork = np.maximum(0.0, syn_b_len - branch_pos)
    fork_dist = np.minimum(prox_fork, dist_fork)

    syn_comp = b_comp_arr[new_bids].copy()
    # Refine AIS vs soma boundary on continuous soma_dist
    soma_override = (syn_comp != "AIS") & (soma_dist <= 15.0)
    syn_comp[soma_override] = "soma"

    # Resolve presynaptic nuc_id: priority 1 = Zenodo v1412 exact synapse_id lookup, priority 2 = v661 root_id fallback
    syn_ids = ps["id"].to_numpy(dtype=np.int64)
    idx_v1412 = np.searchsorted(syn_ids_v1412, syn_ids)
    matched_v1412 = (idx_v1412 < syn_ids_v1412.size) & (
        syn_ids_v1412[np.minimum(idx_v1412, max(0, syn_ids_v1412.size - 1))] == syn_ids
    )
    pre_nucs = np.full(len(ps), -1, dtype=np.int32)
    if syn_ids_v1412.size > 0:
        pre_nucs[matched_v1412] = pre_nucs_v1412[idx_v1412[matched_v1412]]
    unmatched = np.flatnonzero(~matched_v1412)
    if unmatched.size > 0:
        pre_roots_661 = ps["pre_pt_root_id"].to_numpy(dtype=np.int64)
        for ui in unmatched:
            cand_nuc = root661_to_nuc.get(int(pre_roots_661[ui]), -1)
            if cand_nuc > 0 and cand_nuc != post_nuc_id:
                pre_nucs[ui] = np.int32(cand_nuc)
    pre_nucs[pre_nucs == post_nuc_id] = -1

    # Geometric baseline spine_vs_shaft (will be upgraded by official v1412 SSA + VORTEX labels right after!)
    geom_target = np.where(
        syn_comp == "AIS",
        "ais",
        np.where(
            syn_comp == "soma",
            "soma",
            np.where(
                (post_broad_type == "excitatory") & (perp_offset_nm > 380.0),
                "spine",
                "shaft",
            ),
        ),
    )

    # Compute 1D distal_to_proximal_rank and n_syn_on_branch per branch_id
    n_syn = len(ps)
    ranks = np.zeros(n_syn, dtype=np.int32)
    n_on_br = np.zeros(n_syn, dtype=np.int32)
    order_b = np.argsort(new_bids, kind="mergesort")
    sorted_b = new_bids[order_b]
    b_diffs = np.flatnonzero(sorted_b[1:] != sorted_b[:-1]) + 1
    b_starts = np.concatenate(([0], b_diffs))
    b_ends = np.concatenate((b_starts[1:], [n_syn]))
    for s, e in zip(b_starts, b_ends):
        grp_idx = order_b[s:e]
        cnt = int(e - s)
        n_on_br[grp_idx] = cnt
        local_ord = np.argsort(-branch_pos[grp_idx], kind="mergesort")
        local_r = np.empty(cnt, dtype=np.int32)
        local_r[local_ord] = np.arange(cnt, dtype=np.int32)
        ranks[grp_idx] = local_r

    syn_df = pd.DataFrame(
        {
            "synapse_id": syn_ids,
            "pre_nuc_id": pre_nucs,
            "post_nuc_id": np.full(n_syn, post_nuc_id, dtype=np.int32),
            "post_cell_type": post_cell_type,
            "post_visual_area": post_visual_area,
            "branch_id": new_bids.astype(np.int32),
            "compartment": syn_comp.astype(str),
            "spine_vs_shaft": geom_target.astype(str),
            "ssa_detail": np.full(n_syn, "geometric", dtype=object),
            "multi_input_spine_group_id": np.zeros(n_syn, dtype=np.int32),
            "cleft_size": ps["size"].to_numpy(dtype=np.int32),
            "soma_distance_um": soma_dist.astype(np.float32),
            "branch_pos_um": branch_pos.astype(np.float32),
            "branch_length_um": syn_b_len.astype(np.float32),
            "proximal_fork_distance_um": prox_fork.astype(np.float32),
            "distal_fork_distance_um": dist_fork.astype(np.float32),
            "fork_distance_um": fork_dist.astype(np.float32),
            "distal_to_proximal_rank": ranks,
            "n_syn_on_branch": n_on_br,
            "local_radius_nm": local_r_nm.astype(np.float32),
            "perp_shaft_offset_nm": perp_offset_nm.astype(np.float32),
            "syn_x_um": (ctr_nm[:, 0] * 0.001).astype(np.float32),
            "syn_depth_y_um": (ctr_nm[:, 1] * 0.001).astype(np.float32),
            "syn_z_um": (ctr_nm[:, 2] * 0.001).astype(np.float32),
        }
    )

    morph = {
        "n_branches": len(kept_branches),
        "total_dendritic_length_um": apical_len + basal_len,
        "apical_length_um": apical_len,
        "basal_length_um": basal_len,
        "ais_length_um": ais_len,
    }
    return morph, kept_branches, syn_df


def _stream_gzip_text_blocks(
    session: requests.Session, url: str, target_chars: int = 8_000_000
):
    """Yield newline-aligned UTF-8 text blocks (~8 MB each) from a remote .csv.gz stream (< 35 MB RAM)."""
    with session.get(url, stream=True, timeout=180) as resp:
        resp.raise_for_status()
        dec: zlib._Decompress | None = None
        checked_header = False
        buf_parts: list[str] = []
        buf_len = 0
        carry = ""
        for chunk in resp.iter_content(chunk_size=524_288):
            if not chunk:
                continue
            if not checked_header:
                checked_header = True
                if chunk[:2] == b"\x1f\x8b":
                    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
            raw_bytes = dec.decompress(chunk) if dec is not None else chunk
            text = carry + raw_bytes.decode("utf-8", errors="replace")
            nl_idx = text.rfind("\n")
            if nl_idx == -1:
                carry = text
                continue
            complete = text[: nl_idx + 1]
            carry = text[nl_idx + 1 :]
            buf_parts.append(complete)
            buf_len += len(complete)
            if buf_len >= target_chars:
                yield "".join(buf_parts)
                buf_parts.clear()
                buf_len = 0
        if carry:
            buf_parts.append(carry)
        if buf_parts:
            yield "".join(buf_parts)


def _match_streamed_ssa_table(
    session: requests.Session,
    url: str,
    sorted_ids: np.ndarray,
    out_arr: np.ndarray,
) -> None:
    """Vectorized C-CSV block parser mapping column-5 synapse_id to column-6 integer value into out_arr."""
    n_s = sorted_ids.size
    if n_s == 0:
        return
    min_id = int(sorted_ids[0])
    max_id = int(sorted_ids[-1])
    for block in _stream_gzip_text_blocks(session, url):
        dfb = pd.read_csv(
            io.StringIO(block),
            usecols=[4, 5, 6],
            names=["valid", "sid", "val"],
            header=None,
            dtype=str,
            on_bad_lines="skip",
        )
        dfb = dfb[dfb["valid"] == "t"]
        if len(dfb) == 0:
            continue
        sids = pd.to_numeric(dfb["sid"], errors="coerce").to_numpy()
        vals = pd.to_numeric(dfb["val"], errors="coerce").to_numpy()
        ok = np.isfinite(sids) & np.isfinite(vals) & (sids >= min_id) & (sids <= max_id)
        if not np.any(ok):
            continue
        sids_i = sids[ok].astype(np.int64)
        vals_i = vals[ok].astype(np.int64)
        pos = np.searchsorted(sorted_ids, sids_i)
        hit = (pos < n_s) & (sorted_ids[np.minimum(pos, n_s - 1)] == sids_i)
        if np.any(hit):
            out_arr[pos[hit]] = vals_i[hit].astype(out_arr.dtype)


def enrich_synapses_with_v1412_ssa(
    session: requests.Session, syn_df: pd.DataFrame
) -> pd.DataFrame:
    """Stream official v1412 VORTEX, multi-input-spine, and SSA target structure tables onto syn_df in < 60 MB RAM."""
    if len(syn_df) == 0:
        return syn_df
    _log(
        f"Streaming v1412 VORTEX, multi-input-spine, and SSA structure labels onto {len(syn_df)} synapses..."
    )
    syn_ids = syn_df["synapse_id"].to_numpy(dtype=np.int64)
    sort_ord = np.argsort(syn_ids)
    sorted_ids = syn_ids[sort_ord]
    n_s = sorted_ids.size

    # 1. Multi-input spine group predictions (218 MB compressed, ~4s vectorized stream)
    mis_groups = np.zeros(n_s, dtype=np.int32)
    _match_streamed_ssa_table(
        session,
        GCS_V1412_BASE + "multi_input_spine_predictions_ssa.csv.gz",
        sorted_ids,
        mis_groups,
    )

    # 2. Official v1412 synapse_target_structure (984 MB compressed, ~18s vectorized stream)
    ssa_codes = np.full(n_s, -1, dtype=np.int8)
    _match_streamed_ssa_table(
        session,
        GCS_V1412_BASE + "synapse_target_structure.csv.gz",
        sorted_ids,
        ssa_codes,
    )

    # 3. Manual/validated VORTEX compartment targets (1.47 MB, highest priority)
    vortex_txt = _fetch_gzip_text(
        session, GCS_V1412_BASE + "vortex_compartment_targets.csv.gz"
    )
    vortex_tags: dict[int, str] = {}
    for row in csv.reader(io.StringIO(vortex_txt)):
        if len(row) >= 7 and row[5] == "t" and row[-1].isdigit():
            tag = row[4]
            if tag in ("spine", "shaft", "soma", "soma_spine"):
                sid = int(row[-1])
                pos = int(np.searchsorted(sorted_ids, sid))
                if pos < n_s and sorted_ids[pos] == sid:
                    vortex_tags[pos] = "soma" if tag in ("soma", "soma_spine") else tag
    del vortex_txt

    unsort_mis = np.zeros(n_s, dtype=np.int32)
    unsort_mis[sort_ord] = mis_groups
    syn_df["multi_input_spine_group_id"] = unsort_mis

    unsort_codes = np.full(n_s, -1, dtype=np.int8)
    unsort_codes[sort_ord] = ssa_codes

    comp_arr = syn_df["compartment"].to_numpy()
    target_arr = syn_df["spine_vs_shaft"].to_numpy().copy()
    detail_arr = syn_df["ssa_detail"].to_numpy().copy()

    code_to_target = {
        0: "spine",
        1: "spine",
        2: "shaft",
        3: "spine",
        4: "ais",
        5: "ais",
        6: "soma",
    }
    code_to_detail = {
        0: "spine_head",
        1: "spine_neck",
        2: "shaft",
        3: "spine_other",
        4: "ais",
        5: "ais",
        6: "soma",
    }
    for code_val, t_lbl in code_to_target.items():
        m = unsort_codes == code_val
        if code_val in (4, 5):
            m = m & (comp_arr == "AIS")
        target_arr[m] = t_lbl
        detail_arr[m] = code_to_detail[code_val]

    # Multi-input spine prediction guarantees spine placement when not on AIS/soma
    mis_mask = (unsort_mis > 0) & (~np.isin(comp_arr, ["AIS", "soma"]))
    target_arr[mis_mask] = "spine"

    # Keep AIS and soma compartment calls consistent
    ais_mask = comp_arr == "AIS"
    target_arr[ais_mask] = "ais"
    soma_mask = comp_arr == "soma"
    target_arr[soma_mask] = "soma"

    # Apply VORTEX manual ground-truth overrides last
    for sorted_pos, vtag in vortex_tags.items():
        orig_idx = int(sort_ord[sorted_pos])
        if comp_arr[orig_idx] != "AIS":
            target_arr[orig_idx] = vtag
            detail_arr[orig_idx] = f"vortex_{vtag}"

    syn_df["spine_vs_shaft"] = target_arr.astype(str)
    syn_df["ssa_detail"] = detail_arr.astype(str)
    _log(
        f"SSA enrichment complete: {(unsort_codes >= 0).mean() * 100:.1f}% matched official SSA, "
        f"{(unsort_mis > 0).sum()} multi-input spine contacts."
    )
    return syn_df


def _compute_nearest_shaft_distance_along_branch(syn_df: pd.DataFrame) -> np.ndarray:
    """Return 1D intra-branchlet cable distance (um) from each synapse to the nearest shaft synapse on that branchlet."""
    n = len(syn_df)
    out = np.full(n, np.nan, dtype=np.float32)
    if n == 0:
        return out
    p_ids = syn_df["post_nuc_id"].to_numpy(dtype=np.int64)
    b_ids = syn_df["branch_id"].to_numpy(dtype=np.int64)
    pos = syn_df["branch_pos_um"].to_numpy(dtype=np.float32)
    is_shaft = syn_df["spine_vs_shaft"].to_numpy() == "shaft"

    keys = p_ids * 1_000_000 + b_ids
    order = np.argsort(keys, kind="mergesort")
    s_keys = keys[order]
    diffs = np.flatnonzero(s_keys[1:] != s_keys[:-1]) + 1
    starts = np.concatenate(([0], diffs))
    ends = np.concatenate((starts[1:], [n]))

    for s, e in zip(starts, ends):
        idx = order[s:e]
        sh_mask = is_shaft[idx]
        if not np.any(sh_mask):
            continue
        sh_pos = np.sort(pos[idx[sh_mask]])
        all_p = pos[idx]
        ins = np.searchsorted(sh_pos, all_p)
        d_right = np.where(
            ins < sh_pos.size,
            np.abs(sh_pos[np.minimum(ins, sh_pos.size - 1)] - all_p),
            np.inf,
        )
        d_left = np.where(
            ins > 0, np.abs(all_p - sh_pos[np.maximum(ins - 1, 0)]), np.inf
        )
        d_min = np.minimum(d_left, d_right)
        # For a shaft synapse itself, if >=2 shaft synapses exist on the branch, report distance to nearest OTHER shaft synapse
        if sh_pos.size >= 2:
            sh_idx_global = idx[sh_mask]
            sh_ord = np.argsort(pos[sh_idx_global])
            gaps = np.full(sh_pos.size, np.inf, dtype=np.float32)
            gaps[1:] = np.minimum(gaps[1:], sh_pos[1:] - sh_pos[:-1])
            gaps[:-1] = np.minimum(gaps[:-1], sh_pos[1:] - sh_pos[:-1])
            inv_sh = np.empty(sh_pos.size, dtype=np.int32)
            inv_sh[sh_ord] = np.arange(sh_pos.size, dtype=np.int32)
            d_min[sh_mask] = gaps[inv_sh]
        elif sh_pos.size == 1:
            d_min[sh_mask] = np.nan
        out[idx] = d_min.astype(np.float32)
    return out


def stream_all_proofread_skeletons(
    session: requests.Session,
    cells_df: pd.DataFrame,
    syn_ids_v1412: np.ndarray,
    pre_nucs_v1412: np.ndarray,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Stream all discovery and holdout proofread meshwork .h5 files and build neurons, branches, and synapses tables."""
    nuc_to_key, root661_to_nuc = list_s3_meshwork_keys(session)
    cells_df["pt_root_id_v661"] = [
        np.int64(nuc_to_key[int(nid)][0]) if int(nid) in nuc_to_key else np.int64(-1)
        for nid in cells_df["nuc_id"].tolist()
    ]

    targets = cells_df[
        (cells_df["dendrite_proofread"])
        & (cells_df["split_role"].isin(["discovery", "holdout"]))
        & (cells_df["pt_root_id_v661"] > 0)
    ].copy()
    _log(
        f"Streaming {len(targets)} proofread 3D meshworks from AWS S3 (discovery + holdout, 4 bounded I/O threads)..."
    )

    def _download_one(s3_key: str) -> bytes:
        for attempt in range(3):
            try:
                r = requests.get(S3_BOSSDB_BASE + s3_key, timeout=45)
                r.raise_for_status()
                return r.content
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(0.5 * (attempt + 1))
        return b""

    morph_by_nuc: dict[int, dict[str, Any]] = {}
    all_branches: list[dict[str, Any]] = []
    syn_chunks: list[pd.DataFrame] = []

    rows_list = list(targets.itertuples(index=False))
    batch_size = 16
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for b0 in range(0, len(rows_list), batch_size):
            batch = rows_list[b0 : b0 + batch_size]
            futs = [
                pool.submit(_download_one, nuc_to_key[int(r.nuc_id)][1]) for r in batch
            ]
            for row, fut in zip(batch, futs):
                blob = fut.result()
                nid = int(row.nuc_id)
                morph, brs, syn_part = _parse_single_neuron_meshwork(
                    h5_bytes=blob,
                    post_nuc_id=nid,
                    post_cell_type=str(row.cell_type),
                    post_visual_area=str(row.visual_area),
                    post_broad_type=str(row.broad_type),
                    syn_ids_v1412=syn_ids_v1412,
                    pre_nucs_v1412=pre_nucs_v1412,
                    root661_to_nuc=root661_to_nuc,
                )
                del blob
                morph_by_nuc[nid] = morph
                all_branches.extend(brs)
                if len(syn_part) > 0:
                    syn_chunks.append(syn_part)
            gc.collect()
            done = min(len(rows_list), b0 + batch_size)
            if done % 160 == 0 or done == len(rows_list):
                _log(
                    f"  Parsed {done}/{len(rows_list)} proofread 3D skeletons ({time.time() - t0:.1f}s elapsed)..."
                )

    branches_df = pd.DataFrame(all_branches)
    del all_branches
    syn_df = pd.concat(syn_chunks, ignore_index=True) if syn_chunks else pd.DataFrame()
    del syn_chunks
    gc.collect()

    syn_df = enrich_synapses_with_v1412_ssa(session, syn_df)

    # Attach presynaptic attributes onto syn_df
    pre_lookup = cells_df.set_index("nuc_id")
    valid_pre = syn_df["pre_nuc_id"] > 0
    pre_ids_valid = syn_df.loc[valid_pre, "pre_nuc_id"]
    syn_df["pre_broad_type"] = "external_or_unassigned"
    syn_df["pre_cell_type"] = "external_or_unassigned"
    syn_df["pre_visual_area"] = "external_or_unassigned"
    syn_df["pre_axon_proofread"] = False

    syn_df.loc[valid_pre, "pre_broad_type"] = (
        pre_ids_valid.map(pre_lookup["broad_type"]).fillna("unknown").to_numpy()
    )
    syn_df.loc[valid_pre, "pre_cell_type"] = (
        pre_ids_valid.map(pre_lookup["cell_type"]).fillna("unknown").to_numpy()
    )
    syn_df.loc[valid_pre, "pre_visual_area"] = (
        pre_ids_valid.map(pre_lookup["visual_area"]).fillna("unknown").to_numpy()
    )
    syn_df.loc[valid_pre, "pre_axon_proofread"] = (
        pre_ids_valid.map(pre_lookup["axon_proofread"])
        .fillna(False)
        .astype(bool)
        .to_numpy()
    )

    syn_df["nearest_shaft_syn_branch_dist_um"] = (
        _compute_nearest_shaft_distance_along_branch(syn_df)
    )

    # Compute multisynapse compound pair statistics across nucleated (pre_nuc_id, post_nuc_id) pairs
    syn_df["multisynapse_group_id"] = np.int32(0)
    syn_df["pair_synapse_count"] = np.int16(1)
    syn_df["pair_n_distinct_branches"] = np.int16(1)
    syn_df["pair_n_distinct_compartments"] = np.int16(1)

    nuc_syn = syn_df.loc[
        valid_pre, ["pre_nuc_id", "post_nuc_id", "branch_id", "compartment"]
    ]
    if len(nuc_syn) > 0:
        pair_stats = nuc_syn.groupby(["pre_nuc_id", "post_nuc_id"], as_index=False).agg(
            pair_synapse_count=("branch_id", "count"),
            pair_n_distinct_branches=("branch_id", "nunique"),
            pair_n_distinct_compartments=("compartment", "nunique"),
        )
        multi_mask = pair_stats["pair_synapse_count"] >= 2
        pair_stats["multisynapse_group_id"] = np.int32(0)
        pair_stats.loc[multi_mask, "multisynapse_group_id"] = np.arange(
            1, int(multi_mask.sum()) + 1, dtype=np.int32
        )
        pair_stats["pair_synapse_count"] = pair_stats["pair_synapse_count"].astype(
            np.int16
        )
        pair_stats["pair_n_distinct_branches"] = pair_stats[
            "pair_n_distinct_branches"
        ].astype(np.int16)
        pair_stats["pair_n_distinct_compartments"] = pair_stats[
            "pair_n_distinct_compartments"
        ].astype(np.int16)

        merged_pairs = syn_df.loc[valid_pre, ["pre_nuc_id", "post_nuc_id"]].merge(
            pair_stats,
            on=["pre_nuc_id", "post_nuc_id"],
            how="left",
        )
        for col in (
            "multisynapse_group_id",
            "pair_synapse_count",
            "pair_n_distinct_branches",
            "pair_n_distinct_compartments",
        ):
            syn_df.loc[valid_pre, col] = merged_pairs[col].to_numpy()
        del pair_stats, merged_pairs

    # Roll up exact branchlet synapse counts onto branches_df
    syn_df["_is_spine"] = (syn_df["spine_vs_shaft"] == "spine").astype(np.int32)
    syn_df["_is_shaft"] = (syn_df["spine_vs_shaft"] == "shaft").astype(np.int32)
    syn_df["_is_f5_sp"] = (
        (syn_df["spine_vs_shaft"] == "spine") & (syn_df["fork_distance_um"] < 5.0)
    ).astype(np.int32)
    syn_df["_is_f5_sh"] = (
        (syn_df["spine_vs_shaft"] == "shaft") & (syn_df["fork_distance_um"] < 5.0)
    ).astype(np.int32)
    syn_df["_is_nuc_exc"] = (syn_df["pre_broad_type"] == "excitatory").astype(np.int32)
    syn_df["_is_nuc_inh"] = (syn_df["pre_broad_type"] == "inhibitory").astype(np.int32)
    syn_df["_cleft_i64"] = syn_df["cleft_size"].astype(np.int64)
    syn_df["_sh_cleft"] = np.where(
        syn_df["spine_vs_shaft"] == "shaft", syn_df["_cleft_i64"], 0
    )

    br_agg = syn_df.groupby(["post_nuc_id", "branch_id"], as_index=False).agg(
        n_total_syn=("synapse_id", "count"),
        n_spine_syn=("_is_spine", "sum"),
        n_shaft_syn=("_is_shaft", "sum"),
        n_fork5_spine_syn=("_is_f5_sp", "sum"),
        n_fork5_shaft_syn=("_is_f5_sh", "sum"),
        n_nucleated_exc_syn=("_is_nuc_exc", "sum"),
        n_nucleated_inh_syn=("_is_nuc_inh", "sum"),
        sum_cleft_size=("_cleft_i64", "sum"),
        sum_shaft_cleft_size=("_sh_cleft", "sum"),
    )
    branches_df = branches_df.merge(br_agg, on=["post_nuc_id", "branch_id"], how="left")
    for c_i32 in (
        "n_total_syn",
        "n_spine_syn",
        "n_shaft_syn",
        "n_fork5_spine_syn",
        "n_fork5_shaft_syn",
        "n_nucleated_exc_syn",
        "n_nucleated_inh_syn",
    ):
        branches_df[c_i32] = branches_df[c_i32].fillna(0).astype(np.int32)
    for c_i64 in ("sum_cleft_size", "sum_shaft_cleft_size"):
        branches_df[c_i64] = branches_df[c_i64].fillna(0).astype(np.int64)

    # Roll up per-neuron morphology & synapse totals onto cells_df
    cell_syn_agg = syn_df.groupby("post_nuc_id", as_index=False).agg(
        n_total_input_syn=("synapse_id", "count"),
        n_nucleated_input_syn=("pre_nuc_id", lambda s: int((s > 0).sum())),
        n_spine_syn=("_is_spine", "sum"),
        n_shaft_syn=("_is_shaft", "sum"),
        n_soma_syn=("spine_vs_shaft", lambda s: int((s == "soma").sum())),
        n_ais_syn=("spine_vs_shaft", lambda s: int((s == "ais").sum())),
    )
    syn_df = syn_df.drop(
        columns=[
            "_is_spine",
            "_is_shaft",
            "_is_f5_sp",
            "_is_f5_sh",
            "_is_nuc_exc",
            "_is_nuc_inh",
            "_cleft_i64",
            "_sh_cleft",
        ]
    )

    morph_rows = [
        {"nuc_id": np.int32(nid), **vals} for nid, vals in morph_by_nuc.items()
    ]
    morph_df = pd.DataFrame(morph_rows)
    cells_df = cells_df.merge(morph_df, on="nuc_id", how="left").merge(
        cell_syn_agg.rename(columns={"post_nuc_id": "nuc_id"}),
        on="nuc_id",
        how="left",
    )
    for mcol in (
        "total_dendritic_length_um",
        "apical_length_um",
        "basal_length_um",
        "ais_length_um",
    ):
        cells_df[mcol] = cells_df[mcol].fillna(0.0).astype(np.float32)
    for icol in (
        "n_branches",
        "n_total_input_syn",
        "n_nucleated_input_syn",
        "n_spine_syn",
        "n_shaft_syn",
        "n_soma_syn",
        "n_ais_syn",
    ):
        cells_df[icol] = cells_df[icol].fillna(0).astype(np.int32)
    cells_df["frac_spine_syn"] = np.where(
        cells_df["n_total_input_syn"] > 0,
        cells_df["n_spine_syn"] / np.maximum(cells_df["n_total_input_syn"], 1),
        0.0,
    ).astype(np.float32)

    return cells_df, branches_df, syn_df


def _deconvolve_ar1_nonneg(dff: np.ndarray, gamma: float = 0.82) -> np.ndarray:
    """Return fast non-negative AR(1) calcium impulse proxy max(0, dff[t] - gamma * dff[t-1]) for (T, U) float32 array."""
    imp = np.empty_like(dff, dtype=np.float32)
    imp[0] = np.maximum(0.0, dff[0])
    imp[1:] = np.maximum(0.0, dff[1:] - gamma * dff[:-1])
    return imp


def stream_living_2p_scans(
    session: requests.Session,
    cells_df: pd.DataFrame,
    relevant_nucs: set[int],
    edge_pairs_df: pd.DataFrame,
) -> tuple[dict[str, dict[str, Any]], pd.DataFrame]:
    """Stream 3 coregistered DANDI:000402 living 2P + behavior/pupil/eye-saccade scans and compute single-trial pair correlations."""
    _log(
        f"Stage 5/5: Streaming {len(LIVE_SCANS)} living DANDI:000402 multi-plane 2P scans..."
    )
    scan_bundles: dict[str, dict[str, Any]] = {}
    live_pair_rows: list[pd.DataFrame] = []

    f0 = 10_000  # 16 * 625 exact HDF5 chunk boundary
    f1 = 22_500  # 36 * 625 exact HDF5 chunk boundary (12,500 frames = 33.1 minutes)
    n_t = f1 - f0

    for ses_id, scn_id in LIVE_SCANS:
        tag = f"ses{ses_id}_scan{scn_id}"
        sub_cells = cells_df[
            (cells_df["scan_session"] == ses_id)
            & (cells_df["scan_idx"] == scn_id)
            & (cells_df["unit_id"] > 0)
            & (cells_df["nuc_id"].isin(relevant_nucs))
        ][["nuc_id", "unit_id", "split_role"]].drop_duplicates("unit_id")
        if len(sub_cells) == 0:
            continue

        r_meta = session.get(
            DANDI_000402_ASSETS_URL,
            params={"path": f"sub-17797/sub-17797_ses-{ses_id}-scan-{scn_id}"},
            timeout=25,
        ).json()
        if not r_meta.get("results"):
            continue
        asset_id = r_meta["results"][0]["asset_id"]
        asset_info = session.get(
            f"https://api.dandiarchive.org/api/assets/{asset_id}/", timeout=25
        ).json()
        s3_urls = [
            u for u in asset_info.get("contentUrl", []) if "amazonaws" in u or "s3" in u
        ]
        if not s3_urls:
            continue
        s3_url = s3_urls[0]

        t_scan = time.time()
        with h5py.File(remfile.File(s3_url), "r") as f:
            ts_full = f["processing/ophys/Fluorescence/RoiResponseSeries1/timestamps"][
                :
            ]
            f_end = min(len(ts_full), f1)
            f_start = min(f0, max(0, f_end - n_t))
            ts = ts_full[f_start:f_end].astype(np.float64)
            t_len = len(ts)
            t_min, t_max = float(ts[0]), float(ts[-1])

            # Extract stimulus intervals overlapping [t_min, t_max]
            iv_rows: list[dict[str, Any]] = []
            for iv_name in ("Clip", "Monet2", "Trippy"):
                if iv_name not in f["intervals"]:
                    continue
                grp = f[f"intervals/{iv_name}"]
                st_arr = grp["start_time"][:]
                sp_arr = grp["stop_time"][:]
                ch_arr = (
                    grp["condition_hash"][:]
                    if "condition_hash" in grp
                    else np.array([b""] * len(st_arr))
                )
                mv_arr = (
                    grp["short_movie_name"][:]
                    if "short_movie_name" in grp
                    else np.array([b""] * len(st_arr))
                )
                for k in range(len(st_arr)):
                    if sp_arr[k] < t_min or st_arr[k] > t_max:
                        continue
                    sf = int(np.clip(np.searchsorted(ts, st_arr[k]), 0, t_len - 1))
                    ef = int(np.clip(np.searchsorted(ts, sp_arr[k]), sf + 1, t_len))
                    ch_val = (
                        ch_arr[k].decode("utf-8", errors="replace")
                        if isinstance(ch_arr[k], (bytes, np.bytes_))
                        else str(ch_arr[k])
                    )
                    mv_val = (
                        mv_arr[k].decode("utf-8", errors="replace")
                        if isinstance(mv_arr[k], (bytes, np.bytes_))
                        else str(mv_arr[k])
                    )
                    iv_rows.append(
                        {
                            "stimulus_type": iv_name,
                            "condition_hash": ch_val,
                            "short_movie_name": mv_val,
                            "start_time_sec": float(st_arr[k]),
                            "stop_time_sec": float(sp_arr[k]),
                            "start_frame": np.int32(sf),
                            "stop_frame": np.int32(ef),
                        }
                    )
            intervals_df = pd.DataFrame(iv_rows)

            # Behavior: treadmill, pupil major radius, and 2D eye position -> saccade eye_speed
            def _interp_1d(ts_ds, val_ds) -> np.ndarray:
                n_b = len(ts_ds)
                t0_b = float(ts_ds[0])
                t1_b = float(ts_ds[-1])
                rate_est = (n_b - 1) / max(t1_b - t0_b, 1.0)
                i_lo = max(0, int((t_min - t0_b) * rate_est) - 5000)
                i_hi = min(n_b, int((t_max - t0_b) * rate_est) + 5000)
                bt = ts_ds[i_lo:i_hi]
                bv = val_ds[i_lo:i_hi]
                valid = np.isfinite(bt) & np.isfinite(bv)
                if np.sum(valid) < 10:
                    return np.zeros(t_len, dtype=np.float32)
                return np.interp(ts, bt[valid], bv[valid]).astype(np.float32)

            treadmill = _interp_1d(
                f["acquisition/treadmill_velocity/timestamps"],
                f["acquisition/treadmill_velocity/data"],
            )
            pupil = _interp_1d(
                f["acquisition/PupilTracking/pupil_major_radius/timestamps"],
                f["acquisition/PupilTracking/pupil_major_radius/data"],
            )
            eye_ts_ds = f["acquisition/EyeTracking/eye_position/timestamps"]
            eye_xy_ds = f["acquisition/EyeTracking/eye_position/data"]
            n_e = len(eye_ts_ds)
            e0, e1 = float(eye_ts_ds[0]), float(eye_ts_ds[-1])
            erate = (n_e - 1) / max(e1 - e0, 1.0)
            elo = max(0, int((t_min - e0) * erate) - 5000)
            ehi = min(n_e, int((t_max - e0) * erate) + 5000)
            et = eye_ts_ds[elo:ehi]
            exy = eye_xy_ds[elo:ehi]
            v_e = np.isfinite(et) & np.all(np.isfinite(exy), axis=1)
            if np.sum(v_e) >= 10:
                eye_x = np.interp(ts, et[v_e], exy[v_e, 0]).astype(np.float32)
                eye_y = np.interp(ts, et[v_e], exy[v_e, 1]).astype(np.float32)
            else:
                eye_x = np.zeros(t_len, dtype=np.float32)
                eye_y = np.zeros(t_len, dtype=np.float32)
            dt_arr = np.maximum(np.gradient(ts), 0.05).astype(np.float32)
            eye_speed = (
                np.hypot(np.gradient(eye_x), np.gradient(eye_y)) / dt_arr
            ).astype(np.float32)

            # Map cumulative 1-based unit_id across all available PlaneSegmentation1..K planes
            uid_to_nuc = dict(
                zip(sub_cells["unit_id"].astype(int), sub_cells["nuc_id"].astype(int))
            )
            plane_plans: list[tuple[int, list[tuple[int, int]]]] = []
            cum_offset = 0
            for p_idx in range(1, 17):
                ps_path = (
                    f"processing/ophys/ImageSegmentation/PlaneSegmentation{p_idx}/id"
                )
                rr_path = f"processing/ophys/Fluorescence/RoiResponseSeries{p_idx}/data"
                if ps_path not in f or rr_path not in f:
                    break
                ps_ids = f[ps_path][:]
                global_uids = cum_offset + ps_ids.astype(np.int64)
                cum_offset += len(ps_ids)
                wanted = [
                    (col_i, uid_to_nuc[int(guid)])
                    for col_i, guid in enumerate(global_uids)
                    if int(guid) in uid_to_nuc
                ]
                if wanted:
                    plane_plans.append((p_idx, wanted))

        # Read the 8 planes concurrently across 4 HTTP threads by 46-column chunk blocks
        def _fetch_plane(
            plan_item: tuple[int, list[tuple[int, int]]],
        ) -> tuple[np.ndarray, np.ndarray]:
            p_idx, wanted = plan_item
            col_indices = np.array([w[0] for w in wanted], dtype=np.int32)
            nucs_p = np.array([w[1] for w in wanted], dtype=np.int32)
            traces_p = np.empty((t_len, len(wanted)), dtype=np.float32)
            with h5py.File(remfile.File(s3_url), "r") as fp:
                ds = fp[f"processing/ophys/Fluorescence/RoiResponseSeries{p_idx}/data"]
                c_block = ds.chunks[1] if ds.chunks is not None else 46
                block_ids = col_indices // c_block
                for bid in np.unique(block_ids):
                    c_lo = int(bid * c_block)
                    c_hi = min(ds.shape[1], int((bid + 1) * c_block))
                    slab = ds[f_start:f_end, c_lo:c_hi]
                    mask_b = block_ids == bid
                    local_cols = col_indices[mask_b] - c_lo
                    traces_p[:, mask_b] = np.nan_to_num(slab[:, local_cols], nan=0.0)
            # Common-mode rank-1 background subtraction + baseline normalization without clipping negative dips
            p20 = np.percentile(traces_p, 20.0, axis=0, keepdims=True)
            scale = np.maximum(
                np.percentile(traces_p, 80.0, axis=0, keepdims=True) - p20, 1e-3
            )
            norm_p = (traces_p - p20) / scale
            cm = np.median(norm_p, axis=1, keepdims=True)
            cm_z = cm - np.mean(cm)
            cm_denom = float(np.sum(cm_z * cm_z))
            if cm_denom > 1e-6:
                beta = np.maximum(0.0, (cm_z.T @ norm_p) / cm_denom)
                norm_p = norm_p - cm_z @ beta
            return nucs_p, norm_p

        nucs_parts: list[np.ndarray] = []
        dff_parts: list[np.ndarray] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for nucs_p, norm_p in pool.map(_fetch_plane, plane_plans):
                nucs_parts.append(nucs_p)
                dff_parts.append(norm_p)

        if not nucs_parts:
            continue
        scan_nucs = np.concatenate(nucs_parts)
        dff_mat = np.concatenate(dff_parts, axis=1)
        # Deduplicate if any nuc_id matched 2 ROIs
        _, uniq_idx = np.unique(scan_nucs, return_index=True)
        uniq_idx = np.sort(uniq_idx)
        scan_nucs = scan_nucs[uniq_idx]
        dff_mat = dff_mat[:, uniq_idx]
        deconv_mat = _deconvolve_ar1_nonneg(dff_mat)

        # Compute single-trial living pairwise metrics for directed edges present in this scan
        nuc_to_col = {int(n): idx for idx, n in enumerate(scan_nucs)}
        scan_edges = edge_pairs_df[
            edge_pairs_df["pre_nuc_id"].isin(nuc_to_col)
            & edge_pairs_df["post_nuc_id"].isin(nuc_to_col)
        ][["pre_nuc_id", "post_nuc_id"]].drop_duplicates()

        if len(scan_edges) > 0:
            u_cols = np.array(
                [nuc_to_col[int(x)] for x in scan_edges["pre_nuc_id"]], dtype=np.int32
            )
            v_cols = np.array(
                [nuc_to_col[int(x)] for x in scan_edges["post_nuc_id"]], dtype=np.int32
            )

            def _pair_corr_subset(mat_sub: np.ndarray) -> np.ndarray:
                if mat_sub.shape[0] < 25:
                    return np.full(len(u_cols), np.nan, dtype=np.float32)
                mz = mat_sub - np.mean(mat_sub, axis=0, keepdims=True)
                ms = np.linalg.norm(mz, axis=0, keepdims=True)
                mz = np.divide(mz, np.maximum(ms, 1e-8))
                return np.einsum("ti,ti->i", mz[:, u_cols], mz[:, v_cols]).astype(
                    np.float32
                )

            live_raw = _pair_corr_subset(dff_mat)

            # Behavior-partialed correlation (partialling treadmill, pupil, eye_speed)
            X_beh = np.column_stack(
                [
                    np.ones(t_len, dtype=np.float32),
                    np.abs(treadmill),
                    pupil,
                    eye_speed,
                ]
            )
            coef, _, _, _ = np.linalg.lstsq(X_beh, dff_mat, rcond=None)
            resid_beh = dff_mat - X_beh @ coef
            live_beh_part = _pair_corr_subset(resid_beh)
            del resid_beh

            run_mask = np.abs(treadmill) > 1.0
            live_run = _pair_corr_subset(dff_mat[run_mask])
            live_stat = _pair_corr_subset(dff_mat[~run_mask])

            pup_med = float(np.median(pupil))
            live_hi_pup = _pair_corr_subset(dff_mat[pupil >= pup_med])
            live_lo_pup = _pair_corr_subset(dff_mat[pupil < pup_med])

            # Movie-cut surprise onset (first 4 frames = ~0.63s after each Clip start) vs steady movie frames
            onset_mask = np.zeros(t_len, dtype=bool)
            steady_mask = np.zeros(t_len, dtype=bool)
            noise_resid_chunks: list[np.ndarray] = []
            clip_ivs = intervals_df[intervals_df["stimulus_type"] == "Clip"]
            for row in clip_ivs.itertuples(index=False):
                sf = int(row.start_frame)
                ef = int(row.stop_frame)
                if ef - sf >= 8:
                    onset_mask[sf : min(ef, sf + 4)] = True
                    steady_mask[sf + 4 : ef] = True
            live_onset = _pair_corr_subset(dff_mat[onset_mask])
            live_steady = _pair_corr_subset(dff_mat[steady_mask])

            # Repeated Oracle Clip trial-to-trial noise correlation (subtracting exact condition_hash mean trajectory!)
            for _, grp in clip_ivs.groupby("condition_hash"):
                if len(grp) < 2:
                    continue
                min_dur = int((grp["stop_frame"] - grp["start_frame"]).min())
                if min_dur < 10:
                    continue
                trials = np.stack(
                    [
                        dff_mat[int(r.start_frame) : int(r.start_frame) + min_dur]
                        for r in grp.itertuples(index=False)
                    ],
                    axis=0,
                )
                trials_resid = trials - np.mean(trials, axis=0, keepdims=True)
                noise_resid_chunks.append(trials_resid.reshape(-1, dff_mat.shape[1]))
            if noise_resid_chunks:
                live_noise = _pair_corr_subset(
                    np.concatenate(noise_resid_chunks, axis=0)
                )
            else:
                live_noise = np.full(len(u_cols), np.nan, dtype=np.float32)
            del noise_resid_chunks

            live_pair_rows.append(
                pd.DataFrame(
                    {
                        "pre_nuc_id": scan_edges["pre_nuc_id"].to_numpy(dtype=np.int32),
                        "post_nuc_id": scan_edges["post_nuc_id"].to_numpy(
                            dtype=np.int32
                        ),
                        "live_trace_corr": live_raw,
                        "live_beh_partial_corr": live_beh_part,
                        "live_oracle_noise_corr": live_noise,
                        "live_corr_running": live_run,
                        "live_corr_stationary": live_stat,
                        "live_corr_high_pupil": live_hi_pup,
                        "live_corr_low_pupil": live_lo_pup,
                        "live_corr_clip_onset": live_onset,
                        "live_corr_clip_steady": live_steady,
                    }
                )
            )

        scan_bundles[tag] = {
            "nuc_ids": scan_nucs,
            "timestamps_sec": ts.astype(np.float32),
            "dff": np.clip(dff_mat, -20.0, 40.0).astype(np.float16),
            "deconv": np.clip(deconv_mat, 0.0, 40.0).astype(np.float16),
            "treadmill_cm_s": treadmill,
            "pupil_radius": pupil,
            "eye_x": eye_x,
            "eye_y": eye_y,
            "eye_speed": eye_speed,
            "intervals_df": intervals_df,
        }
        del dff_mat, deconv_mat
        gc.collect()
        _log(
            f"  Streamed {tag}: {len(scan_nucs)} coregistered units x {t_len} frames in {time.time() - t_scan:.1f}s."
        )

    live_pairs_df = (
        pd.concat(live_pair_rows, ignore_index=True).drop_duplicates(
            ["pre_nuc_id", "post_nuc_id"]
        )
        if live_pair_rows
        else pd.DataFrame(
            columns=[
                "pre_nuc_id",
                "post_nuc_id",
                "live_trace_corr",
                "live_beh_partial_corr",
                "live_oracle_noise_corr",
                "live_corr_running",
                "live_corr_stationary",
                "live_corr_high_pupil",
                "live_corr_low_pupil",
                "live_corr_clip_onset",
                "live_corr_clip_steady",
            ]
        )
    )
    return scan_bundles, live_pairs_df


def _circular_diff_deg(a: np.ndarray, b: np.ndarray, period: float) -> np.ndarray:
    """Return absolute circular angle difference in [0, period/2] degrees preserving NaNs."""
    diff = np.abs(a - b) % period
    diff = np.minimum(diff, period - diff)
    return diff.astype(np.float32)


def assemble_directed_edges(
    agg_v1412_edges: pd.DataFrame,
    syn_df: pd.DataFrame,
    cells_df: pd.DataFrame,
    movie_bundle: dict[str, Any],
    edge_func_df: pd.DataFrame,
    live_pairs_df: pd.DataFrame,
) -> pd.DataFrame:
    """Combine v1412 graph, subcellular proofread synapse rollups, Ding 2025 tuning, 4999-frame lead-lag, and live 2P correlations."""
    _log(
        "Assembling unified directed edges table with subcellular compartments and multi-lag correlations..."
    )
    nuc_syn = syn_df[syn_df["pre_nuc_id"] > 0].copy()
    nuc_syn["_cleft_f"] = nuc_syn["cleft_size"].astype(np.float64)
    nuc_syn["_is_sp"] = (nuc_syn["spine_vs_shaft"] == "spine").astype(np.float32)
    for comp_key, col_tag in [
        ("AIS", "_c_ais"),
        ("soma", "_c_soma"),
        ("basal", "_c_basal"),
        ("apical_trunk", "_c_trunk"),
        ("apical_oblique", "_c_oblique"),
        ("apical_tuft", "_c_tuft"),
    ]:
        nuc_syn[col_tag] = (nuc_syn["compartment"] == comp_key).astype(np.int16)

    sub_agg = nuc_syn.groupby(["pre_nuc_id", "post_nuc_id"], as_index=False).agg(
        sub_n_syn=("synapse_id", "count"),
        sub_sum_cleft=("cleft_size", "sum"),
        sub_mean_cleft=("_cleft_f", "mean"),
        sub_max_cleft=("cleft_size", "max"),
        sub_std_cleft=("_cleft_f", "std"),
        n_distinct_branches=("branch_id", "nunique"),
        n_distinct_compartments=("compartment", "nunique"),
        n_syn_ais=("_c_ais", "sum"),
        n_syn_soma=("_c_soma", "sum"),
        n_syn_basal=("_c_basal", "sum"),
        n_syn_apical_trunk=("_c_trunk", "sum"),
        n_syn_apical_oblique=("_c_oblique", "sum"),
        n_syn_apical_tuft=("_c_tuft", "sum"),
        frac_spine=("_is_sp", "mean"),
        mean_soma_distance_um=("soma_distance_um", "mean"),
        min_soma_distance_um=("soma_distance_um", "min"),
        min_fork_distance_um=("fork_distance_um", "min"),
    )
    del nuc_syn
    gc.collect()

    edges = agg_v1412_edges.merge(
        sub_agg, on=["pre_nuc_id", "post_nuc_id"], how="outer"
    )
    del sub_agg

    # Prefer exact subcellular counts on dendrite-proofread postsynaptic cells when present, otherwise v1412 graph counts
    has_sub = edges["sub_n_syn"].notna()
    edges["n_synapses"] = np.where(
        edges["n_synapses"].notna(),
        np.maximum(edges["n_synapses"].fillna(0), edges["sub_n_syn"].fillna(0)),
        edges["sub_n_syn"],
    ).astype(np.int32)
    edges["sum_cleft_size"] = np.where(
        edges["sum_cleft_size"].notna(),
        np.maximum(edges["sum_cleft_size"].fillna(0), edges["sub_sum_cleft"].fillna(0)),
        edges["sub_sum_cleft"],
    ).astype(np.int64)
    edges["mean_cleft_size"] = np.where(
        has_sub, edges["sub_mean_cleft"], edges["mean_cleft_size"]
    ).astype(np.float32)
    edges["max_cleft_size"] = np.nan_to_num(
        np.where(has_sub, edges["sub_max_cleft"], edges["max_cleft_size"]),
        nan=0.0,
    ).astype(np.int32)
    edges["std_cleft_size"] = np.where(
        has_sub, edges["sub_std_cleft"].fillna(0.0), edges["std_cleft_size"].fillna(0.0)
    ).astype(np.float32)
    edges["cv_cleft_size"] = np.where(
        (edges["n_synapses"] >= 2) & (edges["mean_cleft_size"] > 0),
        edges["std_cleft_size"] / np.maximum(edges["mean_cleft_size"], 1e-6),
        np.nan,
    ).astype(np.float32)

    for c_i16 in (
        "n_distinct_branches",
        "n_distinct_compartments",
        "n_syn_ais",
        "n_syn_soma",
        "n_syn_basal",
        "n_syn_apical_trunk",
        "n_syn_apical_oblique",
        "n_syn_apical_tuft",
    ):
        edges[c_i16] = edges[c_i16].fillna(0).astype(np.int16)
    for c_f32 in (
        "frac_spine",
        "mean_soma_distance_um",
        "min_soma_distance_um",
        "min_fork_distance_um",
    ):
        edges[c_f32] = edges[c_f32].astype(np.float32)
    edges = edges.drop(
        columns=[
            "sub_n_syn",
            "sub_sum_cleft",
            "sub_mean_cleft",
            "sub_max_cleft",
            "sub_std_cleft",
        ]
    )

    # Attach pre and post metadata
    lookup = cells_df.set_index("nuc_id")
    pre_s = edges["pre_nuc_id"]
    post_s = edges["post_nuc_id"]
    for attr in ("broad_type", "cell_type", "mtype", "cortical_layer", "visual_area"):
        edges[f"pre_{attr}"] = pre_s.map(lookup[attr]).fillna("unknown").astype(str)
        edges[f"post_{attr}"] = post_s.map(lookup[attr]).fillna("unknown").astype(str)
    edges["pre_axon_proofread"] = (
        pre_s.map(lookup["axon_proofread"]).fillna(False).astype(bool)
    )
    edges["post_dendrite_proofread"] = (
        post_s.map(lookup["dendrite_proofread"]).fillna(False).astype(bool)
    )
    edges["post_split_role"] = (
        post_s.map(lookup["split_role"]).fillna("guard").astype(str)
    )
    edges = edges[edges["post_split_role"].isin(["discovery", "holdout"])].reset_index(
        drop=True
    )

    pre_s = edges["pre_nuc_id"]
    post_s = edges["post_nuc_id"]
    dx = post_s.map(lookup["em_x_um"]).to_numpy(dtype=np.float32) - pre_s.map(
        lookup["em_x_um"]
    ).to_numpy(dtype=np.float32)
    dy = post_s.map(lookup["em_depth_y_um"]).to_numpy(dtype=np.float32) - pre_s.map(
        lookup["em_depth_y_um"]
    ).to_numpy(dtype=np.float32)
    dz = post_s.map(lookup["em_z_um"]).to_numpy(dtype=np.float32) - pre_s.map(
        lookup["em_z_um"]
    ).to_numpy(dtype=np.float32)
    edges["soma_dist_3d_um"] = np.sqrt(dx * dx + dy * dy + dz * dz).astype(np.float32)
    edges["lateral_dist_xz_um"] = np.hypot(dx, dz).astype(np.float32)
    edges["vertical_dy_um"] = dy.astype(np.float32)

    pre_has_2p = pre_s.map(lookup["has_2p_match"]).fillna(False).to_numpy(dtype=bool)
    post_has_2p = post_s.map(lookup["has_2p_match"]).fillna(False).to_numpy(dtype=bool)
    edges["both_2p_matched"] = pre_has_2p & post_has_2p
    pre_ses = pre_s.map(lookup["scan_session"]).fillna(-1).to_numpy(dtype=np.int16)
    post_ses = post_s.map(lookup["scan_session"]).fillna(-2).to_numpy(dtype=np.int16)
    pre_scn = pre_s.map(lookup["scan_idx"]).fillna(-1).to_numpy(dtype=np.int16)
    post_scn = post_s.map(lookup["scan_idx"]).fillna(-2).to_numpy(dtype=np.int16)
    edges["same_2p_scan"] = (
        (pre_ses > 0) & (pre_ses == post_ses) & (pre_scn == post_scn)
    )

    # Merge Ding 2025 functional edge properties
    edges = edges.merge(edge_func_df, on=["pre_nuc_id", "post_nuc_id"], how="left")
    edges = edges.rename(
        columns={
            "in_silico_sig_corr_cvt": "in_silico_sig_corr",
            "readout_similarity_cvt": "readout_cos_sim",
            "readout_location_distance_cvt": "rf_dist_cvt",
            "readout_location_distance_sta": "rf_dist_sta_deg",
            "delta_ori_iv": "delta_ori_in_vivo_deg",
            "delta_ori_cvt_monet_full": "delta_ori_digital_twin_deg",
        }
    )
    # Fill delta_ori / delta_dir directly from node tuning whenever missing
    pre_ori_dt = pre_s.map(lookup["pref_ori_digital_twin_deg"]).to_numpy(
        dtype=np.float32
    )
    post_ori_dt = post_s.map(lookup["pref_ori_digital_twin_deg"]).to_numpy(
        dtype=np.float32
    )
    calc_dori = _circular_diff_deg(pre_ori_dt, post_ori_dt, 180.0)
    edges["delta_ori_digital_twin_deg"] = (
        edges["delta_ori_digital_twin_deg"]
        .fillna(pd.Series(calc_dori, index=edges.index))
        .astype(np.float32)
    )

    pre_dir_dt = pre_s.map(lookup["pref_dir_digital_twin_deg"]).to_numpy(
        dtype=np.float32
    )
    post_dir_dt = post_s.map(lookup["pref_dir_digital_twin_deg"]).to_numpy(
        dtype=np.float32
    )
    edges["delta_dir_digital_twin_deg"] = _circular_diff_deg(
        pre_dir_dt, post_dir_dt, 360.0
    )

    # Compute exact 4,999-frame shared-movie zero-lag & [-2..+2] lead-lag correlations (~158.7 ms / frame)
    u_mrow = pre_s.map(lookup["global_movie_row"]).fillna(-1).to_numpy(dtype=np.int32)
    v_mrow = post_s.map(lookup["global_movie_row"]).fillna(-1).to_numpy(dtype=np.int32)
    both_m = np.flatnonzero((u_mrow >= 0) & (v_mrow >= 0))

    n_e = len(edges)
    c_m2 = np.full(n_e, np.nan, dtype=np.float32)
    c_m1 = np.full(n_e, np.nan, dtype=np.float32)
    c_0 = np.full(n_e, np.nan, dtype=np.float32)
    c_p1 = np.full(n_e, np.nan, dtype=np.float32)
    c_p2 = np.full(n_e, np.nan, dtype=np.float32)

    if both_m.size > 0:
        z_mat = movie_bundle["in_silico_z"]  # (12894, 4999) float16 standardized
        t_tot = z_mat.shape[1]
        chunk_sz = 16_384
        for s in range(0, both_m.size, chunk_sz):
            idx_c = both_m[s : s + chunk_sz]
            u_z = z_mat[u_mrow[idx_c]].astype(np.float32)
            v_z = z_mat[v_mrow[idx_c]].astype(np.float32)
            c_0[idx_c] = np.einsum("ij,ij->i", u_z, v_z) / t_tot
            # Positive lag +k: pre(t) leads post(t + k) -> corr(u_z[:, :-k], v_z[:, k:])
            c_p1[idx_c] = np.einsum("ij,ij->i", u_z[:, :-1], v_z[:, 1:]) / (t_tot - 1)
            c_p2[idx_c] = np.einsum("ij,ij->i", u_z[:, :-2], v_z[:, 2:]) / (t_tot - 2)
            c_m1[idx_c] = np.einsum("ij,ij->i", u_z[:, 1:], v_z[:, :-1]) / (t_tot - 1)
            c_m2[idx_c] = np.einsum("ij,ij->i", u_z[:, 2:], v_z[:, :-2]) / (t_tot - 2)
            del u_z, v_z

    edges["movie_corr_zero"] = c_0
    edges["lag_corr_minus2"] = c_m2
    edges["lag_corr_minus1"] = c_m1
    edges["lag_corr_plus1"] = c_p1
    edges["lag_corr_plus2"] = c_p2
    edges["lead_lag_asymmetry"] = ((c_p1 + 0.5 * c_p2) - (c_m1 + 0.5 * c_m2)).astype(
        np.float32
    )

    lag_stack = np.column_stack([c_m2, c_m1, c_0, c_p1, c_p2])
    lag_ms_vals = np.array([-317.4, -158.7, 0.0, 158.7, 317.4], dtype=np.float32)
    valid_lag = np.all(np.isfinite(lag_stack), axis=1)
    peak_ms = np.full(n_e, np.nan, dtype=np.float32)
    if np.any(valid_lag):
        best_k = np.argmax(lag_stack[valid_lag], axis=1)
        peak_ms[valid_lag] = lag_ms_vals[best_k]
    edges["peak_lag_ms"] = peak_ms
    edges["in_silico_sig_corr"] = (
        edges["in_silico_sig_corr"]
        .fillna(pd.Series(c_0, index=edges.index))
        .astype(np.float32)
    )

    # Merge single-trial living DANDI:000402 pairwise correlations
    edges = edges.merge(live_pairs_df, on=["pre_nuc_id", "post_nuc_id"], how="left")
    for lcol in (
        "live_trace_corr",
        "live_beh_partial_corr",
        "live_oracle_noise_corr",
        "live_corr_running",
        "live_corr_stationary",
        "live_corr_high_pupil",
        "live_corr_low_pupil",
        "live_corr_clip_onset",
        "live_corr_clip_steady",
    ):
        edges[lcol] = edges[lcol].astype(np.float32)
    return edges


def write_clean_room_split(
    split_name: str,
    out_dir: Path,
    cells_df: pd.DataFrame,
    branches_df: pd.DataFrame,
    syn_df: pd.DataFrame,
    edges_df: pd.DataFrame,
    movie_bundle: dict[str, Any],
    scan_bundles: dict[str, dict[str, Any]],
    min_3d_sep_um: float,
) -> dict[str, Any]:
    """Materialize one clean-room split directory ('discovery' or 'holdout') with identical schema and zero postsynaptic overlap."""
    out_dir.mkdir(parents=True, exist_ok=True)
    scans_dir = out_dir / "2p_scans"
    stim_dir = out_dir / "2p_stimuli"
    scans_dir.mkdir(parents=True, exist_ok=True)
    stim_dir.mkdir(parents=True, exist_ok=True)

    post_neurons = cells_df[
        (cells_df["dendrite_proofread"]) & (cells_df["split_role"] == split_name)
    ].copy()
    post_nuc_set = set(post_neurons["nuc_id"].astype(int))

    split_branches = branches_df[
        branches_df["post_nuc_id"].isin(post_nuc_set)
    ].reset_index(drop=True)
    split_synapses = syn_df[syn_df["post_nuc_id"].isin(post_nuc_set)].reset_index(
        drop=True
    )
    split_edges = (
        edges_df[edges_df["post_split_role"] == split_name]
        .drop(columns=["post_split_role"])
        .reset_index(drop=True)
    )

    # Identify all functional neurons relevant to this split (postsynaptic targets + presynaptic partners)
    active_nucs = (
        set(post_neurons["nuc_id"].astype(int))
        | set(
            split_synapses.loc[split_synapses["pre_nuc_id"] > 0, "pre_nuc_id"].astype(
                int
            )
        )
        | set(split_edges["pre_nuc_id"].astype(int))
        | set(split_edges["post_nuc_id"].astype(int))
    )

    func_nucs_all = movie_bundle["func_nucs"]
    keep_m_mask = np.isin(func_nucs_all, np.fromiter(active_nucs, dtype=np.int32))
    keep_m_idx = np.flatnonzero(keep_m_mask)
    split_func_nucs = func_nucs_all[keep_m_idx]
    nuc_to_local_mrow = {int(nid): idx for idx, nid in enumerate(split_func_nucs)}

    np.savez_compressed(
        out_dir / "shared_movie_responses.npz",
        nuc_ids=split_func_nucs.astype(np.int32),
        dt_sec=movie_bundle["dt_sec"],
        in_silico_movie_resp=movie_bundle["in_silico_z"][keep_m_idx],
        oracle_in_vivo_mean_resp=movie_bundle["in_vivo_mean"][keep_m_idx],
    )

    neuron_cols = [
        "nuc_id",
        "pt_root_id_v1412",
        "pt_root_id_v661",
        "visual_area",
        "cortical_layer",
        "broad_type",
        "cell_type",
        "mtype",
        "baylor_fine_type",
        "dendrite_proofread",
        "axon_proofread",
        "dendrite_strategy",
        "axon_strategy",
        "em_x_um",
        "em_depth_y_um",
        "em_z_um",
        "split_proj_um",
        "nuc_volume_um3",
        "n_branches",
        "total_dendritic_length_um",
        "apical_length_um",
        "basal_length_um",
        "ais_length_um",
        "n_total_input_syn",
        "n_nucleated_input_syn",
        "n_spine_syn",
        "n_shaft_syn",
        "n_soma_syn",
        "n_ais_syn",
        "frac_spine_syn",
        "has_2p_match",
        "scan_session",
        "scan_idx",
        "unit_id",
        "oracle_cc_norm",
        "oracle_cc_max",
        "oracle_cc_abs",
        "osi_in_vivo",
        "gosi_in_vivo",
        "pref_ori_in_vivo_deg",
        "osi_digital_twin",
        "gosi_digital_twin",
        "dsi_digital_twin",
        "gdsi_digital_twin",
        "pref_ori_digital_twin_deg",
        "pref_dir_digital_twin_deg",
        "rf_x_cvt",
        "rf_y_cvt",
        "rf_x_sta",
        "rf_y_sta",
        "shared_movie_row",
    ]
    post_neurons["shared_movie_row"] = (
        post_neurons["nuc_id"].map(nuc_to_local_mrow).fillna(-1).astype(np.int32)
    )
    post_neurons = (
        post_neurons[neuron_cols].sort_values("nuc_id").reset_index(drop=True)
    )

    pre_cols = [
        "nuc_id",
        "pt_root_id_v1412",
        "visual_area",
        "cortical_layer",
        "broad_type",
        "cell_type",
        "mtype",
        "baylor_fine_type",
        "axon_proofread",
        "axon_strategy",
        "em_x_um",
        "em_depth_y_um",
        "em_z_um",
        "has_2p_match",
        "scan_session",
        "scan_idx",
        "unit_id",
        "oracle_cc_norm",
        "osi_in_vivo",
        "pref_ori_in_vivo_deg",
        "osi_digital_twin",
        "dsi_digital_twin",
        "pref_ori_digital_twin_deg",
        "pref_dir_digital_twin_deg",
        "rf_x_cvt",
        "rf_y_cvt",
        "shared_movie_row",
    ]
    pre_catalog = cells_df[
        cells_df["broad_type"].isin(["excitatory", "inhibitory"])
    ].copy()
    pre_catalog["shared_movie_row"] = (
        pre_catalog["nuc_id"].map(nuc_to_local_mrow).fillna(-1).astype(np.int32)
    )
    pre_catalog = pre_catalog[pre_cols].sort_values("nuc_id").reset_index(drop=True)

    post_neurons.to_parquet(
        out_dir / "neurons.parquet", compression="zstd", index=False
    )
    pre_catalog.to_parquet(
        out_dir / "presynaptic_neurons.parquet", compression="zstd", index=False
    )
    split_branches.to_parquet(
        out_dir / "branches.parquet", compression="zstd", index=False
    )
    split_synapses.to_parquet(
        out_dir / "synapses.parquet", compression="zstd", index=False
    )
    split_edges.to_parquet(out_dir / "edges.parquet", compression="zstd", index=False)

    written_scans: list[str] = []
    for tag, sb in scan_bundles.items():
        s_mask = np.isin(sb["nuc_ids"], np.fromiter(active_nucs, dtype=np.int32))
        s_idx = np.flatnonzero(s_mask)
        np.savez_compressed(
            scans_dir / f"{tag}.npz",
            nuc_ids=sb["nuc_ids"][s_idx].astype(np.int32),
            timestamps_sec=sb["timestamps_sec"],
            dff=sb["dff"][:, s_idx],
            deconv=sb["deconv"][:, s_idx],
            treadmill_cm_s=sb["treadmill_cm_s"],
            pupil_radius=sb["pupil_radius"],
            eye_x=sb["eye_x"],
            eye_y=sb["eye_y"],
            eye_speed=sb["eye_speed"],
        )
        sb["intervals_df"].to_parquet(
            stim_dir / f"{tag}_intervals.parquet", compression="zstd", index=False
        )
        written_scans.append(tag)

    manifest = {
        "split_name": split_name,
        "dataset": "MICrONS minnie65 v1412 + v661 3D meshworks + Ding et al. 2025 Digital Twin + DANDI:000402 2P",
        "split_normal_xyz": [round(float(v), 6) for v in SPLIT_NORMAL],
        "discovery_proj_max_um": DISCOVERY_MAX_PROJ_UM,
        "holdout_proj_min_um": HOLDOUT_MIN_PROJ_UM,
        "guard_band_um": GUARD_BAND_UM,
        "measured_min_3d_postsynaptic_separation_um": round(float(min_3d_sep_um), 3),
        "n_postsynaptic_proofread_neurons": int(len(post_neurons)),
        "postsynaptic_visual_areas": {
            k: int(v)
            for k, v in post_neurons["visual_area"].value_counts().to_dict().items()
        },
        "postsynaptic_cell_types": {
            k: int(v)
            for k, v in post_neurons["cell_type"].value_counts().to_dict().items()
        },
        "n_presynaptic_catalog_neurons": int(len(pre_catalog)),
        "n_branches": int(len(split_branches)),
        "n_synapses": int(len(split_synapses)),
        "n_nucleated_partner_synapses": int((split_synapses["pre_nuc_id"] > 0).sum()),
        "n_directed_edges": int(len(split_edges)),
        "n_proofread_post_edges": int(split_edges["post_dendrite_proofread"].sum()),
        "n_shared_movie_units": int(len(split_func_nucs)),
        "living_2p_scans": written_scans,
    }
    (out_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def build_all(track_dir: Path, readonly_microns_dir: Path, tmp_dir: Path) -> None:
    """Execute end-to-end streaming build of discovery and holdout_vault connectome playground splits."""
    t_start = time.time()
    session = requests.Session()

    ckpt_done = tmp_dir / "_stage4_done.flag"
    if ckpt_done.exists():
        _log("Resuming from Stage-4 checkpoint in temporary scratch...")
        cells_df = pd.read_parquet(tmp_dir / "cells.parquet")
        branches_df = pd.read_parquet(tmp_dir / "branches.parquet")
        syn_df = pd.read_parquet(tmp_dir / "synapses.parquet")
        agg_v1412_edges = pd.read_parquet(tmp_dir / "agg_edges.parquet")
        edge_func_df = pd.read_parquet(tmp_dir / "edge_func.parquet")
        mv_z = np.load(tmp_dir / "movies.npz")
        movie_bundle = {
            "func_nucs": mv_z["func_nucs"],
            "in_silico_z": mv_z["in_silico_z"],
            "in_vivo_mean": mv_z["in_vivo_mean"],
            "dt_sec": mv_z["dt_sec"],
        }
    else:
        cells_df = load_v1412_cell_catalog(session, readonly_microns_dir)
        cells_df, movie_bundle, edge_func_df = load_functional_properties_and_movies(
            session, cells_df
        )
        syn_ids_v1412, pre_nucs_v1412, agg_v1412_edges = (
            extract_v1412_zenodo_connectome(session, cells_df, tmp_dir)
        )
        cells_df, branches_df, syn_df = stream_all_proofread_skeletons(
            session, cells_df, syn_ids_v1412, pre_nucs_v1412
        )
        del syn_ids_v1412, pre_nucs_v1412
        gc.collect()
        tmp_dir.mkdir(parents=True, exist_ok=True)
        cells_df.to_parquet(tmp_dir / "cells.parquet", compression="zstd", index=False)
        branches_df.to_parquet(
            tmp_dir / "branches.parquet", compression="zstd", index=False
        )
        syn_df.to_parquet(tmp_dir / "synapses.parquet", compression="zstd", index=False)
        agg_v1412_edges.to_parquet(
            tmp_dir / "agg_edges.parquet", compression="zstd", index=False
        )
        edge_func_df.to_parquet(
            tmp_dir / "edge_func.parquet", compression="zstd", index=False
        )
        np.savez_compressed(tmp_dir / "movies.npz", **movie_bundle)
        ckpt_done.write_text("ok\n", encoding="utf-8")

    relevant_nucs = (
        set(
            cells_df.loc[
                cells_df["dendrite_proofread"]
                & cells_df["split_role"].isin(["discovery", "holdout"]),
                "nuc_id",
            ].astype(int)
        )
        | set(syn_df.loc[syn_df["pre_nuc_id"] > 0, "pre_nuc_id"].astype(int))
        | set(agg_v1412_edges["pre_nuc_id"].astype(int))
        | set(agg_v1412_edges["post_nuc_id"].astype(int))
    )
    scan_bundles, live_pairs_df = stream_living_2p_scans(
        session, cells_df, relevant_nucs, agg_v1412_edges
    )
    edges_df = assemble_directed_edges(
        agg_v1412_edges, syn_df, cells_df, movie_bundle, edge_func_df, live_pairs_df
    )
    del agg_v1412_edges, edge_func_df, live_pairs_df
    gc.collect()

    # Measure exact 3D Euclidean minimum distance between discovery and holdout proofread postsynaptic cohorts
    d_xyz = cells_df.loc[
        (cells_df["dendrite_proofread"]) & (cells_df["split_role"] == "discovery"),
        ["em_x_um", "em_depth_y_um", "em_z_um"],
    ].to_numpy(dtype=np.float64)
    h_xyz = cells_df.loc[
        (cells_df["dendrite_proofread"]) & (cells_df["split_role"] == "holdout"),
        ["em_x_um", "em_depth_y_um", "em_z_um"],
    ].to_numpy(dtype=np.float64)
    min_3d_sep = float(cdist(d_xyz, h_xyz).min())

    disc_dir = track_dir / "cache" / "discovery"
    hold_dir = track_dir / "cache" / "holdout"

    m_disc = write_clean_room_split(
        "discovery",
        disc_dir,
        cells_df,
        branches_df,
        syn_df,
        edges_df,
        movie_bundle,
        scan_bundles,
        min_3d_sep,
    )
    m_hold = write_clean_room_split(
        "holdout",
        hold_dir,
        cells_df,
        branches_df,
        syn_df,
        edges_df,
        movie_bundle,
        scan_bundles,
        min_3d_sep,
    )
    shutil.rmtree(tmp_dir, ignore_errors=True)
    _log(
        f"BUILD COMPLETE in {time.time() - t_start:.1f}s! "
        f"min_3d_sep={min_3d_sep:.2f}um | discovery={m_disc['n_postsynaptic_proofread_neurons']} cells, "
        f"{m_disc['n_synapses']} synapses, {m_disc['n_directed_edges']} edges | "
        f"holdout={m_hold['n_postsynaptic_proofread_neurons']} cells, "
        f"{m_hold['n_synapses']} synapses, {m_hold['n_directed_edges']} edges."
    )


def main() -> None:
    """Parse CLI paths and launch the Track-03 connectome playground materialization."""
    default_track = Path(__file__).resolve().parent
    default_ro = default_track / "cache" / "coregistration"
    default_tmp = Path("/tmp/microns_connectome_scratch")

    parser = argparse.ArgumentParser(
        description="Build Track-03 subcellular connectome discovery and holdout splits."
    )
    parser.add_argument(
        "--track-dir",
        type=Path,
        default=default_track,
        help="Path to 03-cortical-connectome root.",
    )
    parser.add_argument(
        "--readonly-microns-dir",
        type=Path,
        default=default_ro,
        help="Read-only Track-01 MICrONS cache.",
    )
    parser.add_argument(
        "--tmp-dir",
        type=Path,
        default=default_tmp,
        help="Temporary scratch folder (unlinked after Zenodo read).",
    )
    args = parser.parse_args()

    build_all(args.track_dir, args.readonly_microns_dir, args.tmp_dir)


if __name__ == "__main__":
    main()
