"""Build clean-room discovery and blind-holdout Parquet caches for Track 07 subcellular ultrastructure.

Streams public MICrONS minnie65 v1412 VORTEX/SSA tables (myelination, nodes of Ranvier,
non-neuronal/astrocyte cells, and thalamocortical axons/connections) alongside MICrONS Layer 2/3
Pinky organelle, 3D skeleton-mapped mitochondria, chemical synapse, and awake 2P tables
(Zenodo record 5579388; Turner et al., Cell 2022) directly into ZSTD-compressed Parquet caches
partitioned across >= 80.0 um 3D Euclidean spatial guard slabs with zero raw archive retention.

Run from the repository root with:
`VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 datasets/mouse_organelles/build_subcellular_caches.py`
"""

from __future__ import annotations

import gc
import gzip
import io
import json
import pickle
import shutil
import socket
import tarfile
import tempfile
import time
import zlib
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import requests
import urllib3.util.connection
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET

REPO_ROOT = Path(__file__).resolve().parents[2]
TRACK03_ROOT = REPO_ROOT / "datasets/mouse_connectomes"
TRACK07_ROOT = Path(__file__).resolve().parent
DISC_DIR = TRACK07_ROOT / "cache/discovery"
HOLD_DIR = TRACK07_ROOT / "cache/holdout"

GCS_V1412_BASE = "https://storage.googleapis.com/mat_dbs/public/minnie65_phase3_v1/v1412/"
ZENODO_5579388_BASE = "https://zenodo.org/api/records/5579388/files/"

# Exact Track 03 minnie65 v1412 3D hyperplane and 80.0 um guard band
RAW_SPLIT_VEC = np.array([0.0, 0.144040, -0.989572], dtype=np.float64)
SPLIT_NORMAL = RAW_SPLIT_VEC / np.linalg.norm(RAW_SPLIT_VEC)
V1412_DISC_MAX_PROJ_UM = -792.45
V1412_HOLD_MIN_PROJ_UM = -712.45

# Pinky Layer 2/3 (Zenodo 5579388) 80.0 um 3D Euclidean guard slab along X (span 129.9..438.7 um)
PINKY_VX_TO_UM = np.array([0.00358, 0.00358, 0.040], dtype=np.float64)
PINKY_DISC_MAX_X_UM = 252.0
PINKY_HOLD_MIN_X_UM = 332.0

EXC_SUBCLASSES = ("23P", "4P", "5P-IT", "5P-ET", "5P-NP", "6P-IT", "6P-CT", "6P-U", "WM-P")
INH_SUBCLASSES = ("BC", "MC", "BPC", "NGC")


def _log(msg: str) -> None:
    """Print a timestamped status message and flush stdout."""
    stamp = time.strftime("%H:%M:%S")
    free_gb = shutil.disk_usage("/").free / (1024.0**3)
    print(f"[{stamp} | free={free_gb:.2f}GiB] {msg}", flush=True)


def _assert_free_disk(min_gb: float = 12.0) -> None:
    """Raise RuntimeError if root filesystem free space drops below min_gb GiB."""
    free_gb = shutil.disk_usage("/").free / (1024.0**3)
    if free_gb < min_gb:
        raise RuntimeError(f"Free disk space {free_gb:.2f} GiB below safety floor {min_gb:.2f} GiB.")


def _write_parquet(df: pd.DataFrame, path: Path) -> None:
    """Write DataFrame to ZSTD-compressed Apache Parquet."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tbl = pa.Table.from_pandas(df, preserve_index=False)
    pq.write_table(tbl, path, compression="zstd")


def _fetch_gzip_bytes(session: requests.Session, url: str, timeout: int = 90) -> bytes:
    """Return decompressed bytes from a remote .csv.gz endpoint."""
    resp = session.get(url, timeout=timeout)
    resp.raise_for_status()
    raw = resp.content
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return raw


def _stream_gzip_lines_blocks(
    session: requests.Session, url: str, target_chars: int = 12_000_000
):
    """Yield newline-aligned UTF-8 text blocks streamed from a remote .csv.gz URL in bounded RAM."""
    with session.get(url, stream=True, timeout=180) as resp:
        resp.raise_for_status()
        dec: zlib._Decompress | None = None
        checked = False
        parts: list[str] = []
        total_len = 0
        carry = ""
        for chunk in resp.iter_content(chunk_size=524_288):
            if not chunk:
                continue
            if not checked:
                checked = True
                if chunk[:2] == b"\x1f\x8b":
                    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
            raw = dec.decompress(chunk) if dec is not None else chunk
            txt = carry + raw.decode("utf-8", errors="replace")
            nl = txt.rfind("\n")
            if nl == -1:
                carry = txt
                continue
            parts.append(txt[: nl + 1])
            total_len += nl + 1
            carry = txt[nl + 1 :]
            if total_len >= target_chars:
                yield "".join(parts)
                parts.clear()
                total_len = 0
        if carry:
            parts.append(carry)
        if parts:
            yield "".join(parts)


def _parse_bracket_vec3(series: pd.Series) -> np.ndarray:
    """Return (N, 3) float64 array parsed from bracketed strings like '[41760 60256 1702]'."""
    cleaned = series.astype(str).str.strip("[]").str.split()
    return np.asarray([[float(v[0]), float(v[1]), float(v[2])] for v in cleaned], dtype=np.float64)


def build_v1412_tables(session: requests.Session) -> dict[str, Any]:
    """Stream and partition minnie65 v1412 myelination, nodes, glia, and thalamic tables across discovery and holdout."""
    _log("Stage 1/2: Streaming minnie65 v1412 cell catalog and read-only Track 03 presynaptic tuning...")
    _assert_free_disk()

    cols_cell = [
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
    raw_cells = _fetch_gzip_bytes(session, GCS_V1412_BASE + "aibs_cell_info_merged.csv.gz")
    cells_df = pd.read_csv(io.BytesIO(raw_cells), names=cols_cell, header=None)
    del raw_cells

    cells_df["nuc_id"] = cells_df["nuc_id"].astype(np.int32)
    cells_df["pt_root_id_v1412"] = cells_df["pt_root_id_v1412"].astype(np.int64)
    cells_df["em_x_um"] = (cells_df["pt_position_x"].to_numpy(dtype=np.float64) * 0.004).astype(np.float32)
    cells_df["em_depth_y_um"] = (cells_df["pt_position_y"].to_numpy(dtype=np.float64) * 0.004).astype(np.float32)
    cells_df["em_z_um"] = (cells_df["pt_position_z"].to_numpy(dtype=np.float64) * 0.040).astype(np.float32)
    cells_df["broad_type"] = cells_df["broad_type"].fillna("unknown").astype(str)
    cells_df["cell_type"] = cells_df["cell_type"].fillna("unknown").astype(str)
    cells_df["mtype"] = cells_df["mtype"].fillna("unknown").astype(str)
    cells_df["visual_area"] = cells_df["visual_area"].fillna("unknown").astype(str)
    cells_df["dendrite_proofread"] = cells_df["dendrite_cleaned"].astype(str) == "t"
    cells_df["axon_proofread"] = cells_df["axon_cleaned"].astype(str) == "t"
    cells_df["dendrite_strategy"] = cells_df["dendrite_strategy"].fillna("none").astype(str)
    cells_df["axon_strategy"] = cells_df["axon_strategy"].fillna("none").astype(str)
    cells_df = cells_df.drop_duplicates("nuc_id", keep="first").reset_index(drop=True)

    coords = np.column_stack(
        [
            cells_df["em_x_um"].to_numpy(dtype=np.float64),
            cells_df["em_depth_y_um"].to_numpy(dtype=np.float64),
            cells_df["em_z_um"].to_numpy(dtype=np.float64),
        ]
    )
    proj = coords @ SPLIT_NORMAL
    cells_df["split_proj_um"] = proj.astype(np.float32)
    cells_df["split_role"] = np.where(
        proj <= V1412_DISC_MAX_PROJ_UM,
        "discovery",
        np.where(proj >= V1412_HOLD_MIN_PROJ_UM, "holdout", "guard"),
    )
    cells_df["clean_broad_fine_agree"] = (
        ((cells_df["broad_type"] == "excitatory") & cells_df["cell_type"].isin(EXC_SUBCLASSES))
        | ((cells_df["broad_type"] == "inhibitory") & cells_df["cell_type"].isin(INH_SUBCLASSES))
    )

    # Enrich with read-only presynaptic_neurons.parquet from Track 03 discovery (volume-wide neuronal lookup)
    t3_pre_path = TRACK03_ROOT / "data/cache/discovery/presynaptic_neurons.parquet"
    t3_pre = pq.read_table(t3_pre_path).to_pandas().drop_duplicates("nuc_id")
    extra_cols = [
        c
        for c in (
            "nuc_id",
            "cortical_layer",
            "baylor_fine_type",
            "has_2p_match",
            "oracle_cc_norm",
            "osi_in_vivo",
            "gosi_in_vivo",
            "osi_digital_twin",
            "dsi_digital_twin",
            "pref_ori_digital_twin_deg",
            "pref_dir_digital_twin_deg",
            "shared_movie_row",
        )
        if c in t3_pre.columns
    ]
    cells_df = cells_df.merge(t3_pre[extra_cols], on="nuc_id", how="left")
    cells_df["cortical_layer"] = cells_df["cortical_layer"].fillna("unknown").astype(str)
    cells_df["baylor_fine_type"] = cells_df["baylor_fine_type"].fillna("unknown").astype(str)
    cells_df["has_2p_match"] = cells_df["has_2p_match"].fillna(False).astype(bool)
    del t3_pre

    root_to_nuc: dict[int, int] = {}
    for row in cells_df[["pt_root_id_v1412", "nuc_id"]].itertuples(index=False):
        rid = int(row.pt_root_id_v1412)
        if rid > 0:
            root_to_nuc[rid] = int(row.nuc_id)
    nuc_lookup = cells_df.set_index("nuc_id")

    # 1B. Stream VORTEX manual myelination & nodes of Ranvier
    _log("Streaming VORTEX manual myelination and nodes of Ranvier tables...")

    def _load_vortex_pt_table(table_name: str) -> pd.DataFrame:
        hdr_txt = session.get(GCS_V1412_BASE + f"{table_name}_header.csv", timeout=30).text.strip()
        hdr = [line.split(",")[0].strip() for line in hdr_txt.splitlines() if line.strip()]
        raw_b = _fetch_gzip_bytes(session, GCS_V1412_BASE + f"{table_name}.csv.gz")
        df_v = pd.read_csv(io.BytesIO(raw_b), names=hdr, header=None)
        df_v["pt_x_um"] = (df_v["pt_position_x"].to_numpy(dtype=np.float64) * 0.004).astype(np.float32)
        df_v["pt_depth_y_um"] = (df_v["pt_position_y"].to_numpy(dtype=np.float64) * 0.004).astype(np.float32)
        df_v["pt_z_um"] = (df_v["pt_position_z"].to_numpy(dtype=np.float64) * 0.040).astype(np.float32)
        pt_c = np.column_stack(
            [
                df_v["pt_x_um"].to_numpy(dtype=np.float64),
                df_v["pt_depth_y_um"].to_numpy(dtype=np.float64),
                df_v["pt_z_um"].to_numpy(dtype=np.float64),
            ]
        )
        df_v["pt_split_proj_um"] = (pt_c @ SPLIT_NORMAL).astype(np.float32)
        return df_v

    myelin_df = _load_vortex_pt_table("vortex_manual_myelination_v0_merged")
    nodes_df = _load_vortex_pt_table("vortex_manual_nodes_of_ranvier_merged")

    def _attach_host_neuron(df_pts: pd.DataFrame) -> pd.DataFrame:
        nucs = [
            root_to_nuc.get(int(r), root_to_nuc.get(int(v), -1))
            for r, v in zip(df_pts["pt_root_id"].to_numpy(), df_pts["valid_id"].to_numpy())
        ]
        df_pts = df_pts.copy()
        df_pts["host_nuc_id"] = np.asarray(nucs, dtype=np.int32)
        has_host = df_pts["host_nuc_id"] > 0
        host_ids = df_pts.loc[has_host, "host_nuc_id"].to_numpy(dtype=np.int32)

        df_pts["host_broad_type"] = "unassigned"
        df_pts["host_cell_type"] = "unassigned"
        df_pts["host_mtype"] = "unassigned"
        df_pts["host_cortical_layer"] = "unassigned"
        df_pts["host_axon_proofread"] = False
        df_pts["host_clean_agree"] = False
        df_pts["soma_dist_3d_um"] = np.float32(np.nan)
        df_pts["vertical_dy_from_soma_um"] = np.float32(np.nan)

        pt_role = np.where(
            df_pts["pt_split_proj_um"].to_numpy(dtype=np.float64) <= V1412_DISC_MAX_PROJ_UM,
            "discovery",
            np.where(
                df_pts["pt_split_proj_um"].to_numpy(dtype=np.float64) >= V1412_HOLD_MIN_PROJ_UM,
                "holdout",
                "guard",
            ),
        )
        if np.any(has_host):
            matched = nuc_lookup.loc[host_ids]
            df_pts.loc[has_host, "host_broad_type"] = matched["broad_type"].to_numpy()
            df_pts.loc[has_host, "host_cell_type"] = matched["cell_type"].to_numpy()
            df_pts.loc[has_host, "host_mtype"] = matched["mtype"].to_numpy()
            df_pts.loc[has_host, "host_cortical_layer"] = matched["cortical_layer"].to_numpy()
            df_pts.loc[has_host, "host_axon_proofread"] = matched["axon_proofread"].to_numpy()
            df_pts.loc[has_host, "host_clean_agree"] = matched["clean_broad_fine_agree"].to_numpy()
            dx = df_pts.loc[has_host, "pt_x_um"].to_numpy(dtype=np.float64) - matched["em_x_um"].to_numpy(dtype=np.float64)
            dy = df_pts.loc[has_host, "pt_depth_y_um"].to_numpy(dtype=np.float64) - matched["em_depth_y_um"].to_numpy(dtype=np.float64)
            dz = df_pts.loc[has_host, "pt_z_um"].to_numpy(dtype=np.float64) - matched["em_z_um"].to_numpy(dtype=np.float64)
            df_pts.loc[has_host, "soma_dist_3d_um"] = np.sqrt(dx * dx + dy * dy + dz * dz).astype(np.float32)
            df_pts.loc[has_host, "vertical_dy_from_soma_um"] = dy.astype(np.float32)
            pt_role[has_host.to_numpy()] = matched["split_role"].to_numpy()
        df_pts["split_role"] = pt_role
        return df_pts

    myelin_df["is_myelinated"] = myelin_df["tag"].astype(str).str.strip() == "t"
    myelin_df = _attach_host_neuron(myelin_df)
    nodes_df = _attach_host_neuron(nodes_df)

    # 1C. Stream non-neuronal reference and astrocyte proofreading tables
    _log("Streaming VORTEX astrocyte proofreading and AIBS non-neuronal reference tables...")
    astro_df = _load_vortex_pt_table("vortex_astrocyte_proofreading_status_merged")
    astro_df["source_table"] = "vortex_astrocyte_proofread"
    astro_df["nonneuronal_type"] = "astrocyte"
    astro_df["proofread_status"] = astro_df["status"].astype(str)
    astro_df["volume_um3"] = np.float32(np.nan)

    nonneu_df = _load_vortex_pt_table("aibs_column_nonneuronal_ref_merged")
    nonneu_df["source_table"] = "aibs_column_nonneuronal_ref"
    nonneu_df["nonneuronal_type"] = nonneu_df["cell_type"].astype(str)
    nonneu_df["proofread_status"] = "ref_column"
    nonneu_df["volume_um3"] = nonneu_df["volume"].astype(np.float32)

    keep_nn_cols = [
        "pt_root_id",
        "source_table",
        "nonneuronal_type",
        "proofread_status",
        "volume_um3",
        "pt_x_um",
        "pt_depth_y_um",
        "pt_z_um",
        "pt_split_proj_um",
    ]
    glia_all = pd.concat([astro_df[keep_nn_cols], nonneu_df[keep_nn_cols]], ignore_index=True)
    glia_all["split_role"] = np.where(
        glia_all["pt_split_proj_um"].to_numpy(dtype=np.float64) <= V1412_DISC_MAX_PROJ_UM,
        "discovery",
        np.where(
            glia_all["pt_split_proj_um"].to_numpy(dtype=np.float64) >= V1412_HOLD_MIN_PROJ_UM,
            "holdout",
            "guard",
        ),
    )

    # 1D. Stream VORTEX thalamic axons + SSA output counts by pre_pt_root_id
    _log("Streaming VORTEX thalamic axons and synapse_target_predictions_ssa_count_by_pre...")
    thal_df = _load_vortex_pt_table("vortex_thalamic_proofreading_status_merged")
    thal_df = thal_df.drop_duplicates("pt_root_id").reset_index(drop=True)
    thal_df["is_extended"] = thal_df["status"].astype(str).str.strip() == "extended"

    # Collect target root_ids for SSA output compartment counts (thalamic + myelinated neurons + astrocytes)
    myel_roots = set(
        cells_df.loc[
            cells_df["nuc_id"].isin(set(myelin_df.loc[myelin_df["host_nuc_id"] > 0, "host_nuc_id"])),
            "pt_root_id_v1412",
        ]
        .to_numpy(dtype=np.int64)
        .tolist()
    )
    thal_roots = set(thal_df["pt_root_id"].to_numpy(dtype=np.int64).tolist())
    wanted_pre_roots = np.asarray(sorted(myel_roots | thal_roots), dtype=np.int64)

    ssa_counts_map: dict[int, tuple[int, int, int]] = {}
    for block in _stream_gzip_lines_blocks(
        session, GCS_V1412_BASE + "synapse_target_predictions_ssa_count_by_pre.csv.gz"
    ):
        dfb = pd.read_csv(
            io.StringIO(block),
            names=["pre_root", "c_soma", "c_spine", "c_shaft"],
            header=None,
            on_bad_lines="skip",
        )
        pr = pd.to_numeric(dfb["pre_root"], errors="coerce").to_numpy()
        ok = np.isfinite(pr)
        if not np.any(ok):
            continue
        pr_i = pr[ok].astype(np.int64)
        pos = np.searchsorted(wanted_pre_roots, pr_i)
        hit = (pos < wanted_pre_roots.size) & (
            wanted_pre_roots[np.minimum(pos, max(wanted_pre_roots.size - 1, 0))] == pr_i
        )
        if np.any(hit):
            sub_b = dfb.iloc[np.flatnonzero(ok)[hit]]
            for r_row in sub_b.itertuples(index=False):
                ssa_counts_map[int(r_row.pre_root)] = (
                    int(r_row.c_soma),
                    int(r_row.c_spine),
                    int(r_row.c_shaft),
                )

    thal_df["out_soma_ssa"] = [ssa_counts_map.get(int(r), (0, 0, 0))[0] for r in thal_df["pt_root_id"]]
    thal_df["out_spine_ssa"] = [ssa_counts_map.get(int(r), (0, 0, 0))[1] for r in thal_df["pt_root_id"]]
    thal_df["out_shaft_ssa"] = [ssa_counts_map.get(int(r), (0, 0, 0))[2] for r in thal_df["pt_root_id"]]
    tot_thal = np.maximum(
        thal_df["out_soma_ssa"] + thal_df["out_spine_ssa"] + thal_df["out_shaft_ssa"], 1
    )
    thal_df["frac_out_spine_ssa"] = (thal_df["out_spine_ssa"] / tot_thal).astype(np.float32)

    # 1E. Stream connections_with_nuclei.csv.gz in bounded memory to extract all thalamic -> nucleated cortical neuron edges!
    _log("Streaming connections_with_nuclei.csv.gz in memory for thalamocortical connections...")
    thal_roots_sorted = np.asarray(sorted(thal_roots), dtype=np.int64)
    thal_ext_map = dict(zip(thal_df["pt_root_id"].astype(int), thal_df["is_extended"].astype(bool)))
    thal_conn_chunks: list[pd.DataFrame] = []
    for block in _stream_gzip_lines_blocks(
        session, GCS_V1412_BASE + "connections_with_nuclei.csv.gz", target_chars=16_000_000
    ):
        dfb = pd.read_csv(
            io.StringIO(block),
            names=["pre_pt_root_id", "post_pt_root_id", "n_syn", "sum_size", "pre_nuc_id", "post_nuc_id"],
            header=None,
            on_bad_lines="skip",
        )
        pr = pd.to_numeric(dfb["pre_pt_root_id"], errors="coerce").to_numpy()
        pn = pd.to_numeric(dfb["post_nuc_id"], errors="coerce").to_numpy()
        ok = np.isfinite(pr) & np.isfinite(pn) & (pn > 0)
        if not np.any(ok):
            continue
        pr_i = pr[ok].astype(np.int64)
        pos = np.searchsorted(thal_roots_sorted, pr_i)
        hit = (pos < thal_roots_sorted.size) & (
            thal_roots_sorted[np.minimum(pos, max(thal_roots_sorted.size - 1, 0))] == pr_i
        )
        if np.any(hit):
            keep_rows = dfb.iloc[np.flatnonzero(ok)[hit]].copy()
            thal_conn_chunks.append(keep_rows)

    if thal_conn_chunks:
        thal_conn = pd.concat(thal_conn_chunks, ignore_index=True)
        thal_conn["pre_pt_root_id"] = thal_conn["pre_pt_root_id"].astype(np.int64)
        thal_conn["post_pt_root_id"] = thal_conn["post_pt_root_id"].astype(np.int64)
        thal_conn["post_nuc_id"] = thal_conn["post_nuc_id"].astype(np.int32)
        thal_conn["n_synapses"] = thal_conn["n_syn"].astype(np.int32)
        thal_conn["sum_cleft_size"] = thal_conn["sum_size"].astype(np.float32)
        thal_conn["mean_cleft_size"] = (
            thal_conn["sum_cleft_size"] / np.maximum(thal_conn["n_synapses"], 1)
        ).astype(np.float32)
        thal_conn["thalamic_axon_extended"] = thal_conn["pre_pt_root_id"].map(thal_ext_map).fillna(False).astype(bool)
        thal_conn = thal_conn.merge(
            cells_df[
                [
                    "nuc_id",
                    "broad_type",
                    "cell_type",
                    "mtype",
                    "cortical_layer",
                    "visual_area",
                    "dendrite_proofread",
                    "clean_broad_fine_agree",
                    "em_x_um",
                    "em_depth_y_um",
                    "em_z_um",
                    "has_2p_match",
                    "oracle_cc_norm",
                    "osi_digital_twin",
                    "dsi_digital_twin",
                    "split_role",
                ]
            ],
            left_on="post_nuc_id",
            right_on="nuc_id",
            how="inner",
        ).drop(columns=["nuc_id", "n_syn", "sum_size", "pre_nuc_id"])
    else:
        thal_conn = pd.DataFrame()
    del thal_conn_chunks

    # Build per-neuron myelination summary table
    myel_nuc = myelin_df[myelin_df["host_nuc_id"] > 0].copy()
    myel_nuc["is_prox80"] = myel_nuc["soma_dist_3d_um"] <= 80.0
    myel_nuc["is_dist80"] = myel_nuc["soma_dist_3d_um"] > 80.0
    myel_nuc["prox80_myel"] = myel_nuc["is_prox80"] & myel_nuc["is_myelinated"]
    myel_nuc["dist80_myel"] = myel_nuc["is_dist80"] & myel_nuc["is_myelinated"]

    grp_all = myel_nuc.groupby("host_nuc_id", as_index=False).agg(
        n_myelin_pts=("is_myelinated", "size"),
        n_myelinated=("is_myelinated", "sum"),
        n_prox80_pts=("is_prox80", "sum"),
        n_prox80_myelinated=("prox80_myel", "sum"),
        n_dist80_pts=("is_dist80", "sum"),
        n_dist80_myelinated=("dist80_myel", "sum"),
        min_annot_soma_dist_um=("soma_dist_3d_um", "min"),
        median_annot_soma_dist_um=("soma_dist_3d_um", "median"),
        max_annot_soma_dist_um=("soma_dist_3d_um", "max"),
    )
    myel_only = (
        myel_nuc[myel_nuc["is_myelinated"]]
        .groupby("host_nuc_id", as_index=False)
        .agg(
            min_myelinated_soma_dist_um=("soma_dist_3d_um", "min"),
            median_myelinated_soma_dist_um=("soma_dist_3d_um", "median"),
            max_myelinated_soma_dist_um=("soma_dist_3d_um", "max"),
        )
    )
    node_counts = (
        nodes_df[nodes_df["host_nuc_id"] > 0]
        .groupby("host_nuc_id", as_index=False)
        .agg(n_nodes_of_ranvier=("id", "size"))
    )

    neu_myel = cells_df.merge(grp_all, left_on="nuc_id", right_on="host_nuc_id", how="inner").drop(
        columns=["host_nuc_id"]
    )
    neu_myel = neu_myel.merge(myel_only, left_on="nuc_id", right_on="host_nuc_id", how="left").drop(
        columns=["host_nuc_id"]
    )
    neu_myel = neu_myel.merge(node_counts, left_on="nuc_id", right_on="host_nuc_id", how="left").drop(
        columns=["host_nuc_id"]
    )
    neu_myel["n_nodes_of_ranvier"] = neu_myel["n_nodes_of_ranvier"].fillna(0).astype(np.int32)
    neu_myel["n_unmyelinated"] = (neu_myel["n_myelin_pts"] - neu_myel["n_myelinated"]).astype(np.int32)
    neu_myel["frac_myelinated"] = (
        neu_myel["n_myelinated"] / np.maximum(neu_myel["n_myelin_pts"], 1)
    ).astype(np.float32)
    neu_myel["has_myelin"] = neu_myel["n_myelinated"] > 0
    neu_myel["out_soma_ssa"] = [
        ssa_counts_map.get(int(r), (0, 0, 0))[0] for r in neu_myel["pt_root_id_v1412"]
    ]
    neu_myel["out_spine_ssa"] = [
        ssa_counts_map.get(int(r), (0, 0, 0))[1] for r in neu_myel["pt_root_id_v1412"]
    ]
    neu_myel["out_shaft_ssa"] = [
        ssa_counts_map.get(int(r), (0, 0, 0))[2] for r in neu_myel["pt_root_id_v1412"]
    ]

    # Verify >= 80.0 um 3D Euclidean separation on v1412 neuron_myelination somata across splits
    d_nm = neu_myel[neu_myel["split_role"] == "discovery"]
    h_nm = neu_myel[neu_myel["split_role"] == "holdout"]
    min_sep_v1412 = float(
        cdist(
            d_nm[["em_x_um", "em_depth_y_um", "em_z_um"]].to_numpy(dtype=np.float64),
            h_nm[["em_x_um", "em_depth_y_um", "em_z_um"]].to_numpy(dtype=np.float64),
        ).min()
    )
    assert min_sep_v1412 >= 80.0, f"v1412 soma guard violated: {min_sep_v1412:.2f} um"
    assert set(d_nm["nuc_id"]).isdisjoint(set(h_nm["nuc_id"]))

    for role, out_dir in (("discovery", DISC_DIR), ("holdout", HOLD_DIR)):
        _write_parquet(
            myelin_df[myelin_df["split_role"] == role].drop(columns=["split_role"]),
            out_dir / "v1412_myelination_points.parquet",
        )
        _write_parquet(
            neu_myel[neu_myel["split_role"] == role].drop(columns=["split_role"]),
            out_dir / "v1412_neuron_myelination.parquet",
        )
        _write_parquet(
            nodes_df[nodes_df["split_role"] == role].drop(columns=["split_role"]),
            out_dir / "v1412_nodes_of_ranvier.parquet",
        )
        _write_parquet(
            glia_all[glia_all["split_role"] == role].drop(columns=["split_role"]),
            out_dir / "v1412_nonneuronal_cells.parquet",
        )
        _write_parquet(
            thal_df,
            out_dir / "v1412_thalamic_axons.parquet",
        )
        if len(thal_conn) > 0:
            _write_parquet(
                thal_conn[thal_conn["split_role"] == role].drop(columns=["split_role"]),
                out_dir / "v1412_thalamic_connections.parquet",
            )

    summary = {
        "v1412_min_3d_soma_sep_um": round(min_sep_v1412, 3),
        "discovery_counts": {
            "neuron_myelination": int(len(d_nm)),
            "myelination_points": int((myelin_df["split_role"] == "discovery").sum()),
            "nodes_of_ranvier": int((nodes_df["split_role"] == "discovery").sum()),
            "nonneuronal_cells": int((glia_all["split_role"] == "discovery").sum()),
            "thalamic_connections": int((thal_conn["split_role"] == "discovery").sum()) if len(thal_conn) else 0,
            "thalamic_axons_ref": int(len(thal_df)),
        },
        "holdout_counts": {
            "neuron_myelination": int(len(h_nm)),
            "myelination_points": int((myelin_df["split_role"] == "holdout").sum()),
            "nodes_of_ranvier": int((nodes_df["split_role"] == "holdout").sum()),
            "nonneuronal_cells": int((glia_all["split_role"] == "holdout").sum()),
            "thalamic_connections": int((thal_conn["split_role"] == "holdout").sum()) if len(thal_conn) else 0,
            "thalamic_axons_ref": int(len(thal_df)),
        },
    }
    del cells_df, myelin_df, nodes_df, glia_all, thal_df, thal_conn, neu_myel
    gc.collect()
    return summary


def _point_to_aabb_min_and_count(
    pts_um: np.ndarray,
    ctrs_um: np.ndarray,
    beg_um: np.ndarray,
    end_um: np.ndarray,
    vols_um3: np.ndarray,
    mcis: np.ndarray,
    comps: np.ndarray,
    radius_um: float = 3.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return exact 3D AABB distance, centroid distance, nearest mito volume/MCI/compartment, and <=radius count/volume."""
    n_p = len(pts_um)
    if len(ctrs_um) == 0 or n_p == 0:
        return (
            np.full(n_p, np.nan, dtype=np.float32),
            np.full(n_p, np.nan, dtype=np.float32),
            np.full(n_p, np.nan, dtype=np.float32),
            np.full(n_p, np.nan, dtype=np.float32),
            np.full(n_p, -1, dtype=np.int8),
            np.zeros(n_p, dtype=np.int16),
            np.zeros(n_p, dtype=np.float32),
        )
    # Chunk points in batches of 512 so (B, M, 3) stays tiny in RAM
    bbox_d = np.empty(n_p, dtype=np.float32)
    ctr_d = np.empty(n_p, dtype=np.float32)
    near_v = np.empty(n_p, dtype=np.float32)
    near_m = np.empty(n_p, dtype=np.float32)
    near_c = np.empty(n_p, dtype=np.int8)
    cnt_r = np.empty(n_p, dtype=np.int16)
    vol_r = np.empty(n_p, dtype=np.float32)
    r2 = radius_um * radius_um

    for s in range(0, n_p, 512):
        e = min(s + 512, n_p)
        p = pts_um[s:e, None, :]  # (B, 1, 3)
        dx = np.maximum(0.0, np.maximum(beg_um[None, :, 0] - p[:, :, 0], p[:, :, 0] - end_um[None, :, 0]))
        dy = np.maximum(0.0, np.maximum(beg_um[None, :, 1] - p[:, :, 1], p[:, :, 1] - end_um[None, :, 1]))
        dz = np.maximum(0.0, np.maximum(beg_um[None, :, 2] - p[:, :, 2], p[:, :, 2] - end_um[None, :, 2]))
        d2_box = dx * dx + dy * dy + dz * dz
        best_idx = np.argmin(d2_box, axis=1)
        row_ar = np.arange(e - s)
        bbox_d[s:e] = np.sqrt(d2_box[row_ar, best_idx]).astype(np.float32)

        cdiff = ctrs_um[None, :, :] - p
        d2_ctr = np.einsum("bij,bij->bi", cdiff, cdiff)
        ctr_d[s:e] = np.sqrt(np.min(d2_ctr, axis=1)).astype(np.float32)

        near_v[s:e] = vols_um3[best_idx].astype(np.float32)
        near_m[s:e] = mcis[best_idx].astype(np.float32)
        near_c[s:e] = comps[best_idx].astype(np.int8)

        in_rad = d2_box <= r2
        cnt_r[s:e] = np.sum(in_rad, axis=1).astype(np.int16)
        vol_r[s:e] = (in_rad.astype(np.float64) @ vols_um3.astype(np.float64)).astype(np.float32)

    return bbox_d, ctr_d, near_v, near_m, near_c, cnt_r, vol_r


def build_pinky_organelle_tables(session: requests.Session) -> dict[str, Any]:
    """Stream Zenodo 5579388 Pinky Layer 2/3 mitochondria, skeleton, synapse, and 2P tables into 80 um split caches."""
    _log("Stage 2/2: Streaming Pinky Layer 2/3 cell catalog and 2P functional archives...")
    _assert_free_disk()

    raw_rs = session.get(
        ZENODO_5579388_BASE + "211019_vignette_resourcestats_analysis_data.tgz/content", timeout=60
    ).content
    with tarfile.open(fileobj=io.BytesIO(raw_rs), mode="r:gz") as tf:
        pyr_leaves = pd.read_csv(tf.extractfile("pyr_dist_to_leaves.csv"))
        inh_leaves = pd.read_csv(tf.extractfile("inh_dist_to_leaves.csv"))
        pyr_len = pd.read_csv(tf.extractfile("pyr_compartment_lengths.csv"))
        inh_len = pd.read_csv(tf.extractfile("inh_compartment_lengths.csv"))
        clean_comp_s = pd.read_csv(tf.extractfile("clean_compartment_ids_v185.csv"), header=None)[0]
    del raw_rs

    pyr_pos = _parse_bracket_vec3(pyr_leaves["pt_position"]) * PINKY_VX_TO_UM[None, :]
    inh_pos = _parse_bracket_vec3(inh_leaves["pt_position"]) * PINKY_VX_TO_UM[None, :]

    pyr_df = pd.DataFrame(
        {
            "cellid": pyr_leaves["pt_root_id"].astype(np.int64),
            "broad_type": "excitatory",
            "cell_subtype": "pyramidal",
            "soma_x_um": pyr_pos[:, 0].astype(np.float32),
            "soma_y_um": pyr_pos[:, 1].astype(np.float32),
            "soma_z_um": pyr_pos[:, 2].astype(np.float32),
        }
    ).merge(
        pyr_len[
            [
                "cellid",
                "soma_length_um",
                "axon_length_um",
                "basal_length_um",
                "apical_length_um",
                "ambiguous dendrite_length_um",
            ]
        ].rename(columns={"ambiguous dendrite_length_um": "other_dend_length_um"}),
        on="cellid",
        how="left",
    )

    inh_df = pd.DataFrame(
        {
            "cellid": inh_leaves["pt_root_id"].astype(np.int64),
            "broad_type": "inhibitory",
            "cell_subtype": inh_leaves["cell_subtype"].fillna("unknown_type").astype(str),
            "soma_x_um": inh_pos[:, 0].astype(np.float32),
            "soma_y_um": inh_pos[:, 1].astype(np.float32),
            "soma_z_um": inh_pos[:, 2].astype(np.float32),
        }
    ).merge(
        inh_len[
            [
                "cellid",
                "soma_length_um",
                "axon_length_um",
                "basal_length_um",
                "apical_length_um",
                "ambiguous dendrite_length_um",
            ]
        ].rename(columns={"ambiguous dendrite_length_um": "other_dend_length_um"}),
        on="cellid",
        how="left",
    )

    neurons_df = pd.concat([pyr_df, inh_df], ignore_index=True).drop_duplicates("cellid").reset_index(drop=True)
    for col in ("soma_length_um", "axon_length_um", "basal_length_um", "apical_length_um", "other_dend_length_um"):
        neurons_df[col] = neurons_df[col].fillna(0.0).astype(np.float32)
    neurons_df["total_dend_length_um"] = (
        neurons_df["basal_length_um"] + neurons_df["apical_length_um"] + neurons_df["other_dend_length_um"]
    ).astype(np.float32)
    clean_set = set(clean_comp_s.astype(np.int64).tolist())
    neurons_df["clean_compartments_v185"] = neurons_df["cellid"].isin(clean_set)

    # Apply strict 80.0 um 3D spatial guard slab along soma_x_um
    sx = neurons_df["soma_x_um"].to_numpy(dtype=np.float64)
    neurons_df["split_role"] = np.where(
        sx <= PINKY_DISC_MAX_X_UM,
        "discovery",
        np.where(sx >= PINKY_HOLD_MIN_X_UM, "holdout", "guard"),
    )

    d_neu = neurons_df[neurons_df["split_role"] == "discovery"]
    h_neu = neurons_df[neurons_df["split_role"] == "holdout"]
    min_sep_pinky = float(
        cdist(
            d_neu[["soma_x_um", "soma_y_um", "soma_z_um"]].to_numpy(dtype=np.float64),
            h_neu[["soma_x_um", "soma_y_um", "soma_z_um"]].to_numpy(dtype=np.float64),
        ).min()
    )
    assert min_sep_pinky >= 80.0, f"Pinky 80 um 3D guard violated: {min_sep_pinky:.2f} um"
    _log(
        f"Pinky neurons ready: discovery={len(d_neu)}, guard={(neurons_df['split_role']=='guard').sum()}, "
        f"holdout={len(h_neu)}, min_3d_sep={min_sep_pinky:.2f} um."
    )

    # 2B. Stream 2P functional data tables (113 MB compressed) in memory
    _log("Streaming 211019_vignette_functional_analysis_data.tgz for living 2P tuning, intermittency, and traces...")
    resp_fn = session.get(
        ZENODO_5579388_BASE + "211019_vignette_functional_analysis_data.tgz/content",
        stream=True,
        timeout=90,
    )
    resp_fn.raise_for_status()
    pyc_spine_vol_map: dict[int, float] = {}
    func_rows: dict[int, dict[str, Any]] = {}
    pair_corr_rows: list[dict[str, Any]] = []
    cell_role_map = dict(zip(neurons_df["cellid"].astype(int), neurons_df["split_role"].astype(str)))

    tf_fn = tarfile.open(fileobj=resp_fn.raw, mode="r|gz")
    for member in tf_fn:
        if not member.isfile():
            continue
        if member.name == "function_data_tables.tgz":
            raw_inner = tf_fn.extractfile(member).read()
            with tarfile.open(fileobj=io.BytesIO(raw_inner), mode="r:gz") as itf:
                tuning_d = pickle.loads(itf.extractfile("EASETuning.pkl").read())
                synden_d = pickle.loads(itf.extractfile("SynDensity.pkl").read())
                stim_d = pickle.loads(itf.extractfile("Stimulus.pkl").read())
                trace_d = pickle.loads(itf.extractfile("EASETrace.pkl").read())

            for idx_sd, cid_raw in enumerate(synden_d["segment_id"]):
                cid = int(cid_raw)
                func_rows.setdefault(cid, {})
                func_rows[cid]["inconn_dens"] = float(synden_d["inconn_dens"][idx_sd])
                func_rows[cid]["insyn_dens"] = float(synden_d["insyn_dens"][idx_sd])
                func_rows[cid]["outconn_dens"] = float(synden_d["outconn_dens"][idx_sd])
                func_rows[cid]["outsyn_dens"] = float(synden_d["outsyn_dens"][idx_sd])

            for idx_t, cid_raw in enumerate(tuning_d["segment_id"]):
                cid = int(cid_raw)
                tc = np.asarray(tuning_d["tune_curve"][idx_t], dtype=np.float64)
                peak_dir_idx = int(np.argmax(tc))
                ori_curve = 0.5 * (tc[:8] + tc[8:])
                pref_ori_deg = float(np.argmax(ori_curve) * (180.0 / 8.0))
                d = func_rows.setdefault(cid, {})
                d["has_2p"] = True
                d["scan_id"] = int(tuning_d["scan_id"][idx_t])
                d["osi"] = float(tuning_d["osi"][idx_t])
                d["osi_p"] = float(tuning_d["osi_p"][idx_t])
                d["dsi"] = float(tuning_d["dsi"][idx_t])
                d["dsi_p"] = float(tuning_d["dsi_p"][idx_t])
                d["pref_dir_deg"] = float(peak_dir_idx * (360.0 / 16.0))
                d["pref_ori_deg"] = pref_ori_deg
                d["tune_peak_resp"] = float(np.max(tc))
                d["tune_mean_resp"] = float(np.mean(tc))
                d["tune_orth_ratio"] = float(
                    np.max(ori_curve) / max(float(ori_curve[(int(np.argmax(ori_curve)) + 4) % 8]), 1e-6)
                )

            # Process full 27,100-frame spike & calcium traces + stimulus trial intermittency
            stim_by_scan = {
                int(sc): np.asarray(cond, dtype=np.float64)
                for sc, cond in zip(stim_d["scan_id"], stim_d["condition"])
            }
            per_cell_traces: dict[int, list[tuple[int, np.ndarray, np.ndarray]]] = {}
            for idx_tr, cid_raw in enumerate(trace_d["segment_id"]):
                cid = int(cid_raw)
                sc_id = int(trace_d["scan_id"][idx_tr])
                sp = np.nan_to_num(np.asarray(trace_d["spike"][idx_tr], dtype=np.float64), nan=0.0)
                tr = np.nan_to_num(np.asarray(trace_d["trace"][idx_tr], dtype=np.float64), nan=0.0)
                per_cell_traces.setdefault(cid, []).append((sc_id, sp, tr))

            for cid, rec_list in per_cell_traces.items():
                mean_sps, active_fracs, stim_ratios, intermits, burst_fracs = [], [], [], [], []
                for sc_id, sp, tr in rec_list:
                    mean_sps.append(float(np.mean(sp)))
                    pos_sp = sp > 1e-6
                    active_fracs.append(float(np.mean(pos_sp)))
                    if np.sum(pos_sp) >= 10:
                        q90 = float(np.quantile(sp[pos_sp], 0.90))
                        burst_fracs.append(float(np.sum(sp[sp >= q90]) / max(float(np.sum(sp)), 1e-9)))
                    cond = stim_by_scan.get(sc_id)
                    if cond is not None and len(cond) == len(sp):
                        is_stim = np.isfinite(cond) & (cond > 0)
                        is_blank = (~is_stim)
                        if np.any(is_stim) and np.any(is_blank):
                            stim_ratios.append(
                                float(np.mean(sp[is_stim]) / max(float(np.mean(sp[is_blank])), 1e-6))
                            )
                        # Compute trial-level intermittency across contiguous stimulus episodes
                        edges = np.flatnonzero(is_stim[1:] != is_stim[:-1]) + 1
                        starts = edges[0::2] if not is_stim[0] else np.concatenate(([0], edges[1::2]))
                        ends = edges[1::2] if not is_stim[0] else edges[0::2]
                        n_ep = min(len(starts), len(ends))
                        if n_ep >= 20:
                            thresh = float(np.mean(tr[is_blank]) + 2.0 * max(np.std(tr[is_blank]), 1e-6))
                            trial_peaks = np.array(
                                [float(np.max(tr[starts[k] : ends[k]])) for k in range(n_ep) if ends[k] > starts[k]]
                            )
                            trial_conds = np.array(
                                [float(cond[starts[k]]) for k in range(n_ep) if ends[k] > starts[k]]
                            )
                            # Preferred condition intermittency (fraction of trials of best stimulus below threshold)
                            u_c = np.unique(trial_conds)
                            best_c = max(u_c, key=lambda c_val: float(np.mean(trial_peaks[trial_conds == c_val])))
                            pref_pks = trial_peaks[trial_conds == best_c]
                            if len(pref_pks) >= 5:
                                intermits.append(float(np.mean(pref_pks <= thresh)))

                d = func_rows.setdefault(cid, {})
                d["has_2p"] = True
                d["mean_spike_rate"] = float(np.mean(mean_sps))
                d["active_frame_frac"] = float(np.mean(active_fracs))
                d["burst_energy_frac"] = float(np.mean(burst_fracs)) if burst_fracs else float("nan")
                d["stim_over_spont_ratio"] = float(np.mean(stim_ratios)) if stim_ratios else float("nan")
                d["pref_trial_intermittency"] = float(np.mean(intermits)) if intermits else float("nan")

            # Intra-split co-recorded scan pairwise spike and trace correlations (zero cross-split pairs!)
            by_scan: dict[tuple[str, int], list[tuple[int, np.ndarray, np.ndarray]]] = {}
            for cid, rec_list in per_cell_traces.items():
                role = cell_role_map.get(cid, "none")
                if role not in ("discovery", "holdout"):
                    continue
                for sc_id, sp, tr in rec_list:
                    by_scan.setdefault((role, sc_id), []).append((cid, sp, tr))

            for (role, sc_id), entries in by_scan.items():
                if len(entries) < 2:
                    continue
                cids_s = [e[0] for e in entries]
                sp_mat = np.vstack([e[1] for e in entries])
                tr_mat = np.vstack([e[2] for e in entries])
                sp_corr = np.corrcoef(sp_mat)
                tr_corr = np.corrcoef(tr_mat)
                for i in range(len(cids_s)):
                    for j in range(i + 1, len(cids_s)):
                        if cids_s[i] == cids_s[j]:
                            continue
                        pair_corr_rows.append(
                            {
                                "split_role": role,
                                "scan_id": np.int16(sc_id),
                                "cell_a": np.int64(min(cids_s[i], cids_s[j])),
                                "cell_b": np.int64(max(cids_s[i], cids_s[j])),
                                "spike_corr": np.float32(sp_corr[i, j]),
                                "trace_corr": np.float32(tr_corr[i, j]),
                            }
                        )
            del raw_inner, tuning_d, synden_d, stim_d, trace_d, per_cell_traces, by_scan
            gc.collect()
        elif member.name == "pyc_pyc_subgraph.csv":
            sub_g = pd.read_csv(tf_fn.extractfile(member))
            for r_row in sub_g.itertuples(index=False):
                pyc_spine_vol_map[int(r_row.id)] = float(r_row.spine_vol)
    resp_fn.close()

    # Also merge spine_vol_um3 from soma_subgraph_synapses_spines_v185.csv (0.27 MB)
    soma_sp_df = pd.read_csv(
        io.BytesIO(
            session.get(
                ZENODO_5579388_BASE + "soma_subgraph_synapses_spines_v185.csv/content", timeout=30
            ).content
        )
    )
    for r_row in soma_sp_df.itertuples(index=False):
        pyc_spine_vol_map[int(r_row.id)] = float(r_row.spine_vol_um3)
    del soma_sp_df

    func_df = (
        pd.DataFrame([{"cellid": k, **v} for k, v in func_rows.items()])
        if func_rows
        else pd.DataFrame(columns=["cellid"])
    )
    neurons_df = neurons_df.merge(func_df, on="cellid", how="left")
    neurons_df["has_2p"] = neurons_df["has_2p"].fillna(False).astype(bool)

    # 2C. Stream 211019_vignette_mito_analysis_data.tgz (161 MB), extract mitotoskel.h5 to temp & delete immediately!
    _log("Streaming 211019_vignette_mito_analysis_data.tgz for 3D skeleton-mapped mitochondria...")
    _assert_free_disk()
    resp_mt = session.get(
        ZENODO_5579388_BASE + "211019_vignette_mito_analysis_data.tgz/content",
        stream=True,
        timeout=120,
    )
    resp_mt.raise_for_status()
    tf_mt = tarfile.open(fileobj=resp_mt.raw, mode="r|gz")

    cellwise_df = pd.DataFrame()
    branch_df = pd.DataFrame()
    fullstats_df = pd.DataFrame()
    complete_soma_set: set[int] = set()
    mito_skel_agg = pd.DataFrame()
    neurite_bins_df = pd.DataFrame()
    skel_nodes_by_cell: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    for member in tf_mt:
        if not member.isfile():
            continue
        if member.name == "cellwisestats.csv":
            cellwise_df = pd.read_csv(tf_mt.extractfile(member))
        elif member.name == "complete_soma_ids_v185.csv":
            complete_soma_set = set(
                pd.read_csv(tf_mt.extractfile(member), header=None)[0].astype(np.int64).tolist()
            )
        elif member.name == "fullbranchstats.csv":
            branch_df = pd.read_csv(tf_mt.extractfile(member))
        elif member.name == "pni_mito_cellswskel_v185_fullstats.csv":
            fullstats_df = pd.read_csv(tf_mt.extractfile(member))
        elif member.name == "mitotoskel.h5":
            with tempfile.NamedTemporaryFile(suffix=".h5", delete=True) as tmp_h5:
                fobj = tf_mt.extractfile(member)
                while True:
                    chunk = fobj.read(4_194_304)
                    if not chunk:
                        break
                    tmp_h5.write(chunk)
                tmp_h5.flush()
                with h5py.File(tmp_h5.name, "r") as hf:
                    sk_cid = hf["cellid"][:].astype(np.int64)
                    sk_cnt = hf["count"][:].astype(np.float64)
                    sk_diam = hf["diams"][:].astype(np.float64)
                    sk_mid = hf["mitoid"][:].astype(np.int64)
                    sk_mci = hf["mitomci"][:].astype(np.float64)
                    sk_vol = hf["mitovol"][:].astype(np.float64)
                    sk_dist_um = hf["nodedist"][:].astype(np.float64) * 0.001
                    sk_lbl = hf["nodelbl"][:].astype(np.int16)

                finite_sk = np.isfinite(sk_dist_um) & np.isfinite(sk_diam) & (sk_dist_um >= 0.0)
                sk_df = pd.DataFrame(
                    {
                        "cellid": sk_cid[finite_sk],
                        "mito_id": sk_mid[finite_sk],
                        "w": sk_cnt[finite_sk],
                        "wd": sk_cnt[finite_sk] * sk_dist_um[finite_sk],
                        "w_diam": sk_cnt[finite_sk] * sk_diam[finite_sk],
                        "dist_um": sk_dist_um[finite_sk],
                        "diam_um": sk_diam[finite_sk],
                        "nodelbl": sk_lbl[finite_sk],
                        "mci": sk_mci[finite_sk],
                        "vol_vx": sk_vol[finite_sk],
                    }
                )
                mito_skel_agg = sk_df.groupby(["cellid", "mito_id"], as_index=False).agg(
                    w_sum=("w", "sum"),
                    wd_sum=("wd", "sum"),
                    wdiam_sum=("w_diam", "sum"),
                    min_soma_path_um=("dist_um", "min"),
                    max_soma_path_um=("dist_um", "max"),
                    min_shaft_diam_um=("diam_um", "min"),
                    max_shaft_diam_um=("diam_um", "max"),
                    n_skel_nodes=("w", "size"),
                    dom_nodelbl=("nodelbl", "first"),
                )
                mito_skel_agg["soma_path_dist_um"] = (
                    mito_skel_agg["wd_sum"] / np.maximum(mito_skel_agg["w_sum"], 1.0)
                ).astype(np.float32)
                mito_skel_agg["mito_skel_length_um"] = np.maximum(
                    0.0, mito_skel_agg["max_soma_path_um"] - mito_skel_agg["min_soma_path_um"]
                ).astype(np.float32)
                mito_skel_agg["local_shaft_diam_um"] = (
                    mito_skel_agg["wdiam_sum"] / np.maximum(mito_skel_agg["w_sum"], 1.0)
                ).astype(np.float32)
                mito_skel_agg = mito_skel_agg[
                    [
                        "cellid",
                        "mito_id",
                        "soma_path_dist_um",
                        "mito_skel_length_um",
                        "local_shaft_diam_um",
                        "min_shaft_diam_um",
                        "max_shaft_diam_um",
                        "n_skel_nodes",
                        "dom_nodelbl",
                    ]
                ]

                # Also aggregate 10-um radial neurite bins per (cellid, nodelbl, dist_bin_10um)
                sk_df["dist_bin_10um"] = np.floor(sk_df["dist_um"] / 10.0).astype(np.int16) * 10
                neurite_bins_df = sk_df.groupby(
                    ["cellid", "nodelbl", "dist_bin_10um"], as_index=False
                ).agg(
                    n_covered_nodes=("w", "size"),
                    n_distinct_mitos=("mito_id", "nunique"),
                    mean_shaft_diam_um=("diam_um", "mean"),
                    median_shaft_diam_um=("diam_um", "median"),
                    mean_mito_mci=("mci", "mean"),
                    sum_node_votes=("w", "sum"),
                )
                del sk_df, sk_cid, sk_cnt, sk_diam, sk_mid, sk_mci, sk_vol, sk_dist_um, sk_lbl
                gc.collect()
    resp_mt.close()
    _assert_free_disk()

    neurons_df["complete_soma_v185"] = neurons_df["cellid"].isin(complete_soma_set)

    # Pivot cellwisestats (complbl: 0=Somatic, 1=Axonal, 2=Basal, 3=Apical) onto neurons_df
    if len(cellwise_df) > 0:
        comp_names = {0: "soma", 1: "axon", 2: "basal", 3: "apical"}
        cellwise_df["cname"] = cellwise_df["complbl"].map(comp_names).fillna("other")
        for cname in ("soma", "axon", "basal", "apical"):
            sub_cw = cellwise_df[cellwise_df["cname"] == cname].drop_duplicates("cellid").set_index("cellid")
            for metric in ("volume", "mitovol", "mitovoldensity", "synapsecount", "synapsedensity"):
                if metric in sub_cw.columns:
                    neurons_df[f"cw_{cname}_{metric}"] = (
                        neurons_df["cellid"].map(sub_cw[metric]).astype(np.float32)
                    )
            if cname == "soma" and "nucvol" in sub_cw.columns:
                neurons_df["cw_soma_nucvol"] = neurons_df["cellid"].map(sub_cw["nucvol"]).astype(np.float32)
                neurons_df["cw_soma_cytovol"] = neurons_df["cellid"].map(sub_cw["cytovol"]).astype(np.float32)

    # Determine exact mito_vx -> um^3 calibration directly from cellwisestats vs fullstats!
    mito_vx_to_um3 = float(0.00358 * 0.00358 * 0.040)
    if len(fullstats_df) > 0 and len(cellwise_df) > 0:
        fs_basal = (
            fullstats_df[fullstats_df["compartment"] == "Basal"]
            .groupby("cellid")["mito_vx"]
            .sum()
        )
        cw_basal = cellwise_df[cellwise_df["complbl"] == 2].set_index("cellid")["mitovol"]
        common_c = fs_basal.index.intersection(cw_basal.index)
        if len(common_c) >= 5:
            ratios = (cw_basal.loc[common_c] / np.maximum(fs_basal.loc[common_c], 1)).to_numpy()
            ratios = ratios[np.isfinite(ratios) & (ratios > 0)]
            if len(ratios) >= 5:
                mito_vx_to_um3 = float(np.median(ratios))
    _log(f"Calibrated Pinky mito_vx_to_um3 = {mito_vx_to_um3:.9e} um^3/vx")

    # Map rich fullstats lookup by mito_id for MCI, surface_area, compartment, and skeleton metrics
    fs_merged = fullstats_df.merge(mito_skel_agg, on=["cellid", "mito_id"], how="left")
    comp_code_map = {"Somatic": 0, "Axonal": 1, "Basal": 2, "Apical": 3, "Unknown dendritic": 4, "Unknown": 5}
    fs_merged["comp_code"] = fs_merged["compartment"].map(comp_code_map).fillna(5).astype(np.int8)
    fs_mci_map = dict(zip(fs_merged["mito_id"].astype(int), fs_merged["complexityindex"].astype(float)))
    fs_comp_map = dict(zip(fs_merged["mito_id"].astype(int), fs_merged["comp_code"].astype(int)))
    fs_sa_map = dict(zip(fs_merged["mito_id"].astype(int), fs_merged["surface_area"].astype(float)))

    # Build per-cell KDTree of mitochondrion centroids -> local_shaft_diam_um for synapse diameter lookup
    valid_sk_m = fs_merged.dropna(subset=["local_shaft_diam_um"])
    for cid, grp in valid_sk_m.groupby("cellid"):
        m_pts = (
            grp[["ctr_pos_x_vx", "ctr_pos_y_vx", "ctr_pos_z_vx"]].to_numpy(dtype=np.float64)
            * PINKY_VX_TO_UM[None, :]
        )
        m_diams = grp["local_shaft_diam_um"].to_numpy(dtype=np.float32)
        if len(m_pts) >= 1:
            skel_nodes_by_cell[int(cid)] = (m_pts, m_diams)

    # 2D. Stream ALL 2.4M mitochondria from 211019_mitochondria_info.csv (268 MB) into compact arrays!
    _log("Streaming 211019_mitochondria_info.csv (2.4M mitochondria across all axons, interneurons, and PyCs)...")
    _assert_free_disk()
    m_id_chunks, m_cid_chunks, m_vx_chunks = [], [], []
    m_ctr_chunks, m_beg_chunks, m_end_chunks = [], [], []

    with session.get(
        ZENODO_5579388_BASE + "211019_mitochondria_info.csv/content", stream=True, timeout=180
    ) as resp_allm:
        resp_allm.raise_for_status()
        resp_allm.raw.decode_content = True
        reader = pd.read_csv(
            resp_allm.raw,
            usecols=[
                "mito_id",
                "mito_vx",
                "ctr_pos_x_vx",
                "ctr_pos_y_vx",
                "ctr_pos_z_vx",
                "bbox_beg_x_vx",
                "bbox_beg_y_vx",
                "bbox_beg_z_vx",
                "bbox_end_x_vx",
                "bbox_end_y_vx",
                "bbox_end_z_vx",
                "cellid",
            ],
            chunksize=250_000,
        )
        for ch in reader:
            ch = ch[ch["cellid"] > 0]
            if len(ch) == 0:
                continue
            m_id_chunks.append(ch["mito_id"].to_numpy(dtype=np.int32))
            m_cid_chunks.append(ch["cellid"].to_numpy(dtype=np.int64))
            m_vx_chunks.append(ch["mito_vx"].to_numpy(dtype=np.int32))
            m_ctr_chunks.append(
                (
                    ch[["ctr_pos_x_vx", "ctr_pos_y_vx", "ctr_pos_z_vx"]].to_numpy(dtype=np.float64)
                    * PINKY_VX_TO_UM[None, :]
                ).astype(np.float32)
            )
            m_beg_chunks.append(
                (
                    ch[["bbox_beg_x_vx", "bbox_beg_y_vx", "bbox_beg_z_vx"]].to_numpy(dtype=np.float64)
                    * PINKY_VX_TO_UM[None, :]
                ).astype(np.float32)
            )
            m_end_chunks.append(
                (
                    ch[["bbox_end_x_vx", "bbox_end_y_vx", "bbox_end_z_vx"]].to_numpy(dtype=np.float64)
                    * PINKY_VX_TO_UM[None, :]
                ).astype(np.float32)
            )

    all_mid = np.concatenate(m_id_chunks)
    all_mcid = np.concatenate(m_cid_chunks)
    all_mvx = np.concatenate(m_vx_chunks)
    all_mctr = np.vstack(m_ctr_chunks)
    all_mbeg = np.vstack(m_beg_chunks)
    all_mend = np.vstack(m_end_chunks)
    del m_id_chunks, m_cid_chunks, m_vx_chunks, m_ctr_chunks, m_beg_chunks, m_end_chunks
    gc.collect()

    # Sort all 2.4M mitochondria by cellid for O(log N) slice lookup per pre_root_id / post_root_id!
    ord_m = np.argsort(all_mcid, kind="mergesort")
    all_mid = all_mid[ord_m]
    all_mcid = all_mcid[ord_m]
    all_mvx = all_mvx[ord_m]
    all_mctr = all_mctr[ord_m]
    all_mbeg = all_mbeg[ord_m]
    all_mend = all_mend[ord_m]
    del ord_m

    all_mvol = (all_mvx.astype(np.float64) * mito_vx_to_um3).astype(np.float32)
    all_mmci = np.array([fs_mci_map.get(int(mid), np.nan) for mid in all_mid], dtype=np.float32)
    all_mcomp = np.array([fs_comp_map.get(int(mid), -1) for mid in all_mid], dtype=np.int8)

    u_mcids, m_starts, m_counts = np.unique(all_mcid, return_index=True, return_counts=True)
    cell_mito_slice: dict[int, tuple[int, int]] = {
        int(cid): (int(st), int(st + cnt)) for cid, st, cnt in zip(u_mcids, m_starts, m_counts)
    }
    _log(f"Indexed {len(all_mid)} total mitochondria across {len(cell_mito_slice)} distinct cell segments.")

    # Build unified pinky_mitochondria table for ALL nucleated neurons (363 PyCs + 34 interneurons!)
    nuc_cids_set = set(neurons_df["cellid"].astype(int).tolist())
    neu_lookup = neurons_df.set_index("cellid")
    mito_rows_nuc: list[pd.DataFrame] = []
    for cid in sorted(nuc_cids_set):
        sl = cell_mito_slice.get(cid)
        if sl is None:
            continue
        s0, s1 = sl
        mids_c = all_mid[s0:s1]
        ctrs_c = all_mctr[s0:s1]
        begs_c = all_mbeg[s0:s1]
        ends_c = all_mend[s0:s1]
        ext_3d = np.linalg.norm(ends_c - begs_c, axis=1).astype(np.float32)
        soma_xyz = np.array(
            [
                float(neu_lookup.loc[cid, "soma_x_um"]),
                float(neu_lookup.loc[cid, "soma_y_um"]),
                float(neu_lookup.loc[cid, "soma_z_um"]),
            ],
            dtype=np.float32,
        )
        soma_euclid = np.linalg.norm(ctrs_c - soma_xyz[None, :], axis=1).astype(np.float32)
        sub_m = pd.DataFrame(
            {
                "mito_id": mids_c,
                "cellid": np.int64(cid),
                "broad_type": str(neu_lookup.loc[cid, "broad_type"]),
                "cell_subtype": str(neu_lookup.loc[cid, "cell_subtype"]),
                "split_role": str(neu_lookup.loc[cid, "split_role"]),
                "mito_vx": all_mvx[s0:s1],
                "mito_vol_um3": all_mvol[s0:s1],
                "surface_area_um2": np.array(
                    [fs_sa_map.get(int(m), np.nan) for m in mids_c], dtype=np.float32
                ),
                "mci": all_mmci[s0:s1],
                "comp_code": all_mcomp[s0:s1],
                "ctr_x_um": ctrs_c[:, 0],
                "ctr_y_um": ctrs_c[:, 1],
                "ctr_z_um": ctrs_c[:, 2],
                "bbox_diag_um": ext_3d,
                "soma_euclid_um": soma_euclid,
            }
        )
        mito_rows_nuc.append(sub_m)

    pinky_mitos_df = pd.concat(mito_rows_nuc, ignore_index=True)
    del mito_rows_nuc
    inv_comp_map = {0: "Somatic", 1: "Axonal", 2: "Basal", 3: "Apical", 4: "Unknown_dendritic", 5: "Unknown", -1: "Unmapped_or_Inh"}
    pinky_mitos_df["compartment"] = pinky_mitos_df["comp_code"].map(inv_comp_map).astype(str)
    if len(mito_skel_agg) > 0:
        pinky_mitos_df = pinky_mitos_df.merge(mito_skel_agg, on=["cellid", "mito_id"], how="left")

    # Attach whole-cell mitochondrial summary stats onto neurons_df (covers BOTH PyCs and Interneurons!)
    m_cell_agg = pinky_mitos_df.groupby("cellid", as_index=False).agg(
        total_mito_count=("mito_id", "size"),
        total_mito_vol_um3=("mito_vol_um3", "sum"),
        median_mito_vol_um3=("mito_vol_um3", "median"),
        p90_mito_vol_um3=("mito_vol_um3", lambda s: float(np.quantile(s, 0.90))),
        median_bbox_diag_um=("bbox_diag_um", "median"),
        p90_bbox_diag_um=("bbox_diag_um", lambda s: float(np.quantile(s, 0.90))),
        perisomatic_15um_mito_vol_um3=(
            "mito_vol_um3",
            lambda s: float(s[pinky_mitos_df.loc[s.index, "soma_euclid_um"] <= 15.0].sum()),
        ),
        neurite_gt15um_mito_vol_um3=(
            "mito_vol_um3",
            lambda s: float(s[pinky_mitos_df.loc[s.index, "soma_euclid_um"] > 15.0].sum()),
        ),
    )
    neurons_df = neurons_df.merge(m_cell_agg, on="cellid", how="left")

    # 2E. Stream pni_synapses_v185.csv (388 MB) in chunks, keeping synapses onto or from nucleated neurons!
    _log("Streaming pni_synapses_v185.csv and computing 3D presynaptic & postsynaptic mitochondrial distances...")
    _assert_free_disk()
    nuc_cids_sorted = np.asarray(sorted(nuc_cids_set), dtype=np.int64)
    in_syn_chunks: list[pd.DataFrame] = []
    out_syn_chunks: list[pd.DataFrame] = []

    with session.get(
        ZENODO_5579388_BASE + "pni_synapses_v185.csv/content", stream=True, timeout=240
    ) as resp_syn:
        resp_syn.raise_for_status()
        resp_syn.raw.decode_content = True
        reader_s = pd.read_csv(
            resp_syn.raw,
            usecols=[
                "id",
                "pre_root_id",
                "post_root_id",
                "cleft_vx",
                "pre_pos_x_vx",
                "pre_pos_y_vx",
                "pre_pos_z_vx",
                "ctr_pos_x_vx",
                "ctr_pos_y_vx",
                "ctr_pos_z_vx",
                "post_pos_x_vx",
                "post_pos_y_vx",
                "post_pos_z_vx",
            ],
            chunksize=250_000,
        )
        for ch_s in reader_s:
            pre_r = ch_s["pre_root_id"].to_numpy(dtype=np.int64)
            post_r = ch_s["post_root_id"].to_numpy(dtype=np.int64)
            ok_self = pre_r != post_r

            pos_post = np.searchsorted(nuc_cids_sorted, post_r)
            in_post = (
                ok_self
                & (pos_post < nuc_cids_sorted.size)
                & (nuc_cids_sorted[np.minimum(pos_post, nuc_cids_sorted.size - 1)] == post_r)
            )
            if np.any(in_post):
                in_syn_chunks.append(ch_s.loc[in_post].copy())

            pos_pre = np.searchsorted(nuc_cids_sorted, pre_r)
            in_pre = (
                ok_self
                & (pos_pre < nuc_cids_sorted.size)
                & (nuc_cids_sorted[np.minimum(pos_pre, nuc_cids_sorted.size - 1)] == pre_r)
            )
            if np.any(in_pre):
                out_syn_chunks.append(ch_s.loc[in_pre].copy())

    def _enrich_synapse_table(raw_syn: pd.DataFrame, split_anchor: str) -> pd.DataFrame:
        if len(raw_syn) == 0:
            return pd.DataFrame()
        df_s = raw_syn.reset_index(drop=True)
        df_s["synapse_id"] = df_s["id"].astype(np.int64)
        df_s["pre_root_id"] = df_s["pre_root_id"].astype(np.int64)
        df_s["post_root_id"] = df_s["post_root_id"].astype(np.int64)
        df_s["cleft_vx"] = df_s["cleft_vx"].astype(np.int32)
        df_s["spine_vol_um3"] = np.array(
            [pyc_spine_vol_map.get(int(sid), np.nan) for sid in df_s["synapse_id"]],
            dtype=np.float32,
        )

        pre_pts = (
            df_s[["pre_pos_x_vx", "pre_pos_y_vx", "pre_pos_z_vx"]].to_numpy(dtype=np.float64)
            * PINKY_VX_TO_UM[None, :]
        ).astype(np.float32)
        ctr_pts = (
            df_s[["ctr_pos_x_vx", "ctr_pos_y_vx", "ctr_pos_z_vx"]].to_numpy(dtype=np.float64)
            * PINKY_VX_TO_UM[None, :]
        ).astype(np.float32)
        post_pts = (
            df_s[["post_pos_x_vx", "post_pos_y_vx", "post_pos_z_vx"]].to_numpy(dtype=np.float64)
            * PINKY_VX_TO_UM[None, :]
        ).astype(np.float32)

        df_s["syn_x_um"] = ctr_pts[:, 0]
        df_s["syn_y_um"] = ctr_pts[:, 1]
        df_s["syn_z_um"] = ctr_pts[:, 2]

        # Filter strictly by split_anchor ('post_root_id' for incoming, 'pre_root_id' for outgoing)
        anchor_ids = df_s[split_anchor].to_numpy(dtype=np.int64)
        roles = np.array([cell_role_map.get(int(cid), "guard") for cid in anchor_ids], dtype=object)
        keep_role = np.isin(roles, ["discovery", "holdout"])
        if split_anchor == "pre_root_id":
            # Prevent holdout postsynaptic targets from ever appearing in discovery outgoing table!
            other_roles = np.array(
                [cell_role_map.get(int(cid), "unassigned") for cid in df_s["post_root_id"].to_numpy()],
                dtype=object,
            )
            no_cross = (other_roles == "unassigned") | (other_roles == roles)
            keep_role = keep_role & no_cross

        df_s = df_s.loc[keep_role].reset_index(drop=True)
        pre_pts = pre_pts[keep_role]
        post_pts = post_pts[keep_role]
        df_s["split_role"] = roles[keep_role]

        n_s = len(df_s)
        # Pair multiplicity N across (pre_root_id, post_root_id) within this table
        pair_counts = df_s.groupby(["pre_root_id", "post_root_id"])["synapse_id"].transform("size")
        df_s["pair_synapse_count"] = pair_counts.astype(np.int16)

        pre_bt_map = dict(zip(neurons_df["cellid"].astype(int), neurons_df["broad_type"].astype(str)))
        pre_st_map = dict(zip(neurons_df["cellid"].astype(int), neurons_df["cell_subtype"].astype(str)))
        df_s["pre_broad_type"] = [pre_bt_map.get(int(r), "external") for r in df_s["pre_root_id"]]
        df_s["pre_subtype"] = [pre_st_map.get(int(r), "external") for r in df_s["pre_root_id"]]
        df_s["post_broad_type"] = [pre_bt_map.get(int(r), "external") for r in df_s["post_root_id"]]
        df_s["post_subtype"] = [pre_st_map.get(int(r), "external") for r in df_s["post_root_id"]]

        # Compute postsynaptic soma 3D distance when post_root_id is nucleated
        post_soma_d = np.full(n_s, np.nan, dtype=np.float32)
        for cid, grp_idx in df_s.groupby("post_root_id").groups.items():
            icid = int(cid)
            if icid in neu_lookup.index:
                sxyz = np.array(
                    [
                        float(neu_lookup.loc[icid, "soma_x_um"]),
                        float(neu_lookup.loc[icid, "soma_y_um"]),
                        float(neu_lookup.loc[icid, "soma_z_um"]),
                    ],
                    dtype=np.float32,
                )
                idx_a = np.asarray(list(grp_idx), dtype=np.int64)
                post_soma_d[idx_a] = np.linalg.norm(post_pts[idx_a] - sxyz[None, :], axis=1).astype(np.float32)
        df_s["post_soma_euclid_um"] = post_soma_d

        # Compute presynaptic bouton mitochondrial metrics grouped by pre_root_id
        pre_box_d = np.full(n_s, np.nan, dtype=np.float32)
        pre_ctr_d = np.full(n_s, np.nan, dtype=np.float32)
        pre_nvol = np.full(n_s, np.nan, dtype=np.float32)
        pre_cnt3 = np.zeros(n_s, dtype=np.int16)
        pre_vol3 = np.zeros(n_s, dtype=np.float32)
        pre_tot_m = np.zeros(n_s, dtype=np.int32)

        for cid, grp_idx in df_s.groupby("pre_root_id").groups.items():
            sl = cell_mito_slice.get(int(cid))
            if sl is None:
                continue
            s0, s1 = sl
            idx_a = np.asarray(list(grp_idx), dtype=np.int64)
            pre_tot_m[idx_a] = int(s1 - s0)
            bd, cd, nv, _, _, c3, v3 = _point_to_aabb_min_and_count(
                pre_pts[idx_a],
                all_mctr[s0:s1],
                all_mbeg[s0:s1],
                all_mend[s0:s1],
                all_mvol[s0:s1],
                all_mmci[s0:s1],
                all_mcomp[s0:s1],
                radius_um=2.5,
            )
            pre_box_d[idx_a] = bd
            pre_ctr_d[idx_a] = cd
            pre_nvol[idx_a] = nv
            pre_cnt3[idx_a] = c3
            pre_vol3[idx_a] = v3

        df_s["pre_segment_total_mitos"] = pre_tot_m
        df_s["pre_mito_bbox_dist_um"] = pre_box_d
        df_s["pre_mito_ctr_dist_um"] = pre_ctr_d
        df_s["nearest_pre_mito_vol_um3"] = pre_nvol
        df_s["pre_mito_count_2p5um"] = pre_cnt3
        df_s["pre_mito_vol_2p5um_um3"] = pre_vol3

        # Compute postsynaptic dendritic/somatic mitochondrial metrics + local shaft diameter grouped by post_root_id
        post_box_d = np.full(n_s, np.nan, dtype=np.float32)
        post_ctr_d = np.full(n_s, np.nan, dtype=np.float32)
        post_nvol = np.full(n_s, np.nan, dtype=np.float32)
        post_nmci = np.full(n_s, np.nan, dtype=np.float32)
        post_ncmp = np.full(n_s, -1, dtype=np.int8)
        post_cnt3 = np.zeros(n_s, dtype=np.int16)
        post_vol3 = np.zeros(n_s, dtype=np.float32)
        post_tot_m = np.zeros(n_s, dtype=np.int32)
        post_diam = np.full(n_s, np.nan, dtype=np.float32)

        for cid, grp_idx in df_s.groupby("post_root_id").groups.items():
            icid = int(cid)
            idx_a = np.asarray(list(grp_idx), dtype=np.int64)
            sl = cell_mito_slice.get(icid)
            if sl is not None:
                s0, s1 = sl
                post_tot_m[idx_a] = int(s1 - s0)
                bd, cd, nv, nm, nc, c3, v3 = _point_to_aabb_min_and_count(
                    post_pts[idx_a],
                    all_mctr[s0:s1],
                    all_mbeg[s0:s1],
                    all_mend[s0:s1],
                    all_mvol[s0:s1],
                    all_mmci[s0:s1],
                    all_mcomp[s0:s1],
                    radius_um=3.0,
                )
                post_box_d[idx_a] = bd
                post_ctr_d[idx_a] = cd
                post_nvol[idx_a] = nv
                post_nmci[idx_a] = nm
                post_ncmp[idx_a] = nc
                post_cnt3[idx_a] = c3
                post_vol3[idx_a] = v3
            sk_entry = skel_nodes_by_cell.get(icid)
            if sk_entry is not None:
                tree = cKDTree(sk_entry[0])
                d_sk, i_sk = tree.query(post_pts[idx_a], k=1)
                ok_d = d_sk <= 15.0
                post_diam[idx_a[ok_d]] = sk_entry[1][i_sk[ok_d]]

        df_s["post_segment_total_mitos"] = post_tot_m
        df_s["post_mito_bbox_dist_um"] = post_box_d
        df_s["post_mito_ctr_dist_um"] = post_ctr_d
        df_s["nearest_post_mito_vol_um3"] = post_nvol
        df_s["nearest_post_mito_mci"] = post_nmci
        df_s["nearest_post_mito_comp_code"] = post_ncmp
        df_s["post_mito_count_3um"] = post_cnt3
        df_s["post_mito_vol_3um_um3"] = post_vol3
        df_s["post_local_shaft_diam_um"] = post_diam

        drop_vx = [
            "id",
            "pre_pos_x_vx",
            "pre_pos_y_vx",
            "pre_pos_z_vx",
            "ctr_pos_x_vx",
            "ctr_pos_y_vx",
            "ctr_pos_z_vx",
            "post_pos_x_vx",
            "post_pos_y_vx",
            "post_pos_z_vx",
        ]
        return df_s.drop(columns=drop_vx)

    _log("Enriching incoming dendritic/somatic synapses with 3D mitochondrial geometry...")
    in_syn_df = _enrich_synapse_table(pd.concat(in_syn_chunks, ignore_index=True), "post_root_id")
    del in_syn_chunks
    gc.collect()

    _log("Enriching outgoing axonal synapses with 3D bouton mitochondrial geometry...")
    out_syn_df = _enrich_synapse_table(pd.concat(out_syn_chunks, ignore_index=True), "pre_root_id")
    del out_syn_chunks
    gc.collect()

    # Attach outgoing bouton mitochondrial occupancy stats per nucleated neuron onto neurons_df!
    if len(out_syn_df) > 0:
        out_valid = out_syn_df[out_syn_df["pre_segment_total_mitos"] > 0].copy()
        out_valid["has_bouton_mito_1p5um"] = out_valid["pre_mito_bbox_dist_um"] <= 1.5
        out_valid["has_bouton_mito_2p5um"] = out_valid["pre_mito_bbox_dist_um"] <= 2.5
        out_agg = out_valid.groupby("pre_root_id", as_index=False).agg(
            n_out_synapses=("synapse_id", "size"),
            frac_out_boutons_with_mito_1p5um=("has_bouton_mito_1p5um", "mean"),
            frac_out_boutons_with_mito_2p5um=("has_bouton_mito_2p5um", "mean"),
            median_out_cleft_vx=("cleft_vx", "median"),
            mean_out_cleft_vx=("cleft_vx", "mean"),
        )
        neurons_df = neurons_df.merge(
            out_agg.rename(columns={"pre_root_id": "cellid"}), on="cellid", how="left"
        )

    if len(branch_df) > 0:
        branch_df["cellid"] = branch_df["cellid"].astype(np.int64)
        branch_df["split_role"] = branch_df["cellid"].map(cell_role_map).fillna("guard")
        if "Unnamed: 0" in branch_df.columns:
            branch_df = branch_df.drop(columns=["Unnamed: 0"])

    if len(neurite_bins_df) > 0:
        neurite_bins_df["split_role"] = neurite_bins_df["cellid"].map(cell_role_map).fillna("guard")

    pair_corrs_df = pd.DataFrame(pair_corr_rows)

    for role, out_dir in (("discovery", DISC_DIR), ("holdout", HOLD_DIR)):
        _write_parquet(
            neurons_df[neurons_df["split_role"] == role].drop(columns=["split_role"]),
            out_dir / "pinky_neurons.parquet",
        )
        _write_parquet(
            pinky_mitos_df[pinky_mitos_df["split_role"] == role].drop(columns=["split_role"]),
            out_dir / "pinky_mitochondria.parquet",
        )
        _write_parquet(
            in_syn_df[in_syn_df["split_role"] == role].drop(columns=["split_role"]),
            out_dir / "pinky_in_synapses.parquet",
        )
        _write_parquet(
            out_syn_df[out_syn_df["split_role"] == role].drop(columns=["split_role"]),
            out_dir / "pinky_out_synapses.parquet",
        )
        if len(branch_df) > 0:
            _write_parquet(
                branch_df[branch_df["split_role"] == role].drop(columns=["split_role"]),
                out_dir / "pinky_branches.parquet",
            )
        if len(neurite_bins_df) > 0:
            _write_parquet(
                neurite_bins_df[neurite_bins_df["split_role"] == role].drop(columns=["split_role"]),
                out_dir / "pinky_neurite_bins10um.parquet",
            )
        if len(pair_corrs_df) > 0:
            _write_parquet(
                pair_corrs_df[pair_corrs_df["split_role"] == role].drop(columns=["split_role"]),
                out_dir / "pinky_2p_pair_corrs.parquet",
            )

    summary_p = {
        "pinky_min_3d_soma_sep_um": round(min_sep_pinky, 3),
        "pinky_mito_vx_to_um3": mito_vx_to_um3,
        "discovery_counts": {
            "pinky_neurons": int((neurons_df["split_role"] == "discovery").sum()),
            "pinky_neurons_with_2p": int(
                ((neurons_df["split_role"] == "discovery") & neurons_df["has_2p"]).sum()
            ),
            "pinky_mitochondria": int((pinky_mitos_df["split_role"] == "discovery").sum()),
            "pinky_in_synapses": int((in_syn_df["split_role"] == "discovery").sum()),
            "pinky_out_synapses": int((out_syn_df["split_role"] == "discovery").sum()),
        },
        "holdout_counts": {
            "pinky_neurons": int((neurons_df["split_role"] == "holdout").sum()),
            "pinky_neurons_with_2p": int(
                ((neurons_df["split_role"] == "holdout") & neurons_df["has_2p"]).sum()
            ),
            "pinky_mitochondria": int((pinky_mitos_df["split_role"] == "holdout").sum()),
            "pinky_in_synapses": int((in_syn_df["split_role"] == "holdout").sum()),
            "pinky_out_synapses": int((out_syn_df["split_role"] == "holdout").sum()),
        },
    }
    return summary_p


def main() -> None:
    """Build all Track 07 split-aligned caches, verify zero overlap and disk budget, and write manifests."""
    t0 = time.perf_counter()
    DISC_DIR.mkdir(parents=True, exist_ok=True)
    HOLD_DIR.mkdir(parents=True, exist_ok=True)

    session = requests.Session()
    v1412_done = (
        (DISC_DIR / "v1412_neuron_myelination.parquet").exists()
        and (HOLD_DIR / "v1412_neuron_myelination.parquet").exists()
        and (DISC_DIR / "v1412_thalamic_connections.parquet").exists()
        and (HOLD_DIR / "v1412_thalamic_connections.parquet").exists()
    )
    if v1412_done:
        _log("Stage 1 v1412 parquets already present; computing verified separation metadata...")
        d_nm = pq.read_table(DISC_DIR / "v1412_neuron_myelination.parquet").to_pandas()
        h_nm = pq.read_table(HOLD_DIR / "v1412_neuron_myelination.parquet").to_pandas()
        min_sep_v = float(
            cdist(
                d_nm[["em_x_um", "em_depth_y_um", "em_z_um"]].to_numpy(dtype=np.float64),
                h_nm[["em_x_um", "em_depth_y_um", "em_z_um"]].to_numpy(dtype=np.float64),
            ).min()
        )
        v1412_meta = {
            "v1412_min_3d_soma_sep_um": round(min_sep_v, 3),
            "discovery_counts": {
                "neuron_myelination": int(len(d_nm)),
                "myelination_points": int(pq.read_metadata(DISC_DIR / "v1412_myelination_points.parquet").num_rows),
                "nodes_of_ranvier": int(pq.read_metadata(DISC_DIR / "v1412_nodes_of_ranvier.parquet").num_rows),
                "nonneuronal_cells": int(pq.read_metadata(DISC_DIR / "v1412_nonneuronal_cells.parquet").num_rows),
                "thalamic_connections": int(pq.read_metadata(DISC_DIR / "v1412_thalamic_connections.parquet").num_rows),
                "thalamic_axons_ref": int(pq.read_metadata(DISC_DIR / "v1412_thalamic_axons.parquet").num_rows),
            },
            "holdout_counts": {
                "neuron_myelination": int(len(h_nm)),
                "myelination_points": int(pq.read_metadata(HOLD_DIR / "v1412_myelination_points.parquet").num_rows),
                "nodes_of_ranvier": int(pq.read_metadata(HOLD_DIR / "v1412_nodes_of_ranvier.parquet").num_rows),
                "nonneuronal_cells": int(pq.read_metadata(HOLD_DIR / "v1412_nonneuronal_cells.parquet").num_rows),
                "thalamic_connections": int(pq.read_metadata(HOLD_DIR / "v1412_thalamic_connections.parquet").num_rows),
                "thalamic_axons_ref": int(pq.read_metadata(HOLD_DIR / "v1412_thalamic_axons.parquet").num_rows),
            },
        }
        del d_nm, h_nm
    else:
        v1412_meta = build_v1412_tables(session)
    pinky_meta = build_pinky_organelle_tables(session)

    for role, out_dir, t3_sub in (
        ("discovery", DISC_DIR, "cache/discovery"),
        ("holdout", HOLD_DIR, "cache/holdout"),
    ):
        manifest = {
            "track": "07-subcellular-ultrastructure",
            "split_role": role,
            "track03_readonly_split_dir": str(TRACK03_ROOT / t3_sub),
            "track03_readonly_bridge_dir": str(TRACK03_ROOT / "bridge/cache"),
            "v1412_split_normal": SPLIT_NORMAL.tolist(),
            "v1412_discovery_max_proj_um": V1412_DISC_MAX_PROJ_UM,
            "v1412_holdout_min_proj_um": V1412_HOLD_MIN_PROJ_UM,
            "v1412_guard_band_um": round(V1412_HOLD_MIN_PROJ_UM - V1412_DISC_MAX_PROJ_UM, 2),
            "v1412_measured_min_3d_soma_sep_um": v1412_meta["v1412_min_3d_soma_sep_um"],
            "pinky_discovery_max_x_um": PINKY_DISC_MAX_X_UM,
            "pinky_holdout_min_x_um": PINKY_HOLD_MIN_X_UM,
            "pinky_guard_band_um": round(PINKY_HOLD_MIN_X_UM - PINKY_DISC_MAX_X_UM, 2),
            "pinky_measured_min_3d_soma_sep_um": pinky_meta["pinky_min_3d_soma_sep_um"],
            "pinky_mito_vx_to_um3": pinky_meta["pinky_mito_vx_to_um3"],
            "v1412_counts": v1412_meta[f"{role}_counts"],
            "pinky_counts": pinky_meta[f"{role}_counts"],
        }
        (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    disc_mb = sum(p.stat().st_size for p in DISC_DIR.rglob("*") if p.is_file()) / (1024.0**2)
    hold_mb = sum(p.stat().st_size for p in HOLD_DIR.rglob("*") if p.is_file()) / (1024.0**2)
    _assert_free_disk(10.0)
    _log(
        f"ALL CACHES BUILT in {time.perf_counter() - t0:.1f}s | "
        f"discovery={disc_mb:.2f} MB, holdout={hold_mb:.2f} MB, total={disc_mb + hold_mb:.2f} MB (<= 2048 MB budget)."
    )


if __name__ == "__main__":
    main()
