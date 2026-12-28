"""Build donor- and animal-disjoint discovery and holdout Patch-seq caches across Mouse and Human cortex.

Streams single-cell SMART-Seq transcriptomes (~45,000-50,281 genes, exon and nuclear intron counts),
25-50 kHz intracellular current-clamp waveforms from DANDI NWBs and IPFX tables, and 3D SWC dendritic/axonal
reconstructions across Human (DANDI:000636, DANDI:000209, DANDI:002018, Chartrand L1) and Mouse (DANDI:000020,
DANDI:000008, DANDI:000035) cohorts without retaining raw temporary downloads on disk.

Run from the repository root with:
    VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
      python3 \
      datasets/patchseq/build_patchseq_dataset.py
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gc
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import socket
import tarfile
import tempfile
import threading
import time
from typing import Any

import h5py
import numpy as np
import pandas as pd
import rdata
import requests
from scipy import io as spio
from scipy import sparse
import urllib3.util.connection

_DNS_CACHE: dict[tuple[Any, ...], list[Any]] = {}
_DNS_LOCK = threading.Lock()
_ORIG_GETADDRINFO = socket.getaddrinfo

CONTAM_PANELS_HUMAN: dict[str, tuple[str, ...]] = {
    "contam_astrocyte": ("AQP4", "GFAP", "SLC1A2", "SLC1A3", "ALDH1L1", "GJA1", "FGFR3", "SOX9"),
    "contam_microglia": ("C1QA", "C1QB", "C1QC", "CSF1R", "TYROBP", "CX3CR1", "PTPRC", "AIF1", "ITGAM"),
    "contam_oligo_opc": ("MOG", "MBP", "PLP1", "MOBP", "MAG", "CLDN11", "PDGFRA", "CSPG4", "OLIG1", "OLIG2"),
    "contam_endothelial": ("CLDN5", "FLT1", "PECAM1", "VWF", "FN1"),
    "contam_exc_neuropil": ("SLC17A7", "SLC17A6", "CAMK2A", "NRGN", "SATB2", "TBR1"),
    "contam_inh_neuropil": ("GAD1", "GAD2", "SLC32A1", "DLX1", "DLX2", "LHX6"),
}


def _cached_getaddrinfo(*args: Any) -> list[Any]:
    """Return cached DNS resolution entries across worker threads."""
    with _DNS_LOCK:
        if args in _DNS_CACHE:
            return _DNS_CACHE[args]
    res = _ORIG_GETADDRINFO(*args)
    with _DNS_LOCK:
        _DNS_CACHE[args] = res
    return res


def configure_network() -> str:
    """Return active socket mode after configuring DNS caching and IPv6 fallback."""
    socket.getaddrinfo = _cached_getaddrinfo
    sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    sock.settimeout(1.5)
    try:
        sock.connect(("52.218.224.1", 443))
        sock.close()
        return "IPv4+IPv6"
    except OSError:
        sock.close()
        urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET6
        return "IPv6-only"


def make_session(pool_size: int = 28) -> requests.Session:
    """Return an HTTP session with connection pooling and retry backoff."""
    sess = requests.Session()
    adapter = requests.adapters.HTTPAdapter(
        pool_connections=pool_size,
        pool_maxsize=pool_size,
        max_retries=4,
    )
    sess.mount("https://", adapter)
    sess.mount("http://", adapter)
    sess.headers.update({"User-Agent": "OffPolicy-Track06-PatchSeqBuilder/1.0"})
    return sess


def check_free_disk_gb(min_gb: float = 10.0) -> float:
    """Return free disk space in GiB on `/` and raise RuntimeError if below `min_gb`."""
    free_gb = shutil.disk_usage("/").free / (1024.0**3)
    if free_gb < min_gb:
        raise RuntimeError(f"Free disk space on / dropped to {free_gb:.2f} GiB (< {min_gb:.2f} GiB limit).")
    return free_gb


def fetch_bytes(sess: requests.Session, url: str, timeout: int = 90) -> bytes:
    """Return raw response bytes from `url` with exponential retry."""
    for attempt in range(4):
        try:
            resp = sess.get(url, timeout=timeout)
            resp.raise_for_status()
            return resp.content
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(1.0 * (attempt + 1))
    raise RuntimeError(f"Unreachable download failure for {url}")


def fetch_csv(sess: requests.Session, url: str, sep: str = ",", **kwargs: Any) -> pd.DataFrame:
    """Return a DataFrame parsed directly from `url` in memory."""
    raw = fetch_bytes(sess, url)
    return pd.read_csv(io.BytesIO(raw), sep=sep, **kwargs)


def _num(*vals: Any, default: float = float("nan")) -> float:
    """Return the first finite float parsed from `vals`, or `default` if none are finite."""
    for v in vals:
        if v is None or isinstance(v, bool):
            continue
        try:
            fv = float(v)
            if np.isfinite(fv):
                return fv
        except (TypeError, ValueError):
            continue
    return default


def _clean_records(df: pd.DataFrame) -> list[dict[str, Any]]:
    """Return row dicts omitting missing/None/NA values so `.get(primary, fallback)` chains work cleanly."""
    cleaned: list[dict[str, Any]] = []
    for rec in df.to_dict(orient="records"):
        row_clean: dict[str, Any] = {}
        for k, v in rec.items():
            if v is None:
                continue
            if isinstance(v, (float, np.floating)) and not np.isfinite(v):
                continue
            if isinstance(v, str) and v.strip() in ("", "NA", "N/A", "nan", "NaN", "None", "null"):
                continue
            if pd.isna(v):
                continue
            row_clean[k] = v
        cleaned.append(row_clean)
    return cleaned


def parse_rdata_url(sess: requests.Session, url: str) -> dict[str, Any]:
    """Return parsed RData dictionary downloaded into an auto-deleted temporary file."""
    raw = fetch_bytes(sess, url, timeout=120)
    with tempfile.NamedTemporaryFile(suffix=".RData", delete=True) as tmp:
        tmp.write(raw)
        tmp.flush()
        parsed = rdata.parser.parse_file(Path(tmp.name))
        converted = rdata.conversion.convert(parsed)
    del raw, parsed
    gc.collect()
    return converted


def normalize_to_log2_cpm1p(mat: np.ndarray) -> np.ndarray:
    """Return float32 `(n_cells, n_genes)` matrix strictly in `log2(CPM + 1)` units."""
    arr = np.asarray(mat, dtype=np.float32)
    arr = np.where(np.isfinite(arr) & (arr > 0.0), arr, 0.0)
    probe_max = float(np.max(arr[: min(64, arr.shape[0]), : min(2000, arr.shape[1])])) if arr.size else 0.0
    if probe_max <= 32.0:
        lin = np.expm1(arr * np.float32(np.log(2.0)))
    else:
        lin = arr
    totals = np.sum(lin, axis=1, dtype=np.float64)
    med_tot = float(np.median(totals[totals > 0])) if np.any(totals > 0) else 1e6
    if abs(med_tot - 1e6) > 5e4:
        scale = np.where(totals > 0, 1e6 / totals, 0.0).astype(np.float32)[:, None]
        lin = lin * scale
    out = np.log2(np.float32(1.0) + np.maximum(lin, np.float32(0.0)))
    return out


def parse_swc_text(swc_text: str) -> dict[str, float] | None:
    """Return 3D dendritic, apical, basal, and axonal geometry metrics from an SWC file string."""
    nodes: dict[int, tuple[int, float, float, float, float, int]] = {}
    children: dict[int, list[int]] = {}
    for raw_line in swc_text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 7:
            continue
        try:
            nid = int(float(parts[0]))
            ntype = int(float(parts[1]))
            x, y, z, rad = float(parts[2]), float(parts[3]), float(parts[4]), float(parts[5])
            pid = int(float(parts[6]))
        except ValueError:
            continue
        nodes[nid] = (ntype, x, y, z, max(rad, 0.0), pid)
        children.setdefault(pid, []).append(nid)

    if len(nodes) < 10:
        return None

    soma_nodes = [v for v in nodes.values() if v[0] == 1]
    if soma_nodes:
        sx = float(np.mean([v[1] for v in soma_nodes]))
        sy = float(np.mean([v[2] for v in soma_nodes]))
        sz = float(np.mean([v[3] for v in soma_nodes]))
        soma_rad = float(np.median([v[4] for v in soma_nodes if v[4] > 0])) if any(v[4] > 0 for v in soma_nodes) else float("nan")
    else:
        first = next(iter(nodes.values()))
        sx, sy, sz, soma_rad = first[1], first[2], first[3], float("nan")

    len_by_type = {2: 0.0, 3: 0.0, 4: 0.0}
    bp_by_type = {2: 0, 3: 0, 4: 0}
    max_euclid_by_type = {2: 0.0, 3: 0.0, 4: 0.0}
    dend_radii: list[float] = []
    dend_weights: list[float] = []
    apical_segs_y_len: list[tuple[float, float]] = []
    dend_xs: list[float] = []
    dend_ys: list[float] = []

    for nid, (ntype, x, y, z, rad, pid) in nodes.items():
        ch = [c for c in children.get(nid, []) if nodes[c][0] == ntype]
        if ntype in bp_by_type and len(ch) >= 2:
            bp_by_type[ntype] += len(ch) - 1
        if ntype in max_euclid_by_type:
            d_soma = float(np.sqrt((x - sx) ** 2 + (y - sy) ** 2 + (z - sz) ** 2))
            if d_soma > max_euclid_by_type[ntype]:
                max_euclid_by_type[ntype] = d_soma
        if ntype in (3, 4):
            dend_xs.append(x)
            dend_ys.append(y)
        if pid in nodes and ntype in len_by_type:
            ptype, px, py, pz, prad, _ = nodes[pid]
            seg_len = float(np.sqrt((x - px) ** 2 + (y - py) ** 2 + (z - pz) ** 2))
            if seg_len > 0.0 and seg_len < 500.0:
                len_by_type[ntype] += seg_len
                if ntype in (3, 4) and rad > 0.02:
                    dend_radii.append(0.5 * (rad + (prad if ptype in (3, 4) and prad > 0.02 else rad)))
                    dend_weights.append(seg_len)
                if ntype == 4:
                    apical_segs_y_len.append((0.5 * (y + py), seg_len))

    # Rall 3/2 power ratio, 3D bifurcation angle, branch tortuosity, and Strahler order on dendrites (types 3, 4)
    rall_ratios: list[float] = []
    bif_angles: list[float] = []
    tortuosities: list[float] = []

    def _follow_branch(start_parent: int, first_child: int) -> tuple[int, float, float, float, np.ndarray]:
        """Walk unbranched dendritic chain returning (end_nid, cable_len, mean_rad_5um, chord_len, dir_vec_15um)."""
        cur = first_child
        prev = start_parent
        cable = 0.0
        rad_acc: list[tuple[float, float]] = []
        _, x0, y0, z0, _, _ = nodes[start_parent]
        dir_pt: np.ndarray | None = None
        while True:
            ntype_c, xc, yc, zc, rc, _ = nodes[cur]
            _, xp, yp, zp, _, _ = nodes[prev]
            ds = float(np.sqrt((xc - xp) ** 2 + (yc - yp) ** 2 + (zc - zp) ** 2))
            cable += ds
            if cable <= 8.0 and rc > 0.03:
                rad_acc.append((rc, max(ds, 1e-3)))
            if dir_pt is None and cable >= 12.0:
                dir_pt = np.array([xc - x0, yc - y0, zc - z0], dtype=np.float64)
            dend_ch = [c for c in children.get(cur, []) if nodes[c][0] in (3, 4)]
            if len(dend_ch) != 1:
                if dir_pt is None:
                    dir_pt = np.array([xc - x0, yc - y0, zc - z0], dtype=np.float64)
                chord = float(np.linalg.norm([xc - x0, yc - y0, zc - z0]))
                mrad = float(np.average([r for r, _ in rad_acc], weights=[w for _, w in rad_acc])) if rad_acc else rc
                return cur, cable, mrad, chord, dir_pt
            prev = cur
            cur = dend_ch[0]

    dend_nids = [nid for nid, v in nodes.items() if v[0] in (3, 4)]
    for nid in dend_nids:
        dend_ch = [c for c in children.get(nid, []) if nodes[c][0] in (3, 4)]
        if len(dend_ch) == 2:
            _, _, _, _, rp, pid = nodes[nid]
            # Estimate parent radius just upstream of bifurcation
            p_rads = [rp] if rp > 0.03 else []
            cur_p = pid
            steps_up = 0
            while cur_p in nodes and nodes[cur_p][0] in (3, 4) and steps_up < 4:
                if nodes[cur_p][4] > 0.03:
                    p_rads.append(nodes[cur_p][4])
                cur_p = nodes[cur_p][5]
                steps_up += 1
            r_parent = float(np.median(p_rads)) if p_rads else 0.0
            _, cab1, r1, ch1, v1 = _follow_branch(nid, dend_ch[0])
            _, cab2, r2, ch2, v2 = _follow_branch(nid, dend_ch[1])
            if cab1 >= 10.0 and ch1 > 1.0:
                tortuosities.append(cab1 / ch1)
            if cab2 >= 10.0 and ch2 > 1.0:
                tortuosities.append(cab2 / ch2)
            if r_parent > 0.05 and r1 > 0.05 and r2 > 0.05 and (r1 != r_parent or r2 != r_parent):
                ratio = (r1**1.5 + r2**1.5) / (r_parent**1.5)
                if 0.1 < ratio < 8.0:
                    rall_ratios.append(float(ratio))
            n1 = float(np.linalg.norm(v1))
            n2 = float(np.linalg.norm(v2))
            if n1 > 1.0 and n2 > 1.0:
                cos_ang = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
                bif_angles.append(float(np.degrees(np.arccos(cos_ang))))

    # Bottom-up Strahler order on dendritic nodes
    in_deg = {nid: len([c for c in children.get(nid, []) if nodes[c][0] in (3, 4)]) for nid in dend_nids}
    strahler: dict[int, int] = {}
    queue = [nid for nid, d in in_deg.items() if d == 0]
    for nid in queue:
        strahler[nid] = 1
    idx_q = 0
    while idx_q < len(queue):
        u = queue[idx_q]
        idx_q += 1
        pu = nodes[u][5]
        if pu in in_deg:
            in_deg[pu] -= 1
            if in_deg[pu] == 0:
                ch_orders = [strahler[c] for c in children.get(pu, []) if c in strahler]
                if not ch_orders:
                    strahler[pu] = 1
                else:
                    mx = max(ch_orders)
                    strahler[pu] = mx + 1 if ch_orders.count(mx) >= 2 else mx
                queue.append(pu)

    apical_tuft_frac = float("nan")
    apical_height = float("nan")
    if apical_segs_y_len and len_by_type[4] > 20.0:
        ys_ap = [y for y, _ in apical_segs_y_len]
        ymin_ap, ymax_ap = min(ys_ap), max(ys_ap)
        apical_height = float(ymax_ap - ymin_ap)
        if apical_height > 30.0:
            # In SWC_LayerAligned, pia is toward larger y (or check soma sy relative to apical centroid)
            ap_mean_y = float(np.average(ys_ap, weights=[seg_len for _, seg_len in apical_segs_y_len]))
            if ap_mean_y >= sy:
                thresh_y = ymin_ap + 0.70 * (ymax_ap - ymin_ap)
                tuft_len = sum(seg_len for y, seg_len in apical_segs_y_len if y >= thresh_y)
            else:
                thresh_y = ymax_ap - 0.70 * (ymax_ap - ymin_ap)
                tuft_len = sum(seg_len for y, seg_len in apical_segs_y_len if y <= thresh_y)
            apical_tuft_frac = float(tuft_len / len_by_type[4])

    dend_total = len_by_type[3] + len_by_type[4]
    return {
        "dendrite_total_length_um": float(dend_total) if dend_total > 0 else float("nan"),
        "dendrite_branch_points": float(bp_by_type[3] + bp_by_type[4]) if dend_total > 0 else float("nan"),
        "dendrite_max_euclid_um": float(max(max_euclid_by_type[3], max_euclid_by_type[4])) if dend_total > 0 else float("nan"),
        "dendrite_width_um": float(max(dend_xs) - min(dend_xs)) if len(dend_xs) >= 5 else float("nan"),
        "dendrite_height_um": float(max(dend_ys) - min(dend_ys)) if len(dend_ys) >= 5 else float("nan"),
        "apical_total_length_um": float(len_by_type[4]) if len_by_type[4] > 0 else float("nan"),
        "apical_branch_points": float(bp_by_type[4]) if len_by_type[4] > 0 else float("nan"),
        "apical_height_um": apical_height,
        "basal_total_length_um": float(len_by_type[3]) if len_by_type[3] > 0 else float("nan"),
        "basal_branch_points": float(bp_by_type[3]) if len_by_type[3] > 0 else float("nan"),
        "axon_total_length_um": float(len_by_type[2]) if len_by_type[2] > 0 else float("nan"),
        "axon_branch_points": float(bp_by_type[2]) if len_by_type[2] > 0 else float("nan"),
        "axon_max_euclid_um": float(max_euclid_by_type[2]) if len_by_type[2] > 0 else float("nan"),
        "swc_soma_radius_um": soma_rad,
        "swc_dendrite_mean_radius_um": float(np.average(dend_radii, weights=dend_weights)) if dend_weights else float("nan"),
        "swc_rall_32_ratio_median": float(np.median(rall_ratios)) if len(rall_ratios) >= 3 else float("nan"),
        "swc_bifurcation_angle_deg": float(np.median(bif_angles)) if len(bif_angles) >= 3 else float("nan"),
        "swc_dendrite_tortuosity": float(np.median(tortuosities)) if len(tortuosities) >= 3 else float("nan"),
        "swc_max_strahler_order": float(max(strahler.values())) if strahler else float("nan"),
        "swc_apical_tuft_length_frac": apical_tuft_frac,
    }


def stream_dalley_repo_swcs(sess: requests.Session) -> dict[tuple[str, str], dict[str, float]]:
    """Return `(species, specimen_id) -> swc_metrics` streamed across 24 threads for `SWC_LayerAligned` files."""
    tree_js = sess.get(
        "https://api.github.com/repos/AllenInstitute/human_patchseq_excitatory/git/trees/main?recursive=1",
        timeout=30,
    ).json()
    swc_tasks: list[tuple[str, str, str]] = []
    for item in tree_js.get("tree", []):
        p = str(item.get("path", ""))
        if not p.endswith(".swc") or "SWC_LayerAligned" not in p:
            continue
        sp = "human" if "/human/" in p else ("mouse" if "/mouse/" in p else "macaque")
        if sp in ("human", "mouse"):
            swc_tasks.append((sp, Path(p).stem, f"https://raw.githubusercontent.com/AllenInstitute/human_patchseq_excitatory/main/{p}"))

    out: dict[tuple[str, str], dict[str, float]] = {}

    def _fetch_swc(task: tuple[str, str, str]) -> tuple[str, str, dict[str, float] | None]:
        sp, sid, url = task
        try:
            txt = fetch_bytes(sess, url, timeout=30).decode("utf-8", errors="replace")
            return sp, sid, parse_swc_text(txt)
        except Exception:
            return sp, sid, None

    with ThreadPoolExecutor(max_workers=24) as pool:
        for sp, sid, metrics in pool.map(_fetch_swc, swc_tasks):
            if metrics is not None:
                out[(sp, sid)] = metrics
    print(f"[swc] streamed & parsed {len(out)}/{len(swc_tasks)} layer-aligned 3D SWC reconstructions (0 MB disk)", flush=True)
    return out


def list_dandi_assets(sess: requests.Session, dandiset_id: str) -> list[dict[str, Any]]:
    """Return all asset metadata dicts for `dandiset_id`."""
    assets: list[dict[str, Any]] = []
    url: str | None = f"https://api.dandiarchive.org/api/dandisets/{dandiset_id}/versions/draft/assets/?page_size=500"
    while url:
        resp = sess.get(url, timeout=30)
        resp.raise_for_status()
        js = resp.json()
        assets.extend(js.get("results", []))
        url = js.get("next")
    return assets


def extract_nwb_biophysics_bytes(nwb_bytes: bytes) -> dict[str, float] | None:
    """Return action-potential, AHP, burst, adaptation, and subthreshold metrics from an in-memory NWB file."""
    with h5py.File(io.BytesIO(nwb_bytes), "r") as f:
        if "acquisition" not in f or "stimulus" not in f or "presentation" not in f["stimulus"]:
            return None
        acq = f["acquisition"]
        stim = f["stimulus/presentation"]

        hyper_rins: list[float] = []
        hyper_sags: list[float] = []
        hyper_taus: list[float] = []
        spiking_sweeps: list[dict[str, Any]] = []

        for k in sorted(acq.keys()):
            ds_v = acq[k]
            nt_raw = ds_v.attrs.get("neurodata_type", "")
            nt_str = nt_raw.decode() if isinstance(nt_raw, bytes) else str(nt_raw)
            if "CurrentClamp" not in nt_str and not k.startswith("CurrentClampSeries"):
                continue
            sd_raw = ds_v.attrs.get("stimulus_description", "")
            sdesc = sd_raw.decode() if isinstance(sd_raw, bytes) else str(sd_raw)
            if sdesc and sdesc != "NA":
                low_sd = sdesc.lower()
                if any(bad in low_sd for bad in ("chirp", "ramp", "short", "noise", "smoke", "bath", "break", "att")):
                    continue

            sk = k.replace("CurrentClampSeries", "CurrentClampStimulusSeries").replace("_AD0", "_DA0").replace("_AD1", "_DA1")
            if sk not in stim:
                continue
            ds_i = stim[sk]
            if "data" not in ds_v or "data" not in ds_i:
                continue

            rate = (
                float(ds_v["starting_time"].attrs["rate"])
                if "starting_time" in ds_v and "rate" in ds_v["starting_time"].attrs
                else float(ds_v.attrs.get("rate", 25000.0))
            )
            n_ds = min(int(ds_v["data"].shape[0]), int(ds_i["data"].shape[0]))
            if n_ds < int(0.5 * rate) or n_ds > int(15.0 * rate):
                continue

            v_raw = ds_v["data"][:n_ds].astype(np.float64) * float(ds_v["data"].attrs.get("conversion", 1.0))
            i_raw = ds_i["data"][:n_ds].astype(np.float64) * float(ds_i["data"].attrs.get("conversion", 1.0))
            # Auto-detect V vs mV and A vs pA (Tolias DANDI:000008/000035 stores mV and pA with conversion=1.0)
            v = v_raw * 1e3 if abs(float(np.median(v_raw[: int(0.05 * rate)]))) < 1.5 else v_raw
            max_abs_i = float(np.max(np.abs(i_raw)))
            if max_abs_i == 0.0:
                continue
            i_pa = i_raw * 1e12 if max_abs_i < 1e-5 else i_raw

            di = i_pa - float(np.median(i_pa[: int(0.05 * rate)]))
            mask_act = (np.abs(di) > 5.0).astype(np.int8)
            padded = np.concatenate([[0], mask_act, [0]])
            diffs = np.diff(padded)
            starts_r = np.where(diffs == 1)[0]
            ends_r = np.where(diffs == -1)[0]
            if len(starts_r) == 0:
                continue
            best_run = int(np.argmax(ends_r - starts_r))
            s0, s1 = int(starts_r[best_run]), int(ends_r[best_run])
            dur_s = (s1 - s0) / rate
            if dur_s < 0.35 or dur_s > 2.6 or s0 < int(0.02 * rate):
                continue

            amp_pa = float(np.median(di[s0 + int(0.04 * rate) : s1 - int(0.04 * rate)]))
            v_base = float(np.median(v[max(0, s0 - int(0.06 * rate)) : max(1, s0 - int(0.003 * rate))]))
            if not (-110.0 <= v_base <= -35.0):
                continue

            if -160.0 <= amp_pa <= -25.0:
                v_step = v[s0:s1]
                if float(np.max(v_step)) < -20.0:
                    v_min = float(np.percentile(v_step[: int(min(0.20 * rate, len(v_step)))], 2))
                    v_ss = float(np.median(v_step[max(0, len(v_step) - int(0.15 * rate)) : max(1, len(v_step) - int(0.01 * rate))]))
                    dv_ss = v_ss - v_base
                    dv_min = v_min - v_base
                    if dv_ss < -2.0 and dv_min < -3.0:
                        hyper_rins.append(1000.0 * dv_ss / amp_pa)
                        hyper_sags.append(float(np.clip((dv_min - dv_ss) / dv_min, 0.0, 1.0)))
                        target_v = v_base + 0.63212 * dv_ss
                        hit = np.where(v_step <= target_v)[0]
                        if len(hit) > 0:
                            hyper_taus.append(1000.0 * float(hit[0]) / rate)
            elif amp_pa >= 10.0:
                v_step = v[s0 : min(len(v), s1 + int(0.03 * rate))]
                n_step_only = s1 - s0
                dv_dt = np.diff(v_step) * (rate / 1000.0)
                cross = np.where((v_step[1:n_step_only] > -15.0) & (v_step[: n_step_only - 1] <= -15.0))[0]
                sp_idx: list[int] = []
                last_sp = -int(0.002 * rate)
                for c in cross:
                    if c - last_sp >= int(0.0016 * rate):
                        w_end = min(len(dv_dt), c + int(0.002 * rate))
                        if float(np.max(dv_dt[max(0, c - 8) : w_end])) > 20.0:
                            sp_idx.append(int(c))
                            last_sp = int(c)
                if not sp_idx:
                    continue

                p0 = sp_idx[0]
                pk = p0 + int(np.argmax(v_step[p0 : min(len(v_step), p0 + int(0.0025 * rate))]))
                pre = max(0, pk - int(0.0018 * rate))
                if pk <= pre + 1:
                    continue
                upstroke = float(np.max(dv_dt[pre:pk]))
                post_end = min(len(dv_dt), pk + int(0.0035 * rate))
                if len(sp_idx) >= 2:
                    post_end = min(post_end, sp_idx[1] - 2)
                if post_end <= pk + 1:
                    continue
                downstroke = float(abs(np.min(dv_dt[pk:post_end])))
                if downstroke < 5.0 or upstroke < 20.0:
                    continue

                th_cut = max(20.0, 0.05 * upstroke)
                th_hits = np.where(dv_dt[pre:pk] >= th_cut)[0]
                th_idx = pre + int(th_hits[0]) if len(th_hits) > 0 else p0
                v_th = float(v_step[th_idx])
                v_pk = float(v_step[pk])
                v_half = 0.5 * (v_th + v_pk)

                # Sub-sample linearly interpolated AP half-width
                seg_up = v_step[th_idx : pk + 1]
                up_rel = np.where(seg_up >= v_half)[0]
                if len(up_rel) > 0 and up_rel[0] > 0:
                    i_u = th_idx + int(up_rel[0])
                    frac_u = (v_half - v_step[i_u - 1]) / max(v_step[i_u] - v_step[i_u - 1], 1e-9)
                    t_up = (i_u - 1) + frac_u
                else:
                    t_up = float(th_idx)

                seg_dn = v_step[pk : min(len(v_step), pk + int(0.004 * rate))]
                dn_rel = np.where(seg_dn <= v_half)[0]
                if len(dn_rel) > 0 and dn_rel[0] > 0:
                    i_d = pk + int(dn_rel[0])
                    frac_d = (v_step[i_d - 1] - v_half) / max(v_step[i_d - 1] - v_step[i_d], 1e-9)
                    t_dn = (i_d - 1) + frac_d
                else:
                    t_dn = float(pk + len(seg_dn) - 1)
                hw_ms = max(0.05, 1000.0 * (t_dn - t_up) / rate)

                ft_end = min(len(v_step), pk + int(0.005 * rate))
                if len(sp_idx) >= 2:
                    ft_end = min(ft_end, sp_idx[1])
                fast_trough = float(np.min(v_step[pk:ft_end])) if ft_end > pk else float("nan")

                mahp_start = pk + int(0.005 * rate)
                mahp_end = min(len(v_step), pk + int(0.035 * rate))
                if len(sp_idx) >= 2:
                    mahp_end = min(mahp_end, sp_idx[1] - int(0.002 * rate))
                med_ahp = float(v_th - np.min(v_step[mahp_start:mahp_end])) if mahp_end > mahp_start + int(0.005 * rate) else float("nan")

                sp_ms = 1000.0 * np.array(sp_idx, dtype=np.float64) / rate
                isis = np.diff(sp_ms)
                adapt_idx = float(np.mean((isis[1:] - isis[:-1]) / (isis[1:] + isis[:-1]))) if len(isis) >= 3 else float("nan")
                burst_idx = float(np.mean(isis[1:]) / max(isis[0], 0.5)) if len(isis) >= 3 else float("nan")

                spiking_sweeps.append(
                    {
                        "amp_pa": amp_pa,
                        "n_spikes": len(sp_idx),
                        "rate_hz": len(sp_idx) / dur_s,
                        "lat_ms": float(sp_ms[0]),
                        "v_base": v_base,
                        "v_th": v_th,
                        "v_pk": v_pk,
                        "hw_ms": hw_ms,
                        "upstroke": upstroke,
                        "downstroke": downstroke,
                        "ud_ratio": upstroke / downstroke,
                        "fast_trough": fast_trough,
                        "fast_ahp": v_th - fast_trough if np.isfinite(fast_trough) else float("nan"),
                        "med_ahp": med_ahp,
                        "adapt_idx": adapt_idx,
                        "burst_idx": burst_idx,
                    }
                )

        if not spiking_sweeps:
            return None
        spiking_sweeps.sort(key=lambda d: d["amp_pa"])
        rheo = spiking_sweeps[0]
        multi = [s for s in spiking_sweeps if s["n_spikes"] >= 5]
        hero = multi[min(len(multi) // 2, len(multi) - 1)] if multi else spiking_sweeps[-1]
        med_mahps = [s["med_ahp"] for s in spiking_sweeps[:3] if np.isfinite(s["med_ahp"])]
        return {
            "nwb_ap_halfwidth_ms": float(rheo["hw_ms"]),
            "nwb_upstroke_v_per_s": float(rheo["upstroke"]),
            "nwb_downstroke_v_per_s": float(rheo["downstroke"]),
            "nwb_upstroke_downstroke_ratio": float(rheo["ud_ratio"]),
            "nwb_ap_threshold_mv": float(rheo["v_th"]),
            "nwb_ap_peak_mv": float(rheo["v_pk"]),
            "nwb_fast_trough_mv": float(rheo["fast_trough"]),
            "nwb_fast_ahp_depth_mv": float(rheo["fast_ahp"]),
            "nwb_medium_ahp_depth_mv": float(np.median(med_mahps)) if med_mahps else float("nan"),
            "nwb_v_rest_mv": float(rheo["v_base"]),
            "nwb_rheobase_pa": float(rheo["amp_pa"]),
            "nwb_rheobase_latency_ms": float(rheo["lat_ms"]),
            "nwb_r_in_mohm": float(np.median(hyper_rins)) if hyper_rins else float("nan"),
            "nwb_tau_m_ms": float(np.median(hyper_taus)) if hyper_taus else float("nan"),
            "nwb_sag_ratio": float(np.median(hyper_sags)) if hyper_sags else float("nan"),
            "nwb_max_firing_rate_hz": float(max(s["rate_hz"] for s in spiking_sweeps)),
            "nwb_isi_adaptation_index": float(hero["adapt_idx"]),
            "nwb_burst_index": float(hero["burst_idx"]),
        }


def stream_tolias_dandi_waveforms(
    sess: requests.Session,
    dandiset_id: str,
    valid_cells: set[str],
    max_workers: int = 20,
) -> tuple[dict[str, str], dict[str, dict[str, float]]]:
    """Return `(cell_to_asset_id, cell_to_nwb_features)` streamed in memory across `dandiset_id`."""
    assets = list_dandi_assets(sess, dandiset_id)
    cell_to_aid: dict[str, str] = {}
    tasks: list[tuple[str, str]] = []
    for item in assets:
        m = re.search(r"cell-([0-9]+-sample-[0-9]+)_icephys\.nwb", item.get("path", ""))
        if not m:
            continue
        cname = m.group(1).replace("-", "_")
        aid = str(item["asset_id"])
        cell_to_aid[cname] = aid
        if cname in valid_cells:
            tasks.append((cname, aid))

    results: dict[str, dict[str, float]] = {}
    t0 = time.time()

    def _worker(pair: tuple[str, str]) -> tuple[str, dict[str, float] | None]:
        cname, aid = pair
        try:
            raw = fetch_bytes(sess, f"https://api.dandiarchive.org/api/assets/{aid}/download/", timeout=60)
            feats = extract_nwb_biophysics_bytes(raw)
            del raw
            return cname, feats
        except Exception:
            return cname, None

    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        for idx, (cname, feats) in enumerate(pool.map(_worker, tasks), start=1):
            if feats is not None:
                results[cname] = feats
            if idx % 200 == 0 or idx == len(tasks):
                print(
                    f"[dandi:{dandiset_id}] streamed {idx}/{len(tasks)} 25 kHz NWBs "
                    f"({len(results)} extracted, {idx / max(time.time() - t0, 0.1):.1f} cells/s, 0 MB disk)",
                    flush=True,
                )
                gc.collect()
    return cell_to_aid, results


def harmonize_subclass(raw_sc: str, raw_ttype: str, broad_class: str) -> str:
    """Return harmonized mammalian cortical subclass name."""
    s = str(raw_sc or "").strip()
    t = str(raw_ttype or "").strip()
    up = f"{s} {t}".upper()
    if broad_class == "GABA":
        if "PVALB" in up:
            return "PVALB"
        if "SST" in up:
            return "SST"
        if "VIP" in up and "PVALB" not in up:
            return "VIP"
        if "LAMP5" in up or "NDNF" in up:
            return "LAMP5"
        if "SNCG" in up:
            return "SNCG"
        if "PAX6" in up:
            return "PAX6"
        return "Other_GABA"
    if "CAR3" in up:
        return "L6 IT Car3"
    if "L5 ET" in up or s == "ET" or t.startswith("L5 ET"):
        return "L5 ET"
    if "NP" in up:
        return "L5/6 NP"
    if "CT" in up:
        return "L6 CT"
    if "L6B" in up:
        return "L6b"
    if "L2/3" in up or "L2-3" in up or "LINC00507" in up:
        return "L2/3 IT"
    if "L4/5" in up:
        return "L4/5 IT"
    if "L4" in up:
        return "L4 IT"
    if "L5 IT" in up or "THEMIS" in up or "RORB" in up:
        return "L5 IT"
    if "L6 IT" in up:
        return "L6 IT"
    return "IT_Other"


def build_human_cohorts(
    sess: requests.Session,
    swc_map: dict[tuple[str, str], dict[str, float]],
) -> tuple[pd.DataFrame, list[str], sparse.csr_matrix]:
    """Return `(human_cells_df, human_genes_50281, human_expr_csr_float16)` across all human Patch-seq cohorts."""
    # 1. DANDI:000636 Lee, Dalley et al. Science 2023 Human GABAergic Interneurons
    gaba_base = "https://raw.githubusercontent.com/AllenInstitute/human_patchseq_gaba/main/data"
    hg_meta = fetch_csv(sess, f"{gaba_base}/LeeDalley_manuscript_metadata_v2.csv")
    hg_ephys = fetch_csv(sess, f"{gaba_base}/LeeDalley_ephys_fx.csv")
    hg_morph = fetch_csv(sess, f"{gaba_base}/LeeDalley_morpho_features.csv")
    hg_d1 = parse_rdata_url(sess, f"{gaba_base}/complete_patchseq_data_sets1.RData")["datPatch1"]
    hg_d2_raw = parse_rdata_url(sess, f"{gaba_base}/complete_patchseq_data_sets2.RData")
    hg_d2 = hg_d2_raw["datPatch2"]
    hg_anno = hg_d2_raw["annoPatch"]

    human_genes = [str(g) for g in hg_d1.coords[hg_d1.dims[0]].values]
    hg_samps = [str(s) for s in hg_d1.coords[hg_d1.dims[1]].values] + [str(s) for s in hg_d2.coords[hg_d2.dims[1]].values]
    hg_mat = np.concatenate(
        [
            np.asarray(hg_d1.values, dtype=np.float32).T,
            np.asarray(hg_d2.values, dtype=np.float32).T,
        ],
        axis=0,
    )
    hg_mat = normalize_to_log2_cpm1p(hg_mat)
    del hg_d1, hg_d2, hg_d2_raw
    gc.collect()

    hg_samp_idx = {s: i for i, s in enumerate(hg_samps)}
    tcol = [c for c in hg_meta.columns if "Transcriptomic" in c][0]
    hg_meta = hg_meta.rename(columns={tcol: "ttype_raw", "specimen_id_x": "specimen_id"})
    hg_meta["specimen_id"] = pd.to_numeric(hg_meta["specimen_id"], errors="coerce")
    hg_df = hg_meta[hg_meta["patched_cell_container"].astype(str).isin(hg_samp_idx)].copy()
    hg_df = hg_df.drop_duplicates("specimen_id")
    hg_df = hg_df.merge(hg_ephys, on="specimen_id", how="left")
    hg_df = hg_df.merge(hg_morph, on="specimen_id", how="left", suffixes=("", "_morph"))
    if "sample_id" in hg_anno.columns and "depth_from_pia_um" in hg_anno.columns:
        hg_df = hg_df.merge(
            hg_anno[["sample_id", "depth_from_pia_um"]].drop_duplicates("sample_id"),
            left_on="patched_cell_container",
            right_on="sample_id",
            how="left",
        )

    # Map DANDI:000636 NWB asset IDs
    d636_assets = list_dandi_assets(sess, "000636")
    d636_sub_to_aid: dict[str, str] = {}
    for it in d636_assets:
        m = re.search(r"sub-([0-9]+)/", it.get("path", ""))
        if m:
            d636_sub_to_aid[m.group(1)] = str(it["asset_id"])

    expr_blocks: list[sparse.csr_matrix] = []
    rows_out: list[dict[str, Any]] = []
    cur_expr_row = 0

    hg_take_indices = [hg_samp_idx[str(s)] for s in hg_df["patched_cell_container"]]
    hg_sub_mat = hg_mat[hg_take_indices]
    expr_blocks.append(sparse.csr_matrix(hg_sub_mat.astype(np.float32)))
    del hg_mat, hg_sub_mat
    gc.collect()

    for r in _clean_records(hg_df):
        sid_int = int(_num(r.get("specimen_id"), default=-1.0))
        sid_str = str(sid_int)
        donor_raw = str(r.get("Donor", "")).strip()
        if not donor_raw or donor_raw == "nan":
            donor_raw = f"unk_hg_{sid_str}"
        tt = str(r.get("ttype_raw", "")).strip()
        sc = harmonize_subclass(str(r.get("Revised_subclass_label", "")), tt, "GABA")
        cond = str(r.get("condition", r.get("Days_In_culture", ""))).lower()
        cult = "culture" if ("cult" in cond or (pd.notna(r.get("Days_In_culture")) and float(r.get("Days_In_culture", 0) or 0) > 0)) else "acute"

        w_rheo = float(r.get("width_rheo", np.nan))
        if np.isfinite(w_rheo) and w_rheo < 0.05:
            w_rheo *= 1000.0
        tau_v = float(r.get("tau", np.nan))
        if np.isfinite(tau_v) and tau_v < 0.5:
            tau_v *= 1000.0
        lat_v = float(r.get("latency_rheo", np.nan))
        if np.isfinite(lat_v) and lat_v < 5.0:
            lat_v *= 1000.0
        up_v = float(r.get("upstroke_rheo", r.get("upstroke_short_square", np.nan)))
        dn_v = abs(float(r.get("downstroke_rheo", r.get("downstroke_short_square", np.nan))))
        ud_v = float(r.get("upstroke_downstroke_ratio_rheo", r.get("upstroke_downstroke_ratio_short_square", np.nan)))
        th_v = float(r.get("threshold_v_rheo", r.get("threshold_v_short_square", np.nan)))
        pk_dv = float(r.get("peak_deltav_rheo", np.nan))
        pk_v = th_v + pk_dv if (np.isfinite(th_v) and np.isfinite(pk_dv)) else float("nan")
        ft_dv = float(r.get("fast_trough_deltav_rheo", np.nan))
        ft_v = th_v - abs(ft_dv) if (np.isfinite(th_v) and np.isfinite(ft_dv)) else float(r.get("fast_trough_v_last_rheo", np.nan))
        rin_v = float(r.get("input_resistance", np.nan))
        first_inv = float(r.get("first_isi_inv_hero", np.nan))
        avg_hero = float(r.get("avg_rate_hero", np.nan))
        burst_v = first_inv / max(avg_hero, 1.0) if (np.isfinite(first_inv) and np.isfinite(avg_hero) and avg_hero > 0) else float("nan")

        b_len = float(r.get("basal_dendrite_total_length", np.nan))
        ax_len = float(r.get("axon_total_length", np.nan))
        has_m = bool(np.isfinite(b_len) or np.isfinite(ax_len))

        rows_out.append(
            {
                "cell_id": f"human_gaba::{sid_str}",
                "native_id": sid_str,
                "dandi_nwb_asset_id": d636_sub_to_aid.get(sid_str, ""),
                "cohort": "human_gaba",
                "dandiset": "000636",
                "species": "human",
                "brain_region": str(r.get("lobe", r.get("structure", "CTX"))),
                "donor_id": f"human::{donor_raw}",
                "sex": "unknown",
                "age_numeric": float("nan"),
                "recording_temp_c": 33.0,
                "culture_condition": cult,
                "broad_class": "GABA",
                "subclass": sc,
                "ttype": tt,
                "cross_species_homolog": str(r.get("M_H_Hodge_cross_species_types", sc)),
                "cortical_layer": str(r.get("Cortical_layer", "")),
                "soma_depth_um": float(r.get("depth_from_pia_um", r.get("soma_aligned_dist_from_pia", np.nan))),
                "soma_depth_norm": float("nan"),
                "has_sc_rnaseq": True,
                "has_intron_rnaseq": False,
                "expr_row": cur_expr_row,
                "ap_halfwidth_ms": w_rheo,
                "upstroke_v_per_s": up_v,
                "downstroke_v_per_s": dn_v,
                "upstroke_downstroke_ratio": ud_v,
                "ap_threshold_mv": th_v,
                "ap_peak_mv": pk_v,
                "ap_amplitude_mv": pk_dv,
                "fast_trough_mv": ft_v,
                "fast_ahp_depth_mv": abs(ft_dv) if np.isfinite(ft_dv) else float("nan"),
                "medium_ahp_depth_mv": abs(float(r.get("trough_slowdeltav_rheo", np.nan))),
                "v_rest_mv": float(r.get("v_baseline", np.nan)),
                "r_in_mohm": rin_v,
                "tau_m_ms": tau_v,
                "c_m_pf": 1000.0 * tau_v / rin_v if (np.isfinite(tau_v) and np.isfinite(rin_v) and rin_v > 1.0) else float("nan"),
                "rheobase_pa": float(r.get("rheobase_i", np.nan)),
                "rheobase_latency_ms": lat_v,
                "sag_ratio": float(r.get("sag", np.nan)),
                "fi_slope_hz_per_pa": float(r.get("fi_fit_slope", np.nan)),
                "max_firing_rate_hz": avg_hero,
                "isi_adaptation_index": float(r.get("adapt_mean", r.get("adapt_hero", np.nan))),
                "burst_index": burst_v,
                "zap_peak_freq_hz": float(r.get("peak_freq_chirp", np.nan)),
                "zap_3db_cutoff_hz": float(r.get("3db_freq_chirp", np.nan)),
                "zap_peak_ratio": float(r.get("peak_ratio_chirp", np.nan)),
                "has_3d_morph": has_m,
                "has_raw_swc": False,
                "dendrite_total_length_um": b_len,
                "dendrite_branch_points": float(r.get("basal_dendrite_num_branches", np.nan)),
                "dendrite_max_euclid_um": float(r.get("basal_dendrite_max_euclidean_distance", np.nan)),
                "dendrite_width_um": float(r.get("basal_dendrite_extent_x", np.nan)),
                "dendrite_height_um": float(r.get("basal_dendrite_extent_y", np.nan)),
                "apical_total_length_um": float("nan"),
                "apical_branch_points": float("nan"),
                "apical_height_um": float("nan"),
                "basal_total_length_um": b_len,
                "basal_branch_points": float(r.get("basal_dendrite_num_branches", np.nan)),
                "apical_over_basal_length_ratio": float("nan"),
                "axon_total_length_um": ax_len,
                "axon_branch_points": float(r.get("axon_num_branches", np.nan)),
                "axon_max_euclid_um": float(r.get("axon_max_euclidean_distance", np.nan)),
                "axon_max_branch_order": float(r.get("axon_max_branch_order", np.nan)),
                "axon_emd_dendrite": float(r.get("axon_emd_with_basal_dendrite", np.nan)),
                "swc_soma_radius_um": float("nan"),
                "swc_dendrite_mean_radius_um": 0.5 * float(r.get("basal_dendrite_mean_diameter", np.nan)),
                "swc_rall_32_ratio_median": float("nan"),
                "swc_bifurcation_angle_deg": float("nan"),
                "swc_dendrite_tortuosity": 1.0 / max(float(r.get("basal_dendrite_mean_contraction", np.nan)), 1e-3)
                if np.isfinite(float(r.get("basal_dendrite_mean_contraction", np.nan)))
                else float("nan"),
                "swc_max_strahler_order": float("nan"),
                "swc_apical_tuft_length_frac": float("nan"),
            }
        )
        cur_expr_row += 1

    seen_human_specs = {int(r["native_id"]) for r in rows_out if r["native_id"].isdigit()}

    # Enrich human_gaba donor age & sex from DataS1_Donor_table.csv if present
    try:
        hg_donors = fetch_csv(sess, f"{gaba_base}/DataS1_Donor_table.csv")
        dcol = [c for c in hg_donors.columns if "donor" in c.lower()][0]
        scol = next((c for c in hg_donors.columns if "sex" in c.lower() or "gender" in c.lower()), None)
        acol = next((c for c in hg_donors.columns if "age" in c.lower()), None)
        dmap_sex: dict[str, str] = {}
        dmap_age: dict[str, float] = {}
        for dr in hg_donors.to_dict(orient="records"):
            dk = f"human::{str(dr[dcol]).strip()}"
            if scol and pd.notna(dr.get(scol)):
                sv = str(dr[scol]).strip().upper()
                dmap_sex[dk] = "M" if sv.startswith("M") else ("F" if sv.startswith("F") else "unknown")
            if acol and pd.notna(dr.get(acol)):
                m_age = re.search(r"([0-9]+(?:\.[0-9]+)?)", str(dr[acol]))
                if m_age:
                    dmap_age[dk] = float(m_age.group(1))
        for row in rows_out:
            if row["donor_id"] in dmap_sex:
                row["sex"] = dmap_sex[row["donor_id"]]
            if row["donor_id"] in dmap_age:
                row["age_numeric"] = dmap_age[row["donor_id"]]
    except Exception:
        pass

    # 2. Chartrand et al. Science 2023 Human L1 GABAergic Interneurons (non-overlapping with DANDI:000636)
    l1_base = "https://raw.githubusercontent.com/AllenInstitute/patchseq_human_L1/main/data"
    hl1_meta = fetch_csv(sess, f"{l1_base}/human_l1_dataset_2023_02_06.csv")
    hl1_ep = fetch_csv(sess, f"{l1_base}/aibs_features_E.csv")
    hl1_mo = fetch_csv(sess, f"{l1_base}/RawFeatureWide_human+derivatives.csv")
    hl1_rdata = parse_rdata_url(sess, f"{l1_base}/ps_human.RData")
    hl1_da = hl1_rdata["datPS"]
    hl1_genes = [str(g) for g in hl1_da.coords[hl1_da.dims[0]].values]
    hl1_samps = [str(s) for s in hl1_da.coords[hl1_da.dims[1]].values]
    hl1_mat = normalize_to_log2_cpm1p(np.asarray(hl1_da.values, dtype=np.float32).T)
    if hl1_genes != human_genes:
        g_to_i = {g: i for i, g in enumerate(hl1_genes)}
        remap = np.zeros((hl1_mat.shape[0], len(human_genes)), dtype=np.float32)
        for j_dst, g in enumerate(human_genes):
            j_src = g_to_i.get(g)
            if j_src is not None:
                remap[:, j_dst] = hl1_mat[:, j_src]
        hl1_mat = remap
    del hl1_da, hl1_rdata
    gc.collect()

    hl1_smap = {s: i for i, s in enumerate(hl1_samps)}
    hl1_meta["spec_id_int"] = pd.to_numeric(hl1_meta["spec_id"], errors="coerce")
    hl1_meta = hl1_meta[
        hl1_meta["spec_id_int"].notna()
        & (~hl1_meta["spec_id_int"].astype(np.int64).isin(seen_human_specs))
        & hl1_meta["exp_component_name"].astype(str).isin(hl1_smap)
    ].drop_duplicates("spec_id_int")
    hl1_meta = hl1_meta.merge(hl1_ep, on="cell_name", how="left", suffixes=("", "_ep"))
    mo_id_col = [c for c in hl1_mo.columns if "spec" in c.lower() or "cell" in c.lower() or "unnamed" in c.lower()][0]
    hl1_mo["spec_id_int"] = pd.to_numeric(hl1_mo[mo_id_col], errors="coerce")
    hl1_meta = hl1_meta.merge(hl1_mo, on="spec_id_int", how="left", suffixes=("", "_mo"))

    hl1_take = [hl1_smap[str(s)] for s in hl1_meta["exp_component_name"]]
    if hl1_take:
        expr_blocks.append(sparse.csr_matrix(hl1_mat[hl1_take].astype(np.float32)))
    del hl1_mat
    gc.collect()

    for r in _clean_records(hl1_meta):
        sid_int = int(_num(r.get("spec_id_int"), default=-1.0))
        sid_str = str(sid_int)
        seen_human_specs.add(sid_int)
        donor_raw = str(r.get("donor", "")).strip() or f"unk_hl1_{sid_str}"
        sv = str(r.get("gender", "")).strip().upper()
        sex_str = "M" if sv.startswith("M") else ("F" if sv.startswith("F") else "unknown")
        m_age = re.search(r"([0-9]+(?:\.[0-9]+)?)", str(r.get("age", "")))
        age_v = float(m_age.group(1)) if m_age else float("nan")
        tt = str(r.get("cluster", r.get("t_type", r.get("subclass", "LAMP5")))).strip()
        sc = harmonize_subclass(str(r.get("subclass", "")), tt, "GABA")

        w_v = float(r.get("width_rheo", r.get("width_short_square", np.nan)))
        if np.isfinite(w_v) and w_v < 0.05:
            w_v *= 1000.0
        tau_v = float(r.get("tau", np.nan))
        if np.isfinite(tau_v) and tau_v < 0.5:
            tau_v *= 1000.0
        rin_v = float(r.get("input_resistance", np.nan))
        up_v = float(r.get("upstroke_rheo", r.get("upstroke_short_square", np.nan)))
        dn_v = abs(float(r.get("downstroke_rheo", r.get("downstroke_short_square", np.nan))))
        ud_v = float(r.get("upstroke_downstroke_ratio_rheo", r.get("upstroke_downstroke_ratio_short_square", np.nan)))
        th_v = float(r.get("threshold_v_rheo", r.get("threshold_v_short_square", np.nan)))
        pk_dv = float(r.get("peak_deltav_rheo", np.nan))
        ft_dv = float(r.get("fast_trough_deltav_rheo", np.nan))
        b_len = float(r.get("dendrite_total_length", r.get("basal_dendrite_total_length", np.nan)))
        ax_len = float(r.get("axon_total_length", np.nan))

        rows_out.append(
            {
                "cell_id": f"human_l1_gaba::{sid_str}",
                "native_id": sid_str,
                "dandi_nwb_asset_id": "",
                "cohort": "human_l1_gaba",
                "dandiset": "L1_Chartrand2023",
                "species": "human",
                "brain_region": str(r.get("region", r.get("structure", "MTG"))),
                "donor_id": f"human::{donor_raw}",
                "sex": sex_str,
                "age_numeric": age_v,
                "recording_temp_c": 33.0,
                "culture_condition": "acute",
                "broad_class": "GABA",
                "subclass": sc,
                "ttype": tt,
                "cross_species_homolog": sc,
                "cortical_layer": "L1",
                "soma_depth_um": float(r.get("depth_from_pia_um", r.get("soma_depth_um", np.nan))),
                "soma_depth_norm": float(r.get("norm_depth", np.nan)),
                "has_sc_rnaseq": True,
                "has_intron_rnaseq": False,
                "expr_row": cur_expr_row,
                "ap_halfwidth_ms": w_v,
                "upstroke_v_per_s": up_v,
                "downstroke_v_per_s": dn_v,
                "upstroke_downstroke_ratio": ud_v,
                "ap_threshold_mv": th_v,
                "ap_peak_mv": th_v + pk_dv if (np.isfinite(th_v) and np.isfinite(pk_dv)) else float("nan"),
                "ap_amplitude_mv": pk_dv,
                "fast_trough_mv": th_v - abs(ft_dv) if (np.isfinite(th_v) and np.isfinite(ft_dv)) else float("nan"),
                "fast_ahp_depth_mv": abs(ft_dv) if np.isfinite(ft_dv) else float("nan"),
                "medium_ahp_depth_mv": abs(float(r.get("trough_slowdeltav_rheo", np.nan))),
                "v_rest_mv": float(r.get("v_baseline", np.nan)),
                "r_in_mohm": rin_v,
                "tau_m_ms": tau_v,
                "c_m_pf": 1000.0 * tau_v / rin_v if (np.isfinite(tau_v) and np.isfinite(rin_v) and rin_v > 1.0) else float("nan"),
                "rheobase_pa": float(r.get("rheobase_i", np.nan)),
                "rheobase_latency_ms": float(r.get("latency_rheo", np.nan)) * 1000.0
                if float(r.get("latency_rheo", 99.0)) < 5.0
                else float(r.get("latency_rheo", np.nan)),
                "sag_ratio": float(r.get("sag", np.nan)),
                "fi_slope_hz_per_pa": float(r.get("fi_fit_slope", np.nan)),
                "max_firing_rate_hz": float(r.get("avg_rate_hero", np.nan)),
                "isi_adaptation_index": float(r.get("adapt_mean", np.nan)),
                "burst_index": float("nan"),
                "zap_peak_freq_hz": float(r.get("peak_freq_chirp", np.nan)),
                "zap_3db_cutoff_hz": float(r.get("3db_freq_chirp", np.nan)),
                "zap_peak_ratio": float(r.get("peak_ratio_chirp", np.nan)),
                "has_3d_morph": bool(np.isfinite(b_len) or np.isfinite(ax_len)),
                "has_raw_swc": False,
                "dendrite_total_length_um": b_len,
                "dendrite_branch_points": float(r.get("basal_dendrite_num_branches", np.nan)),
                "dendrite_max_euclid_um": float(r.get("basal_dendrite_max_euclidean_distance", np.nan)),
                "dendrite_width_um": float(r.get("basal_dendrite_extent_x", np.nan)),
                "dendrite_height_um": float(r.get("basal_dendrite_extent_y", np.nan)),
                "apical_total_length_um": float("nan"),
                "apical_branch_points": float("nan"),
                "apical_height_um": float("nan"),
                "basal_total_length_um": b_len,
                "basal_branch_points": float(r.get("basal_dendrite_num_branches", np.nan)),
                "apical_over_basal_length_ratio": float("nan"),
                "axon_total_length_um": ax_len,
                "axon_branch_points": float(r.get("axon_num_branches", np.nan)),
                "axon_max_euclid_um": float(r.get("axon_max_euclidean_distance", np.nan)),
                "axon_max_branch_order": float(r.get("axon_max_branch_order", np.nan)),
                "axon_emd_dendrite": float("nan"),
                "swc_soma_radius_um": float("nan"),
                "swc_dendrite_mean_radius_um": float("nan"),
                "swc_rall_32_ratio_median": float("nan"),
                "swc_bifurcation_angle_deg": float("nan"),
                "swc_dendrite_tortuosity": float("nan"),
                "swc_max_strahler_order": float("nan"),
                "swc_apical_tuft_length_frac": float("nan"),
            }
        )
        cur_expr_row += 1

    # 3. DANDI:000209 Berg et al. Nature 2021 Human MTG L2/3 IT + DANDI:002018 Dalley et al. Cell Reports 2026 L2-L6 Excitatory
    berg_base = "https://raw.githubusercontent.com/AllenInstitute/patchseq_human_L23/master/data"
    dalley_base = "https://raw.githubusercontent.com/AllenInstitute/human_patchseq_excitatory/main/data"
    dh_meta = fetch_csv(sess, f"{dalley_base}/human/metadata/20260807/human_metadata.csv")
    dh_ephys = fetch_csv(sess, f"{dalley_base}/human/electrophysiology/features/20260807/ephys_features.csv")
    dh_dend = fetch_csv(sess, f"{dalley_base}/human/morphology/dendrite/20260712/RawFeatureWide.csv")
    dh_axon = fetch_csv(sess, f"{dalley_base}/human/morphology/axon/20260715/RawFeatureWide.csv")

    dh_meta["specimen_id"] = pd.to_numeric(dh_meta["cell_id"], errors="coerce")
    dh_full = dh_meta.drop_duplicates("specimen_id").merge(dh_ephys, on="specimen_id", how="left", suffixes=("", "_ep"))
    dh_full = dh_full.merge(dh_dend, on="specimen_id", how="left", suffixes=("", "_dend"))
    dh_full = dh_full.merge(dh_axon, on="specimen_id", how="left", suffixes=("", "_axon"))
    dh_by_spec = {int(r["specimen_id"]): r for r in _clean_records(dh_full[dh_full["specimen_id"].notna()])}

    berg_obj = parse_rdata_url(sess, f"{berg_base}/input_patchseq_data_sets.RData")
    bg_da = berg_obj["datPatch"]
    bg_anno = berg_obj["annoPatch"].copy()
    bg_consol = fetch_csv(sess, f"{berg_base}/human_IVSCC_excitatory_L23_consolidated_0131.csv")
    bg_ephys = fetch_csv(sess, f"{berg_base}/human_mouse_ephys_all_0127.csv")
    bg_morph = fetch_csv(sess, f"{berg_base}/All_L23_Lockdown_all_raw_features.csv")

    bg_genes = [str(g) for g in bg_da.coords[bg_da.dims[0]].values]
    bg_samps = [str(s) for s in bg_da.coords[bg_da.dims[1]].values]
    bg_mat = normalize_to_log2_cpm1p(np.asarray(bg_da.values, dtype=np.float32).T)
    if bg_genes != human_genes:
        g_to_i = {g: i for i, g in enumerate(bg_genes)}
        remap = np.zeros((bg_mat.shape[0], len(human_genes)), dtype=np.float32)
        for j_dst, g in enumerate(human_genes):
            j_src = g_to_i.get(g)
            if j_src is not None:
                remap[:, j_dst] = bg_mat[:, j_src]
        bg_mat = remap
    del bg_da, berg_obj
    gc.collect()

    bg_smap = {s: i for i, s in enumerate(bg_samps)}
    bg_anno["specimen_id"] = pd.to_numeric(bg_anno["SpecimenID"], errors="coerce")
    bg_consol["specimen_id"] = pd.to_numeric(bg_consol["SpecimenID"], errors="coerce")
    ep_id_col = [c for c in bg_ephys.columns if "spec" in c.lower() or "id" in c.lower()][0]
    bg_ephys = bg_ephys.rename(columns={ep_id_col: "specimen_id"})
    bg_ephys["specimen_id"] = pd.to_numeric(bg_ephys["specimen_id"], errors="coerce")
    bg_morph["specimen_id"] = pd.to_numeric(bg_morph["specimen_id"], errors="coerce")

    bg_df = bg_anno[bg_anno["sample_id"].astype(str).isin(bg_smap) & bg_anno["specimen_id"].notna()].drop_duplicates("specimen_id")
    bg_df = bg_df.merge(
        bg_consol[[c for c in bg_consol.columns if c == "specimen_id" or c not in bg_df.columns]].drop_duplicates("specimen_id"),
        on="specimen_id",
        how="left",
    )
    bg_df = bg_df.merge(bg_ephys.drop_duplicates("specimen_id"), on="specimen_id", how="left", suffixes=("", "_ep"))
    bg_df = bg_df.merge(bg_morph.drop_duplicates("specimen_id"), on="specimen_id", how="left", suffixes=("", "_mo"))

    d209_assets = list_dandi_assets(sess, "000209")
    d209_sub_to_aid = {
        m.group(1): str(it["asset_id"])
        for it in d209_assets
        for m in [re.search(r"sub-([0-9]+)/", it.get("path", ""))]
        if m
    }
    d2018_assets = list_dandi_assets(sess, "002018")
    d2018_sub_to_aid = {
        m.group(1): str(it["asset_id"])
        for it in d2018_assets
        for m in [re.search(r"sub-([0-9]+)/", it.get("path", ""))]
        if m
    }

    bg_take = [bg_smap[str(s)] for s in bg_df["sample_id"]]
    expr_blocks.append(sparse.csr_matrix(bg_mat[bg_take].astype(np.float32)))
    del bg_mat
    gc.collect()

    for r in _clean_records(bg_df):
        sid_int = int(_num(r.get("specimen_id"), default=-1.0))
        sid_str = str(sid_int)
        seen_human_specs.add(sid_int)
        d_row = dh_by_spec.get(sid_int, {})
        swc_r = swc_map.get(("human", sid_str), {})

        donor_raw = str(d_row.get("donor_name", r.get("donor", ""))).strip()
        if not donor_raw or donor_raw == "nan":
            donor_raw = f"unk_bg_{sid_str}"
        sv = str(d_row.get("sex", r.get("gender", ""))).strip().upper()
        sex_str = "M" if sv.startswith("M") else ("F" if sv.startswith("F") else "unknown")
        m_age = re.search(r"([0-9]+(?:\.[0-9]+)?)", str(d_row.get("age(yrs)", r.get("age", ""))))
        age_v = float(m_age.group(1)) if m_age else float("nan")

        tt = str(d_row.get("cluster_label_Hierarchical", r.get("SeuratMapping", "L2/3 IT"))).strip()
        if not tt or tt == "nan":
            tt = str(r.get("SeuratMapping", "L2/3 IT")).strip()
        sc = harmonize_subclass(str(d_row.get("subclass_label_Hierarchical", "L2/3 IT")), tt, "Glut")

        w_v = float(d_row.get("combined_width", np.nan))
        if np.isfinite(w_v) and w_v < 0.05:
            w_v *= 1000.0
        up_v = float(d_row.get("combined_upstroke", r.get("upstroke_long_square", np.nan)))
        dn_v = abs(float(d_row.get("combined_downstroke", r.get("downstroke_long_square", np.nan))))
        ud_v = float(d_row.get("combined_upstroke_downstroke_ratio", r.get("upstroke_downstroke_ratio_long_square", np.nan)))
        th_v = float(d_row.get("combined_ap_threshold", r.get("threshold_v_long_square", np.nan)))
        pk_v = float(d_row.get("combined_ap_peak", np.nan))
        if not np.isfinite(pk_v) and np.isfinite(th_v) and np.isfinite(float(r.get("peak_v_long_square_rel", np.nan))):
            pk_v = th_v + float(r.get("peak_v_long_square_rel"))
        ft_v = float(d_row.get("combined_fast_trough_v", np.nan))
        if not np.isfinite(ft_v) and np.isfinite(th_v) and np.isfinite(float(r.get("fast_trough_v_long_square_rel", np.nan))):
            ft_v = th_v + float(r.get("fast_trough_v_long_square_rel"))
        tau_v = float(d_row.get("combined_tau", r.get("tau", np.nan)))
        if np.isfinite(tau_v) and tau_v < 0.5:
            tau_v *= 1000.0
        rin_v = float(d_row.get("combined_input_resistance_SS", r.get("input_resistance", np.nan)))

        ap_len = float(
            swc_r.get(
                "apical_total_length_um",
                d_row.get("apical_dendrite_total_length", r.get("apical_dendrite_total_length_none", np.nan)),
            )
        )
        ba_len = float(
            swc_r.get(
                "basal_total_length_um",
                d_row.get("basal_dendrite_total_length", r.get("basal_dendrite_total_length_none", np.nan)),
            )
        )
        d_tot = float(swc_r.get("dendrite_total_length_um", ap_len + ba_len if (np.isfinite(ap_len) and np.isfinite(ba_len)) else np.nan))
        ax_len = float(swc_r.get("axon_total_length_um", d_row.get("axon_total_length", np.nan)))
        first_inv = float(d_row.get("first_isi_inv", r.get("first_isi_hero_inv", np.nan)))
        avg_rt = float(d_row.get("avg_rate", r.get("avg_rate_hero", np.nan)))

        rows_out.append(
            {
                "cell_id": f"human_exc_l23::{sid_str}",
                "native_id": sid_str,
                "dandi_nwb_asset_id": d209_sub_to_aid.get(sid_str, d2018_sub_to_aid.get(sid_str, "")),
                "cohort": "human_exc_l23",
                "dandiset": "000209",
                "species": "human",
                "brain_region": str(d_row.get("structure", r.get("region", "MTG"))),
                "donor_id": f"human::{donor_raw}",
                "sex": sex_str,
                "age_numeric": age_v,
                "recording_temp_c": 33.0,
                "culture_condition": "culture" if float(d_row.get("days_in_culture", 0) or 0) > 0 else "acute",
                "broad_class": "Glut",
                "subclass": sc,
                "ttype": tt,
                "cross_species_homolog": sc,
                "cortical_layer": str(d_row.get("cortex_layer", "L2/3")),
                "soma_depth_um": float(r.get("depth_from_pia_microns", d_row.get("depth_from_pia_um", np.nan))),
                "soma_depth_norm": float(d_row.get("depth_from_pia_norm", r.get("L23_depth_normalized", np.nan))),
                "has_sc_rnaseq": True,
                "has_intron_rnaseq": False,
                "expr_row": cur_expr_row,
                "ap_halfwidth_ms": w_v,
                "upstroke_v_per_s": up_v,
                "downstroke_v_per_s": dn_v,
                "upstroke_downstroke_ratio": ud_v,
                "ap_threshold_mv": th_v,
                "ap_peak_mv": pk_v,
                "ap_amplitude_mv": pk_v - th_v if (np.isfinite(pk_v) and np.isfinite(th_v)) else float("nan"),
                "fast_trough_mv": ft_v,
                "fast_ahp_depth_mv": th_v - ft_v if (np.isfinite(th_v) and np.isfinite(ft_v)) else float("nan"),
                "medium_ahp_depth_mv": abs(float(d_row.get("trough_slowdeltav", np.nan))),
                "v_rest_mv": float(d_row.get("combined_baseline", r.get("v_baseline", np.nan))),
                "r_in_mohm": rin_v,
                "tau_m_ms": tau_v,
                "c_m_pf": 1000.0 * tau_v / rin_v if (np.isfinite(tau_v) and np.isfinite(rin_v) and rin_v > 1.0) else float("nan"),
                "rheobase_pa": float(d_row.get("rheobase_i", r.get("rheobase_i", np.nan))),
                "rheobase_latency_ms": float(d_row.get("latency", r.get("latency_rheo", np.nan))) * 1000.0
                if float(d_row.get("latency", r.get("latency_rheo", 99.0))) < 5.0
                else float(d_row.get("latency", r.get("latency_rheo", np.nan))),
                "sag_ratio": float(d_row.get("combined_sag", r.get("sag", np.nan))),
                "fi_slope_hz_per_pa": float(d_row.get("fi_fit_slope", r.get("fi_fit_slope", np.nan))),
                "max_firing_rate_hz": avg_rt,
                "isi_adaptation_index": float(d_row.get("adapt_mean", r.get("adapt_mean", np.nan))),
                "burst_index": first_inv / max(avg_rt, 1.0) if (np.isfinite(first_inv) and np.isfinite(avg_rt) and avg_rt > 0) else float("nan"),
                "zap_peak_freq_hz": float(d_row.get("combined_peak_freq_chirp", np.nan)),
                "zap_3db_cutoff_hz": float("nan"),
                "zap_peak_ratio": float("nan"),
                "has_3d_morph": bool(np.isfinite(d_tot) or np.isfinite(ap_len) or np.isfinite(ba_len) or np.isfinite(ax_len)),
                "has_raw_swc": bool(swc_r),
                "dendrite_total_length_um": d_tot,
                "dendrite_branch_points": float(
                    swc_r.get(
                        "dendrite_branch_points",
                        float(d_row.get("apical_dendrite_num_branches", r.get("apical_dendrite_num_branches_none", 0)))
                        + float(d_row.get("basal_dendrite_num_branches", r.get("basal_dendrite_num_branches_none", np.nan))),
                    )
                ),
                "dendrite_max_euclid_um": float(
                    swc_r.get(
                        "dendrite_max_euclid_um",
                        d_row.get("apical_dendrite_max_euclidean_distance", r.get("apical_dendrite_max_euclidean_distance_none", np.nan)),
                    )
                ),
                "dendrite_width_um": float(swc_r.get("dendrite_width_um", d_row.get("basal_dendrite_extent_x", r.get("basal_dendrite_extent_x", np.nan)))),
                "dendrite_height_um": float(swc_r.get("dendrite_height_um", d_row.get("apical_dendrite_extent_y", r.get("apical_dendrite_extent_y", np.nan)))),
                "apical_total_length_um": ap_len,
                "apical_branch_points": float(
                    swc_r.get("apical_branch_points", d_row.get("apical_dendrite_num_branches", r.get("apical_dendrite_num_branches_none", np.nan)))
                ),
                "apical_height_um": float(swc_r.get("apical_height_um", d_row.get("apical_dendrite_extent_y", r.get("apical_dendrite_extent_y", np.nan)))),
                "basal_total_length_um": ba_len,
                "basal_branch_points": float(
                    swc_r.get("basal_branch_points", d_row.get("basal_dendrite_num_branches", r.get("basal_dendrite_num_branches_none", np.nan)))
                ),
                "apical_over_basal_length_ratio": ap_len / ba_len if (np.isfinite(ap_len) and np.isfinite(ba_len) and ba_len > 20.0) else float("nan"),
                "axon_total_length_um": ax_len,
                "axon_branch_points": float(swc_r.get("axon_branch_points", d_row.get("axon_num_branches", np.nan))),
                "axon_max_euclid_um": float(swc_r.get("axon_max_euclid_um", d_row.get("axon_max_euclidean_distance", np.nan))),
                "axon_max_branch_order": float(d_row.get("axon_max_branch_order", np.nan)),
                "axon_emd_dendrite": float("nan"),
                "swc_soma_radius_um": float(swc_r.get("swc_soma_radius_um", r.get("soma_radius", np.nan))),
                "swc_dendrite_mean_radius_um": float(
                    swc_r.get("swc_dendrite_mean_radius_um", 0.5 * float(d_row.get("basal_dendrite_mean_diameter", np.nan)))
                ),
                "swc_rall_32_ratio_median": float(swc_r.get("swc_rall_32_ratio_median", np.nan)),
                "swc_bifurcation_angle_deg": float(swc_r.get("swc_bifurcation_angle_deg", np.nan)),
                "swc_dendrite_tortuosity": float(swc_r.get("swc_dendrite_tortuosity", np.nan)),
                "swc_max_strahler_order": float(swc_r.get("swc_max_strahler_order", np.nan)),
                "swc_apical_tuft_length_frac": float(swc_r.get("swc_apical_tuft_length_frac", np.nan)),
            }
        )
        cur_expr_row += 1

    # 4. Non-overlapping DANDI:002018 Dalley et al. 2026 Human Layers 2-6 Excitatory cells (ephys + 3D SWC + SEA-AD supertype)
    for sid_int, d_row in sorted(dh_by_spec.items()):
        if sid_int in seen_human_specs:
            continue
        sid_str = str(sid_int)
        swc_r = swc_map.get(("human", sid_str), {})
        w_v = float(d_row.get("combined_width", np.nan))
        if np.isfinite(w_v) and w_v < 0.05:
            w_v *= 1000.0
        ap_len = float(swc_r.get("apical_total_length_um", d_row.get("apical_dendrite_total_length", np.nan)))
        ba_len = float(swc_r.get("basal_total_length_um", d_row.get("basal_dendrite_total_length", np.nan)))
        ax_len = float(swc_r.get("axon_total_length_um", d_row.get("axon_total_length", np.nan)))
        if not (np.isfinite(w_v) or np.isfinite(float(d_row.get("combined_tau", np.nan))) or np.isfinite(ap_len) or np.isfinite(ba_len)):
            continue

        donor_raw = str(d_row.get("donor_name", "")).strip() or f"unk_dh_{sid_str}"
        sv = str(d_row.get("sex", "")).strip().upper()
        sex_str = "M" if sv.startswith("M") else ("F" if sv.startswith("F") else "unknown")
        m_age = re.search(r"([0-9]+(?:\.[0-9]+)?)", str(d_row.get("age(yrs)", "")))
        age_v = float(m_age.group(1)) if m_age else float("nan")
        tt = str(d_row.get("cluster_label_Hierarchical", "")).strip()
        sc = harmonize_subclass(str(d_row.get("subclass_label_Hierarchical", "")), tt, "Glut")
        tau_v = float(d_row.get("combined_tau", np.nan))
        if np.isfinite(tau_v) and tau_v < 0.5:
            tau_v *= 1000.0
        rin_v = float(d_row.get("combined_input_resistance_SS", np.nan))
        th_v = float(d_row.get("combined_ap_threshold", np.nan))
        pk_v = float(d_row.get("combined_ap_peak", np.nan))
        ft_v = float(d_row.get("combined_fast_trough_v", np.nan))
        d_tot = float(swc_r.get("dendrite_total_length_um", ap_len + ba_len if (np.isfinite(ap_len) and np.isfinite(ba_len)) else np.nan))
        first_inv = float(d_row.get("first_isi_inv", np.nan))
        avg_rt = float(d_row.get("avg_rate", np.nan))

        rows_out.append(
            {
                "cell_id": f"human_exc_l26::{sid_str}",
                "native_id": sid_str,
                "dandi_nwb_asset_id": d2018_sub_to_aid.get(sid_str, ""),
                "cohort": "human_exc_l26",
                "dandiset": "002018",
                "species": "human",
                "brain_region": str(d_row.get("structure", d_row.get("lobe", "CTX"))),
                "donor_id": f"human::{donor_raw}",
                "sex": sex_str,
                "age_numeric": age_v,
                "recording_temp_c": 33.0,
                "culture_condition": "culture" if float(d_row.get("days_in_culture", 0) or 0) > 0 else "acute",
                "broad_class": "Glut",
                "subclass": sc,
                "ttype": tt,
                "cross_species_homolog": sc,
                "cortical_layer": str(d_row.get("cortex_layer", "")),
                "soma_depth_um": float(d_row.get("depth_from_pia_um", np.nan)),
                "soma_depth_norm": float(d_row.get("depth_from_pia_norm", np.nan)),
                "has_sc_rnaseq": False,
                "has_intron_rnaseq": False,
                "expr_row": -1,
                "ap_halfwidth_ms": w_v,
                "upstroke_v_per_s": float(d_row.get("combined_upstroke", np.nan)),
                "downstroke_v_per_s": abs(float(d_row.get("combined_downstroke", np.nan))),
                "upstroke_downstroke_ratio": float(d_row.get("combined_upstroke_downstroke_ratio", np.nan)),
                "ap_threshold_mv": th_v,
                "ap_peak_mv": pk_v,
                "ap_amplitude_mv": pk_v - th_v if (np.isfinite(pk_v) and np.isfinite(th_v)) else float("nan"),
                "fast_trough_mv": ft_v,
                "fast_ahp_depth_mv": th_v - ft_v if (np.isfinite(th_v) and np.isfinite(ft_v)) else float("nan"),
                "medium_ahp_depth_mv": abs(float(d_row.get("trough_slowdeltav", np.nan))),
                "v_rest_mv": float(d_row.get("combined_baseline", np.nan)),
                "r_in_mohm": rin_v,
                "tau_m_ms": tau_v,
                "c_m_pf": 1000.0 * tau_v / rin_v if (np.isfinite(tau_v) and np.isfinite(rin_v) and rin_v > 1.0) else float("nan"),
                "rheobase_pa": float(d_row.get("rheobase_i", np.nan)),
                "rheobase_latency_ms": float(d_row.get("latency", np.nan)) * 1000.0
                if float(d_row.get("latency", 99.0)) < 5.0
                else float(d_row.get("latency", np.nan)),
                "sag_ratio": float(d_row.get("combined_sag", np.nan)),
                "fi_slope_hz_per_pa": float(d_row.get("fi_fit_slope", np.nan)),
                "max_firing_rate_hz": avg_rt,
                "isi_adaptation_index": float(d_row.get("adapt_mean", np.nan)),
                "burst_index": first_inv / max(avg_rt, 1.0) if (np.isfinite(first_inv) and np.isfinite(avg_rt) and avg_rt > 0) else float("nan"),
                "zap_peak_freq_hz": float(d_row.get("combined_peak_freq_chirp", np.nan)),
                "zap_3db_cutoff_hz": float("nan"),
                "zap_peak_ratio": float("nan"),
                "has_3d_morph": bool(np.isfinite(d_tot) or np.isfinite(ap_len) or np.isfinite(ba_len) or np.isfinite(ax_len)),
                "has_raw_swc": bool(swc_r),
                "dendrite_total_length_um": d_tot,
                "dendrite_branch_points": float(
                    swc_r.get(
                        "dendrite_branch_points",
                        float(d_row.get("apical_dendrite_num_branches", 0)) + float(d_row.get("basal_dendrite_num_branches", np.nan)),
                    )
                ),
                "dendrite_max_euclid_um": float(swc_r.get("dendrite_max_euclid_um", d_row.get("apical_dendrite_max_euclidean_distance", np.nan))),
                "dendrite_width_um": float(swc_r.get("dendrite_width_um", d_row.get("basal_dendrite_extent_x", np.nan))),
                "dendrite_height_um": float(swc_r.get("dendrite_height_um", d_row.get("apical_dendrite_extent_y", np.nan))),
                "apical_total_length_um": ap_len,
                "apical_branch_points": float(swc_r.get("apical_branch_points", d_row.get("apical_dendrite_num_branches", np.nan))),
                "apical_height_um": float(swc_r.get("apical_height_um", d_row.get("apical_dendrite_extent_y", np.nan))),
                "basal_total_length_um": ba_len,
                "basal_branch_points": float(swc_r.get("basal_branch_points", d_row.get("basal_dendrite_num_branches", np.nan))),
                "apical_over_basal_length_ratio": ap_len / ba_len if (np.isfinite(ap_len) and np.isfinite(ba_len) and ba_len > 20.0) else float("nan"),
                "axon_total_length_um": ax_len,
                "axon_branch_points": float(swc_r.get("axon_branch_points", d_row.get("axon_num_branches", np.nan))),
                "axon_max_euclid_um": float(swc_r.get("axon_max_euclid_um", d_row.get("axon_max_euclidean_distance", np.nan))),
                "axon_max_branch_order": float(d_row.get("axon_max_branch_order", np.nan)),
                "axon_emd_dendrite": float("nan"),
                "swc_soma_radius_um": float(swc_r.get("swc_soma_radius_um", np.nan)),
                "swc_dendrite_mean_radius_um": float(
                    swc_r.get("swc_dendrite_mean_radius_um", 0.5 * float(d_row.get("basal_dendrite_mean_diameter", np.nan)))
                ),
                "swc_rall_32_ratio_median": float(swc_r.get("swc_rall_32_ratio_median", np.nan)),
                "swc_bifurcation_angle_deg": float(swc_r.get("swc_bifurcation_angle_deg", np.nan)),
                "swc_dendrite_tortuosity": float(swc_r.get("swc_dendrite_tortuosity", np.nan)),
                "swc_max_strahler_order": float(swc_r.get("swc_max_strahler_order", np.nan)),
                "swc_apical_tuft_length_frac": float(swc_r.get("swc_apical_tuft_length_frac", np.nan)),
            }
        )

    human_expr_csr = sparse.vstack(expr_blocks, format="csr").astype(np.float32)
    human_df = pd.DataFrame(rows_out)
    print(
        f"[human] built {len(human_df)} human cells ({human_expr_csr.shape[0]} with full 50,281-gene SMART-Seq) "
        f"across {human_df['donor_id'].nunique()} unique surgical patients",
        flush=True,
    )
    return human_df, human_genes, human_expr_csr


def stream_nemo_mouse_tar_counts(
    sess: requests.Session,
    tar_url: str,
    keep_sample_ids: list[str],
) -> tuple[list[str], sparse.csr_matrix, np.ndarray]:
    """Stream a NeMO `*.csv.tar` count matrix directly into a `(n_keep_cells, n_genes)` float16 log2(CPM+1) CSR matrix."""
    t0 = time.time()
    resp = sess.get(tar_url, stream=True, timeout=180)
    resp.raise_for_status()
    genes: list[str] = []
    row_chunks: list[np.ndarray] = []
    col_chunks: list[np.ndarray] = []
    val_chunks: list[np.ndarray] = []

    with tarfile.open(fileobj=resp.raw, mode="r|*") as tf:
        member = tf.next()
        if member is None:
            raise RuntimeError(f"Empty tar archive at {tar_url}")
        fobj = tf.extractfile(member)
        if fobj is None:
            raise RuntimeError(f"Unreadable member in {tar_url}")
        hdr = [c.strip().strip('"') for c in fobj.readline().decode("utf-8", errors="replace").split(",")]
        col_map = {s: idx for idx, s in enumerate(hdr[1:])}
        take_cols = np.array([col_map[s] for s in keep_sample_ids], dtype=np.int32)
        n_keep = len(take_cols)
        lib_totals = np.zeros(n_keep, dtype=np.float64)

        g_idx = 0
        for raw_line in fobj:
            if not raw_line:
                continue
            sline = raw_line.decode("utf-8", errors="replace").strip()
            if not sline:
                continue
            cpos = sline.find(",")
            if cpos < 0:
                continue
            gname = sline[:cpos].strip('"')
            arr_all = np.fromstring(sline[cpos + 1 :], dtype=np.float32, sep=",")
            if arr_all.shape[0] < len(hdr) - 1:
                continue
            sub = arr_all[take_cols]
            nz = np.nonzero(sub > 0.0)[0]
            if nz.size > 0:
                vals = sub[nz]
                lib_totals[nz] += vals.astype(np.float64)
                row_chunks.append(nz.astype(np.int32))
                col_chunks.append(np.full(nz.size, g_idx, dtype=np.int32))
                val_chunks.append(vals)
            genes.append(gname)
            g_idx += 1
            if g_idx % 15000 == 0:
                print(f"[nemo] streamed {g_idx} genes from {Path(tar_url).name} in {time.time() - t0:.1f}s (0 MB disk)", flush=True)
    resp.close()

    rows_all = np.concatenate(row_chunks) if row_chunks else np.empty(0, dtype=np.int32)
    cols_all = np.concatenate(col_chunks) if col_chunks else np.empty(0, dtype=np.int32)
    vals_all = np.concatenate(val_chunks) if val_chunks else np.empty(0, dtype=np.float32)
    del row_chunks, col_chunks, val_chunks
    gc.collect()

    denom = np.maximum(lib_totals, 1.0)[rows_all]
    log_vals = np.log2(1.0 + (1e6 * vals_all.astype(np.float64) / denom)).astype(np.float32)
    del vals_all, denom
    csr = sparse.csr_matrix((log_vals, (rows_all, cols_all)), shape=(len(keep_sample_ids), len(genes)), dtype=np.float32)
    del rows_all, cols_all, log_vals
    gc.collect()
    print(f"[nemo] finished {Path(tar_url).name}: shape={csr.shape}, nnz={csr.nnz} in {time.time() - t0:.1f}s", flush=True)
    return genes, csr, lib_totals


def stream_gzip_counts_csv(
    sess: requests.Session,
    gz_url: str,
    keep_cells: list[str],
) -> tuple[list[str], sparse.csr_matrix, np.ndarray]:
    """Stream a gzipped gene-by-cell CSV (`berenslab/mini-atlas`) into a float16 log2(CPM+1) CSR matrix."""
    raw = fetch_bytes(sess, gz_url, timeout=90)
    genes: list[str] = []
    row_chunks: list[np.ndarray] = []
    col_chunks: list[np.ndarray] = []
    val_chunks: list[np.ndarray] = []
    with gzip.open(io.BytesIO(raw), "rt", encoding="utf-8") as gz:
        rdr = csv.reader(gz)
        hdr = next(rdr)
        col_map = {str(c).strip(): i for i, c in enumerate(hdr[1:])}
        take_cols = np.array([col_map[c] for c in keep_cells], dtype=np.int32)
        lib_totals = np.zeros(len(take_cols), dtype=np.float64)
        g_idx = 0
        for row in rdr:
            if not row:
                continue
            gname = row[0].strip()
            vals_all = np.array([float(x) for x in row[1:]], dtype=np.float32)
            sub = vals_all[take_cols]
            nz = np.nonzero(sub > 0.0)[0]
            if nz.size > 0:
                v = sub[nz]
                lib_totals[nz] += v.astype(np.float64)
                row_chunks.append(nz.astype(np.int32))
                col_chunks.append(np.full(nz.size, g_idx, dtype=np.int32))
                val_chunks.append(v)
            genes.append(gname)
            g_idx += 1
    del raw
    rows_all = np.concatenate(row_chunks) if row_chunks else np.empty(0, dtype=np.int32)
    cols_all = np.concatenate(col_chunks) if col_chunks else np.empty(0, dtype=np.int32)
    vals_all = np.concatenate(val_chunks) if val_chunks else np.empty(0, dtype=np.float32)
    denom = np.maximum(lib_totals, 1.0)[rows_all]
    log_vals = np.log2(1.0 + (1e6 * vals_all.astype(np.float64) / denom)).astype(np.float32)
    csr = sparse.csr_matrix((log_vals, (rows_all, cols_all)), shape=(len(keep_cells), len(genes)), dtype=np.float32)
    gc.collect()
    return genes, csr, lib_totals


def align_csr_columns(csr: sparse.csr_matrix, src_genes: list[str], target_genes: list[str]) -> sparse.csr_matrix:
    """Return `csr` with columns reindexed to `target_genes` (summing duplicate symbols if any)."""
    if src_genes == target_genes:
        return csr
    t_map = {g: i for i, g in enumerate(target_genes)}
    coo = csr.tocoo()
    src_arr = np.array([t_map.get(g, -1) for g in src_genes], dtype=np.int32)
    mapped_cols = src_arr[coo.col]
    valid = mapped_cols >= 0
    out = sparse.csr_matrix(
        (coo.data[valid].astype(np.float32), (coo.row[valid], mapped_cols[valid])),
        shape=(csr.shape[0], len(target_genes)),
        dtype=np.float32,
    )
    return out


def build_mouse_cohorts(
    sess: requests.Session,
    swc_map: dict[tuple[str, str], dict[str, float]],
) -> tuple[pd.DataFrame, list[str], sparse.csr_matrix, sparse.csr_matrix]:
    """Return `(mouse_cells_df, mouse_genes, mouse_exon_csr, mouse_intron_csr)` across VISp and MOp cohorts."""
    # 1. DANDI:000020 Gouwens et al. Cell 2020 Mouse VISp GABAergic Interneurons (3,411 paired T+E cells)
    gm = fetch_csv(
        sess,
        "https://raw.githubusercontent.com/ewesteinde/patchseq_models/main/20200711_patchseq_metadata_mouse.csv",
        low_memory=False,
    )
    mf = fetch_csv(
        sess,
        "https://raw.githubusercontent.com/tschwider09/cross-species-ephys-transfer/main/2021-09-13_mouse_file_manifest.csv",
    )
    mf_nwb = mf[(mf["archive"] == "DANDI") & (mf["file_type"] == "nwb")][["cell_specimen_id", "archive_uri"]].dropna()
    mf_nwb["cell_specimen_id"] = pd.to_numeric(mf_nwb["cell_specimen_id"], errors="coerce")
    nwb_aid_map = {
        int(r["cell_specimen_id"]): str(r["archive_uri"]).rstrip("/").split("/")[-2]
        for r in mf_nwb.drop_duplicates("cell_specimen_id").to_dict(orient="records")
    }

    mat_bytes = fetch_bytes(
        sess,
        "https://raw.githubusercontent.com/AllenInstitute/coupledAE-patchseq/cplAE-TE/data/proc/PS_v5_beta_0-4_pc_scaled_ipfx_eqTE.mat",
        timeout=60,
    )
    cmat = spio.loadmat(io.BytesIO(mat_bytes))
    del mat_bytes
    fnames = [str(x[0]) if hasattr(x, "__len__") and len(x) > 0 else str(x) for x in cmat["feature_name"].ravel()]
    fmean = cmat["feature_mean"].ravel().astype(np.float64)
    fstd = cmat["feature_std"].ravel().astype(np.float64)
    efeat_phys = cmat["E_feature"].astype(np.float64) * fstd[None, :] + fmean[None, :]
    espec_ids = cmat["E_spec_id_label"].ravel().astype(np.int64)
    paired_mask = (cmat["T_ispaired"].ravel() > 0) & (cmat["E_ispaired"].ravel() > 0)
    ep_df = pd.DataFrame(efeat_phys[paired_mask], columns=fnames)
    ep_df["cell_specimen_id"] = espec_ids[paired_mask]
    ep_df = ep_df.drop_duplicates("cell_specimen_id")
    del cmat
    gc.collect()

    gm["cell_specimen_id"] = pd.to_numeric(gm["cell_specimen_id"], errors="coerce")
    gm_paired = gm[gm["cell_specimen_id"].notna() & gm["transcriptomics_sample_id"].notna()].merge(
        ep_df, on="cell_specimen_id", how="inner"
    ).drop_duplicates("cell_specimen_id")

    nemo_base = "https://data.nemoarchive.org/other/AIBS/AIBS_patchseq/transcriptome/scell/SMARTseq/processed/analysis/20200611"
    gw_samps = [str(s) for s in gm_paired["transcriptomics_sample_id"]]
    visp_genes, gw_exon_csr, gw_exon_lib = stream_nemo_mouse_tar_counts(
        sess, f"{nemo_base}/20200513_Mouse_PatchSeq_Release_exon.v2.csv.tar", gw_samps
    )
    _, gw_intron_csr, gw_intron_lib = stream_nemo_mouse_tar_counts(
        sess, f"{nemo_base}/20200513_Mouse_PatchSeq_Release_intron.v2.csv.tar", gw_samps
    )
    check_free_disk_gb(10.0)

    # 2. DANDI:000020 Berg et al. Nature 2021 Mouse VISp L2/3 IT Excitatory
    berg_base = "https://raw.githubusercontent.com/AllenInstitute/patchseq_human_L23/master/data"
    berg_obj = parse_rdata_url(sess, f"{berg_base}/input_patchseq_data_sets.RData")
    bm_da = berg_obj["datPatchM"]
    bm_anno = berg_obj["annoPatchM"].copy()
    bm_genes = [str(g) for g in bm_da.coords[bm_da.dims[0]].values]
    bm_samps = [str(s) for s in bm_da.coords[bm_da.dims[1]].values]
    bm_mat = normalize_to_log2_cpm1p(np.asarray(bm_da.values, dtype=np.float32).T)
    del bm_da, berg_obj
    gc.collect()

    bm_consol = fetch_csv(sess, f"{berg_base}/mouse_IVSCC_excitatory_L23_consolidated_0129.csv")
    bm_ephys = fetch_csv(sess, f"{berg_base}/human_mouse_ephys_all_0127.csv")
    bm_morph = fetch_csv(sess, f"{berg_base}/All_Mouse_Cells_Lockdown_All_raw_features.csv")
    ep_id_col = [c for c in bm_ephys.columns if "spec" in c.lower() or "id" in c.lower()][0]
    bm_ephys = bm_ephys.rename(columns={ep_id_col: "specimen_id"})
    bm_ephys["specimen_id"] = pd.to_numeric(bm_ephys["specimen_id"], errors="coerce")
    bm_morph["specimen_id"] = pd.to_numeric(bm_morph["specimen_id"], errors="coerce")
    bm_anno["specimen_id"] = pd.to_numeric(bm_anno["SpecimenID"], errors="coerce")
    bm_consol["specimen_id"] = pd.to_numeric(bm_consol["SpecimenID"], errors="coerce")

    bm_smap = {s: i for i, s in enumerate(bm_samps)}
    bm_df = bm_anno[bm_anno["sample_id"].astype(str).isin(bm_smap) & bm_anno["specimen_id"].notna()].drop_duplicates("specimen_id")
    bm_df = bm_df.merge(
        bm_consol[[c for c in bm_consol.columns if c == "specimen_id" or c not in bm_df.columns]].drop_duplicates("specimen_id"),
        on="specimen_id",
        how="left",
    )
    bm_df = bm_df.merge(bm_ephys.drop_duplicates("specimen_id"), on="specimen_id", how="left", suffixes=("", "_ep"))
    bm_df = bm_df.merge(bm_morph.drop_duplicates("specimen_id"), on="specimen_id", how="left", suffixes=("", "_mo"))
    bm_take = [bm_smap[str(s)] for s in bm_df["sample_id"]]
    bm_exon_csr = sparse.csr_matrix(bm_mat[bm_take].astype(np.float32))
    bm_intron_csr = sparse.csr_matrix((len(bm_take), len(bm_genes)), dtype=np.float32)
    del bm_mat
    gc.collect()

    # 3. DANDI:000008 (25 C) & DANDI:000035 (34 C) Scala et al. Nature 2021 Tolias Lab Mouse MOp
    sc_base = "https://raw.githubusercontent.com/berenslab/mini-atlas/master/data"
    mrt_meta = fetch_csv(sess, f"{sc_base}/m1_patchseq_meta_data.csv", sep="\t")
    mrt_ep = fetch_csv(sess, f"{sc_base}/m1_patchseq_ephys_features.csv")
    mrt_mo = fetch_csv(sess, f"{sc_base}/m1_patchseq_morph_features.csv")
    mrt_df = mrt_meta[mrt_meta["RNA family"].astype(str) != "low quality"].merge(
        mrt_ep, left_on="Cell", right_on="cell id", how="inner"
    )
    mrt_df = mrt_df.merge(mrt_mo, left_on="Cell", right_on="cell id", how="left", suffixes=("", "_mo")).drop_duplicates("Cell")
    mrt_cells = [str(c) for c in mrt_df["Cell"]]
    sc_genes, mrt_exon_csr, mrt_exon_lib = stream_gzip_counts_csv(sess, f"{sc_base}/m1_patchseq_exon_counts.csv.gz", mrt_cells)
    _, mrt_intron_csr, mrt_intron_lib = stream_gzip_counts_csv(sess, f"{sc_base}/m1_patchseq_intron_counts.csv.gz", mrt_cells)

    mpt_meta = fetch_csv(sess, f"{sc_base}/m1_patchseq_phys_temp_meta_data.csv", sep="\t")
    mpt_ep = fetch_csv(sess, f"{sc_base}/m1_patchseq_phys_temp_ephys_features.csv")
    mpt_df = mpt_meta[mpt_meta["RNA family"].astype(str) != "low quality"].merge(
        mpt_ep, left_on="Cell", right_on="cell id", how="inner"
    ).drop_duplicates("Cell")
    mpt_cells = [str(c) for c in mpt_df["Cell"]]
    sc_pt_genes, mpt_exon_csr, mpt_exon_lib = stream_gzip_counts_csv(
        sess, f"{sc_base}/m1_patchseq_phys_temp_exon_counts.csv.gz", mpt_cells
    )
    _, mpt_intron_csr, mpt_intron_lib = stream_gzip_counts_csv(
        sess, f"{sc_base}/m1_patchseq_phys_temp_intron_counts.csv.gz", mpt_cells
    )

    # Stream raw 25 kHz NWB waveforms for Tolias MOp 34 C (DANDI:000035) and RT (DANDI:000008)
    pt_aid_map, pt_nwb_feats = stream_tolias_dandi_waveforms(sess, "000035", set(mpt_cells), max_workers=20)
    rt_aid_map, rt_nwb_feats = stream_tolias_dandi_waveforms(sess, "000008", set(mrt_cells), max_workers=24)
    check_free_disk_gb(10.0)

    # Unify mouse gene list (preserving Allen 45,768 order + any additional Scala symbols)
    seen_g = set(visp_genes)
    mouse_genes = list(visp_genes)
    for g in bm_genes + sc_genes + sc_pt_genes:
        if g not in seen_g:
            seen_g.add(g)
            mouse_genes.append(g)

    gw_exon_al = align_csr_columns(gw_exon_csr, visp_genes, mouse_genes)
    gw_intron_al = align_csr_columns(gw_intron_csr, visp_genes, mouse_genes)
    bm_exon_al = align_csr_columns(bm_exon_csr, bm_genes, mouse_genes)
    bm_intron_al = align_csr_columns(bm_intron_csr, bm_genes, mouse_genes)
    mrt_exon_al = align_csr_columns(mrt_exon_csr, sc_genes, mouse_genes)
    mrt_intron_al = align_csr_columns(mrt_intron_csr, sc_genes, mouse_genes)
    mpt_exon_al = align_csr_columns(mpt_exon_csr, sc_pt_genes, mouse_genes)
    mpt_intron_al = align_csr_columns(mpt_intron_csr, sc_pt_genes, mouse_genes)

    mouse_exon_csr = sparse.vstack([gw_exon_al, bm_exon_al, mrt_exon_al, mpt_exon_al], format="csr").astype(np.float32)
    mouse_intron_csr = sparse.vstack([gw_intron_al, bm_intron_al, mrt_intron_al, mpt_intron_al], format="csr").astype(np.float32)
    del gw_exon_csr, gw_intron_csr, bm_exon_csr, bm_intron_csr, mrt_exon_csr, mrt_intron_csr, mpt_exon_csr, mpt_intron_csr
    del gw_exon_al, gw_intron_al, bm_exon_al, bm_intron_al, mrt_exon_al, mrt_intron_al, mpt_exon_al, mpt_intron_al
    gc.collect()

    rows_m: list[dict[str, Any]] = []
    cur_m_row = 0

    # Populate Gouwens VISp GABA rows
    for idx_i, r in enumerate(_clean_records(gm_paired)):
        sid_int = int(_num(r.get("cell_specimen_id"), default=-1.0))
        sid_str = str(sid_int)
        did_raw = str(int(float(r["donor_id"]))) if pd.notna(r.get("donor_id")) else f"unk_gw_{sid_str}"
        sv = str(r.get("biological_sex", "")).strip().upper()
        sex_str = "M" if sv.startswith("M") else ("F" if sv.startswith("F") else "unknown")
        m_age = re.search(r"([0-9]+(?:\.[0-9]+)?)", str(r.get("age", "")))
        age_d = float(m_age.group(1)) if m_age else float("nan")
        tt = str(r.get("T-type Label", "")).strip()
        sc = harmonize_subclass("", tt, "GABA")

        w_ms = float(r.get("ap_1_width_0_long_square", r.get("ap_1_width_short_square", np.nan))) * 1000.0
        up_v = float(r.get("ap_1_upstroke_0_long_square", r.get("ap_1_upstroke_short_square", np.nan)))
        dn_v = abs(float(r.get("ap_1_downstroke_0_long_square", r.get("ap_1_downstroke_short_square", np.nan))))
        ud_v = float(r.get("ap_1_upstroke_downstroke_ratio_0_long_square", r.get("ap_1_upstroke_downstroke_ratio_short_square", np.nan)))
        th_v = float(r.get("ap_1_threshold_v_0_long_square", r.get("ap_1_threshold_v_short_square", np.nan)))
        pk_v = float(r.get("ap_1_peak_v_0_long_square", r.get("ap_1_peak_v_short_square", np.nan)))
        ft_v = float(r.get("ap_1_fast_trough_v_0_long_square", r.get("ap_1_fast_trough_v_short_square", np.nan)))
        tau_ms = float(r.get("tau", np.nan)) * 1000.0
        rin_v = float(r.get("input_resistance", np.nan))
        ex_tot = float(gw_exon_lib[idx_i])
        in_tot = float(gw_intron_lib[idx_i])

        rows_m.append(
            {
                "cell_id": f"mouse_visp_gaba::{sid_str}",
                "native_id": sid_str,
                "dandi_nwb_asset_id": nwb_aid_map.get(sid_int, ""),
                "cohort": "mouse_visp_gaba",
                "dandiset": "000020",
                "species": "mouse",
                "brain_region": str(r.get("structure", "VISp")),
                "donor_id": f"mouse_aibs::{did_raw}",
                "sex": sex_str,
                "age_numeric": age_d,
                "recording_temp_c": 34.0,
                "culture_condition": "acute",
                "broad_class": "GABA",
                "subclass": sc,
                "ttype": tt,
                "cross_species_homolog": sc,
                "cortical_layer": str(r.get("structure", ""))[-2:] if "VISp" in str(r.get("structure", "")) else "",
                "soma_depth_um": float(r.get("depth_from_pia_um", np.nan)),
                "soma_depth_norm": float(r.get("cell_soma_normalized_depth", np.nan)),
                "has_sc_rnaseq": True,
                "has_intron_rnaseq": True,
                "expr_row": cur_m_row,
                "lib_size_raw_pre": ex_tot,
                "intron_fraction_pre": in_tot / max(ex_tot + in_tot, 1.0),
                "ap_halfwidth_ms": w_ms,
                "upstroke_v_per_s": up_v,
                "downstroke_v_per_s": dn_v,
                "upstroke_downstroke_ratio": ud_v,
                "ap_threshold_mv": th_v,
                "ap_peak_mv": pk_v,
                "ap_amplitude_mv": pk_v - th_v if (np.isfinite(pk_v) and np.isfinite(th_v)) else float("nan"),
                "fast_trough_mv": ft_v,
                "fast_ahp_depth_mv": th_v - ft_v if (np.isfinite(th_v) and np.isfinite(ft_v)) else float("nan"),
                "medium_ahp_depth_mv": float("nan"),
                "v_rest_mv": float(r.get("v_baseline", np.nan)),
                "r_in_mohm": rin_v,
                "tau_m_ms": tau_ms,
                "c_m_pf": 1000.0 * tau_ms / rin_v if (np.isfinite(tau_ms) and np.isfinite(rin_v) and rin_v > 1.0) else float("nan"),
                "rheobase_pa": float(r.get("rheobase_i", np.nan)),
                "rheobase_latency_ms": float(r.get("latency_0_long_square", np.nan)) * 1000.0,
                "sag_ratio": float(r.get("sag_nearest_minus_100", np.nan)),
                "fi_slope_hz_per_pa": float("nan"),
                "max_firing_rate_hz": float(r.get("avg_rate_0_long_square", np.nan)),
                "isi_adaptation_index": float("nan"),
                "burst_index": float("nan"),
                "zap_peak_freq_hz": float("nan"),
                "zap_3db_cutoff_hz": float("nan"),
                "zap_peak_ratio": float("nan"),
                "has_3d_morph": False,
                "has_raw_swc": False,
                "dendrite_total_length_um": float("nan"),
                "dendrite_branch_points": float("nan"),
                "dendrite_max_euclid_um": float("nan"),
                "dendrite_width_um": float("nan"),
                "dendrite_height_um": float("nan"),
                "apical_total_length_um": float("nan"),
                "apical_branch_points": float("nan"),
                "apical_height_um": float("nan"),
                "basal_total_length_um": float("nan"),
                "basal_branch_points": float("nan"),
                "apical_over_basal_length_ratio": float("nan"),
                "axon_total_length_um": float("nan"),
                "axon_branch_points": float("nan"),
                "axon_max_euclid_um": float("nan"),
                "axon_max_branch_order": float("nan"),
                "axon_emd_dendrite": float("nan"),
                "swc_soma_radius_um": float("nan"),
                "swc_dendrite_mean_radius_um": float("nan"),
                "swc_rall_32_ratio_median": float("nan"),
                "swc_bifurcation_angle_deg": float("nan"),
                "swc_dendrite_tortuosity": float("nan"),
                "swc_max_strahler_order": float("nan"),
                "swc_apical_tuft_length_frac": float("nan"),
            }
        )
        cur_m_row += 1

    # Populate Berg Mouse VISp L2/3 IT rows
    for r in _clean_records(bm_df):
        sid_int = int(_num(r.get("specimen_id"), default=-1.0))
        sid_str = str(sid_int)
        swc_r = swc_map.get(("mouse", sid_str), {})
        did_raw = str(int(float(r["donor_mouse"]))) if pd.notna(r.get("donor_mouse")) else f"unk_bm_{sid_str}"
        tt = str(r.get("SeuratMapping", "L2/3 IT")).strip()
        tau_v = float(r.get("tau", np.nan))
        if np.isfinite(tau_v) and tau_v < 0.5:
            tau_v *= 1000.0
        rin_v = float(r.get("input_resistance", np.nan))
        th_v = float(r.get("threshold_v_long_square", np.nan))
        pk_rel = float(r.get("peak_v_long_square_rel", np.nan))
        ft_rel = float(r.get("fast_trough_v_long_square_rel", np.nan))
        ap_len = float(swc_r.get("apical_total_length_um", r.get("apical_dendrite_total_length_none", np.nan)))
        ba_len = float(swc_r.get("basal_total_length_um", r.get("basal_dendrite_total_length_none", np.nan)))
        d_tot = float(swc_r.get("dendrite_total_length_um", ap_len + ba_len if (np.isfinite(ap_len) and np.isfinite(ba_len)) else np.nan))
        first_inv = float(r.get("first_isi_hero_inv", np.nan))
        avg_rt = float(r.get("avg_rate_hero", np.nan))

        rows_m.append(
            {
                "cell_id": f"mouse_visp_l23::{sid_str}",
                "native_id": sid_str,
                "dandi_nwb_asset_id": nwb_aid_map.get(sid_int, ""),
                "cohort": "mouse_visp_l23",
                "dandiset": "000020",
                "species": "mouse",
                "brain_region": "VISp",
                "donor_id": f"mouse_aibs::{did_raw}",
                "sex": "unknown",
                "age_numeric": float("nan"),
                "recording_temp_c": 34.0,
                "culture_condition": "acute",
                "broad_class": "Glut",
                "subclass": "L2/3 IT",
                "ttype": tt,
                "cross_species_homolog": "L2/3 IT",
                "cortical_layer": "L2/3",
                "soma_depth_um": float(r.get("depth_from_pia_microns", np.nan)),
                "soma_depth_norm": float(r.get("L23_depth_normalized", np.nan)),
                "has_sc_rnaseq": True,
                "has_intron_rnaseq": False,
                "expr_row": cur_m_row,
                "lib_size_raw_pre": float("nan"),
                "intron_fraction_pre": float("nan"),
                "ap_halfwidth_ms": float("nan"),
                "upstroke_v_per_s": float(r.get("upstroke_long_square", np.nan)),
                "downstroke_v_per_s": abs(float(r.get("downstroke_long_square", np.nan))),
                "upstroke_downstroke_ratio": float(r.get("upstroke_downstroke_ratio_long_square", np.nan)),
                "ap_threshold_mv": th_v,
                "ap_peak_mv": th_v + pk_rel if (np.isfinite(th_v) and np.isfinite(pk_rel)) else float("nan"),
                "ap_amplitude_mv": pk_rel,
                "fast_trough_mv": th_v + ft_rel if (np.isfinite(th_v) and np.isfinite(ft_rel)) else float("nan"),
                "fast_ahp_depth_mv": abs(ft_rel) if np.isfinite(ft_rel) else float("nan"),
                "medium_ahp_depth_mv": float("nan"),
                "v_rest_mv": float(r.get("v_baseline", np.nan)),
                "r_in_mohm": rin_v,
                "tau_m_ms": tau_v,
                "c_m_pf": 1000.0 * tau_v / rin_v if (np.isfinite(tau_v) and np.isfinite(rin_v) and rin_v > 1.0) else float("nan"),
                "rheobase_pa": float(r.get("rheobase_i", np.nan)),
                "rheobase_latency_ms": float(r.get("latency_rheo", np.nan)) * 1000.0
                if float(r.get("latency_rheo", 99.0)) < 5.0
                else float(r.get("latency_rheo", np.nan)),
                "sag_ratio": float(r.get("sag", np.nan)),
                "fi_slope_hz_per_pa": float(r.get("fi_fit_slope", np.nan)),
                "max_firing_rate_hz": avg_rt,
                "isi_adaptation_index": float(r.get("adapt_mean", np.nan)),
                "burst_index": first_inv / max(avg_rt, 1.0) if (np.isfinite(first_inv) and np.isfinite(avg_rt) and avg_rt > 0) else float("nan"),
                "zap_peak_freq_hz": float("nan"),
                "zap_3db_cutoff_hz": float("nan"),
                "zap_peak_ratio": float("nan"),
                "has_3d_morph": bool(np.isfinite(d_tot) or np.isfinite(ap_len) or np.isfinite(ba_len)),
                "has_raw_swc": bool(swc_r),
                "dendrite_total_length_um": d_tot,
                "dendrite_branch_points": float(
                    swc_r.get(
                        "dendrite_branch_points",
                        float(r.get("apical_dendrite_num_branches_none", 0)) + float(r.get("basal_dendrite_num_branches_none", np.nan)),
                    )
                ),
                "dendrite_max_euclid_um": float(swc_r.get("dendrite_max_euclid_um", r.get("apical_dendrite_max_euclidean_distance_none", np.nan))),
                "dendrite_width_um": float(swc_r.get("dendrite_width_um", r.get("basal_dendrite_extent_x", np.nan))),
                "dendrite_height_um": float(swc_r.get("dendrite_height_um", r.get("apical_dendrite_extent_y", np.nan))),
                "apical_total_length_um": ap_len,
                "apical_branch_points": float(swc_r.get("apical_branch_points", r.get("apical_dendrite_num_branches_none", np.nan))),
                "apical_height_um": float(swc_r.get("apical_height_um", r.get("apical_dendrite_extent_y", np.nan))),
                "basal_total_length_um": ba_len,
                "basal_branch_points": float(swc_r.get("basal_branch_points", r.get("basal_dendrite_num_branches_none", np.nan))),
                "apical_over_basal_length_ratio": ap_len / ba_len if (np.isfinite(ap_len) and np.isfinite(ba_len) and ba_len > 20.0) else float("nan"),
                "axon_total_length_um": float(swc_r.get("axon_total_length_um", np.nan)),
                "axon_branch_points": float(swc_r.get("axon_branch_points", np.nan)),
                "axon_max_euclid_um": float(swc_r.get("axon_max_euclid_um", np.nan)),
                "axon_max_branch_order": float("nan"),
                "axon_emd_dendrite": float("nan"),
                "swc_soma_radius_um": float(swc_r.get("swc_soma_radius_um", r.get("soma_radius", np.nan))),
                "swc_dendrite_mean_radius_um": float(swc_r.get("swc_dendrite_mean_radius_um", np.nan)),
                "swc_rall_32_ratio_median": float(swc_r.get("swc_rall_32_ratio_median", np.nan)),
                "swc_bifurcation_angle_deg": float(swc_r.get("swc_bifurcation_angle_deg", np.nan)),
                "swc_dendrite_tortuosity": float(swc_r.get("swc_dendrite_tortuosity", np.nan)),
                "swc_max_strahler_order": float(swc_r.get("swc_max_strahler_order", np.nan)),
                "swc_apical_tuft_length_frac": float(swc_r.get("swc_apical_tuft_length_frac", np.nan)),
            }
        )
        cur_m_row += 1

    # Helper for Scala MOp RT (25 C) and 34 C
    def _add_scala_rows(
        df_sc: pd.DataFrame,
        cohort_tag: str,
        dandi_tag: str,
        temp_c: float,
        ex_lib: np.ndarray,
        in_lib: np.ndarray,
        aid_map: dict[str, str],
        nwb_feats: dict[str, dict[str, float]],
    ) -> None:
        nonlocal cur_m_row
        for idx_s, r in enumerate(_clean_records(df_sc)):
            cname = str(r["Cell"]).strip()
            nf = nwb_feats.get(cname, {})
            m_id = str(r.get("Mouse", "")).strip() or f"unk_{cohort_tag}_{cname}"
            sv = str(r.get("Mouse gender", "")).strip().upper()
            sex_str = "M" if sv.startswith("M") else ("F" if sv.startswith("F") else "unknown")
            age_d = float(pd.to_numeric(r.get("Mouse age"), errors="coerce"))
            fam = str(r.get("RNA family", "")).strip()
            tt = str(r.get("RNA type", "")).strip()
            bclass = "GABA" if fam in ("Pvalb", "Sst", "Vip", "Lamp5", "Sncg") else "Glut"
            sc = harmonize_subclass(fam, tt, bclass)

            w_ms = float(r.get("AP width (ms)", nf.get("nwb_ap_halfwidth_ms", np.nan)))
            ud_v = float(r.get("Upstroke-to-downstroke ratio", nf.get("nwb_upstroke_downstroke_ratio", np.nan)))
            up_v = float(nf.get("nwb_upstroke_v_per_s", np.nan))
            dn_v = float(nf.get("nwb_downstroke_v_per_s", np.nan))
            th_v = float(r.get("AP threshold (mV)", nf.get("nwb_ap_threshold_mv", np.nan)))
            amp_v = float(r.get("AP amplitude (mV)", np.nan))
            pk_v = float(nf.get("nwb_ap_peak_mv", th_v + amp_v if (np.isfinite(th_v) and np.isfinite(amp_v)) else np.nan))
            ahp_v = abs(float(r.get("Afterhyperpolarization (mV)", nf.get("nwb_fast_ahp_depth_mv", np.nan))))
            rin_v = float(r.get("Input resistance (MOhm)", nf.get("nwb_r_in_mohm", np.nan)))
            tau_ms = float(r.get("Membrane time constant (ms)", nf.get("nwb_tau_m_ms", np.nan)))
            d_len = float(pd.to_numeric(r.get("dendrite total length"), errors="coerce"))
            ap_len = float(pd.to_numeric(r.get('"apical" total length'), errors="coerce"))
            ba_len = d_len - ap_len if (np.isfinite(d_len) and np.isfinite(ap_len) and d_len >= ap_len) else (d_len if bclass == "GABA" else float("nan"))
            ax_len = float(pd.to_numeric(r.get("axon total length"), errors="coerce"))
            ex_t = float(ex_lib[idx_s])
            in_t = float(in_lib[idx_s])

            rows_m.append(
                {
                    "cell_id": f"{cohort_tag}::{cname}",
                    "native_id": cname,
                    "dandi_nwb_asset_id": aid_map.get(cname, ""),
                    "cohort": cohort_tag,
                    "dandiset": dandi_tag,
                    "species": "mouse",
                    "brain_region": "MOp",
                    "donor_id": f"mouse_tolias::{m_id}",
                    "sex": sex_str,
                    "age_numeric": age_d,
                    "recording_temp_c": temp_c,
                    "culture_condition": "acute",
                    "broad_class": bclass,
                    "subclass": sc,
                    "ttype": tt,
                    "cross_species_homolog": sc,
                    "cortical_layer": str(r.get("Inferred layer", r.get("Targeted layer", ""))),
                    "soma_depth_um": float(pd.to_numeric(r.get("Soma depth (µm)"), errors="coerce")),
                    "soma_depth_norm": float(pd.to_numeric(r.get("normalized depth"), errors="coerce")),
                    "has_sc_rnaseq": True,
                    "has_intron_rnaseq": True,
                    "expr_row": cur_m_row,
                    "lib_size_raw_pre": ex_t,
                    "intron_fraction_pre": in_t / max(ex_t + in_t, 1.0),
                    "ap_halfwidth_ms": w_ms,
                    "upstroke_v_per_s": up_v,
                    "downstroke_v_per_s": dn_v,
                    "upstroke_downstroke_ratio": ud_v,
                    "ap_threshold_mv": th_v,
                    "ap_peak_mv": pk_v,
                    "ap_amplitude_mv": amp_v,
                    "fast_trough_mv": float(nf.get("nwb_fast_trough_mv", th_v - ahp_v if (np.isfinite(th_v) and np.isfinite(ahp_v)) else np.nan)),
                    "fast_ahp_depth_mv": ahp_v,
                    "medium_ahp_depth_mv": float(nf.get("nwb_medium_ahp_depth_mv", np.nan)),
                    "v_rest_mv": float(r.get("Resting membrane potential (mV)", nf.get("nwb_v_rest_mv", np.nan))),
                    "r_in_mohm": rin_v,
                    "tau_m_ms": tau_ms,
                    "c_m_pf": 1000.0 * tau_ms / rin_v if (np.isfinite(tau_ms) and np.isfinite(rin_v) and rin_v > 1.0) else float("nan"),
                    "rheobase_pa": float(r.get("Rheobase (pA)", nf.get("nwb_rheobase_pa", np.nan))),
                    "rheobase_latency_ms": float(r.get("Latency (ms)", nf.get("nwb_rheobase_latency_ms", np.nan))),
                    "sag_ratio": float(r.get("Sag ratio", nf.get("nwb_sag_ratio", np.nan))),
                    "fi_slope_hz_per_pa": float("nan"),
                    "max_firing_rate_hz": float(nf.get("nwb_max_firing_rate_hz", float(r.get("Max number of APs", np.nan)) / 0.6)),
                    "isi_adaptation_index": float(r.get("ISI adaptation index", nf.get("nwb_isi_adaptation_index", np.nan))),
                    "burst_index": float(r.get("Burstiness", nf.get("nwb_burst_index", np.nan))),
                    "zap_peak_freq_hz": float("nan"),
                    "zap_3db_cutoff_hz": float("nan"),
                    "zap_peak_ratio": float("nan"),
                    "has_3d_morph": bool(np.isfinite(d_len) or np.isfinite(ax_len)),
                    "has_raw_swc": False,
                    "dendrite_total_length_um": d_len,
                    "dendrite_branch_points": float(pd.to_numeric(r.get("dendrite branch points"), errors="coerce")),
                    "dendrite_max_euclid_um": float(pd.to_numeric(r.get("dendrite max Euclidean dist"), errors="coerce")),
                    "dendrite_width_um": float(pd.to_numeric(r.get("dendrite width"), errors="coerce")),
                    "dendrite_height_um": float(pd.to_numeric(r.get("dendrite height"), errors="coerce")),
                    "apical_total_length_um": ap_len,
                    "apical_branch_points": float(pd.to_numeric(r.get('"apical" branch points'), errors="coerce")),
                    "apical_height_um": float(pd.to_numeric(r.get('"apical" height'), errors="coerce")),
                    "basal_total_length_um": ba_len,
                    "basal_branch_points": float("nan"),
                    "apical_over_basal_length_ratio": ap_len / ba_len if (np.isfinite(ap_len) and np.isfinite(ba_len) and ba_len > 20.0) else float("nan"),
                    "axon_total_length_um": ax_len,
                    "axon_branch_points": float(pd.to_numeric(r.get("axon branch points"), errors="coerce")),
                    "axon_max_euclid_um": float(pd.to_numeric(r.get("axon max Euclidean dist"), errors="coerce")),
                    "axon_max_branch_order": float(pd.to_numeric(r.get("axon max branch order"), errors="coerce")),
                    "axon_emd_dendrite": float(pd.to_numeric(r.get("EMD axon dendrite"), errors="coerce")),
                    "swc_soma_radius_um": float(pd.to_numeric(r.get("soma radius"), errors="coerce")),
                    "swc_dendrite_mean_radius_um": float(pd.to_numeric(r.get("dendrite mean neurite radius"), errors="coerce")),
                    "swc_rall_32_ratio_median": float("nan"),
                    "swc_bifurcation_angle_deg": float("nan"),
                    "swc_dendrite_tortuosity": float(np.exp(pd.to_numeric(r.get("dendrite log median tortuosity"), errors="coerce"))),
                    "swc_max_strahler_order": float("nan"),
                    "swc_apical_tuft_length_frac": float("nan"),
                }
            )
            cur_m_row += 1

    _add_scala_rows(mrt_df, "mouse_mop_rt", "000008", 25.0, mrt_exon_lib, mrt_intron_lib, rt_aid_map, rt_nwb_feats)
    _add_scala_rows(mpt_df, "mouse_mop_34c", "000035", 34.0, mpt_exon_lib, mpt_intron_lib, pt_aid_map, pt_nwb_feats)

    # Also include non-overlapping Dalley 2026 Mouse VISp excitatory cells with raw 3D SWCs & ephys (morpho-electric cross-species reference)
    dalley_base = "https://raw.githubusercontent.com/AllenInstitute/human_patchseq_excitatory/main/data"
    dm_meta = fetch_csv(sess, f"{dalley_base}/mouse/metadata/20260826/mouse_metadata.csv")
    dm_ep = fetch_csv(sess, f"{dalley_base}/mouse/electrophysiology/20260908/ephys_features.csv")
    dm_id_col = [c for c in dm_meta.columns if "cell" in c.lower() or "spec" in c.lower()][0]
    dm_ep_id = [c for c in dm_ep.columns if "spec" in c.lower() or "cell" in c.lower()][0]
    dm_meta["specimen_id"] = pd.to_numeric(dm_meta[dm_id_col], errors="coerce")
    dm_ep["specimen_id"] = pd.to_numeric(dm_ep[dm_ep_id], errors="coerce")
    dm_full = dm_meta.dropna(subset=["specimen_id"]).drop_duplicates("specimen_id").merge(
        dm_ep.drop_duplicates("specimen_id"), on="specimen_id", how="left", suffixes=("", "_ep")
    )
    seen_mouse_specs = {int(r["native_id"]) for r in rows_m if str(r["native_id"]).isdigit()}
    for r in _clean_records(dm_full):
        sid_int = int(_num(r.get("specimen_id"), default=-1.0))
        if sid_int in seen_mouse_specs:
            continue
        sid_str = str(sid_int)
        swc_r = swc_map.get(("mouse", sid_str), {})
        if not swc_r and not np.isfinite(float(r.get("combined_width", r.get("width", np.nan)))):
            continue
        d_col = next((c for c in r.keys() if "donor" in c.lower()), None)
        did_raw = str(r.get(d_col, "")).strip() if d_col and pd.notna(r.get(d_col)) else f"unk_dm_{sid_str}"
        m_num = re.search(r"([0-9]{5,})", did_raw)
        if m_num:
            did_raw = m_num.group(1)
        sc_col = next((c for c in r.keys() if "subclass" in c.lower()), "")
        tt_col = next((c for c in r.keys() if "cluster" in c.lower() or "ttype" in c.lower()), "")
        tt = str(r.get(tt_col, "")).strip()
        sc = harmonize_subclass(str(r.get(sc_col, "L5 IT")), tt, "Glut")
        w_v = float(r.get("combined_width", np.nan))
        if np.isfinite(w_v) and w_v < 0.05:
            w_v *= 1000.0
        tau_v = float(r.get("combined_tau", np.nan))
        if np.isfinite(tau_v) and tau_v < 0.5:
            tau_v *= 1000.0
        rin_v = float(r.get("combined_input_resistance_SS", np.nan))
        ap_len = float(swc_r.get("apical_total_length_um", np.nan))
        ba_len = float(swc_r.get("basal_total_length_um", np.nan))

        rows_m.append(
            {
                "cell_id": f"mouse_visp_l23::{sid_str}",
                "native_id": sid_str,
                "dandi_nwb_asset_id": nwb_aid_map.get(sid_int, ""),
                "cohort": "mouse_visp_l23",
                "dandiset": "000020",
                "species": "mouse",
                "brain_region": "VISp",
                "donor_id": f"mouse_aibs::{did_raw}",
                "sex": "unknown",
                "age_numeric": float("nan"),
                "recording_temp_c": 34.0,
                "culture_condition": "acute",
                "broad_class": "Glut",
                "subclass": sc,
                "ttype": tt,
                "cross_species_homolog": sc,
                "cortical_layer": str(r.get("cortex_layer", "")),
                "soma_depth_um": float(r.get("depth_from_pia_um", np.nan)),
                "soma_depth_norm": float(r.get("depth_from_pia_norm", np.nan)),
                "has_sc_rnaseq": False,
                "has_intron_rnaseq": False,
                "expr_row": -1,
                "lib_size_raw_pre": float("nan"),
                "intron_fraction_pre": float("nan"),
                "ap_halfwidth_ms": w_v,
                "upstroke_v_per_s": float(r.get("combined_upstroke", np.nan)),
                "downstroke_v_per_s": abs(float(r.get("combined_downstroke", np.nan))),
                "upstroke_downstroke_ratio": float(r.get("combined_upstroke_downstroke_ratio", np.nan)),
                "ap_threshold_mv": float(r.get("combined_ap_threshold", np.nan)),
                "ap_peak_mv": float(r.get("combined_ap_peak", np.nan)),
                "ap_amplitude_mv": float(r.get("combined_ap_height", np.nan)),
                "fast_trough_mv": float(r.get("combined_fast_trough_v", np.nan)),
                "fast_ahp_depth_mv": float("nan"),
                "medium_ahp_depth_mv": float("nan"),
                "v_rest_mv": float(r.get("combined_baseline", np.nan)),
                "r_in_mohm": rin_v,
                "tau_m_ms": tau_v,
                "c_m_pf": 1000.0 * tau_v / rin_v if (np.isfinite(tau_v) and np.isfinite(rin_v) and rin_v > 1.0) else float("nan"),
                "rheobase_pa": float(r.get("rheobase_i", np.nan)),
                "rheobase_latency_ms": float("nan"),
                "sag_ratio": float(r.get("combined_sag", np.nan)),
                "fi_slope_hz_per_pa": float(r.get("fi_fit_slope", np.nan)),
                "max_firing_rate_hz": float(r.get("avg_rate", np.nan)),
                "isi_adaptation_index": float(r.get("adapt_mean", np.nan)),
                "burst_index": float("nan"),
                "zap_peak_freq_hz": float(r.get("combined_peak_freq_chirp", np.nan)),
                "zap_3db_cutoff_hz": float("nan"),
                "zap_peak_ratio": float("nan"),
                "has_3d_morph": bool(swc_r),
                "has_raw_swc": bool(swc_r),
                "dendrite_total_length_um": float(swc_r.get("dendrite_total_length_um", np.nan)),
                "dendrite_branch_points": float(swc_r.get("dendrite_branch_points", np.nan)),
                "dendrite_max_euclid_um": float(swc_r.get("dendrite_max_euclid_um", np.nan)),
                "dendrite_width_um": float(swc_r.get("dendrite_width_um", np.nan)),
                "dendrite_height_um": float(swc_r.get("dendrite_height_um", np.nan)),
                "apical_total_length_um": ap_len,
                "apical_branch_points": float(swc_r.get("apical_branch_points", np.nan)),
                "apical_height_um": float(swc_r.get("apical_height_um", np.nan)),
                "basal_total_length_um": ba_len,
                "basal_branch_points": float(swc_r.get("basal_branch_points", np.nan)),
                "apical_over_basal_length_ratio": ap_len / ba_len if (np.isfinite(ap_len) and np.isfinite(ba_len) and ba_len > 20.0) else float("nan"),
                "axon_total_length_um": float(swc_r.get("axon_total_length_um", np.nan)),
                "axon_branch_points": float(swc_r.get("axon_branch_points", np.nan)),
                "axon_max_euclid_um": float(swc_r.get("axon_max_euclid_um", np.nan)),
                "axon_max_branch_order": float("nan"),
                "axon_emd_dendrite": float("nan"),
                "swc_soma_radius_um": float(swc_r.get("swc_soma_radius_um", np.nan)),
                "swc_dendrite_mean_radius_um": float(swc_r.get("swc_dendrite_mean_radius_um", np.nan)),
                "swc_rall_32_ratio_median": float(swc_r.get("swc_rall_32_ratio_median", np.nan)),
                "swc_bifurcation_angle_deg": float(swc_r.get("swc_bifurcation_angle_deg", np.nan)),
                "swc_dendrite_tortuosity": float(swc_r.get("swc_dendrite_tortuosity", np.nan)),
                "swc_max_strahler_order": float(swc_r.get("swc_max_strahler_order", np.nan)),
                "swc_apical_tuft_length_frac": float(swc_r.get("swc_apical_tuft_length_frac", np.nan)),
            }
        )

    mouse_df = pd.DataFrame(rows_m)
    print(
        f"[mouse] built {len(mouse_df)} mouse cells ({mouse_exon_csr.shape[0]} with full {len(mouse_genes)}-gene SMART-Seq) "
        f"across {mouse_df['donor_id'].nunique()} unique animals",
        flush=True,
    )
    return mouse_df, mouse_genes, mouse_exon_csr, mouse_intron_csr


def attach_contamination_scores(
    df: pd.DataFrame,
    genes: list[str],
    expr_csr: sparse.csr_matrix,
) -> pd.DataFrame:
    """Return `df` with `Tripathy et al. (2018)` off-target glial/neuropil contamination and gene-detection columns."""
    out = df.copy()
    upper_to_idx: dict[str, int] = {}
    for idx, g in enumerate(genes):
        ug = g.upper()
        if ug not in upper_to_idx:
            upper_to_idx[ug] = idx

    n_det = np.diff(expr_csr.indptr).astype(np.int32)
    rna_mask = out["expr_row"].to_numpy() >= 0
    erows = out.loc[rna_mask, "expr_row"].to_numpy(dtype=np.int32)

    out["n_genes_detected"] = np.int32(0)
    out.loc[rna_mask, "n_genes_detected"] = n_det[erows]
    out["lib_size_raw"] = out["lib_size_raw_pre"] if "lib_size_raw_pre" in out.columns else float("nan")
    out["intron_fraction"] = (
        out["intron_fraction_pre"].astype(np.float32) if "intron_fraction_pre" in out.columns else np.float32(np.nan)
    )
    for drop_c in ("lib_size_raw_pre", "intron_fraction_pre"):
        if drop_c in out.columns:
            out = out.drop(columns=[drop_c])

    for panel_name, syms in CONTAM_PANELS_HUMAN.items():
        idxs = [upper_to_idx[s] for s in syms if s in upper_to_idx]
        out[panel_name] = np.float32(np.nan)
        if idxs and np.any(rna_mask):
            sub = expr_csr[:, idxs].toarray().astype(np.float32)
            scores = np.mean(sub, axis=1)
            out.loc[rna_mask, panel_name] = scores[erows]

    glial_sum = (
        out["contam_astrocyte"].fillna(0.0)
        + out["contam_microglia"].fillna(0.0)
        + out["contam_oligo_opc"].fillna(0.0)
        + out["contam_endothelial"].fillna(0.0)
    )
    opp_neuropil = np.where(
        out["broad_class"].to_numpy() == "GABA",
        out["contam_exc_neuropil"].fillna(0.0).to_numpy(),
        out["contam_inh_neuropil"].fillna(0.0).to_numpy(),
    )
    tot_contam = (glial_sum.to_numpy() + opp_neuropil).astype(np.float32)
    tot_contam[~rna_mask] = np.float32(np.nan)
    out["contam_offtarget_total"] = tot_contam
    return out


def assign_donor_disjoint_split(cells_df: pd.DataFrame) -> dict[str, str]:
    """Return deterministic `donor_id -> 'discovery' | 'holdout'` map stratified 60% / 40% by species, cohort signature, and cell count."""
    donor_grp = (
        cells_df.groupby(["species", "donor_id"], as_index=False)
        .agg(
            n_cells=("cell_id", "count"),
            n_rna_cells=("has_sc_rnaseq", "sum"),
            cohort_sig=("cohort", lambda s: "|".join(sorted(set(s)))),
            primary_class=("broad_class", lambda s: "+".join(sorted(set(s)))),
        )
    )
    donor_grp["stratum"] = donor_grp["species"] + "::" + donor_grp["cohort_sig"] + "::" + donor_grp["primary_class"]
    donor_grp["tie_hash"] = [
        hashlib.sha256(f"track06_cleanroom_v1::{d}".encode("utf-8")).hexdigest() for d in donor_grp["donor_id"]
    ]

    split_map: dict[str, str] = {}
    # Sort within each stratum by descending cell count (with deterministic hash tie-breaker) and assign 3-of-5 (60%) blocks to discovery
    pattern_5 = ("discovery", "holdout", "discovery", "holdout", "discovery")
    for _, sub in donor_grp.groupby("stratum", sort=True):
        ordered = sub.sort_values(["n_rna_cells", "n_cells", "tie_hash"], ascending=[False, False, True]).reset_index(drop=True)
        n_d = len(ordered)
        if n_d == 1:
            h_bit = int(ordered.loc[0, "tie_hash"][:8], 16) % 5
            split_map[str(ordered.loc[0, "donor_id"])] = "discovery" if h_bit < 3 else "holdout"
        elif n_d == 2:
            split_map[str(ordered.loc[0, "donor_id"])] = "discovery"
            split_map[str(ordered.loc[1, "donor_id"])] = "holdout"
        else:
            for idx_r, row in ordered.iterrows():
                split_map[str(row["donor_id"])] = pattern_5[int(idx_r) % 5]
    return split_map


def write_split_bundle(
    split_dir: Path,
    split_name: str,
    split_cells: pd.DataFrame,
    human_expr_full: sparse.csr_matrix,
    mouse_exon_full: sparse.csr_matrix,
    mouse_intron_full: sparse.csr_matrix,
    other_donors: set[str],
    other_cells: set[str],
) -> dict[str, Any]:
    """Write `cells.parquet`, `expr_*.npz`, and `manifest.json` for one clean-room split."""
    split_dir.mkdir(parents=True, exist_ok=True)
    df_s = split_cells.sort_values(["species", "cohort", "cell_id"]).reset_index(drop=True).copy()

    # Re-index expr_row strictly 0..N_split_species_rna-1 inside this split
    h_rna_mask = (df_s["species"] == "human") & (df_s["expr_row"] >= 0)
    h_old_rows = df_s.loc[h_rna_mask, "expr_row"].to_numpy(dtype=np.int32)
    h_sub_csr = human_expr_full[h_old_rows].tocsr()
    df_s.loc[h_rna_mask, "expr_row"] = np.arange(len(h_old_rows), dtype=np.int32)
    h_cids = df_s.loc[h_rna_mask, "cell_id"].to_numpy(dtype="U64")

    m_rna_mask = (df_s["species"] == "mouse") & (df_s["expr_row"] >= 0)
    m_old_rows = df_s.loc[m_rna_mask, "expr_row"].to_numpy(dtype=np.int32)
    m_ex_sub = mouse_exon_full[m_old_rows].tocsr()
    m_in_sub = mouse_intron_full[m_old_rows].tocsr()
    df_s.loc[m_rna_mask, "expr_row"] = np.arange(len(m_old_rows), dtype=np.int32)
    m_cids = df_s.loc[m_rna_mask, "cell_id"].to_numpy(dtype="U64")

    df_s["expr_row"] = df_s["expr_row"].astype(np.int32)
    df_s.to_parquet(split_dir / "cells.parquet", index=False)

    np.savez_compressed(
        split_dir / "expr_human_exon.npz",
        data=h_sub_csr.data.astype(np.float16),
        indices=h_sub_csr.indices,
        indptr=h_sub_csr.indptr,
        shape=np.array(h_sub_csr.shape, dtype=np.int64),
        cell_ids=h_cids,
    )
    np.savez_compressed(
        split_dir / "expr_mouse_exon.npz",
        data=m_ex_sub.data.astype(np.float16),
        indices=m_ex_sub.indices,
        indptr=m_ex_sub.indptr,
        shape=np.array(m_ex_sub.shape, dtype=np.int64),
        cell_ids=m_cids,
    )
    np.savez_compressed(
        split_dir / "expr_mouse_intron.npz",
        data=m_in_sub.data.astype(np.float16),
        indices=m_in_sub.indices,
        indptr=m_in_sub.indptr,
        shape=np.array(m_in_sub.shape, dtype=np.int64),
        cell_ids=m_cids,
    )

    my_donors = set(df_s["donor_id"].astype(str))
    my_cells = set(df_s["cell_id"].astype(str))
    if my_donors & other_donors:
        raise RuntimeError(f"Donor leakage detected in {split_name}: {len(my_donors & other_donors)} shared donors!")
    if my_cells & other_cells:
        raise RuntimeError(f"Cell leakage detected in {split_name}: {len(my_cells & other_cells)} shared cells!")

    cohort_summary: dict[str, dict[str, int]] = {}
    for coh, g in df_s.groupby("cohort", sort=True):
        cohort_summary[str(coh)] = {
            "n_cells": int(len(g)),
            "n_rna_cells": int(g["has_sc_rnaseq"].sum()),
            "n_3d_morph_cells": int(g["has_3d_morph"].sum()),
            "n_donors": int(g["donor_id"].nunique()),
        }

    total_bytes = sum(p.stat().st_size for p in split_dir.glob("*") if p.is_file())
    manifest = {
        "split": split_name,
        "zero_donor_overlap_verified": True,
        "zero_cell_overlap_verified": True,
        "n_total_cells": int(len(df_s)),
        "n_human_rna_cells": int(h_sub_csr.shape[0]),
        "n_human_genes": int(h_sub_csr.shape[1]),
        "n_mouse_rna_cells": int(m_ex_sub.shape[0]),
        "n_mouse_genes": int(m_ex_sub.shape[1]),
        "n_unique_donors_or_animals": int(len(my_donors)),
        "disk_size_mb": round(total_bytes / (1024.0 * 1024.0), 2),
        "cohorts": cohort_summary,
    }
    (split_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main() -> None:
    """Build donor- and animal-disjoint Track 06 Patch-seq discovery and blind holdout directories."""
    pillar_root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Build Human + Mouse Patch-seq discovery and holdout datasets.")
    parser.add_argument("--data-dir", type=Path, default=pillar_root)
    parser.add_argument("--discovery-dir", type=Path, default=pillar_root / "cache" / "discovery")
    parser.add_argument("--holdout-dir", type=Path, default=pillar_root / "cache" / "holdout")
    args = parser.parse_args()

    t0 = time.time()
    free0 = check_free_disk_gb(10.0)
    net_mode = configure_network()
    sess = make_session(28)
    print(f"[init] network={net_mode}, free_disk={free0:.2f} GiB", flush=True)

    # 1. Ortholog dictionary
    ortho_df = fetch_csv(
        sess,
        "https://raw.githubusercontent.com/AllenInstitute/patchseq_human_L23/master/data/ortholog_table_20191122.csv",
    )
    ortho_1to1 = (
        ortho_df[["human_geneid", "mouse_geneid", "human_symbol", "mouse_symbol"]]
        .dropna(subset=["human_symbol", "mouse_symbol"])
        .drop_duplicates("human_symbol")
        .drop_duplicates("mouse_symbol")
        .reset_index(drop=True)
    )

    # 2. Stream raw 3D SWC skeletons in memory
    swc_map = stream_dalley_repo_swcs(sess)

    # 3. Build Human & Mouse cohorts
    human_df, human_genes, human_expr_csr = build_human_cohorts(sess, swc_map)
    mouse_df, mouse_genes, mouse_exon_csr, mouse_intron_csr = build_mouse_cohorts(sess, swc_map)

    # 4. Attach Tripathy et al. (2018) off-target contamination panels
    human_df = attach_contamination_scores(human_df, human_genes, human_expr_csr)
    mouse_df = attach_contamination_scores(mouse_df, mouse_genes, mouse_exon_csr)
    all_cells = pd.concat([human_df, mouse_df], ignore_index=True)

    # 5. Save read-only gene dictionaries (zero cell measurements)
    args.data_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"gene_idx": np.arange(len(human_genes), dtype=np.int32), "gene_symbol": human_genes}).to_parquet(
        args.data_dir / "genes_human.parquet", index=False
    )
    pd.DataFrame({"gene_idx": np.arange(len(mouse_genes), dtype=np.int32), "gene_symbol": mouse_genes}).to_parquet(
        args.data_dir / "genes_mouse.parquet", index=False
    )
    h_idx_map = {g: i for i, g in enumerate(human_genes)}
    m_idx_map = {g: i for i, g in enumerate(mouse_genes)}
    ortho_1to1["human_gene_idx"] = [h_idx_map.get(str(g), -1) for g in ortho_1to1["human_symbol"]]
    ortho_1to1["mouse_gene_idx"] = [m_idx_map.get(str(g), -1) for g in ortho_1to1["mouse_symbol"]]
    ortho_1to1.to_parquet(args.data_dir / "orthologs_1to1.parquet", index=False)

    # 6. Strict 60% discovery / 40% holdout donor- and animal-disjoint split
    split_map = assign_donor_disjoint_split(all_cells)
    all_cells["split"] = all_cells["donor_id"].map(split_map)
    disc_df = all_cells[all_cells["split"] == "discovery"].drop(columns=["split"]).copy()
    hold_df = all_cells[all_cells["split"] == "holdout"].drop(columns=["split"]).copy()

    disc_donors = set(disc_df["donor_id"].astype(str))
    hold_donors = set(hold_df["donor_id"].astype(str))
    disc_cids = set(disc_df["cell_id"].astype(str))
    hold_cids = set(hold_df["cell_id"].astype(str))

    disc_manifest = write_split_bundle(
        args.discovery_dir,
        "discovery",
        disc_df,
        human_expr_csr,
        mouse_exon_csr,
        mouse_intron_csr,
        hold_donors,
        hold_cids,
    )
    hold_manifest = write_split_bundle(
        args.holdout_dir,
        "holdout",
        hold_df,
        human_expr_csr,
        mouse_exon_csr,
        mouse_intron_csr,
        disc_donors,
        disc_cids,
    )

    free1 = check_free_disk_gb(10.0)
    print(
        f"[done] built Track 06 clean-room caches in {time.time() - t0:.1f}s "
        f"(discovery={disc_manifest['n_total_cells']} cells/{disc_manifest['n_unique_donors_or_animals']} donors "
        f"[{disc_manifest['disk_size_mb']} MB]; "
        f"holdout={hold_manifest['n_total_cells']} cells/{hold_manifest['n_unique_donors_or_animals']} donors "
        f"[{hold_manifest['disk_size_mb']} MB]; free_disk={free1:.2f} GiB)",
        flush=True,
    )


if __name__ == "__main__":
    main()
