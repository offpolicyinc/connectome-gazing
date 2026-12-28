"""Standalone verifier for Finding 02: Collapse of Dendrite-Over-Axon 3D Mitochondrial Polarization in Cortical Inhibitory Interneurons.

Evaluates unweighted unique 3D segmented mitochondria across ground-truth nucleated Layer 2/3
pyramidal neurons and inhibitory interneurons (`Basket`, `Chandelier`, `Bipolar`, `Martinotti`)
in `MICrONS` `Pinky` `v185`, testing dendritic hyper-tubular suppression, axonal bouton
mitochondrial enlargement, within-neuron `Dendrite / Axon` polarization collapse, unbroken-dendrite
tandem packing, thin-caliber distal basal controls, and counterfactual cell-label shuffles.

Run from the repository root with:
`VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 findings/03-mouse-interneuron-mito-polarity/verify.py --data-dir datasets/mouse_organelles/cache/discovery --out findings/03-mouse-interneuron-mito-polarity/discovery_check.json`
"""

from __future__ import annotations

import argparse
import json
import resource
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow.parquet as pq
from scipy import stats
from scipy.spatial import cKDTree

REPO_ROOT = Path(__file__).resolve().parents[2]
TRACK_TOOLS_DIR = REPO_ROOT / "datasets" / "mouse_organelles"
if str(TRACK_TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_TOOLS_DIR))

from subcellular_nulls import benjamini_hochberg_fdr, two_way_clustered_ols  # noqa: E402

CUMULATIVE_TRACK07_HYPOTHESES = 18


def _peak_rss_mb() -> float:
    """Return peak resident set size of the current process in megabytes."""
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return round(float(ru) / (1024.0 * 1024.0), 2)
    return round(float(ru) / 1024.0, 2)


def _welch_satterthwaite_log10(a: np.ndarray, b: np.ndarray) -> dict[str, Any]:
    """Return Welch unequal-variance t-test and exact Satterthwaite degrees of freedom on log10-transformed positive arrays."""
    la = np.log10(np.clip(np.asarray(a, dtype=np.float64), 1e-12, None))
    lb = np.log10(np.clip(np.asarray(b, dtype=np.float64), 1e-12, None))
    na, nb = len(la), len(lb)
    if na < 2 or nb < 2:
        return {"sufficient_data": False}
    va = float(np.var(la, ddof=1)) / na
    vb = float(np.var(lb, ddof=1)) / nb
    se = float(np.sqrt(max(va + vb, 1e-24)))
    diff_log10 = float(np.mean(la) - np.mean(lb))
    t_val = diff_log10 / se
    num = (va + vb) ** 2
    den = (va ** 2) / max(na - 1, 1) + (vb ** 2) / max(nb - 1, 1)
    df_satt = float(num / max(den, 1e-24))
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=max(df_satt, 1.0)))
    return {
        "sufficient_data": True,
        "geom_ratio_a_over_b": round(float(10.0 ** diff_log10), 4),
        "diff_mean_log10": round(diff_log10, 6),
        "se_log10": round(se, 6),
        "welch_t_stat": round(float(t_val), 4),
        "satterthwaite_df": round(df_satt, 2),
        "welch_p_two_sided": p_val,
    }


def _two_group_cell_comparison(
    e_vals: np.ndarray,
    i_vals: np.ndarray,
    n_perm: int = 10000,
    seed: int = 20261227,
) -> dict[str, Any]:
    """Return nonparametric Mann-Whitney U, exact Monte-Carlo label-permutation, and Welch log10 statistics comparing excitatory vs inhibitory cell vectors."""
    ev = np.asarray(e_vals, dtype=np.float64)
    iv = np.asarray(i_vals, dtype=np.float64)
    ev = ev[np.isfinite(ev)]
    iv = iv[np.isfinite(iv)]
    if len(ev) < 2 or len(iv) < 2:
        return {"sufficient_data": False, "n_exc_cells": int(len(ev)), "n_inh_cells": int(len(iv))}

    e_med = float(np.median(ev))
    i_med = float(np.median(iv))
    u_stat, p_mwu = stats.mannwhitneyu(ev, iv, alternative="two-sided")

    pooled = np.concatenate([ev, iv])
    n_e = len(ev)
    obs_diff_med = e_med - i_med
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(n_perm):
        perm = rng.permutation(pooled)
        d_p = float(np.median(perm[:n_e]) - np.median(perm[n_e:]))
        if abs(d_p) >= abs(obs_diff_med) - 1e-12:
            exceed += 1
    p_perm = float((exceed + 1) / (n_perm + 1))

    welch = _welch_satterthwaite_log10(ev, iv)
    return {
        "sufficient_data": True,
        "n_exc_cells": int(len(ev)),
        "n_inh_cells": int(len(iv)),
        "exc_median": round(e_med, 5),
        "exc_iqr": [round(float(np.quantile(ev, 0.25)), 5), round(float(np.quantile(ev, 0.75)), 5)],
        "exc_min": round(float(np.min(ev)), 5),
        "inh_median": round(i_med, 5),
        "inh_iqr": [round(float(np.quantile(iv, 0.25)), 5), round(float(np.quantile(iv, 0.75)), 5)],
        "inh_max": round(float(np.max(iv)), 5),
        "median_fold_exc_over_inh": round(e_med / max(i_med, 1e-12), 4),
        "percentage_diff_exc_vs_inh": round(((e_med - i_med) / max(i_med, 1e-12)) * 100.0, 2),
        "n_inh_strictly_below_exc_min": int(np.sum(iv < np.min(ev))),
        "n_inh_strictly_above_exc_max": int(np.sum(iv > np.max(ev))),
        "mann_whitney_u": round(float(u_stat), 2),
        "mann_whitney_p_two_sided": float(p_mwu),
        "perm_10k_p_two_sided": p_perm,
        "welch_log10": welch,
    }


def _compute_indirect_spine_context(manifest: dict[str, Any]) -> dict[str, Any]:
    """Return indirect cross-connectome dendritic spine-isolation rates across pyramidal and interneuron subclasses in MICrONS v1412 and Allen V1DD."""
    out: dict[str, Any] = {
        "qualification": (
            "3D neuronal mitochondria are segmented directly in 1 mouse visual-cortex volume (MICrONS Pinky v185). "
            "Dendritic spine-input fractions in MICrONS minnie65 v1412 and Allen V1DD v742 provide an indirect "
            "cross-connectome structural context linking postsynaptic spine isolation (vs direct shaft glutamatergic "
            "bombardment) to the observed excitatory-pyramidal vs sparsely-spiny-Martinotti vs aspiny-interneuron gradient."
        )
    }
    split_role = "holdout" if manifest.get("split_role") == "holdout" else "discovery"
    t3_split = Path(manifest.get("track03_readonly_split_dir", ""))
    if not (t3_split / "neurons.parquet").exists():
        t3_split = REPO_ROOT / "datasets" / "mouse_connectomes" / "cache" / split_role
    if (t3_split / "neurons.parquet").exists():
        m_neu = pq.read_table(
            t3_split / "neurons.parquet",
            columns=["broad_type", "cell_type", "dendrite_proofread", "n_spine_syn", "n_shaft_syn"],
        ).to_pandas()
        m_pr = m_neu[m_neu["dendrite_proofread"] & ((m_neu["n_spine_syn"] + m_neu["n_shaft_syn"]) >= 50)].copy()
        m_pr["dend_spine_frac"] = m_pr["n_spine_syn"] / (m_pr["n_spine_syn"] + m_pr["n_shaft_syn"])
        out["microns_minnie65_v1412_dendritic_spine_fraction"] = {
            str(ct): {
                "n_cells": int(len(g)),
                "median_dend_spine_fraction": round(float(g["dend_spine_frac"].median()), 4),
            }
            for ct, g in m_pr.groupby("cell_type")
            if len(g) >= 3
        }

    bridge_dir = Path(manifest.get("track03_readonly_bridge_dir", ""))
    if not (bridge_dir / "v1dd_neurons.parquet").exists():
        bridge_dir = REPO_ROOT / "datasets" / "mouse_connectomes" / "bridge" / "cache"
    if (bridge_dir / "v1dd_neurons.parquet").exists():
        v_neu = pq.read_table(
            bridge_dir / "v1dd_neurons.parquet",
            columns=["microns_ortholog_subclass", "has_morph_features", "dendrite_proofread", "frac_syn_spine_dendrite"],
        ).to_pandas()
        v_pr = v_neu[v_neu["has_morph_features"] & v_neu["dendrite_proofread"] & v_neu["frac_syn_spine_dendrite"].notna()]
        out["allen_v1dd_v742_dendritic_spine_fraction"] = {
            str(ct): {
                "n_cells": int(len(g)),
                "median_dend_spine_fraction": round(float(g["frac_syn_spine_dendrite"].median()), 4),
            }
            for ct, g in v_pr.groupby("microns_ortholog_subclass")
            if len(g) >= 10
        }
    return out


def evaluate_finding(data_dir: Path, shuffle_seed: int | None = None) -> dict[str, Any]:
    """Run all cell-level, within-neuron dendrite/axon polarization, and physical-confound tests on data_dir."""
    t0 = time.perf_counter()
    manifest = json.loads((data_dir / "manifest.json").read_text(encoding="utf-8"))

    p_neu = pq.read_table(
        data_dir / "pinky_neurons.parquet",
        columns=["cellid", "broad_type", "cell_subtype", "soma_x_um", "soma_y_um", "soma_z_um", "total_dend_length_um"],
    ).to_pandas()
    p_neu = p_neu[p_neu["broad_type"].isin(["excitatory", "inhibitory"])].drop_duplicates("cellid").reset_index(drop=True)

    if shuffle_seed is not None:
        rng = np.random.default_rng(int(shuffle_seed))
        perm_idx = rng.permutation(len(p_neu))
        p_neu["broad_type"] = p_neu["broad_type"].to_numpy()[perm_idx]
        p_neu["cell_subtype"] = p_neu["cell_subtype"].to_numpy()[perm_idx]

    cell_meta = p_neu.set_index("cellid")[["broad_type", "cell_subtype", "soma_y_um", "soma_z_um", "total_dend_length_um"]]

    pm = pq.read_table(
        data_dir / "pinky_mitochondria.parquet",
        columns=[
            "mito_id",
            "cellid",
            "mito_vol_um3",
            "surface_area_um2",
            "mci",
            "ctr_x_um",
            "ctr_y_um",
            "ctr_z_um",
            "bbox_diag_um",
            "soma_euclid_um",
            "compartment",
            "soma_path_dist_um",
            "local_shaft_diam_um",
        ],
    ).to_pandas()
    pm = pm[
        pm["cellid"].isin(cell_meta.index)
        & (pm["mito_vol_um3"] > 0.0)
        & np.isfinite(pm["mci"])
        & (pm["mci"] > 0.0)
        & np.isfinite(pm["bbox_diag_um"])
    ].drop_duplicates(["cellid", "mito_id"]).reset_index(drop=True)
    pm["broad_type"] = cell_meta.loc[pm["cellid"], "broad_type"].to_numpy()
    pm["cell_subtype"] = cell_meta.loc[pm["cellid"], "cell_subtype"].to_numpy()

    pin = pq.read_table(
        data_dir / "pinky_in_synapses.parquet",
        columns=["post_root_id", "syn_x_um", "syn_y_um", "syn_z_um"],
    ).to_pandas()
    pout = pq.read_table(
        data_dir / "pinky_out_synapses.parquet",
        columns=["pre_root_id", "syn_x_um", "syn_y_um", "syn_z_um"],
    ).to_pandas()

    in_trees = {
        int(cid): cKDTree(grp[["syn_x_um", "syn_y_um", "syn_z_um"]].to_numpy(dtype=np.float64))
        for cid, grp in pin.groupby("post_root_id")
        if len(grp) > 0
    }
    out_trees = {
        int(cid): cKDTree(grp[["syn_x_um", "syn_y_um", "syn_z_um"]].to_numpy(dtype=np.float64))
        for cid, grp in pout.groupby("pre_root_id")
        if len(grp) > 0
    }

    xmin, xmax = float(pm["ctr_x_um"].min()), float(pm["ctr_x_um"].max())
    ymin, ymax = float(pm["ctr_y_um"].min()), float(pm["ctr_y_um"].max())
    zmin, zmax = float(pm["ctr_z_um"].min()), float(pm["ctr_z_um"].max())

    pm["in_interior_6face_box"] = (
        (pm["ctr_x_um"] >= xmin + 10.0)
        & (pm["ctr_x_um"] <= xmax - 10.0)
        & (pm["ctr_y_um"] >= ymin + 10.0)
        & (pm["ctr_y_um"] <= ymax - 10.0)
        & (pm["ctr_z_um"] >= zmin + 8.0)
        & (pm["ctr_z_um"] <= zmax - 8.0)
    )

    non_peri = pm[pm["soma_euclid_um"] >= 20.0].copy().reset_index(drop=True)
    n_in_2p5 = np.zeros(len(non_peri), dtype=np.int32)
    n_out_2p5 = np.zeros(len(non_peri), dtype=np.int32)
    for cid, grp in non_peri.groupby("cellid"):
        cid_i = int(cid)
        mc = grp[["ctr_x_um", "ctr_y_um", "ctr_z_um"]].to_numpy(dtype=np.float64)
        idx = grp.index.to_numpy()
        if cid_i in in_trees:
            n_in_2p5[idx] = [len(h) for h in in_trees[cid_i].query_ball_point(mc, r=2.5)]
        if cid_i in out_trees:
            n_out_2p5[idx] = [len(h) for h in out_trees[cid_i].query_ball_point(mc, r=2.5)]
    non_peri["n_in_syn_2p5um"] = n_in_2p5
    non_peri["n_out_syn_2p5um"] = n_out_2p5

    # Unweighted unique volume-interior strict dendritic mitochondria (>=25 um from soma, 6-face interior, >=2 in syn, 0 out syn)
    dend_m = non_peri[
        (non_peri["soma_euclid_um"] >= 25.0)
        & non_peri["in_interior_6face_box"]
        & (non_peri["n_in_syn_2p5um"] >= 2)
        & (non_peri["n_out_syn_2p5um"] == 0)
    ].copy().reset_index(drop=True)

    # Unweighted unique strict axonal bouton mitochondria (>=20 um from soma, >=1 out syn, 0 in syn)
    axon_m = non_peri[
        (non_peri["n_out_syn_2p5um"] >= 1)
        & (non_peri["n_in_syn_2p5um"] == 0)
    ].copy().reset_index(drop=True)

    # 1. Equal-weighted cell-level dendritic mitochondrial architecture (cells with >=5 interior dendritic mitochondria)
    cell_dend = dend_m.groupby(["cellid", "broad_type", "cell_subtype"], as_index=False).agg(
        n_dend_mitos=("mito_id", "size"),
        med_vol_um3=("mito_vol_um3", "median"),
        p90_vol_um3=("mito_vol_um3", lambda s: float(np.percentile(s, 90))),
        med_mci=("mci", "median"),
        p90_mci=("mci", lambda s: float(np.percentile(s, 90))),
        med_bbox_diag_um=("bbox_diag_um", "median"),
        frac_tubular_gt5um=("bbox_diag_um", lambda s: float((s >= 5.0).mean())),
    )
    cell_dend = cell_dend[cell_dend["n_dend_mitos"] >= 5].reset_index(drop=True)
    ce = cell_dend[cell_dend["broad_type"] == "excitatory"]
    ci = cell_dend[cell_dend["broad_type"] == "inhibitory"]

    primary_p90_mci = _two_group_cell_comparison(ce["p90_mci"].to_numpy(), ci["p90_mci"].to_numpy())
    primary_frac_gt5 = _two_group_cell_comparison(ce["frac_tubular_gt5um"].to_numpy(), ci["frac_tubular_gt5um"].to_numpy())
    cell_med_mci = _two_group_cell_comparison(ce["med_mci"].to_numpy(), ci["med_mci"].to_numpy())
    cell_p90_vol = _two_group_cell_comparison(ce["p90_vol_um3"].to_numpy(), ci["p90_vol_um3"].to_numpy())
    cell_med_diag = _two_group_cell_comparison(ce["med_bbox_diag_um"].to_numpy(), ci["med_bbox_diag_um"].to_numpy())

    bh_q_p90_mci = float(
        benjamini_hochberg_fdr(
            [float(primary_p90_mci.get("mann_whitney_p_two_sided", 1.0))] + [1.0] * (CUMULATIVE_TRACK07_HYPOTHESES - 1)
        )[0]
    )

    subtype_dend_summary = {
        f"{bt}__{st}": {
            "n_cells": int(len(g)),
            "median_n_dend_mitos": round(float(g["n_dend_mitos"].median()), 1),
            "median_cell_med_mci": round(float(g["med_mci"].median()), 4),
            "median_cell_p90_mci": round(float(g["p90_mci"].median()), 4),
            "median_cell_p90_vol_um3": round(float(g["p90_vol_um3"].median()), 5),
            "median_cell_bbox_diag_um": round(float(g["med_bbox_diag_um"].median()), 4),
            "median_cell_frac_tubular_gt5um": round(float(g["frac_tubular_gt5um"].median()), 4),
        }
        for (bt, st), g in cell_dend.groupby(["broad_type", "cell_subtype"])
    }

    # 2. Within-neuron Dendrite / Axon mitochondrial polarization collapse (exact same single cellid!)
    cell_axon = axon_m.groupby(["cellid", "broad_type", "cell_subtype"], as_index=False).agg(
        n_axon_bouton_mitos=("mito_id", "size"),
        axon_med_vol_um3=("mito_vol_um3", "median"),
        axon_med_mci=("mci", "median"),
    )
    cell_axon = cell_axon[cell_axon["n_axon_bouton_mitos"] >= 3].reset_index(drop=True)
    within_cell = cell_dend.merge(cell_axon, on=["cellid", "broad_type", "cell_subtype"], how="inner")
    within_cell["p90_dend_over_med_axon_vol"] = within_cell["p90_vol_um3"] / np.maximum(within_cell["axon_med_vol_um3"], 1e-9)
    within_cell["med_dend_over_med_axon_vol"] = within_cell["med_vol_um3"] / np.maximum(within_cell["axon_med_vol_um3"], 1e-9)
    within_cell["med_dend_over_med_axon_mci"] = within_cell["med_mci"] / np.maximum(within_cell["axon_med_mci"], 1e-9)

    we = within_cell[within_cell["broad_type"] == "excitatory"]
    wi = within_cell[within_cell["broad_type"] == "inhibitory"]

    within_p90_vol_pol = _two_group_cell_comparison(
        we["p90_dend_over_med_axon_vol"].to_numpy(),
        wi["p90_dend_over_med_axon_vol"].to_numpy(),
    )
    within_med_vol_pol = _two_group_cell_comparison(
        we["med_dend_over_med_axon_vol"].to_numpy(),
        wi["med_dend_over_med_axon_vol"].to_numpy(),
    )
    within_mci_pol = _two_group_cell_comparison(
        we["med_dend_over_med_axon_mci"].to_numpy(),
        wi["med_dend_over_med_axon_mci"].to_numpy(),
    )
    axon_bouton_vol_i_vs_e = _two_group_cell_comparison(
        wi["axon_med_vol_um3"].to_numpy(),
        we["axon_med_vol_um3"].to_numpy(),
    )

    # Strict 6-face interior box applied to axonal bouton mitochondria as well
    axon_int = axon_m[axon_m["in_interior_6face_box"]].groupby(["cellid", "broad_type"], as_index=False).agg(
        n_ax_int=("mito_id", "size"),
        ax_int_vol=("mito_vol_um3", "median"),
    )
    axon_int = axon_int[axon_int["n_ax_int"] >= 3]
    wc_int = cell_dend.merge(axon_int, on=["cellid", "broad_type"], how="inner")
    wc_int["p90_pol_int"] = wc_int["p90_vol_um3"] / np.maximum(wc_int["ax_int_vol"], 1e-9)
    strict_interior_axon_pol = _two_group_cell_comparison(
        wc_int.loc[wc_int["broad_type"] == "excitatory", "p90_pol_int"].to_numpy(),
        wc_int.loc[wc_int["broad_type"] == "inhibitory", "p90_pol_int"].to_numpy(),
    )

    subtype_within_cell_polarization = {
        f"{bt}__{st}": {
            "n_cells": int(len(g)),
            "median_axon_bouton_vol_um3": round(float(g["axon_med_vol_um3"].median()), 5),
            "median_dend_over_axon_vol_ratio": round(float(g["med_dend_over_med_axon_vol"].median()), 4),
            "p90_dend_over_axon_vol_ratio": round(float(g["p90_dend_over_med_axon_vol"].median()), 4),
            "median_dend_over_axon_mci_ratio": round(float(g["med_dend_over_med_axon_mci"].median()), 4),
        }
        for (bt, st), g in within_cell.groupby(["broad_type", "cell_subtype"])
    }

    # 3. Organelle-level cell-clustered regression on log10(MCI) & 4-quadrant Y x Z spatial replication
    y_org = np.log10(dend_m["mci"].to_numpy(dtype=np.float64))
    is_exc_org = (dend_m["broad_type"].to_numpy() == "excitatory").astype(np.float64)
    x_org = np.column_stack([np.ones(len(dend_m)), is_exc_org])
    org_ols = two_way_clustered_ols(
        y=y_org,
        x_design=x_org,
        cluster_a=dend_m["cellid"].to_numpy(),
        cluster_b=dend_m["cellid"].to_numpy(),
        target_coef_idx=1,
    )

    y_mid = float(dend_m["ctr_y_um"].median())
    z_mid = float(dend_m["ctr_z_um"].median())
    quad_ratios: dict[str, float] = {}
    for yi, y_mask in enumerate([dend_m["ctr_y_um"] <= y_mid, dend_m["ctr_y_um"] > y_mid]):
        for zi, z_mask in enumerate([dend_m["ctr_z_um"] <= z_mid, dend_m["ctr_z_um"] > z_mid]):
            sub_q = dend_m[y_mask & z_mask]
            qe = sub_q.loc[sub_q["broad_type"] == "excitatory", "mci"]
            qi = sub_q.loc[sub_q["broad_type"] == "inhibitory", "mci"]
            if len(qe) >= 10 and len(qi) >= 10:
                quad_ratios[f"Y{yi}_Z{zi}"] = round(float(qe.median() / max(float(qi.median()), 1e-9)), 4)

    # 4. Physical confound kill-tests: (A) Tandem unbroken-dendrite packing & (B) Thin-caliber distal basal control
    nn_same_dend = np.full(len(dend_m), np.nan, dtype=np.float64)
    for cid, grp in dend_m.groupby("cellid"):
        if len(grp) >= 5:
            mc = grp[["ctr_x_um", "ctr_y_um", "ctr_z_um"]].to_numpy(dtype=np.float64)
            dists, _ = cKDTree(mc).query(mc, k=2)
            nn_same_dend[grp.index.to_numpy()] = dists[:, 1]
    dend_m["nn_same_dend_um"] = nn_same_dend
    nn_e = dend_m.loc[(dend_m["broad_type"] == "excitatory") & dend_m["nn_same_dend_um"].notna(), "nn_same_dend_um"]
    nn_i = dend_m.loc[(dend_m["broad_type"] == "inhibitory") & dend_m["nn_same_dend_um"].notna(), "nn_same_dend_um"]

    tandem_unbroken_control = {
        "exc_median_nn_same_cell_dend_mito_um": round(float(nn_e.median()), 4) if len(nn_e) > 0 else None,
        "inh_median_nn_same_cell_dend_mito_um": round(float(nn_i.median()), 4) if len(nn_i) > 0 else None,
        "exc_frac_tandem_le_3p5um": round(float((nn_e <= 3.5).mean()), 4) if len(nn_e) > 0 else None,
        "inh_frac_tandem_le_3p5um": round(float((nn_i <= 3.5).mean()), 4) if len(nn_i) > 0 else None,
        "exc_median_organelles_per_cell": round(float(ce["n_dend_mitos"].median()), 1) if len(ce) > 0 else None,
        "inh_median_organelles_per_cell": round(float(ci["n_dend_mitos"].median()), 1) if len(ci) > 0 else None,
    }

    # Note: compartment=="Basal" and local_shaft_diam_um come from mitotoskel.h5 (unshuffled PyC skeletons),
    # so under --shuffle-seed we restrict thin_pyc to cells currently labeled excitatory!
    thin_pyc = dend_m[
        (dend_m["broad_type"] == "excitatory")
        & (dend_m["compartment"] == "Basal")
        & (dend_m["soma_path_dist_um"] >= 60.0)
        & dend_m["local_shaft_diam_um"].between(0.35, 0.60)
    ]
    inh_all_d = dend_m[dend_m["broad_type"] == "inhibitory"]
    thin_caliber_control = {
        "n_thin_distal_pyc_basal_mitos": int(len(thin_pyc)),
        "n_inh_dendritic_mitos": int(len(inh_all_d)),
        "thin_pyc_median_shaft_diam_um": round(float(thin_pyc["local_shaft_diam_um"].median()), 4) if len(thin_pyc) > 0 else None,
        "thin_pyc_median_mci": round(float(thin_pyc["mci"].median()), 4) if len(thin_pyc) > 0 else None,
        "inh_dend_median_mci": round(float(inh_all_d["mci"].median()), 4) if len(inh_all_d) > 0 else None,
        "thin_pyc_over_inh_mci_fold": (
            round(float(thin_pyc["mci"].median() / max(float(inh_all_d["mci"].median()), 1e-9)), 4)
            if (len(thin_pyc) > 0 and len(inh_all_d) > 0)
            else None
        ),
        "thin_pyc_frac_tubular_gt5um": round(float((thin_pyc["bbox_diag_um"] >= 5.0).mean()), 4) if len(thin_pyc) > 0 else None,
        "inh_dend_frac_tubular_gt5um": round(float((inh_all_d["bbox_diag_um"] >= 5.0).mean()), 4) if len(inh_all_d) > 0 else None,
    }

    indirect_context = _compute_indirect_spine_context(manifest)

    gate_dendritic_suppression = (
        bool(primary_p90_mci.get("sufficient_data", False))
        and float(primary_p90_mci.get("median_fold_exc_over_inh", 0.0)) >= 2.2
        and float(primary_p90_mci.get("mann_whitney_p_two_sided", 1.0)) <= 1e-4
        and bh_q_p90_mci <= 1e-3
        and float(primary_frac_gt5.get("median_fold_exc_over_inh", 0.0)) >= 2.0
        and float(primary_frac_gt5.get("mann_whitney_p_two_sided", 1.0)) <= 1e-4
    )
    gate_within_neuron_polarization = (
        bool(within_p90_vol_pol.get("sufficient_data", False))
        and float(within_p90_vol_pol.get("median_fold_exc_over_inh", 0.0)) >= 2.5
        and float(within_p90_vol_pol.get("mann_whitney_p_two_sided", 1.0)) <= 5e-4
        and float(within_med_vol_pol.get("median_fold_exc_over_inh", 0.0)) >= 2.0
        and float(within_med_vol_pol.get("mann_whitney_p_two_sided", 1.0)) <= 1e-3
    )
    gate_confound_controls = (
        tandem_unbroken_control["inh_median_nn_same_cell_dend_mito_um"] is not None
        and tandem_unbroken_control["exc_median_nn_same_cell_dend_mito_um"] is not None
        and float(tandem_unbroken_control["inh_median_nn_same_cell_dend_mito_um"])
        < float(tandem_unbroken_control["exc_median_nn_same_cell_dend_mito_um"])
        and thin_caliber_control["thin_pyc_over_inh_mci_fold"] is not None
        and float(thin_caliber_control["thin_pyc_over_inh_mci_fold"]) >= 2.0
        and len(quad_ratios) == 4
        and all(v > 1.5 for v in quad_ratios.values())
    )
    overall_passed = bool(gate_dendritic_suppression and gate_within_neuron_polarization and gate_confound_controls)

    return {
        "finding_id": "02-interneuron-mitochondrial-polarity-collapse",
        "title": "Cortical Inhibitory Interneurons Collapse the 7-Fold Dendrite-Over-Axon 3D Mitochondrial Polarization of Spiny Pyramidal Neurons",
        "data_dir": str(data_dir),
        "shuffle_seed": shuffle_seed,
        "pinky_voxel_calibration_nm": "3.58 x 3.58 x 40.0 nm^3",
        "cumulative_hypotheses_tested_track07": CUMULATIVE_TRACK07_HYPOTHESES,
        "sample_counts": {
            "n_nucleated_neurons_total": int(len(p_neu)),
            "n_unweighted_interior_dendritic_mitos": int(len(dend_m)),
            "n_unweighted_axonal_bouton_mitos": int(len(axon_m)),
            "n_exc_cells_ge5_dend_mitos": int(len(ce)),
            "n_inh_cells_ge5_dend_mitos": int(len(ci)),
            "n_exc_cells_within_neuron_paired": int(len(we)),
            "n_inh_cells_within_neuron_paired": int(len(wi)),
        },
        "primary_cell_level_dendritic_architecture": {
            "experiment_wide_bh_fdr_q_p90_mci": bh_q_p90_mci,
            "cell_p90_mci": primary_p90_mci,
            "cell_frac_tubular_gt5um": primary_frac_gt5,
            "cell_median_mci": cell_med_mci,
            "cell_p90_vol_um3": cell_p90_vol,
            "cell_median_bbox_diag_um": cell_med_diag,
            "by_cell_subtype": subtype_dend_summary,
        },
        "within_neuron_dendrite_over_axon_polarization": {
            "p90_dend_vol_over_med_axon_vol": within_p90_vol_pol,
            "med_dend_vol_over_med_axon_vol": within_med_vol_pol,
            "med_dend_mci_over_med_axon_mci": within_mci_pol,
            "axonal_bouton_mito_vol_inh_over_exc": axon_bouton_vol_i_vs_e,
            "strict_6face_interior_axonal_bouton_polarization": strict_interior_axon_pol,
            "by_cell_subtype": subtype_within_cell_polarization,
        },
        "organelle_level_clustered_and_spatial_checks": {
            "cell_clustered_ols_log10_mci_exc_vs_inh": org_ols,
            "orthogonal_yz_quadrant_exc_over_inh_mci_ratios": quad_ratios,
        },
        "physical_confound_controls": {
            "tandem_unbroken_dendrite_packing": tandem_unbroken_control,
            "thin_caliber_distal_pyramidal_basal_control": thin_caliber_control,
        },
        "indirect_cross_connectome_dendritic_spine_context": indirect_context,
        "gates": {
            "gate_dendritic_suppression": gate_dendritic_suppression,
            "gate_within_neuron_polarization": gate_within_neuron_polarization,
            "gate_confound_controls": gate_confound_controls,
        },
        "runtime_seconds": round(time.perf_counter() - t0, 3),
        "peak_rss_mb": _peak_rss_mb(),
        "overall_passed": overall_passed,
    }


def main() -> None:
    """Parse CLI arguments, execute Finding 02 verification, and save JSON report."""
    parser = argparse.ArgumentParser(description="Verify Track 07 Finding 02 on discovery or blind holdout.")
    parser.add_argument("--data-dir", type=Path, default=REPO_ROOT / "datasets/mouse_organelles/cache/discovery", help="Path to split-aligned organelle cache directory.")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "verification_report.json", help="Output JSON report path.")
    parser.add_argument("--shuffle-seed", type=int, default=None, help="Optional counterfactual cell-label shuffle seed.")
    args = parser.parse_args()

    report = evaluate_finding(args.data_dir.resolve(), shuffle_seed=args.shuffle_seed)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"[Finding 02] overall_passed={report['overall_passed']} | "
        f"p90_MCI E/I={report['primary_cell_level_dendritic_architecture']['cell_p90_mci'].get('median_fold_exc_over_inh')}x "
        f"(MWU p={report['primary_cell_level_dendritic_architecture']['cell_p90_mci'].get('mann_whitney_p_two_sided')}) | "
        f"within-cell P90_dend/axon_vol E/I={report['within_neuron_dendrite_over_axon_polarization']['p90_dend_vol_over_med_axon_vol'].get('median_fold_exc_over_inh')}x "
        f"(MWU p={report['within_neuron_dendrite_over_axon_polarization']['p90_dend_vol_over_med_axon_vol'].get('mann_whitney_p_two_sided')}) | "
        f"runtime={report['runtime_seconds']}s"
    )


if __name__ == "__main__":
    main()
