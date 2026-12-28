"""Audit clean-room spatial separation, schema parity, geometry invariants, and null helpers for Track 03.

Run from the repository root with:
`VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python neuro/conjectures/03-cortical-connectome/data/audit_connectome_playground.py`
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

PARQUET_TABLES: tuple[str, ...] = (
    "neurons.parquet",
    "presynaptic_neurons.parquet",
    "branches.parquet",
    "synapses.parquet",
    "edges.parquet",
)
VALID_COMPARTMENTS: frozenset[str] = frozenset(
    {
        "AIS",
        "soma",
        "basal",
        "apical_trunk",
        "apical_oblique",
        "apical_tuft",
    }
)
VALID_TARGETS: frozenset[str] = frozenset({"spine", "shaft", "soma", "ais"})


def _dir_size_mb(root: Path) -> float:
    """Return recursive directory size in megabytes (10^6 bytes)."""
    total = sum(p.stat().st_size for p in root.rglob("*") if p.is_file())
    return float(total) / 1e6


def _load_geometry_nulls_module(tools_path: Path):
    """Dynamically load and return the Track-03 geometry_nulls module for live integration testing."""
    spec = importlib.util.spec_from_file_location("geometry_nulls", tools_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load module from {tools_path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["geometry_nulls"] = mod
    spec.loader.exec_module(mod)
    return mod


def audit_playground(track_dir: Path) -> dict[str, Any]:
    """Run exhaustive clean-room, schema, geometry, disk, and null-model checks; return summary dictionary."""
    disc_dir = track_dir / "data" / "cache" / "discovery"
    hold_dir = track_dir / "holdout_vault"
    tools_path = track_dir / "tools" / "geometry_nulls.py"
    schema_doc = track_dir / "data" / "SCHEMA.md"

    assert disc_dir.is_dir(), f"Missing discovery directory: {disc_dir}"
    assert hold_dir.is_dir(), f"Missing holdout directory: {hold_dir}"
    assert tools_path.is_file(), f"Missing geometry nulls helper: {tools_path}"
    assert schema_doc.is_file(), f"Missing schema documentation: {schema_doc}"

    disc_files = sorted(
        str(p.relative_to(disc_dir)) for p in disc_dir.rglob("*") if p.is_file()
    )
    hold_files = sorted(
        str(p.relative_to(hold_dir)) for p in hold_dir.rglob("*") if p.is_file()
    )
    assert disc_files == hold_files, (
        f"File tree mismatch: disc={disc_files} vs hold={hold_files}"
    )

    tables_d: dict[str, pd.DataFrame] = {}
    tables_h: dict[str, pd.DataFrame] = {}
    for tname in PARQUET_TABLES:
        df_d = pd.read_parquet(disc_dir / tname)
        df_h = pd.read_parquet(hold_dir / tname)
        assert list(df_d.columns) == list(df_h.columns), f"Column mismatch in {tname}"
        dtypes_d = [str(dt) for dt in df_d.dtypes]
        dtypes_h = [str(dt) for dt in df_h.dtypes]
        assert dtypes_d == dtypes_h, (
            f"Dtype mismatch in {tname}: {dtypes_d} vs {dtypes_h}"
        )
        assert len(df_d) > 0 and len(df_h) > 0, f"Empty table {tname}"
        tables_d[tname] = df_d
        tables_h[tname] = df_h

    # Clean-room zero postsynaptic neuron overlap & >= 80.0 um 3D Euclidean guard band
    d_nucs = set(tables_d["neurons.parquet"]["nuc_id"].astype(int))
    h_nucs = set(tables_h["neurons.parquet"]["nuc_id"].astype(int))
    assert len(d_nucs & h_nucs) == 0, (
        f"Postsynaptic neuron leak: {len(d_nucs & h_nucs)} shared nuc_ids!"
    )

    d_br_nucs = set(tables_d["branches.parquet"]["post_nuc_id"].astype(int))
    h_br_nucs = set(tables_h["branches.parquet"]["post_nuc_id"].astype(int))
    assert d_br_nucs <= d_nucs and h_br_nucs <= h_nucs
    assert len(d_br_nucs & h_br_nucs) == 0

    d_syn_nucs = set(tables_d["synapses.parquet"]["post_nuc_id"].astype(int))
    h_syn_nucs = set(tables_h["synapses.parquet"]["post_nuc_id"].astype(int))
    assert d_syn_nucs <= d_nucs and h_syn_nucs <= h_nucs
    assert len(d_syn_nucs & h_syn_nucs) == 0

    d_edge_post = set(tables_d["edges.parquet"]["post_nuc_id"].astype(int))
    h_edge_post = set(tables_h["edges.parquet"]["post_nuc_id"].astype(int))
    assert len(d_edge_post & h_edge_post) == 0, (
        "Postsynaptic edge target overlap detected!"
    )

    d_xyz = tables_d["neurons.parquet"][
        ["em_x_um", "em_depth_y_um", "em_z_um"]
    ].to_numpy(dtype=np.float64)
    h_xyz = tables_h["neurons.parquet"][
        ["em_x_um", "em_depth_y_um", "em_z_um"]
    ].to_numpy(dtype=np.float64)
    min_3d_proof_um = float(cdist(d_xyz, h_xyz).min())
    assert min_3d_proof_um >= 80.0, (
        f"Guard band violated on neurons.parquet: min_3d={min_3d_proof_um:.3f} um < 80.0 um"
    )

    # Also verify >= 80.0 um separation across ALL postsynaptic targets in edges.parquet
    pre_cat = tables_d["presynaptic_neurons.parquet"].set_index("nuc_id")
    d_e_xyz = (
        pre_cat.reindex(sorted(d_edge_post))[["em_x_um", "em_depth_y_um", "em_z_um"]]
        .dropna()
        .to_numpy(dtype=np.float64)
    )
    h_e_xyz = (
        pre_cat.reindex(sorted(h_edge_post))[["em_x_um", "em_depth_y_um", "em_z_um"]]
        .dropna()
        .to_numpy(dtype=np.float64)
    )
    min_3d_edges_um = float(cdist(d_e_xyz, h_e_xyz).min())
    assert min_3d_edges_um >= 80.0, (
        f"Guard band violated on edges.parquet targets: min_3d={min_3d_edges_um:.3f} um"
    )

    # Visual area and cortical subclass coverage in both splits
    for split_lbl, ndf, bdf, sdf, edf, sdir in [
        (
            "discovery",
            tables_d["neurons.parquet"],
            tables_d["branches.parquet"],
            tables_d["synapses.parquet"],
            tables_d["edges.parquet"],
            disc_dir,
        ),
        (
            "holdout",
            tables_h["neurons.parquet"],
            tables_h["branches.parquet"],
            tables_h["synapses.parquet"],
            tables_h["edges.parquet"],
            hold_dir,
        ),
    ]:
        areas = set(ndf["visual_area"].astype(str))
        assert "V1" in areas and len(areas & {"RL", "AL"}) >= 1, (
            f"{split_lbl} missing V1 or HVA: {areas}"
        )
        btypes = set(ndf["broad_type"].astype(str))
        assert {"excitatory", "inhibitory"} <= btypes, (
            f"{split_lbl} missing broad_type: {btypes}"
        )

        assert set(bdf["compartment"].unique()) <= VALID_COMPARTMENTS
        assert set(sdf["compartment"].unique()) <= VALID_COMPARTMENTS
        assert set(sdf["spine_vs_shaft"].unique()) <= VALID_TARGETS

        for col in (
            "cleft_size",
            "soma_distance_um",
            "branch_pos_um",
            "branch_length_um",
            "fork_distance_um",
            "distal_to_proximal_rank",
            "syn_x_um",
            "syn_depth_y_um",
            "syn_z_um",
        ):
            assert not sdf[col].isna().any(), f"NaN found in {split_lbl} synapses.{col}"

        f_dist = sdf["fork_distance_um"].to_numpy(dtype=np.float64)
        b_len = sdf["branch_length_um"].to_numpy(dtype=np.float64)
        assert np.all(f_dist >= -1e-5) and np.all(f_dist <= 0.5 * b_len + 1e-2), (
            f"Invalid fork_distance_um in {split_lbl}"
        )
        assert (sdf["cleft_size"] > 0).all()
        assert (edf["n_synapses"] >= 1).all()

        # Verify shared_movie_responses.npz and 2p_scans/*.npz align cleanly
        mv_npz = np.load(sdir / "shared_movie_responses.npz")
        assert mv_npz["in_silico_movie_resp"].shape[0] == mv_npz["nuc_ids"].shape[0]
        assert mv_npz["in_silico_movie_resp"].shape[1] == 4999
        max_mrow = int(ndf["shared_movie_row"].max())
        assert max_mrow < int(mv_npz["nuc_ids"].shape[0])

        scan_files = sorted((sdir / "2p_scans").glob("*.npz"))
        assert len(scan_files) >= 3, (
            f"Expected >=3 living 2P scans in {split_lbl}, found {len(scan_files)}"
        )
        for sf in scan_files:
            snz = np.load(sf)
            t_frames, u_units = snz["dff"].shape
            assert t_frames >= 5000 and u_units >= 50
            assert snz["deconv"].shape == (t_frames, u_units)
            assert snz["nuc_ids"].shape == (u_units,)
            assert snz["treadmill_cm_s"].shape == (t_frames,)
            assert snz["pupil_radius"].shape == (t_frames,)
            assert snz["eye_speed"].shape == (t_frames,)

    # Smoke-test geometry_nulls.py directly on real materialized discovery rows
    gnulls = _load_geometry_nulls_module(tools_path)
    sub_syn = tables_d["synapses.parquet"].head(4000).copy()
    r_1d = gnulls.evaluate_intrabranchlet_null(
        sub_syn,
        stat_fn=lambda d: float(
            np.mean((d["spine_vs_shaft"] == "shaft") & (d["fork_distance_um"] < 5.0))
        ),
        n_draws=20,
        mode="uniform_cable",
        seed=101,
    )
    assert r_1d["n_draws"] == 20 and np.isfinite(r_1d["null_mean"])

    nuc_sub_syn = (
        tables_d["synapses.parquet"][tables_d["synapses.parquet"]["pre_nuc_id"] > 0]
        .head(1500)
        .copy()
    )
    p_draws = gnulls.peters_rule_3d_spatial_proximity_null(
        nuc_sub_syn, bandwidth_um=25.0, n_draws=5, seed=103
    )
    assert p_draws.shape == (5, len(nuc_sub_syn))

    proof_edges = tables_d["edges.parquet"][
        tables_d["edges.parquet"]["pre_axon_proofread"]
        & tables_d["edges.parquet"]["post_dendrite_proofread"]
    ].copy()
    r_rew = gnulls.evaluate_rewiring_null(
        proof_edges,
        stat_fn=lambda e: float(
            gnulls.count_typed_triad_motifs(e, "23P", "BC", "23P", motif="feedforward")
        ),
        n_draws=20,
        seed=107,
    )
    assert r_rew["n_draws"] == 20 and np.isfinite(r_rew["null_mean"])

    disc_mb = _dir_size_mb(disc_dir)
    hold_mb = _dir_size_mb(hold_dir)
    total_mb = disc_mb + hold_mb
    assert total_mb < 550.0, f"Disk budget exceeded: {total_mb:.1f} MB >= 550 MB"

    m_disc = json.loads((disc_dir / "manifest.json").read_text(encoding="utf-8"))
    m_hold = json.loads((hold_dir / "manifest.json").read_text(encoding="utf-8"))

    report = {
        "status": "CLEAN_ROOM_TRACK03_VERIFIED",
        "disc_mb": round(disc_mb, 2),
        "hold_mb": round(hold_mb, 2),
        "total_mb": round(total_mb, 2),
        "min_3d_proofread_separation_um": round(min_3d_proof_um, 3),
        "min_3d_all_edge_targets_separation_um": round(min_3d_edges_um, 3),
        "discovery_neurons": m_disc["n_postsynaptic_proofread_neurons"],
        "discovery_branches": m_disc["n_branches"],
        "discovery_synapses": m_disc["n_synapses"],
        "discovery_nucleated_synapses": m_disc["n_nucleated_partner_synapses"],
        "discovery_edges": m_disc["n_directed_edges"],
        "holdout_neurons": m_hold["n_postsynaptic_proofread_neurons"],
        "holdout_branches": m_hold["n_branches"],
        "holdout_synapses": m_hold["n_synapses"],
        "holdout_nucleated_synapses": m_hold["n_nucleated_partner_synapses"],
        "holdout_edges": m_hold["n_directed_edges"],
    }
    print(json.dumps(report, indent=2))
    return report


def main() -> None:
    """Execute the Track-03 connectome playground audit from the repository root."""
    repo_root = Path(__file__).resolve().parents[4]
    track_dir = repo_root / "neuro" / "conjectures" / "03-cortical-connectome"
    audit_playground(track_dir)


if __name__ == "__main__":
    main()
