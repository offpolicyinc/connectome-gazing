# Track 03 Connectome Playground Schema (`MICrONS` `minnie65` `v1412` + `DANDI:000402`)

A cortical neuron computes local nonlinear operations along branched three-dimensional dendritic cables before somatic spiking, so collapsing electron-microscopy wiring into point-neuron adjacency matrices erases the physical geometry where dendritic integration happens. The Track-03 playground preserves nanometer-resolved `3D` skeleton branchlets, `1D` intra-branchlet synapse sequences, compound multisynaptic pair contacts, and coregistered living two-photon (`2P`) visual and behavioral time series across two spatially disjoint cortical splits (`data/cache/discovery/` and `holdout_vault/`).

## 1. Architecture and Clean-Room Spatial Split

Standard random edge splits leak postsynaptic dendritic morphology across training and test sets because sibling synapses on the same postsynaptic arbor share identical somatic excitability, proofread completeness, and imaging noise. By contrast, `build_connectome_playground.py` partitions postsynaptic cortical neurons across a single `3D` Euclidean half-space normal to the tilted radial column axis (`SPLIT_NORMAL = [0.0, 0.144040, -0.989572]`) with an `80.0 um` physical guard slab (`split_proj_um <= -792.45 um` for `data/cache/discovery/`, `-792.45 um < split_proj_um < -712.45 um` excluded from all postsynaptic tables as the guard slab, and `split_proj_um >= -712.45 um` for `holdout_vault/`), guaranteeing zero postsynaptic neuron overlap and at least `80.0 um` `3D` Euclidean soma separation while retaining primary visual cortex (`V1`) and higher visual areas (`RL` and `AL`) plus all excitatory and inhibitory cortical subclasses inside each split.

```
+---------------------------------------------------------------------------------------------------+
| Stage 1: CAVE v1412 Cell Catalog & 80.0 um Column-Orthogonal Guard Split                          |
| Streams 144,120 minnie65 v1412 nuclei, converts [4, 4, 40] nm voxels to um, and partitions        |
| postsynaptic neurons across SPLIT_NORMAL with an 80.0 um 3D Euclidean guard slab.                 |
| Outputs: Split-assigned postsynaptic proofread neurons and full presynaptic neuron catalog.       |
+---------------------------------------------------------------------------------------------------+
                                                 |
                                                 v
+---------------------------------------------------------------------------------------------------+
| Stage 2: Subcellular 3D Skeleton Decomposition & v1412 SSA Spine-vs-Shaft Snapping                |
| Decomposes each proofread 3D skeleton into maximal unbranched 1D branchlets, maps Zenodo v1412    |
| presynaptic nuclei, and overlays v1412 SSA, multi-input-spine, and VORTEX target classifications. |
| Outputs: branches.parquet, synapses.parquet, and subcellular compartment rollups on edges.parquet.|
+---------------------------------------------------------------------------------------------------+
                                                 |
                                                 v
+---------------------------------------------------------------------------------------------------+
| Stage 3: Digital Twin Shared Movies, Lead-Lag Cross-Correlations, & DANDI:000402 Living 2P Scans  |
| Joins Ding et al. 2025 orientation/direction/RF tuning, computes [-317..+317 ms] 4,999-frame      |
| lead-lag correlations, and extracts living 8-plane 2P fluorescence, locomotion, pupil, & saccades.|
| Outputs: shared_movie_responses.npz, 2p_scans/*.npz, 2p_stimuli/*_intervals.parquet, manifest.json|
+---------------------------------------------------------------------------------------------------+
```

Explorers and `@critic` read `datasets/mouse_connectomes/cache/discovery/` exclusively; `@verifier` runs `@critic`-certified scripts untouched on `datasets/mouse_connectomes/cache/holdout/`, which carries the exact same file names, column names, and data types as `data/cache/discovery/`.

## 2. Directory Layout Per Split

Every file listed below exists with an identical schema inside `data/cache/discovery/` and inside `holdout_vault/`:

- `manifest.json`: UTF-8 JSON dictionary recording split hyperplane coordinates, measured `3D` Euclidean minimum postsynaptic soma separation in micrometers (`um`), neuron counts by visual area and cortical subclass, branchlet counts, synapse counts, directed edge counts, and living `2P` scan tags.
- `neurons.parquet`: One row per dendrite-proofread postsynaptic cortical neuron belonging to the split (`nuc_id` disjoint across splits, separated by `>= 80.0 um` in `3D` cortical space).
- `presynaptic_neurons.parquet`: Read-only lookup table of all neuronal `v1412` nuclei (`excitatory` and `inhibitory`) across the `1 mm^3` volume so every presynaptic `pre_nuc_id` in `synapses.parquet` and `edges.parquet` resolves cell subclass, `axon_proofread` status, `3D` soma coordinates, and `2P` visual tuning without exposing holdout postsynaptic dendrites or synapses.
- `branches.parquet`: One row per maximal unbranched `1D` dendritic, somatic, or axon-initial-segment (`AIS`) skeleton branchlet of the split's postsynaptic proofread neurons.
- `synapses.parquet`: One row per physical chemical input synapse snapped onto the split's postsynaptic proofread neurons (`100%` of dendritic, somatic, and `AIS` electron-microscopy synapses, covering nucleated presynaptic partners with `pre_nuc_id > 0` alongside external/background axons with `pre_nuc_id == -1`).
- `edges.parquet`: One row per directed nucleated neuron-to-neuron connection (`pre_nuc_id -> post_nuc_id`) onto postsynaptic targets strictly inside the split's half-space, combining all connections onto `post_dendrite_proofread == True` neurons with all `pre_axon_proofread == True` connections onto neuronal nuclei inside the same half-space for three-neuron and four-neuron motif closure.
- `shared_movie_responses.npz`: Compressed NumPy archive containing standardized `4,999`-frame natural-movie response trajectories (`in_silico_movie_resp`, shape `(N_func, 4999)`, `float16`, frame step `dt_sec = 0.158684 s` at `6.30 Hz`) and repeated-trial living `2P` Oracle natural-movie mean trajectories (`oracle_in_vivo_mean_resp`, shape `(N_func, T_oracle)`, `float16`) indexed by `nuc_ids` (`int32[N_func]`).
- `2p_scans/ses{S}_scan{K}.npz`: Compressed living `DANDI:000402` eight-plane `2P` calcium and behavioral time-series archives (`ses8_scan5.npz`, `ses9_scan3.npz`, `ses7_scan4.npz`), each spanning `T = 12,500` contiguous frames (`33.1 minutes` at `6.30 Hz`) for coregistered neurons active in the split.
- `2p_stimuli/ses{S}_scan{K}_intervals.parquet`: Frame-aligned visual stimulus trial tables (`Clip` natural movies with `condition_hash` for repeated Oracle clips, `Monet2` directional noise gratings, and `Trippy` parametric spatial-frequency textures) synchronized to `2p_scans/ses{S}_scan{K}.npz`.

## 3. Table Schemas, Shapes, and Physical Units

### 3.1 `neurons.parquet` (Proofread Postsynaptic Neurons) and `presynaptic_neurons.parquet`

- `nuc_id` (`int32`, dimensionless identifier): Unique CAVE nucleus detection identifier in `minnie65_phase3_v1` `v1412`, serving as the primary neuron join key across every table and `.npz` archive.
- `pt_root_id_v1412` (`int64`, dimensionless identifier): `64`-bit proofread segmentation root identifier in CAVE materialization `v1412`.
- `pt_root_id_v661` (`int64`, dimensionless identifier, in `neurons.parquet`): `64`-bit segmentation root identifier of the corresponding `v661` `3D` MeshParty skeleton file.
- `visual_area` (`string`, categorical): Cortical visual area assignment (`"V1"`, `"RL"`, or `"AL"`).
- `cortical_layer` (`string`, categorical): Laminar assignment (`"L1"`, `"L2/3"`, `"L4"`, `"L5"`, `"L6"`, or `"WM"`).
- `broad_type` (`string`, categorical): Coarse neurotransmitter class (`"excitatory"` glutamatergic or `"inhibitory"` GABAergic).
- `cell_type` (`string`, categorical): Morphological-transcriptomic cortical subclass (`"23P"`, `"4P"`, `"5P-IT"`, `"5P-ET"`, `"5P-NP"`, `"6P-IT"`, `"6P-CT"`, `"6P-U"`, `"WM-P"` for excitatory neurons; `"BC"` basket/`Pvalb`-like, `"MC"` Martinotti/`Sst`-like, `"BPC"` bipolar/`Vip`-like, `"NGC"` neurogliaform/`Lamp5`-like for inhibitory interneurons).
- `mtype` (`string`, categorical): Fine Allen metamodel morphological type (`"L2a"`, `"L4b"`, `"L5ET"`, `"ITC"`, `"PTC"`, `"DTC"`, `"STC"`, or `"unknown"`).
- `baylor_fine_type` (`string`, categorical): Baylor graph-neural-network fine cell-type prediction (`v2`).
- `dendrite_proofread` (`bool`, in `neurons.parquet`) and `axon_proofread` (`bool`): Proofreading flags indicating whether dendritic arbors and axonal arbors were cleaned and extended against false merges and splits in `v1412`.
- `dendrite_strategy` (`string`, in `neurons.parquet`) and `axon_strategy` (`string`): Exact CAVE `v1412` proofreading strategy tags (such as `"dendrite_extended"`, `"axon_fully_extended"`, `"axon_partially_extended"`, or `"none"`).
- `em_x_um`, `em_depth_y_um`, `em_z_um` (`float32`, in `um`): Physical `3D` soma nucleus coordinates in micrometers converted from `[4, 4, 40] nm` voxels, where `em_x_um` runs medial-to-lateral (`V1` into `RL`/`AL`), `em_depth_y_um` increases from pia toward white matter, and `em_z_um` runs anterior-to-posterior.
- `split_proj_um` (`float32`, in `um`, in `neurons.parquet`): Signed scalar projection of `(em_x_um, em_depth_y_um, em_z_um)` onto `SPLIT_NORMAL` (`<= -792.45` in `discovery`, `>= -712.45` in `holdout_vault`).
- `nuc_volume_um3` (`float32`, in `um^3`, in `neurons.parquet`): Physical `3D` nucleus segmentation volume.
- `n_branches` (`int32`, count, in `neurons.parquet`): Total count of `1D` dendritic, somatic, and `AIS` branchlets reconstructed on the neuron.
- `total_dendritic_length_um`, `apical_length_um`, `basal_length_um`, `ais_length_um` (`float32`, in `um`, in `neurons.parquet`): Total `3D` cable path lengths across all dendritic arbors, apical compartments, basal dendrites, and the axon initial segment (`<= 50.0 um` from soma).
- `n_total_input_syn`, `n_nucleated_input_syn`, `n_spine_syn`, `n_shaft_syn`, `n_soma_syn`, `n_ais_syn` (`int32`, counts, in `neurons.parquet`) and `frac_spine_syn` (`float32`, dimensionless fraction in `[0, 1]`): Complete postsynaptic input census across target structures.
- `has_2p_match` (`bool`), `scan_session` (`int16`), `scan_idx` (`int16`), `unit_id` (`int32`): Two-photon functional coregistration flags and `DANDI:000402` scan/ROI identifiers (`-1` when not functionally imaged).
- `oracle_cc_norm`, `oracle_cc_max`, `oracle_cc_abs` (`float32`, dimensionless Pearson correlation in `[-1, 1]`): Visual response reliability and Digital Twin predictive correlation across repeated natural-movie Oracle clips (`NaN` when not imaged).
- `osi_in_vivo`, `gosi_in_vivo`, `osi_digital_twin`, `gosi_digital_twin`, `dsi_digital_twin`, `gdsi_digital_twin` (`float32`, dimensionless selectivity indices in `[0, 1]`): Orientation and direction selectivity indices measured in vivo and from the `Monet2` Digital Twin tuning protocol.
- `pref_ori_in_vivo_deg`, `pref_ori_digital_twin_deg` (`float32`, in `deg` within `[0, 180)`) and `pref_dir_digital_twin_deg` (`float32`, in `deg` within `[0, 360)`): Preferred grating orientation and drift direction angles.
- `rf_x_cvt`, `rf_y_cvt` (`float32`, normalized screen coordinates) and `rf_x_sta`, `rf_y_sta` (`float32`, normalized screen coordinates, in `neurons.parquet`): Receptive-field center coordinates estimated from the foundation model readout and spike-triggered stimulus average.
- `shared_movie_row` (`int32`, `0`-based row index): Row index into `shared_movie_responses.npz` (`-1` when no shared-movie trace exists for that `nuc_id`).

### 3.2 `branches.parquet` (Subcellular `1D` Dendritic and `AIS` Branchlets)

- `post_nuc_id` (`int32`, identifier) and `branch_id` (`int32`, `0`-based per-neuron identifier): Postsynaptic neuron identifier and maximal unbranched `1D` cable segment identifier (`branch_id == 0` represents the somatic root compartment).
- `parent_branch_id` (`int32`, identifier): Proximal parent `branch_id` toward the soma (`-1` at the somatic root).
- `compartment` (`string`, categorical): Biophysical subcellular compartment (`"AIS"`, `"soma"`, `"basal"`, `"apical_trunk"`, `"apical_oblique"`, or `"apical_tuft"`).
- `strahler_order` (`int16`, count `>= 1`) and `centrifugal_order` (`int16`, count `>= 0`): Bottom-up topological Strahler stream order (`1` at terminal dendritic tips, incrementing where equal-order child branches merge) and top-down bifurcation depth from the soma.
- `is_terminal_branch` (`bool`): `True` when the branchlet ends at a distal dendritic or `AIS` tip with zero child branches.
- `start_soma_dist_um`, `end_soma_dist_um`, `branch_length_um` (`float32`, in `um`): Geodesic cable path distance $d_{\text{path}}$ from the soma at the proximal fork and distal end of the branchlet, plus physical `1D` branchlet cable length.
- `mean_radius_nm` (`float32`, in `nm`) and `mean_area_factor` (`float32`, dimensionless surface-to-cylinder ratio): Mean effective dendritic shaft cable radius $r_{\text{eff}}$ in nanometers and local mesh surface-area Spine-enrichment factor along the branchlet.
- `start_x_um`, `start_depth_y_um`, `start_z_um`, `mid_x_um`, `mid_depth_y_um`, `mid_z_um`, `end_x_um`, `end_depth_y_um`, `end_z_um` (`float32`, in `um`): Physical `3D` cortical coordinates of the proximal origin, cable midpoint, and distal endpoint of the branchlet.
- `n_total_syn`, `n_spine_syn`, `n_shaft_syn`, `n_fork5_spine_syn`, `n_fork5_shaft_syn`, `n_nucleated_exc_syn`, `n_nucleated_inh_syn` (`int32`, counts): Exact counts of all synapses, spine synapses, shaft synapses, bifurcation-proximal (`fork_distance_um < 5.0 um`) spine and shaft synapses, and nucleated excitatory or inhibitory partner synapses on that branchlet.
- `sum_cleft_size`, `sum_shaft_cleft_size` (`int64`, in `3D EM voxels`): Total summed postsynaptic density (`PSD`) cleft voxel volume across all synapses and across shaft synapses on that branchlet.

### 3.3 `synapses.parquet` (Subcellular-Snapped Chemical Synapses)

- `synapse_id` (`int64`, identifier): Immutable CAVE `synapses_pni_2` chemical synapse identifier.
- `pre_nuc_id` (`int32`, identifier) and `post_nuc_id` (`int32`, identifier): Presynaptic and postsynaptic nucleus identifiers (`pre_nuc_id > 0` for synapses arising from nucleated neurons inside the `1 mm^3` volume; `pre_nuc_id == -1` for external/unassigned axons).
- `pre_broad_type`, `pre_cell_type`, `pre_visual_area` (`string`) and `pre_axon_proofread` (`bool`): Presynaptic partner annotations (`"external_or_unassigned"` and `False` when `pre_nuc_id == -1`).
- `post_cell_type`, `post_visual_area` (`string`): Postsynaptic target neuron subclass and visual area.
- `branch_id` (`int32`, identifier) and `compartment` (`string`, categorical): Target `1D` branchlet identifier (`joins` `(post_nuc_id, branch_id)` in `branches.parquet`) and canonical compartment (`"AIS"`, `"soma"`, `"basal"`, `"apical_trunk"`, `"apical_oblique"`, or `"apical_tuft"`).
- `spine_vs_shaft` (`string`, categorical in `{"spine", "shaft", "soma", "ais"}`) and `ssa_detail` (`string`, categorical): Postsynaptic ultrastructural target class integrating manual `VORTEX` ground-truth annotations (`"vortex_spine"`, `"vortex_shaft"`, `"vortex_soma"`), CAVE `v1412` deep-learning `synapse_target_structure` calls (`"spine_head"`, `"spine_neck"`, `"spine_other"`, `"shaft"`, `"soma"`, `"ais"`), and perpendicular `3D` skeleton-centerline offset fallback (`"geometric"`).
- `multi_input_spine_group_id` (`int32`, identifier): CAVE `v1412` multi-input spine cluster identifier (`> 0` when two or more distinct boutons innervate the exact same physical dendritic spine; `0` otherwise).
- `cleft_size` (`int32`, in `3D EM voxels` at `[4, 4, 40] nm` = `640 nm^3/voxel`): Segmented postsynaptic density (`PSD`) cleft volume, proportional to physiological AMPA/GABA receptor conductance.
- `soma_distance_um` (`float32`, in `um`): Continuous geodesic path distance $d_{\text{path}}$ from the postsynaptic soma along the `3D` dendritic or `AIS` skeleton tree.
- `branch_pos_um` and `branch_length_um` (`float32`, in `um`): `1D` longitudinal position along `branch_id` measured from `0.0 um` at the proximal parent fork to `branch_length_um` at the distal endpoint.
- `proximal_fork_distance_um`, `distal_fork_distance_um`, `fork_distance_um` (`float32`, in `um`): `1D` cable distance to the proximal parent bifurcation, `1D` cable distance to the distal bifurcation or tip, and the nearer bifurcation distance `fork_distance_um = min(proximal_fork_distance_um, distal_fork_distance_um)`.
- `distal_to_proximal_rank` (`int32`, `0`-based rank in `0..n_syn_on_branch-1`) and `n_syn_on_branch` (`int32`, count): Exact ordinal rank of the synapse along `branch_id` ordered from the most distal synapse (`rank == 0`) inward toward the soma (`rank == n_syn_on_branch - 1`).
- `local_radius_nm` (`float32`, in `nm`) and `perp_shaft_offset_nm` (`float32`, in `nm`): Local dendritic shaft radius $r_{\text{eff}}$ and perpendicular Euclidean offset of the postsynaptic contact outside the shaft cylinder surface.
- `nearest_shaft_syn_branch_dist_um` (`float32`, in `um`): `1D` intra-branchlet cable distance to the nearest dendritic shaft synapse on the same `(post_nuc_id, branch_id)` (`NaN` when zero peer shaft synapses exist on that branchlet).
- `syn_x_um`, `syn_depth_y_um`, `syn_z_um` (`float32`, in `um`): Physical `3D` cortical coordinates of the synaptic cleft centroid.
- `multisynapse_group_id` (`int32`, identifier), `pair_synapse_count` (`int16`, count), `pair_n_distinct_branches` (`int16`, count), `pair_n_distinct_compartments` (`int16`, count): Compound-connection identifiers grouping `N >= 2` distinct physical synapses linking the exact same `(pre_nuc_id, post_nuc_id)` neuron pair (`multisynapse_group_id == 0` for single-contact pairs or `pre_nuc_id == -1`).

### 3.4 `edges.parquet` (Directed Neuron-to-Neuron Connectome & Pairwise Functional Correlations)

- `pre_nuc_id`, `post_nuc_id` (`int32`, identifiers), `pre_broad_type`, `post_broad_type`, `pre_cell_type`, `post_cell_type`, `pre_mtype`, `post_mtype`, `pre_cortical_layer`, `post_cortical_layer`, `pre_visual_area`, `post_visual_area` (`string`), `pre_axon_proofread`, `post_dendrite_proofread` (`bool`): Complete directed edge endpoints and proofreading completeness flags (Gate-2 completeness controls filter `pre_axon_proofread & post_dendrite_proofread`).
- `n_synapses` (`int32`, count), `sum_cleft_size` (`int64`, voxels), `mean_cleft_size` (`float32`, voxels), `max_cleft_size` (`int32`, voxels), `std_cleft_size` (`float32`, voxels), `cv_cleft_size` (`float32`, dimensionless $\sigma / \mu$ across `n_synapses >= 2` contacts): Compound synaptic weight and cleft-size consistency metrics.
- `n_distinct_branches`, `n_distinct_compartments`, `n_syn_ais`, `n_syn_soma`, `n_syn_basal`, `n_syn_apical_trunk`, `n_syn_apical_oblique`, `n_syn_apical_tuft` (`int16`, counts), `frac_spine` (`float32`), `mean_soma_distance_um`, `min_soma_distance_um`, `min_fork_distance_um` (`float32`, in `um`): Subcellular targeting profile for edges onto proofread postsynaptic dendrites.
- `soma_dist_3d_um`, `lateral_dist_xz_um`, `vertical_dy_um` (`float32`, in `um`): `3D` Euclidean soma-to-soma distance, tangential horizontal distance in `(x, z)`, and signed vertical laminar displacement `post_depth_y_um - pre_depth_y_um`.
- `both_2p_matched`, `same_2p_scan` (`bool`): Flags indicating whether the presynaptic neuron and the postsynaptic neuron each carry a `2P` visual response match and whether the presynaptic neuron and the postsynaptic neuron were simultaneously imaged inside the exact same `DANDI:000402` scan.
- `in_vivo_sig_corr`, `in_silico_sig_corr`, `readout_cos_sim` (`float32`, dimensionless in `[-1, 1]`): Ding et al. (`2025`) living `2P` natural-movie signal correlation, Digital Twin foundation-model movie signal correlation, and foundation-model feature-weight cosine similarity.
- `rf_dist_cvt` (`float32`, normalized screen units) and `rf_dist_sta_deg` (`float32`, visual degrees): Pairwise receptive-field center separation from foundation-model readouts and spike-triggered averages.
- `delta_ori_in_vivo_deg`, `delta_ori_digital_twin_deg` (`float32`, in `[0, 90]` `deg`) and `delta_dir_digital_twin_deg` (`float32`, in `[0, 180]` `deg`): Circular orientation and motion-direction tuning differences.
- `movie_corr_zero`, `lag_corr_minus2`, `lag_corr_minus1`, `lag_corr_plus1`, `lag_corr_plus2` (`float32`, dimensionless Pearson $r$), `lead_lag_asymmetry` (`float32`, dimensionless), `peak_lag_ms` (`float32`, in `{-317.4, -158.7, 0.0, +158.7, +317.4}` `ms`): Multi-lag temporal cross-correlations across the `4,999`-frame shared natural-movie stimulus, where positive lag (`lag_corr_plus1`, `lead_lag_asymmetry > 0`) indicates presynaptic activity at frame $t$ predicts postsynaptic activity at frame $t + 1$ (`+158.7 ms` later).
- `live_trace_corr`, `live_beh_partial_corr`, `live_oracle_noise_corr`, `live_corr_running`, `live_corr_stationary`, `live_corr_high_pupil`, `live_corr_low_pupil`, `live_corr_clip_onset`, `live_corr_clip_steady` (`float32`, dimensionless Pearson $r`): Single-trial living `DANDI:000402` co-recorded correlations covering full-trace correlation, locomotion/pupil/saccade-partialed correlation, repeated-Oracle-clip trial-to-trial noise correlation, active running (`|treadmill_cm_s| > 1.0`) versus stationary states, high versus low pupil arousal, and movie-cut surprise onset (`0..0.63 s` post-cut) versus steady viewing.

### 3.5 Living `2P` Time-Series Archives (`2p_scans/*.npz` and `2p_stimuli/*_intervals.parquet`)

Each `2p_scans/ses{S}_scan{K}.npz` archive contains:

- `nuc_ids` (`int32[U]`): Coregistered CAVE `nuc_id` for each column `0..U-1`.
- `timestamps_sec` (`float32[T]`): Scan clock time in seconds (`T = 12,500` frames at `6.30 Hz`, `~158.7 ms/frame`).
- `dff` (`float16[T, U]`): Common-mode-decontaminated, quantile-normalized somatic calcium fluorescence traces preserving negative suppression dips without clipping.
- `deconv` (`float16[T, U]`): Non-negative `AR(1)` deconvolved calcium impulse proxy (`max(0, dff[t] - 0.82 * dff[t-1])`).
- `treadmill_cm_s` (`float32[T]`, in `cm/s`), `pupil_radius` (`float32[T]`, tracked pupil major radius in pixels), `eye_x` and `eye_y` (`float32[T]`, pupil center coordinates), and `eye_speed` (`float32[T]`, angular/pixel eye velocity per second indexing rapid saccades).

## 4. Subcellular and Graph Geometry Null Generators (`tools/geometry_nulls.py`)

Every Track-03 candidate discovery must pass `p < 0.001` (`BH FDR q < 0.005`) against the matched physical geometry null in `neuro/conjectures/03-cortical-connectome/tools/geometry_nulls.py`:

- `permute_intrabranchlet_synapses(synapses_df, mode="rank_shuffle" | "uniform_cable", strata_cols=("post_nuc_id", "branch_id"), seed=42)` and `evaluate_intrabranchlet_null(..., n_draws=1000)`: Permutes `1D` synapse slots strictly within each `(post_nuc_id, branch_id)` (`mode="rank_shuffle"`, testing `1D` directional sequences and `< 15 um` co-tuned cooperativity clusters on fixed spine/shaft sites) or draws uniform `1D` coordinates along each branchlet's exact `branch_length_um` (`mode="uniform_cable"`, testing `< 5.0 um` bifurcation-veto enrichment).
- `peters_rule_3d_spatial_proximity_null(synapses_df, bandwidth_um=25.0, stratify_cols=("pre_cell_type",), n_draws=500, seed=42)` and `evaluate_peters_rule_3d_null(...)`: Reassigns `pre_nuc_id` among actual observed presynaptic boutons of the same presynaptic subclass within a local `25.0 um` `3D` ball weighted by Gaussian `3D` proximity, controlling directly for local axonal and dendritic arbor overlap (Peters' rule).
- `rewire_directed_connectome(edges_df, dist_bin_um=40.0, preserve_cols=("pre_cell_type", "post_cell_type", "pre_visual_area", "post_visual_area"), seed=42)`, `count_typed_triad_motifs(...)`, and `evaluate_rewiring_null(..., n_draws=1000)`: Performs degree-preserving directed edge swaps stratified by `40.0 um` `3D` soma-distance bins, presynaptic and postsynaptic cortical subclasses, and visual areas while rejecting self-loops and duplicate edges.
