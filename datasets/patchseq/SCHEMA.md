# Track 06 Patch-seq Whole-Transcriptome Biophysics & 3D Morphology Schema

Whole-cell Patch-seq measures intracellular voltage waveforms (`25` to `50 kHz` current clamp), three-dimensional dendritic and axonal `SWC` reconstructions, and full `~45,000` to `50,281`-gene single-cell `SMART-Seq` transcriptomes inside the **exact same patched neuron**. The Track 06 dataset builder (`data/build_patchseq_dataset.py`) streams six open Mouse and living Human surgical cortex archives, extracts harmonized action-potential kinetics, subthreshold impedance resonance, node-level `3D` `SWC` arbor geometry, nuclear intronic versus mature exonic `log2(CPM + 1)` expression matrices, and `Tripathy et al. (2018)` off-target neuropil contamination scores into two strictly donor-disjoint and animal-disjoint directories (`data/cache/discovery/` and `holdout_vault/`), deleting all temporary raw `.nwb`, `.tar`, and `.RData` buffers immediately so total on-disk cache remains under `0.5 GB`.

```
+---------------------------------------------------------------------------------------------------+
| Stage 1: Global Donor- and Animal-Disjoint Clean-Room Split (build_patchseq_dataset.py)           |
| Canonicalizes every human neurosurgical patient ID across DANDI:000636, 000209, 002018, and L1    |
| and every mouse ID across DANDI:000020, 000008, and 000035 into a 60% discovery / 40% holdout map.|
| Outputs: Strict zero-donor-overlap split assignment stratified by species, cohort, and cell yield.|
+---------------------------------------------------------------------------------------------------+
                                                 |
                                                 v
+---------------------------------------------------------------------------------------------------+
| Stage 2: 25-50 kHz Waveform Biophysics & Node-Level 3D SWC Tree Geometry Extraction               |
| Streams raw DANDI NWB sweeps in memory to compute dV/dt upstroke, downstroke, asymmetry, AHP, and |
| burst kinetics across Tolias MOp (RT + 34 C) & Allen cohorts, and parses 1,344 3D SWC skeletons.  |
| Outputs: Harmonized biophysical (mV, pA, ms, V/s, Hz) and 3D SWC (um, deg, Rall 3/2) cell columns.|
+---------------------------------------------------------------------------------------------------+
                                                 |
                                                 v
+---------------------------------------------------------------------------------------------------+
| Stage 3: Full 45k-50k Gene Exon/Intron Sparse Float16 Matrices & Tripathy Contamination Controls  |
| Converts single-cell SMART-Seq counts to exact log2(CPM + 1) float16 CSR matrices, separates      |
| Mouse nuclear intron pre-mRNA from mature exon mRNA, and scores 6 off-target contamination axes.  |
| Outputs: cells.parquet, expr_human_exon.npz, expr_mouse_exon.npz, expr_mouse_intron.npz, manifest.|
+---------------------------------------------------------------------------------------------------+
```

## 1. Cohorts Integrated and Clean-Room Donor/Animal Split

Human neurosurgical patients frequently contribute cortical slices to multiple Allen Institute Patch-seq studies (`58` shared patients between `DANDI:000636` GABAergic and `DANDI:000209` `L2/3` excitatory; `112` shared patients between `DANDI:000636` and `DANDI:002018`). Splitting cohorts independently would leak patient genetics, surgical anesthesia, age, and tissue quality across discovery and holdout. Instead, `build_patchseq_dataset.py` canonicalizes every human donor (`human::<donor_code>`) across all human cohorts simultaneously and assigns `60%` of patients to `data/cache/discovery/` and `40%` of patients to `holdout_vault/`, stratified by multi-cohort participation and cell count. Every mouse subject (`mouse_aibs::<donor_id>` across Allen `VISp` cohorts; `mouse_tolias::<mouse_code>` across Tolias `MOp` `25 C` and `34 C` cohorts) is likewise assigned strictly `60%` to `data/cache/discovery/` and `40%` to `holdout_vault/`. Once built, `holdout_vault/` is sealed for one-shot evaluation by `@holdout-judge`.

| `cohort` | Dandiset & Primary Reference | Species & Area | Temp (`C`) | Modalities Joined on Same Cell |
| :--- | :--- | :--- | :---: | :--- |
| `human_gaba` | `DANDI:000636` (`Lee, Dalley et al., Science 2023`) | Human surgical temporal/frontal cortex (`GABA`) | `32–34` | `50,281`-gene `SMART-Seq` + `50 kHz` `IPFX`/ZAP chirp + `3D` morph (`140` cells) |
| `human_l1_gaba` | `Chartrand et al., Science 2023` (non-overlapping `L1` cells) | Human surgical `L1` neocortex (`GABA`) | `32–34` | `50,281`-gene `SMART-Seq` + `50 kHz` `IPFX` + `3D` morph |
| `human_exc_l23` | `DANDI:000209` (`Berg et al., Nature 2021`) | Human surgical `MTG` `L2/3 IT` (`Glut`) | `32–34` | `50,281`-gene `SMART-Seq` + `50 kHz` `IPFX`/chirp + `3D` `SWC` morph |
| `human_exc_l26` | `DANDI:002018` (`Dalley et al., Cell Reports 2026`, non-`000209` cells) | Human surgical `L2–L6` (`IT`, `ET`, `NP`, `CT`, `L6b`) | `32–34` | `50 kHz` `IPFX`/ZAP chirp + node-level `3D` `SWC` skeletons (`SEA-AD` supertype mapped; `has_sc_rnaseq = False`) |
| `mouse_visp_gaba` | `DANDI:000020` (`Gouwens et al., Cell 2020`) | Mouse `VISp` (`Pvalb`, `Sst`, `Vip`, `Lamp5`, `Sncg`) | `34` | `45,768`-gene `SMART-Seq` (`exon` + `intron`) + `50 kHz` `IPFX` & waveform PCs |
| `mouse_visp_l23` | `DANDI:000020` (`Berg et al., Nature 2021` + `Dalley 2026` `SWC`s) | Mouse `VISp` `L2/3–L6` (`Glut`) | `34` | `45,768`-gene `SMART-Seq` (`L2/3 IT`) + `50 kHz` `IPFX` + `3D` `SWC` skeletons |
| `mouse_mop_rt` | `DANDI:000008` (`Scala et al., Nature 2021`) | Mouse `MOp` (`IT`, `ET`, `CT`, `NP`, `Pvalb`, `Sst`, `Vip`, `Lamp5`) | `25` | `42,466`-gene `SMART-Seq` (`exon` + `intron`) + streamed `25 kHz` `NWB` waveforms + `3D` morph (`646` cells) |
| `mouse_mop_34c` | `DANDI:000035` (`Scala et al., Nature 2021`) | Mouse `MOp` (`Glut` + `GABA`) | `34` | `42,466`-gene `SMART-Seq` (`exon` + `intron`) + streamed `25 kHz` `NWB` waveforms |

## 2. Directory Layout

Shared read-only gene dictionaries (`data/genes_human.parquet`, `data/genes_mouse.parquet`, `data/orthologs_1to1.parquet`) sit in `data/` and contain zero cell-level measurements. Both `data/cache/discovery/` and `holdout_vault/` contain identical files:

- `manifest.json`: Split cell counts, donor/animal counts per cohort, SHA-256 donor-disjoint audit, and file sizes.
- `cells.parquet`: One row per patched neuron with metadata, `Tripathy 2018` RNA contamination controls, harmonized `25–50 kHz` biophysical measurements, `3D` `SWC` morphological measurements, and integer row index `expr_row` into the species expression matrix (`-1` when `has_sc_rnaseq == False`).
- `expr_human_exon.npz`: `scipy.sparse.csr_matrix` of shape `(N_human_rna_cells, 50281)` in `float16` storing exact `log2(CPM + 1)` across all `50,281` human genes (`genes_human.parquet` row order), plus `cell_ids` array matching `cells.parquet`.
- `expr_mouse_exon.npz`: `scipy.sparse.csr_matrix` of shape `(N_mouse_rna_cells, N_mouse_genes)` in `float16` storing exact exonic `log2(CPM + 1)` across the unified mouse transcriptome (`genes_mouse.parquet` row order), plus `cell_ids`.
- `expr_mouse_intron.npz`: `scipy.sparse.csr_matrix` of shape `(N_mouse_rna_cells, N_mouse_genes)` in `float16` storing nuclear unspliced intronic `log2(CPM_intron + 1)` across `mouse_visp_gaba`, `mouse_mop_rt`, and `mouse_mop_34c`. Because aspirated extracellular neuropil and glial processes contain mature spliced cytoplasmic mRNA (`exon`) rather than nuclear pre-mRNA (`intron`), replicating a gene–biophysics association on `expr_mouse_intron.npz` physically rules out extracellular neuropil aspiration artifacts.

## 3. Column Specifications and Physical Units (`cells.parquet`)

### 3.1 Identifiers, Taxonomy, and Recording Metadata

- `cell_id` (`string`): Globally unique cell key (`<cohort>::<native_id>`).
- `native_id` (`string`), `dandi_nwb_asset_id` (`string`): Original specimen/cell identifier and `DANDI` `NWB` asset UUID (`""` when unavailable).
- `cohort` (`string`), `dandiset` (`string`), `species` (`string` in `{"human", "mouse"}`), `brain_region` (`string`, e.g. `"MTG"`, `"FRO"`, `"VISp"`, `"MOp"`).
- `donor_id` (`string`): Canonical biological patient or animal identifier (primary cluster unit for degrees of freedom and donor fixed effects).
- `sex` (`string` in `{"M", "F", "unknown"}`), `age_numeric` (`float32`, years in human, postnatal days in mouse), `recording_temp_c` (`float32`, degrees Celsius: `25.0` for `mouse_mop_rt`, `33.0–34.0` for physiological cohorts), `culture_condition` (`string`: `"acute"` vs `"culture"` in human surgical slices).
- `broad_class` (`string` in `{"GABA", "Glut"}`), `subclass` (`string`, harmonized across species: `"PVALB"`, `"SST"`, `"VIP"`, `"LAMP5"`, `"SNCG"`, `"PAX6"`, `"L2/3 IT"`, `"L4 IT"`, `"L4/5 IT"`, `"L5 IT"`, `"L6 IT"`, `"L6 IT Car3"`, `"L5 ET"`, `"L5/6 NP"`, `"L6 CT"`, `"L6b"`), `ttype` (`string`, fine transcriptomic cluster / `SEA-AD` supertype), `cross_species_homolog` (`string`, homologous mammalian supertype/subclass label).
- `cortical_layer` (`string`), `soma_depth_um` (`float32`, micrometers below pia), `soma_depth_norm` (`float32`, dimensionless `[0, 1]` pia-to-white-matter depth).
- `has_sc_rnaseq` (`bool`), `has_intron_rnaseq` (`bool`), `expr_row` (`int32`, `0`-based row index into `expr_<species>_exon.npz`; `-1` if `has_sc_rnaseq == False`).

### 3.2 `Tripathy et al. (2018)` Off-Target Contamination and RNA Quality Controls

- `n_genes_detected` (`int32`, count of genes with `log2(CPM + 1) > 0`), `lib_size_raw` (`float64`, total raw exon counts or raw sum where available), `intron_fraction` (`float32`, `intron_counts / (exon_counts + intron_counts)`).
- `contam_astrocyte` (`float32`, `log2(CPM + 1)` mean across `AQP4`, `GFAP`, `SLC1A2`, `SLC1A3`, `ALDH1L1`, `GJA1`, `FGFR3`, `SOX9`).
- `contam_microglia` (`float32`, `log2(CPM + 1)` mean across `C1QA`, `C1QB`, `C1QC`, `CSF1R`, `TYROBP`, `CX3CR1`, `PTPRC`, `AIF1`, `ITGAM`).
- `contam_oligo_opc` (`float32`, `log2(CPM + 1)` mean across `MOG`, `MBP`, `PLP1`, `MOBP`, `MAG`, `CLDN11`, `PDGFRA`, `CSPG4`, `OLIG1`, `OLIG2`).
- `contam_endothelial` (`float32`, `log2(CPM + 1)` mean across `CLDN5`, `FLT1`, `PECAM1`, `VWF`, `FN1`).
- `contam_exc_neuropil` (`float32`, `log2(CPM + 1)` mean across `SLC17A7`, `SLC17A6`, `CAMK2A`, `NRGN`, `SATB2`, `TBR1`; measures excitatory neuropil aspiration when `broad_class == "GABA"`).
- `contam_inh_neuropil` (`float32`, `log2(CPM + 1)` mean across `GAD1`, `GAD2`, `SLC32A1`, `DLX1`, `DLX2`, `LHX6`; measures inhibitory neuropil aspiration when `broad_class == "Glut"`).
- `contam_offtarget_total` (`float32`, sum of the four non-neuronal glial/endothelial scores plus the opposite-neurotransmitter neuropil score).

### 3.3 `25–50 kHz` Intracellular Current-Clamp Biophysics

- `ap_halfwidth_ms` (`float32`, milliseconds `ms`): Action-potential full-width at half-maximum between threshold and peak.
- `upstroke_v_per_s` (`float32`, `V/s` = `mV/ms`): Maximum action-potential rising slope $\max(dV/dt)$.
- `downstroke_v_per_s` (`float32`, positive magnitude in `V/s` = `mV/ms`): Maximum action-potential repolarization speed $|\min(dV/dt)|$.
- `upstroke_downstroke_ratio` (`float32`, dimensionless): Action-potential phase-plane asymmetry `upstroke_v_per_s / downstroke_v_per_s`.
- `ap_threshold_mv` (`float32`, `mV`), `ap_peak_mv` (`float32`, `mV`), `ap_amplitude_mv` (`float32`, `mV`, `ap_peak_mv - ap_threshold_mv`).
- `fast_trough_mv` (`float32`, `mV`), `fast_ahp_depth_mv` (`float32`, `mV`, `ap_threshold_mv - fast_trough_mv`), `medium_ahp_depth_mv` (`float32`, `mV`, `5–30 ms` post-spike hyperpolarization depth below threshold from streamed `NWB` sweeps).
- `v_rest_mv` (`float32`, `mV`), `r_in_mohm` (`float32`, `MOhm`), `tau_m_ms` (`float32`, `ms`), `c_m_pf` (`float32`, `pF`, `1000.0 * tau_m_ms / r_in_mohm`), `rheobase_pa` (`float32`, `pA`), `rheobase_latency_ms` (`float32`, `ms`).
- `sag_ratio` (`float32`, dimensionless hyperpolarizing `I_h` sag fraction `(V_min - V_ss) / (V_min - V_base)`).
- `fi_slope_hz_per_pa` (`float32`, `Hz/pA`), `max_firing_rate_hz` (`float32`, `Hz`), `isi_adaptation_index` (`float32`, dimensionless successive-ISI fractional lengthening), `burst_index` (`float32`, dimensionless initial high-frequency burst ratio).
- `zap_peak_freq_hz` (`float32`, `Hz`, subthreshold ZAP/chirp impedance peak frequency), `zap_3db_cutoff_hz` (`float32`, `Hz`, subthreshold `-3 dB` impedance cutoff frequency), `zap_peak_ratio` (`float32`, dimensionless resonance ratio `|Z_max| / |Z_0.5Hz|`).

### 3.4 `3D` `SWC` Dendritic and Axonal Reconstructions

- `has_3d_morph` (`bool`), `has_raw_swc` (`bool`): Availability flags for `3D` morphological summaries and parsed raw `3D` `SWC` node skeletons.
- `dendrite_total_length_um` (`float32`, `um`), `dendrite_branch_points` (`float32`, count), `dendrite_max_euclid_um` (`float32`, `um`), `dendrite_width_um` (`float32`, `um`), `dendrite_height_um` (`float32`, `um`).
- `apical_total_length_um` (`float32`, `um`), `apical_branch_points` (`float32`, count), `apical_height_um` (`float32`, `um`), `basal_total_length_um` (`float32`, `um`), `basal_branch_points` (`float32`, count), `apical_over_basal_length_ratio` (`float32`, dimensionless).
- `axon_total_length_um` (`float32`, `um`), `axon_branch_points` (`float32`, count), `axon_max_euclid_um` (`float32`, `um`), `axon_max_branch_order` (`float32`, count), `axon_emd_dendrite` (`float32`, Earth Mover's Distance between axonal and dendritic laminar profiles).
- `swc_soma_radius_um` (`float32`, `um`), `swc_dendrite_mean_radius_um` (`float32`, `um`), `swc_rall_32_ratio_median` (`float32`, dimensionless median `(r_{c1}^{3/2} + r_{c2}^{3/2}) / r_p^{3/2}` across dendritic bifurcations), `swc_bifurcation_angle_deg` (`float32`, degrees `deg` in `3D`), `swc_dendrite_tortuosity` (`float32`, dimensionless cable-to-Euclidean branch ratio), `swc_max_strahler_order` (`float32`, count), `swc_apical_tuft_length_frac` (`float32`, fraction of apical cable located in the upper `30%` of apical vertical reach).
