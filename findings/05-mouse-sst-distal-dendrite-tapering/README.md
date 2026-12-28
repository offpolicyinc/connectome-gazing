# Finding 02 · Distal Excitatory Synapse Shrinkage and Full-Sized Martinotti Inhibition on Thin Dendritic Branches

When an excitatory signal travels out toward the sealed tip of a thin dendritic branch, the thin cable cannot leak current away easily, so local electrical resistance rises sharply. To keep a single input from saturating the branch tip near `0 mV`, neocortical pyramidal neurons shrink excitatory contact pads by `17%` to `21%` toward thin basal and oblique branch tips while keeping somatostatin Martinotti (`MC`, `Sst`) inhibitory contact pads full-sized, raising the local `MC / Excitatory` inhibitory-to-excitatory contact-size ratio by `23%` to `35%`.

## Why Thin Sealed Branches Differ From Thick Main Trunks and Layer 1 Tufts

Along the thick, leaky main apical trunk of hippocampal `CA1` pyramids, `Magee & Cook (Nat. Neurosci. 2000)` found that distal excitatory synapses grow larger so distant inputs can still reach the cell body. Along thin `CA1` side branches (`apical obliques`), `Katz et al. (Neuron 2009)` found the opposite pattern: excitatory synapses shrink toward sealed branch tips so neighboring spines must fire together to trigger a local `NMDA` (N-methyl-D-aspartate) dendritic spike.

Neocortical pyramidal neurons apply `Katz et al. (2009)`'s sealed-tip shrinkage rule across thin `basal` and non-Layer-1 `apical_oblique` branches, while thick `apical_trunk` cables stay flat and long-range Layer 1 `apical_tuft` spines stay large (`Iascone et al., Neuron 2020`). On the exact same thin distal branches, local `NMDA` activity drives `CaMKIIalpha`-dependent inhibitory long-term potentiation (`iLTP`) specifically at `Sst` Martinotti synapses (`Chiu et al., Science 2013; Neuron 2018`; `Udakis et al., Nat. Commun. 2020`), keeping distal Martinotti contact pads full-sized while Basket (`BC`, `Pvalb`) and Neurogliaform (`NGC`, `Lamp5`) inhibitory contact pads shrink.

```
+---------------------------------------------------------------------------------------------+
| Step 1: Within-Neuron Proximal vs Distal Pairing (verify_conjecture.py)                     |
| Compares distal (>= 110 um) against proximal (30..75 um) log10(cleft_size) on the same cell |
| for excitatory spines, Martinotti (MC) shafts, and Basket (BC) contacts.                    |
| Outputs: Paired within-neuron Exc shrinkage, MC stability, and MC/Exc distal ratio gain.    |
+---------------------------------------------------------------------------------------------+
                                               |
                                               v
+---------------------------------------------------------------------------------------------+
| Step 2: Single-Branchlet Tip Order Null & Compartment Controls                              |
| Shuffles synapse order along >= 40 um sealed terminal branches (2,000 draws) and controls   |
| for local shaft radius, pial depth, pure basal arbors, and fixed presynaptic cell classes.  |
| Outputs: Permutation z-scores, BH-FDR q-values, and 4-compartment architecture table.       |
+---------------------------------------------------------------------------------------------+
                                               |
                                               v
+---------------------------------------------------------------------------------------------+
| Step 3: One-Shot Blind Holdout (>= 82.4 um Guard) & Second-Brain V1DD Check                 |
| Runs untouched once on 369 unseen MICrONS holdout neurons (plus 3-seed cleft shuffles) and  |
| checks 1,475 doubly proofread pyramidal neurons in the independent Mouse V1DD connectome.   |
| Outputs: Frozen replication_report.json (SHA-256: 9e7005e5) and external validation JSON.   |
+---------------------------------------------------------------------------------------------+
```

## Physical Quantities, Shapes, and Units

- **Postsynaptic density cleft volume (`cleft_size`, `int32` vector of shape `(N_syn,)`, in 3D electron-microscopy voxels):** Volume of the segmented synaptic cleft (`1 voxel = 4 x 4 x 40 nm^3 = 640 nm^3` in `MICrONS` `v1412`; `9 x 9 x 45 nm^3 = 3,645 nm^3` in `V1DD` `v742`), which scales linearly with postsynaptic density (`PSD`) receptor area and unitary `AMPA` or `GABA_A` conductance (`Holler et al., Nature 2021`).
- **Cable path distance from the cell body (`soma_distance_um`, `float32`, micrometers `um`) and shaft radius (`local_radius_nm`, `float32`, nanometers `nm`):** Geodesic `1D` distance traced along the `3D` dendritic skeleton from the postsynaptic nucleus to each synapse (`3D` radial distance in `V1DD`), paired with local dendritic cylinder radius and pial depth (`syn_depth_y_um`, `um`).
- **Within-neuron distal-over-proximal fold change (`10 ** delta_log10`, dimensionless) and `MC / Exc` shunt gain (`10 ** (delta_log10_MC - delta_log10_Exc)`, dimensionless):** Geometric contact-size ratio between distal (`>= 110 um`, or `>= 100 um` on pure `basal` arbors; `>= 130 um` in `V1DD`) and proximal (`30..75 um`; `35..80 um` in `V1DD`) zones on the same pyramidal neuron (`>= 2` contacts per zone).
- **Normalized terminal branchlet position (`u_rel = branch_pos_um / branch_length_um`, `float64` in `[0.0, 1.0]`):** Fractional position from the last branch fork (`0.0`) to the sealed dendritic tip (`1.0`) along unbranched terminal segments `>= 40.0 um` long.

## Measured Discovery, Blind Holdout, and Second-Brain (`V1DD`) Evidence

Frozen script [verify.py](verify.py) (`SHA-256: 9e7005e5f02b3261120b56c48a3ffbce74f7c481882fd675107e36b0f9e92139`, [critic_report.json](critic_report.json)) passed one-shot blind holdout verification untouched (`overall_passed = True`) in [holdout_report.json](holdout_report.json):

| Measurement or Control | `MICrONS` Discovery (`data/cache/discovery/`) | `MICrONS` Blind Holdout (`holdout_vault/`) | Holdout Null / External Brain (`V1DD` & `H01`) |
| :--- | :--- | :--- | :--- |
| **Excitatory spine distal vs proximal** (all nucleated) | **`0.7714x`** (`n = 468`, `p = 1.75e-28`) | **`0.7886x`** (`n = 307`, `p = 3.20e-14`) | `3`-seed cleft-shuffle null: `0.9668x` (`0/3` pass) |
| **Excitatory spine distal vs proximal** (`100%` doubly proofread) | **`0.8452x`** (`n = 261`, `p = 0.000657`) | **`0.8289x`** (`n = 137`, `p = 0.00620`) | `V1DD` doubly proofread: **`0.8263x`** (`n = 2,129`, `p = 1.64e-16`) |
| **Pure `basal` doubly proofread Exc shrinkage** (`>= 100` vs `30..75 um`) | **`0.7035x`** (`n = 183`, `p = 1.55e-9`) | **`0.7927x`** (`n = 115`, `p = 0.000855`) | `basal` + radius & depth OLS: **`0.8274x`** (`n = 176`, `p = 0.00794`) |
| **Fixed `(post_cell x pre_subclass)` doubly proofread Exc** | **`0.7216x`** (`n = 188`, `p = 1.34e-6`) | Pure basal holdout `MC/Exc`: **`1.3545x`** (`p = 0.00595`) | `V1DD` fixed-afferent Exc: **`0.7650x`** (`n = 285`, `p = 4.59e-8`) |
| **Martinotti (`MC` / `Sst`) distal vs proximal** (`100%` doubly proofread) | **`0.9988x`** (`n = 224`, `p = 0.970`, flat) | **`1.0779x`** (`n = 128`, `p = 0.142`, flat) | `V1DD` `Sst_MC`: **`1.0553x`** (`n = 4,224`, `p = 1.14e-11`, vs `Pvalb` `0.908x`) |
| **Within-neuron `MC / Exc` distal ratio gain** (`100%` doubly proofread) | **`1.2312x`** (`n = 165`, `p = 0.00314`; all-nuc `1.2657x`) | **`1.3480x`** (`n = 81`, `p = 0.00286`; all-nuc `1.2370x`) | `V1DD` doubly proofread: **`1.3113x`** (`n = 1,475`, `p = 5.95e-18`, `5/5` classes) |
| **Single `>= 40 um` terminal branchlet slope** (`u_rel` vs `log10(cleft)`) | **`r = -0.1155`** (`5,418` branches, `z = -12.95`) | **`r = -0.1161`** (`3,533` branches, `z = -11.14`, `q = 5.0e-4`) | `3`-seed null `r = -0.00017`; `8/8` holdout sub-cols (`p = 5.5e-5`) |

## Four-Compartment Architecture and Cell-Class Boundaries

Splitting `MICrONS` discovery `apical_oblique` branches at the Layer 1 / Layer 2/3 border (`syn_depth_y_um < 415.8 um`) shows exactly which dendritic cables shrink excitatory synapses and which do not:

| Dendritic Compartment (`MICrONS` Discovery) | Doubly Proofread Exc (`>= 100` vs `30..75 um`) | All Proofread Spines (`>= 40 um` Terminal `r`) | Doubly Proofread `MC` Median `PSD` | Physical Role |
| :--- | :--- | :--- | :--- | :--- |
| **`basal` branches** | **`0.7874x`** (`n = 295` cells, `p = 5.81e-5`) | **`0.7985x`** (`r = -0.0833`, `8,753` branches) | `2,588` voxels (`MC/Exc` **`1.184x`**) | Thin local branches shrink distal spines to prevent tip saturation. |
| **Non-`L1` `apical_oblique` branches** | **`0.7886x`** at `>= 125 um` (`0.895x` at `>= 100 um`) | **`0.8087x`** (`r = -0.0852`, `2,617` branches) | `2,786` voxels (`MC/Exc` **`1.251x`**) | Thin local side branches follow the same `~0.80x` shrinkage rule. |
| **`L1` `apical_tuft` branches** (`< 415.8 um` depth) | **`1.0296x` flat** (`1.304x` larger than distal basal) | `0.9421x` (`1.210x` larger than distal basal) | **`2,918` voxels** (peak `MC` size) | Matches `Iascone et al. (2020)`: large `L1` feedback spines meet peak `MC` inhibition. |
| **`apical_trunk` & `6P-CT` pyramids** | `apical_trunk` **`1.0915x` flat** (`p = 0.638`) | `trunk` `r = -0.0085`; `6P-CT` `r = -0.0069` | `2,716` voxels | Thick main trunks and `L4`-ending `6P-CT` pyramids do not taper. |

## What Is Prior Art Versus Genuinely New ([literature_novelty_audit.md](../../tools/literature_novelty_audit.md))

- **Already known (`[ALREADY KNOWN]`):** Neocortical pyramids lack upward `Magee & Cook` conductance scaling (`Williams & Stuart, Science 2002; J. Physiol. 2003`; `Nevian et al., Nat. Neurosci. 2007`; `Konur et al., 2003`; `Ballesteros-Yáñez et al., 2006`; `Arellano et al., 2007`; `Benavides-Piccione et al., 2013`; `Pedigo et al., bioRxiv Feb 20, 2026`), and fast-spiking Basket (`BC`/`Pvalb`) `GABA` active zones shrink with shaft circumference away from the soma (`Kubota & Kawaguchi, J. Neurosci. 2000`; `Kubota et al., eLife 2015`, `Tables 2–3` & `Fig. 10B`).
- **Partially known (`[PARTIALLY KNOWN]`):** `Katz et al. (Neuron 2009)` (`Menon et al., 2013`; `Bloss et al., Nat. Neurosci. 2018`) discovered sealed-tip excitatory `PSD` shrinkage on `CA1` thin obliques, while `Kubota et al. (Cereb. Cortex 2007; eLife 2015 Fig. 10J)` noted Martinotti terminals as a local exception to shaft-circumference scaling and `Chiu et al. (Science 2013; Neuron 2018)` plus `Udakis et al. (Nat. Commun. 2020)` uncovered `CaMKIIalpha`-dependent `SST -> dendrite` `iLTP`.
- **Genuinely unreported (`[GENUINELY UNREPORTED]`):** Whole-arbor within-neuron `MC`/`Sst_MC` radial `PSD` stability or growth (`1.078x` holdout, `1.055x` `V1DD`) contrasted against `Pvalb_BC` (`0.908x`) and `Lamp5_NGC` (`0.874x`) shrinkage on the same pyramidal trees, the `+23%` to `+35%` distal `MC / Excitatory` unitary `PSD` ratio gain (`1.348x` holdout, `1.311x` `V1DD`), and the contrast with `Human H01` synapse-count density where distal `I / E` *counts* drop `0.777x` (`79` human `SWC` trees) — proving an active-zone **size** law rather than a synapse-count law.
- **Direct wet-lab falsification test:** Under tetrodotoxin (`TTX`) in mouse `V1` slices, pairing two-photon single-spine `MNI-glutamate` uncaging with adjacent shaft `RuBi-GABA` uncaging at `45 um` versus `135 um` along one `>= 80 um` terminal basal branch will show `-20%` smaller cable-corrected unitary `AMPA` conductance alongside unchanged unitary `Sst` `GABA_A` conductance, doubling the distal spine count required to ignite an `NMDA` plateau during single-bouton `GABA` uncaging.

## Reproducing Blind Holdout Verification

```bash
VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
  uv run --python /opt/homebrew/bin/python3 --with numpy --with scipy --with pandas --with pyarrow \
  python3 findings/05-mouse-sst-distal-dendrite-tapering/verify.py \
  --data-dir datasets/mouse_connectomes/cache/holdout \
  --bridge-dir datasets/mouse_connectomes/bridge/cache \
  --out /tmp/conjecture_01_holdout_check.json
```
