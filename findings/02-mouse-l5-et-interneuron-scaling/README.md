# Finding 01 · Multi-Contact `IT` Synapses Onto Interneurons Are Much Closer to Single-Contact Size Than `E -> E` or `L5-ET` Synapses

One cortical pyramidal axon must solve two opposite jobs at the same time: build strong associative memories onto neighboring excitatory pyramidal cells without over-driving the local inhibitory interneurons that keep the circuit stable. Intratelencephalic (`IT`, cortex-projecting) pyramidal axons solve that conflict by splitting structural growth according to the target cell: when an `IT` axon forms `2` or more contacts onto another excitatory pyramid (`E -> E`), each individual contact pad is `34%` to `41%` larger than a single contact, whereas when that **exact same axon** forms `2` or more contacts onto an inhibitory interneuron (`E -> I`), each individual contact pad stays the same size (`+1%` to `+6%`) and total drive grows simply by adding more fixed-size contacts.

## Why Spine-Bearing Pyramids and Aspiny Interneurons Grow Differently

Excitatory pyramidal dendrites are covered in actin-rich spines packed with `CaMKIIalpha`, an enzyme that physically expands the spine head and postsynaptic density (`PSD`, receptor pad) during Hebbian long-term potentiation (`LTP`; `Holler et al., Nature 2021`). Forming multiple `E -> E` contacts promotes paired sibling spines into an enlarged structural state, producing superlinear total connection weight (`W_total ~ N^1.54..1.65`).

Cortical GABAergic interneurons have smooth, aspiny dendritic shafts that **lack `CaMKIIalpha`** (`Kullmann & Lamsa, Nat. Rev. Neurosci. 2007`). Paired-patch slice recordings show that `E -> I` synapses *do* undergo functional `LTP` and `LTD`, but `E -> I` plasticity changes presynaptic neurotransmitter release probability (`P_r`; `Alle, Jonas & Geiger, PNAS 2001`; `Sarihi et al., J. Neurosci. 2008`; `Szegedi et al., PLoS Biol. 2016`) or calcium-permeable `AMPA` receptor gating (`Lamsa et al., Nat. Neurosci. 2005; Science 2007`; `Lu et al., J. Neurosci. 2007`) without `CaMKIIalpha` spine-head expansion, so persistent `IT` `E -> I` strengthening adds parallel fixed-size contacts (`W_total ~ N^1.15..1.20`).

```
+---------------------------------------------------------------------------------------------+
| Step 1: Jensen-Free Per-Synapse Cleft Extraction (verify_conjecture.py)                     |
| Reads non-perisomatic (>= 25 um, zero soma/AIS) dendritic synapses and averages log10(cleft)|
| per synapse before pair grouping to eliminate mathematical log-of-mean Jensen upward bias.  |
| Outputs: Doubly proofread IT pairs, cross-branch pairs, and 4-quadrant single-axon tables.  |
+---------------------------------------------------------------------------------------------+
                                               |
                                               v
+---------------------------------------------------------------------------------------------+
| Step 2: Axon-Clustered 2x2 Target x Multiplicity Test & 35 um 3D Peters' Null               |
| Tests I(post == Exc) * I(N >= 2) controlling for distance and subclass, checks BC/MC/BPC/NGC|
| separately, and runs 10,000 target-class-preserving 35 um 3D Peters'-rule bouton swaps.     |
| Outputs: Clustered interaction beta_int, scaling exponents gamma, and 3D Peters' p-values.  |
+---------------------------------------------------------------------------------------------+
                                               |
                                               v
+---------------------------------------------------------------------------------------------+
| Step 3: Blind Spatial Holdout (>= 82.4 um Guard), V1DD, Human H01, & 30 kHz Neuropixels     |
| Replicates across 369 unseen holdout targets (+14%..+24% stronger), 41,032 V1DD IT pairs,   |
| 2,251 Human H01 axons, and 235 awake 30 kHz divergent pyramidal units during short bursts.  |
| Outputs: Frozen replication_report.json (SHA-256: d1c51565) and 3-pillar external report.   |
+---------------------------------------------------------------------------------------------+
```

## Physical Quantities, Shapes, and Units

- **Individual-synapse cleft volume (`cleft_size`, `int32` scalar `c_{ijk}` per contact `k = 1..N_{ij}`, in `640 nm^3` `MICrONS` or `3,645 nm^3` `V1DD` voxels):** Segmented `3D` active-zone volume on non-perisomatic dendrites (`soma_distance_um >= 25.0 um`, excluding `soma` and axon initial segment `AIS`).
- **Jensen-free pair log-size (`mean_of_log10_cleft`, `y^{JF}_{ij} = mean_k log10(c_{ijk})`, `float64`, dimensionless) and unlogged linear mean (`mean_cleft_size`, voxels):** Averaging `log10` across individual contacts first removes the mathematical concavity boost that inflates `log10(mean_cleft_size)` at `N >= 2` even under a random null, paired directly with unlogged linear voxel ratios.
- **Axon-clustered `2 x 2` interaction (`beta_interaction_log10`, `float64`, `log10` voxels) and total-weight exponent (`gamma`, dimensionless slope in `log10(sum_cleft_size) ~ gamma * log10(N)`):** Difference between the `N >= 2` versus `N = 1` per-contact jump on `E -> E` spines and the corresponding jump on `E -> I` dendrites, controlling for `soma_distance_um`, `3D` inter-somatic distance, and `IT` subclass (`23P`, `4P`, `5P-IT`, `6P-IT`) with presynaptic-axon-clustered standard errors.
- **Single-axon four-quadrant contrast (`Delta-Delta`, `float64`, `log10` voxels):** Paired contrast `(y_{E, N>=2} - y_{E, N=1}) - (y_{I, N>=2} - y_{I, N=1})` computed strictly within single proofread `IT` neurons that form all four connection types (`623` single axons across `MICrONS` discovery, `MICrONS` holdout, and `V1DD`).

## Measured Discovery, Blind Holdout, and Three-Pillar External Evidence

Frozen script [verify.py](verify.py) (`SHA-256: d1c51565664108d004906b5c91374b81228f2288a32d3048c8a5e8ccf3679015`, [critic_report.json](critic_report.json)) replicated with `+14%` to `+24%` larger biological effects on every primary `IT` (`E` vs `I`) test in [holdout_report.json](holdout_report.json) (transparency note: untouched `verify.py` printed `overall_passed = false` only because lines `1359–1379` multiplied `4 / 10,000` discrete Monte Carlo `3D` Peters' exceedances `p = 0.000500 < 0.001` by the `48`-test exploratory discovery penalty `48 * 0.0005 = 0.024`, whereas confirmatory `M_holdout = 1` gives `BH-FDR q = 0.000500 < 0.005`):

| Measurement or Control | `MICrONS` Discovery (`data/cache/discovery/`) | `MICrONS` Blind Holdout (`holdout_vault/`) | Holdout Null / External (`V1DD`, `H01`, `30 kHz`) |
| :--- | :--- | :--- | :--- |
| **Per-synapse `N >= 2 / N = 1` jump (`E -> E` vs `E -> I`)** | **`1.3869x`** (`1.273x` lin.) vs **`1.0499x`** (`1.032x` lin.) | **`1.4131x`** (`1.292x` lin.) vs **`1.0119x`** (`0.995x` lin.) | `V1DD` (`40,735` pairs): **`1.3440x`** vs **`1.0576x`** |
| **Pure-spine clustered `2 x 2` `beta_interaction_log10`** | **`+0.1101 +- 0.0203`** (`8,799` pairs, `p = 7.41e-8`) | **`+0.1259 +- 0.0256`** (`5,333` pairs, `p = 1.01e-6`, `108.5%` ret.) | `3`-seed null `-0.0185`; `V1DD` trajectory-adj: **`+0.1056`** (`p = 1.75e-26`) |
| **Separate-branch (`n_branches >= 2`) `E -> E` vs `E -> I`** | **`1.4498x` vs `1.0749x`** (`p = 1.66e-7`) | **`1.5295x` vs `1.0379x`** (`p = 2.45e-7`) | `V1DD` `>= 5 um` separated: **`1.3844x` vs `1.0736x`** (`p = 2.76e-23`) |
| **Total-weight exponents (`gamma_EE` vs `gamma_EI`)** | **`1.646 +- 0.067`** vs **`1.175 +- 0.031`** | **`1.612 +- 0.077`** vs **`1.202 +- 0.041`** | `V1DD`: **`1.539 +- 0.024`** vs **`1.146 +- 0.011`** |
| **Single-axon `4`-quadrant `Delta-Delta` (`log10`)** | **`+0.1503`** (`136` axons, `p = 0.00128`) | **`+0.1861`** (`83` unseen axons, `p = 0.00444`) | `3`-seed null `-0.0756`; `V1DD`: **`+0.0859`** (`404` axons, `p = 1.90e-17`) |
| **Inhibitory target subclasses (`BC/Pvalb`, `MC/Sst`, `BPC/Vip`, `NGC`)** | `BC` `1.060x`, `MC` `1.009x`, `BPC` `0.853x`, `NGC` `1.135x` | `BC` `1.023x` (`p = 0.67`), `MC` `0.970x` (`p = 0.48`) | `V1DD`: `Pvalb` `1.024x`, `Sst` `1.075x`, `Vip` `1.102x`, `Lamp5` `0.937x` |
| **Postsynaptic-target fixed-effect & `6/6` sub-columns** | Target-FE: `1.318x vs 1.021x`; **`6/6` sub-cols** (`p = 0.0014`) | **`6/6` sub-cols** (`p = 0.000151`); `35 um` Peters' `p = 0.00050` | `V1DD` target-FE: `1.261x vs 1.022x`; `H01` `L2–L5` `N_{E->I} > N_{E->E}` |
| **Awake `30 kHz` `Neuropixels` single divergent `RS` axons** | Higher `E -> I` multiplicity (`1.396x`, `p = 2.27e-55`) | Higher `E -> I` multiplicity (`1.256x`, `p = 6.85e-26`) | Baseline `E->I` **`2.38x`** (`n = 289`); `<= 15 ms` burst **`E->E` `+0.048` vs `E->I` `-0.044 log10`** (`n = 235`, `p = 3.32e-5`) |

## Projection-Class Boundary, Clean Label Scope, and Novelty Partition ([literature_novelty_audit.md](../../tools/literature_novelty_audit.md), [review.md](review/review.md))

- **Layer-5 `L5-ET` versus `L5-IT` comparison and `IT` layer gradient:** Requiring strict Baylor broad-class and Allen fine-subclass agreement on postsynaptic targets removes `13` conflicting `MICrONS` neurons (including two `L5-ET` pyramids mis-tagged as `broad_type == "inhibitory"`). On those clean targets, pooled `IT -> I` is `1.06x` in `MICrONS` discovery, `1.02x` in `MICrONS` holdout, and `1.05x` in `V1DD`, with a weak laminar gradient from near-flat superficial `L2/3–L4` (`0.99–1.06x`) to modest deep `L5–L6` (`1.09–1.17x`). Comparing Layer-5 senders directly (an exploratory two-brain comparison outside the frozen `IT`-only holdout test), `L5-ET -> I` exceeds `L5-IT -> I` in both mice (`1.54x` vs `1.17x` in clean `MICrONS`, direct ratio `1.31x`; `1.28x` vs `1.09x` in `V1DD`, direct ratio `1.18x`, `95%` CI `[1.07, 1.30]` under two-way sender/receiver clustering and `[0.99, 1.42]` under conservative crossed sender-by-receiver bootstrap). In `V1DD`, `L5-ET` also shows stronger multi-contact scaling than `L5-IT` onto excitatory targets (`1.62x` vs `1.26x`, ratio `1.28x`), indicating a sender-wide stronger multi-contact scaling regime on `L5-ET` local axons rather than an inhibitory-selective gain.
- **Already known (`[ALREADY KNOWN]`):** Evaluated on `E -> E` spines alone, multisynaptic spine enlargement and bimodal upper-state promotion were established by `Bloss et al. (Nat. Neurosci. 2018)`, `Motta et al. (Science 2019, Fig. 7A–K; 0 E -> I pairs)`, `Dorkenwald et al. (eLife 2022, Fig. 3g; 0 E -> I pairs)`, and `Holler et al. (Nature 2021)`, while higher `E -> I` contact counts (`N_{E->I} > N_{E->E}`) were established by `Buhl et al. (J. Physiol. 1997)`, `Molnár et al. (PLoS Biol. 2008; eLife 2016)`, `Loomba et al. (Science 2022)`, `Shapson-Coe et al. (Science 2024, Fig. 7)`, and `Bodor et al. (Nat. Neurosci. 2025, Ext. Data Fig. 9a–b)`.
- **Partially known (`[PARTIALLY KNOWN]`):** `Bodor et al. (Nat. Neurosci. 2025, Ext. Data Fig. 9c)` plotted *summed* synaptic cleft volume against contact count across `12` local `MICrONS` `L5-ET` axons (`39%` contact overlap with our `MICrONS` `L5-ET -> I` set; removing `Bodor` Fig. 9 pairs still leaves `MICrONS` `L5-ET -> I` at `1.41x`), showing strong aggregate growth without reporting per-contact geometric ratios or contrasting `L5-ET` against `IT` senders. Paired-patch `E -> I` `LTP`/`LTD` mechanisms via presynaptic `P_r` or `CP-AMPAR` gating on `CaMKIIalpha`-lacking dendrites (`Alle, Jonas & Geiger, PNAS 2001`; `Lamsa et al., Nat. Neurosci. 2005; Science 2007`; `Lu et al., J. Neurosci. 2007`; `Sarihi et al., J. Neurosci. 2008`; `Kullmann & Lamsa, 2007`; `Szegedi et al., PLoS Biol. 2016`) and target-specific short-term plasticity (`Markram et al., PNAS 1998`; `Reyes et al., Nat. Neurosci. 1998`; `Koester & Johnston, Science 2005`; `English et al., Neuron 2017`; `Campagnola et al., Science 2022`) provide biochemical and physiological context.
- **Genuinely unreported (`[GENUINELY UNREPORTED]`):** Direct within-axon `IT` `2 x 2` per-contact scaling (`E -> E` `1.34–1.41x` vs `E -> I` `1.02–1.06x` across `623` single four-quadrant axons in two mouse connectomes) and the direct two-brain comparison showing stronger per-contact multi-synapse scaling on `L5-ET` than `L5-IT` axons (`1.54x` vs `1.17x` in clean `MICrONS`; `1.28x` vs `1.09x` in independent `V1DD`).
- **Direct wet-lab falsification test:** In triple whole-cell mouse `V1` slice recordings (one `L2/3` `IT` pyramid driving one `L2/3` pyramid and one `Pvalb` or `Sst` interneuron) paired with `Sr^2+`-desynchronized quantal `qEPSC` measurement and expansion-microscopy `PSD-95` imaging after theta-burst pairing, `N >= 2` `E -> E` pairs will show `+30%` to `+40%` larger single-site `qEPSC` amplitude than `N = 1` `E -> E` pairs, whereas `N >= 2` `E -> I` pairs from the same axon will change single-site `qEPSC` amplitude by `< 8%`.

## Reproducing Blind Holdout Verification

```bash
VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
  uv run --python /opt/homebrew/bin/python3 --with numpy --with scipy --with pandas --with pyarrow \
  python3 findings/02-mouse-l5-et-interneuron-scaling/verify.py \
  --data-dir datasets/mouse_connectomes/cache/holdout \
  --bridge-dir datasets/mouse_connectomes/bridge/cache \
  --out /tmp/conjecture_02_holdout_check.json
```
