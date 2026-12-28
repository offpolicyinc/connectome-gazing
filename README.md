# Open Neuroscience Conjectures

Standalone verification scripts, public-archive dataset builders, adversarial control and literature-review dossiers, and publication figure generators accompanying [**Open Neuroscience Conjectures**](https://offpolicyinc.com/work/open-neuroscience-conjectures/) by Peter Wang and Nico Christie.

Every finding in this repository is computed directly from public 3D electron-microscopy connectomes and single-cell Patch-seq recordings across adult human cortex, mouse visual cortex, and whole adult *Drosophila* brains and ventral nerve cords. Raw multi-gigabyte connectome and electrophysiology archives are never committed to Git; instead, the scripts under [`datasets/`](datasets/) stream or download pinned public releases on demand with checksum verification, while frozen verification reports and precomputed summary tables let anyone inspect the statistical outputs and regenerate all 33 publication SVG figures immediately after cloning.

## Findings

### Human Cortex

- **[`01-human-pvalb-scn3b-spike-width`](findings/01-human-pvalb-scn3b-spike-width/)** — Adult human fast-spiking `PVALB` basket interneurons retain the juvenile sodium-channel auxiliary subunit `SCN3B` (`Nav β3`) that adult mouse `Pvalb` basket cells shut off (`+4.7` to `+5.0 log2` shift in `SCN3B − SCN1B`), and each human cell's `SCN3B − SCN1B` balance predicts broader action-potential half-width and slower repolarization across 280 cells from 99 living surgical patients ([DANDI `000636`](https://dandiarchive.org/dandiset/000636), [`000020`](https://dandiarchive.org/dandiset/000020), [`000008`](https://dandiarchive.org/dandiset/000008), [`000035`](https://dandiarchive.org/dandiset/000035)).

### Mouse Cortex

- **[`02-mouse-l5-et-interneuron-scaling`](findings/02-mouse-l5-et-interneuron-scaling/)** — While intratelencephalic (`IT`) cortical pyramids enlarge multi-contact synapses selectively onto excitatory spines (`+74%`) with near-flat growth onto inhibitory shafts (`+9%`), subcortical-output Layer-5 extratelencephalic (`L5-ET`) pyramids break that split along the same axon and scale multi-contact synapses onto inhibitory interneurons (`+70%`) even more strongly than onto excitatory spines across both [MICrONS `minnie65`](https://www.microns-explorer.org) and [Allen `V1DD`](https://www.microns-explorer.org/v1dd).
- **[`03-mouse-interneuron-mito-polarity`](findings/03-mouse-interneuron-mito-polarity/)** — All four major cortical inhibitory interneuron classes (`Basket`, `Chandelier`, `Bipolar`, `Martinotti`) invert the classic pyramidal organelle layout in [MICrONS `Pinky100`](https://zenodo.org/records/5579388): instead of fusing long tubular mitochondria inside dendrites (`8–9 µm` P90 length in pyramids) and keeping tiny axonal capsules, interneurons break dendritic mitochondria into `~2.5 µm` capsules while stationing `1.8–2.1x` larger mitochondria in their axonal boutons (`p = 2.6 × 10⁻¹³`).
- **[`04-mouse-bouton-mito-spine-scaling`](findings/04-mouse-bouton-mito-spine-scaling/)** — Along individual cortical excitatory axons in [MICrONS `Pinky100`](https://zenodo.org/records/5579388), boutons carrying a parked mitochondrion accompany `+59%` larger postsynaptic clefts onto pyramidal dendritic spines than bare sibling boutons on the same axon, versus only `+17%` onto aspiny inhibitory dendritic shafts, and matching spine-head volume removes nearly all of that target-class gap.
- **[`05-mouse-sst-distal-dendrite-tapering`](findings/05-mouse-sst-distal-dendrite-tapering/)** — As thin pyramidal basal and oblique branches taper away from the cell body across [MICrONS `minnie65`](https://www.microns-explorer.org) and [Allen `V1DD`](https://www.microns-explorer.org/v1dd), excitatory spine synapses and perisomatic basket synapses shrink by `20–36%`, whereas `Somatostatin` (`SST` / Martinotti) inhibitory shaft synapses resist distal tapering (`+1–3%`), raising the local inhibitory-to-excitatory cleft-area ratio along distal tips.

### *Drosophila*

- **[`06-fly-mb-concentric-food-social-rings`](findings/06-fly-mb-concentric-food-social-rings/)** — Across adult *Drosophila* connectomes ([`MaleCNS v1.0`](https://male-cns.janelia.org/), [`FAFB-FlyWire v783`](https://codex.flywire.ai/), [`Hemibrain v1.2`](https://neuprint.janelia.org/)), long-term memory `α/β` Mushroom Body Kenyon cell axons sort radially into concentric inner food-odor and outer pheromone/social-odor rings around the `KCab-c` core (whereas short-term memory `γ` axons scramble odor identity), and individual `PAM04` dopamine teaching arbors selectively weight inner versus outer rings before pooled `MBON` readout.
- **[`07-fly-twin-interneuron-tbar-tiling`](findings/07-fly-twin-interneuron-tbar-tiling/)** — Identical sister copies of pan-glomerular antennal-lobe local interneurons (`lLN2F_a`, `lLN2F_b`, `lLN2T`) share nearly identical glomerular odor weights (`r = 0.96`) and contact the exact same sensory axons across [`MaleCNS`](https://male-cns.janelia.org/), [`FlyWire`](https://codex.flywire.ai/), [`BANC`](https://github.com/jasper-tms/the-BANC-fly-connectome), and [`Hemibrain`](https://neuprint.janelia.org/), yet repel only their identical twin (`5–10x` depletion) at individual `< 0.5 µm` polyadic sensory release sites (`T-bars`) so each twin samples independent vesicle-release fluctuations.
- **[`08-fly-sensory-gaba-glutamate-split`](findings/08-fly-sensory-gaba-glutamate-split/)** — Across five whole-brain and nerve-cord connectomes ([`FlyWire`](https://codex.flywire.ai/), [`BANC`](https://github.com/jasper-tms/the-BANC-fly-connectome), [`MaleCNS`](https://male-cns.janelia.org/), [`MANC`](https://neuprint.janelia.org/), [`FANC`](https://github.com/htem/FANC_auto_recon)), fast inhibition splits sharply by transmitter at sensory entry: `GABA` accounts for `98.5–100.0%` of inhibitory synapses directly onto incoming sensory axon terminals, whereas sensory-driven `Glutamate` (`GluClα`) interneurons send `97.8–99.9%` of their output forward onto central and premotor targets.
- **[`09-fly-descending-gaba-joint-clamp`](findings/09-fly-descending-gaba-joint-clamp/)** — Across four ventral nerve-cord connectomes of both sexes ([`MANC`](https://neuprint.janelia.org/), [`MaleCNS`](https://male-cns.janelia.org/), [`BANC`](https://github.com/jasper-tms/the-BANC-fly-connectome), [`FANC`](https://github.com/htem/FANC_auto_recon)), local premotor interneurons and excitatory `ACh` descending neurons obey Sherringtonian reciprocal selectivity at single leg joints despite `46–49%` `≤ 3 µm` 3D dendritic proximity to the opposing pool, whereas six pan-thoracic gnathal `GABA` descending cell types (`DNg93`, `DNg74a/b`, `DNg108`, `DNg105`, `DNge079`) co-inhibit opposing flexor and extensor motor pools simultaneously across `83–100%` of innervated joints.

## Quickstart

### 1. Instant offline inspection and figure generation (no data download required)

Requires Python `3.12+` (only the Python standard library is needed to check frozen reports and render all 33 publication SVG figures):

```bash
# Audit all 9 frozen verification/holdout JSON reports
python3 run_all_verifiers.py --check-reports

# Render all 33 standalone publication SVG figures into figures/svg/
python3 figures/build_figures.py
```

### 2. Install scientific Python dependencies

Using [`uv`](https://docs.astral.sh/uv/) or `pip`:

```bash
uv sync
# or:
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
```

### 3. Build or download the public datasets and run the verifiers

Each dataset pillar under [`datasets/`](datasets/README.md) streams or downloads directly from public `CC-BY-4.0` / `CC0` archives:

```bash
# Finding 01: Human & Mouse Patch-seq (~180 MB cached from DANDI 000636, 000020, 000008, 000035)
python3 datasets/patchseq/build_patchseq_dataset.py
python3 findings/01-human-pvalb-scn3b-spike-width/verify.py

# Findings 02 & 05: Mouse Cortex MICrONS minnie65 v1412 + Allen V1DD (~3.5 GB cached from GCS, BossDB, Zenodo)
python3 datasets/mouse_connectomes/build_connectome_playground.py
python3 datasets/mouse_connectomes/build_v1dd.py
python3 findings/02-mouse-l5-et-interneuron-scaling/verify.py
python3 findings/05-mouse-sst-distal-dendrite-tapering/verify.py

# Findings 03 & 04: Mouse Cortex Pinky100 + minnie65 Organelles (~350 MB cached from Zenodo 5579388 & GCS)
python3 datasets/mouse_organelles/build_subcellular_caches.py
python3 findings/03-mouse-interneuron-mito-polarity/verify.py
python3 findings/04-mouse-bouton-mito-spine-scaling/verify.py

# Findings 06–09: Adult Drosophila Connectomes (~4.4 GB MD5-verified tables from GCS, Zenodo, GitHub)
python3 datasets/fly_connectomes/download_fly_connectomes.py
python3 findings/06-fly-mb-concentric-food-social-rings/verify.py
python3 findings/07-fly-twin-interneuron-tbar-tiling/verify.py
python3 findings/08-fly-sensory-gaba-glutamate-split/verify.py
python3 findings/09-fly-descending-gaba-joint-clamp/verify.py

# Or run every verifier whose dataset cache is present in one command:
python3 run_all_verifiers.py
```

## Repository Layout

- **[`findings/`](findings/)** — Nine self-contained folders (`01` through `09`, matching the website tabs in exact order), each holding a `README.md`, a standalone `verify.py`, frozen verification/holdout JSON reports, and a `review/` dossier with adversarial control tables, sensitivity checks, and literature-audit query ledgers.
- **[`datasets/`](datasets/README.md)** — Streaming builders, checksum-verified downloaders, shared Polars/NumPy helpers, and `SCHEMA.md` references for the four public data pillars (`patchseq`, `mouse_connectomes`, `mouse_organelles`, `fly_connectomes`).
- **[`figures/`](figures/README.md)** — Pure-Python inline SVG generators (`human_figures.py`, `mouse_figures.py`, `organelle_figures.py`, `fly_figures.py`, `fly_figures_05_06.py`), precomputed verified summary tables (`figures/data/*.json`), and `build_figures.py`.
- **[`falsified/`](falsified/README.md)** — Transparent ledgers of more than 120 candidate hypotheses rejected during discovery, blind holdout evaluation, physical-confound testing, or full-text prior-art audits (~85–90% rejection rate).

## Data Acknowledgments

These findings exist only because experimental consortia, foundations, and public archives spent years reconstructing, proofreading, cell-typing, and releasing their data openly:

- **Human & Mouse Cortical Patch-seq:** **Allen Institute for Brain Science**, human neurosurgical collaborators (Lee, Dalley et al., *Science* 2023; Chartrand et al., *Science* 2023; Gouwens et al., *Cell* 2020), Baylor / Tolias Mouse `MOp` Patch-seq team (Scala et al., *Nature* 2021), and the **DANDI Archive** (`000636`, `000020`, `000008`, `000035`).
- **Mouse Cortical Connectomes & Organelles:** **IARPA MICrONS Consortium** — Baylor College of Medicine, Allen Institute for Brain Science, Princeton University, and Johns Hopkins APL **BossDB / CAVE** (*Nature* 2025; Bodor et al., *Nature Neuroscience* 2025; Schneider-Mizell et al., *Nature* 2025; Elabbady et al., *Nature* 2025; Turner et al., *Cell* 2022 `Pinky100`; `Allen V1DD`), hosted via Google Cloud Storage, BossDB, and Zenodo (`16744240`, `5579388`).
- ***Drosophila* Whole-CNS, Brain & Nerve-Cord Connectomes:** **HHMI Janelia FlyEM**, University of Cambridge, MRC Laboratory of Molecular Biology, and Google Research (`MaleCNS v1.0`, `MANC v1.0`, `Hemibrain v1.2`); the **FlyWire Consortium** — Princeton University, Cambridge, MRC LMB, and community proofreaders (Dorkenwald et al., *Nature* 2024; Schlegel et al., *Nature* 2024; Eckstein et al., *Cell* 2024 `FAFB v783`); and the **Harvard Medical School Lee Lab** and **BANC / FANC Consortia** (Phelps et al., *Cell* 2021; Azevedo et al., *Nature* 2024; Bates et al., 2025 `BANC v888` and `FANC v1816`).

Source datasets retain their original `CC-BY-4.0` / `CC0` open licenses and consortium attributions. All code and analysis notes in this repository are released under the [MIT License](LICENSE).

## Citation

```bibtex
@misc{wang2026conjectures,
  author = {Wang, Peter and Christie, Nico},
  title = {Open Neuroscience Conjectures},
  year = {2026},
  howpublished = {off policy},
  url = {https://offpolicyinc.com/work/open-neuroscience-conjectures/}
}
```
