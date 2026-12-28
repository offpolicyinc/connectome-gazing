# Publication Figure Generators (`figures/`)

Pure-Python SVG figure generators and verified summary JSON tables (`figures/data/*.json`) for all 33 figures across Findings `01`–`09` in [**Open Neuroscience Conjectures**](https://offpolicyinc.com/work/open-neuroscience-conjectures/).

Running [`build_figures.py`](build_figures.py) uses only the Python standard library and writes standalone `.svg` files into `figures/svg/` (gitignored) in under one second:

```bash
python3 figures/build_figures.py
```

| Module | Findings Rendered | Summary JSON Input |
| :--- | :--- | :--- |
| [`human_figures.py`](human_figures.py) | Finding `01` (`Fig. 1–4`: Human vs. Mouse `PVALB` `SCN3B / SCN1B` spike broadening) | `data/findings_mouse_organelles_and_human.json` |
| [`mouse_figures.py`](mouse_figures.py) | Finding `02` (`Fig. 1–4`: `L5-ET` vs. `IT` multi-contact interneuron scaling) and Finding `05` (`Fig. 1–4`: `SST` distal dendrite tapering) | `data/finding01_mouse_it_et.json`, `data/finding02_mouse_sst_taper.json`, plus frozen reports in `findings/02-*` and `findings/05-*` |
| [`organelle_figures.py`](organelle_figures.py) | Finding `03` (`Fig. 1–3`: Interneuron mitochondrial size polarity) and Finding `04` (`Fig. 1–3`: Bouton mitochondria spine vs. shaft scaling) | `data/findings_mouse_organelles_and_human.json` |
| [`fly_figures.py`](fly_figures.py) | Finding `06` (`Fig. 1–5`: Mushroom Body concentric food-to-social rings) and Finding `07` (`Fig. 1–4`: Twin olfactory interneuron T-bar tiling) | `data/findings03_04_drosophila.json` |
| [`fly_figures_05_06.py`](fly_figures_05_06.py) | Finding `08` (`Fig. 1–3`: Sensory `GABA` vs. feedforward `Glutamate` split) and Finding `09` (`Fig. 1–3`: Gnathal `GABA` descending joint clamp) | `data/findings05_06_drosophila.json` |
