# Public Dataset Builders & Schemas

Raw multi-gigabyte connectome and electrophysiology files are never stored in Git. Each folder below builds or downloads one of the four public dataset pillars directly from its upstream `CC-BY-4.0` / `CC0` archive into a gitignored `cache/` or `raw/` directory.

| Dataset Pillar | Findings Covered | Upstream Public Archives | Approx. Disk Footprint | Build / Download Command |
| :--- | :--- | :--- | :--- | :--- |
| **[`patchseq/`](patchseq/SCHEMA.md)** | `01` | DANDI `000636` (Human neurosurgical cortex), `000020` (Mouse `VISp`), `000008` & `000035` (Mouse `MOp`), Allen transcriptomic tables | `~180 MB` (`cache/discovery` + `cache/holdout`) | `python3 datasets/patchseq/build_patchseq_dataset.py` |
| **[`mouse_connectomes/`](mouse_connectomes/SCHEMA.md)** | `02`, `05` (and spine-fraction context for `03`, `04`) | MICrONS `minnie65 v1412` (Google Cloud Storage, BossDB S3 skeletons, Zenodo `16744240`, DANDI `000402`) and Allen `V1DD` ([`V1DD_SCHEMA.md`](mouse_connectomes/V1DD_SCHEMA.md)) | `~3.5 GB` (`cache/discovery`, `cache/holdout`, `bridge/cache`) | `python3 datasets/mouse_connectomes/build_connectome_playground.py && python3 datasets/mouse_connectomes/build_v1dd.py` |
| **[`mouse_organelles/`](mouse_organelles/SCHEMA.md)** | `03`, `04` | MICrONS `Pinky100 v185` 3D segmented mitochondria & chemical synapses (Zenodo `5579388`) + `minnie65 v1412` VORTEX tables | `~350 MB` (`cache/discovery` + `cache/holdout`) | `python3 datasets/mouse_organelles/build_subcellular_caches.py` |
| **[`fly_connectomes/`](fly_connectomes/SCHEMA.md)** | `06`, `07`, `08`, `09` | `MaleCNS v1.0`, `FAFB-FlyWire v783`, `BANC v888`, `MANC v1.0`, `FANC v1816`, and `Hemibrain v1.2` | `~4.4 GB` core (`--extended-sites` adds `~7 GB` for optional 3D `review/audit_controls.py` checks) | `python3 datasets/fly_connectomes/download_fly_connectomes.py` |
