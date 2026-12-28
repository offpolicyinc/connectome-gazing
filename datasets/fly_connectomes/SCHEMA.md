# *Drosophila* Multi-Connectome Schema (`datasets/fly_connectomes/`)

Uniform raw tables and Polars loaders ([`connectomes.py`](connectomes.py)) across six public adult *Drosophila melanogaster* connectomes used in Findings `06`–`09`.

## Core Tables (`download_fly_connectomes.py`)

Running `python3 datasets/fly_connectomes/download_fly_connectomes.py` downloads and MD5-verifies the ten flat files required by all four primary `verify.py` scripts (`~4.4 GB` total):

| Local File (`raw/`) | Connectome Release | Contents | MD5 Digest |
| :--- | :--- | :--- | :--- |
| `body-annotations-male-cns-v1.0-minconf-0.5.feather` | **MaleCNS v1.0** (Whole male CNS) | 166,606 traced body IDs, cell types, superclasses, soma sides, cross-connectome type mappings | `50a7718770c57220f160ba4f431ab89e` |
| `weights.feather` | **MaleCNS v1.0** | Directed neuron-to-neuron synapse counts (`minconf >= 0.5`, traced only) | `6601d4ad0afa99fd03eb087965ef2423` |
| `sites.feather` | **MaleCNS v1.0** | 8 nm 3D presynaptic T-bar and postsynaptic partner coordinates (`2.8 GB`) | `f5bc1c5ce34a01b68956414b530edda8` |
| `banc.feather` | **BANC v888** (Whole female CNS) | Neuron metadata, cell types, predicted neurotransmitters, proofreading flags | `623cab0026fcbfcaf627fdaaf9e9fb1d` |
| `synapses_v3_human_readable_sizethresh3_connectioncounts_countthresh3.parquet` | **BANC v888** | Directed neuron-to-neuron synapse counts (`count >= 3`) | `6d241f99fc4a7c0f9e6684bec6f26aaf` |
| `annotations.tsv` | **FAFB-FlyWire v783** (Whole female brain) | 139,255 proofread neuron types, classes, neurotransmitters, and `known_nt` ground truth | `fd4fcb205256ca2f80a2eca3a0cc5d87` |
| `fafb.feather` | **FAFB-FlyWire v783** | Neuropil-resolved directed synapse counts and neurotransmitter probabilities (Zenodo `10676866`) | `f48f972d262323a102aed49af1396b8a` |
| `manc-v1.0-neuron-properties.feather` | **MANC v1.0** (Male VNC) | Ventral nerve-cord cell types, motor-pool targets, soma sides, neurotransmitter predictions | `f4673117559cc727e1befcb022b6a143` |
| `traced-connections.csv` | **MANC v1.0** | Directed neuron-to-neuron synapse counts across the male ventral nerve cord | `c543dc9a0c367d9f7c88901d892d78a0` |
| `hemi.tar.gz` | **Hemibrain v1.2** (Female central brain) | `traced-neurons.csv` and `traced-total-connections.csv` streamed directly from `.tar.gz` | `ec1e076d15442f368fa5978b00f4a61c` |

## Extended 3D Site Tables (`--extended-sites`)

Passing `--extended-sites` to `download_fly_connectomes.py` additionally downloads **FANC v1816** (`fanc/neuron_information.parquet`, `fanc/synapses_nov2022_human_readable_connectioncounts_countthresh3.parquet`, `fanc/cell_ids_v2.parquet`, `fanc/peripheral_nerves.parquet`), **MANC v1.0** 3D synapse coordinates (`manc-sites.feather`), and 3D synapse coordinate tables for **BANC v888** (`banc-sites/proofread.parquet`) and **FlyWire v783** (`raw-783/proofread.parquet`), which are used by the secondary cross-brain `review/audit_controls.py` scripts.

You can point `connectomes.py` and all *Drosophila* verifiers at an existing raw directory without moving files by setting `FLY_RAW_DIR=/path/to/raw`.
