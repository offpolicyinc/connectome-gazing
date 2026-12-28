# Reproducing the Bodor comparison

Run the following commands from neuro/conjectures/03-cortical-connectome with the local data, holdout and bridge caches present. The analysis downloads two public Feather tables from a pinned Allen Institute revision and one public MICrONS metadata table. The analysis checks the SHA-256 digests before using the tables. The analysis writes its outputs under /tmp/bodor-audit and leaves the project data untouched. Use integer or text fields for identifiers because floating-point conversion loses precision.

~~~sh
mkdir -p /tmp/bodor-audit
sed -n '/^```python$/,/^```$/p' findings/01-it-vs-et-interneuron-growth/review/bodor/reproduction.md | sed '1d;$d' > /tmp/bodor-audit/replay.py
uv run --python 3.13 --with pandas==3.1.2 --with pyarrow==27.0.0 --with numpy==2.5.5 python /tmp/bodor-audit/replay.py
~~~

Each connection receives equal weight. A single ratio uses the multi-contact geometric mean divided by the single-contact geometric mean. The two-class comparison divides the ET ratio by the IT ratio. The specificity comparison divides that result for inhibitory targets by the corresponding result for excitatory targets. For the arithmetic column, the analysis first averages raw sizes within each connection and then averages the connection means in each group.

The crossed bootstrap draws senders and receivers independently with replacement, weighting each connection by the product of its sender and receiver counts. The bounds are the 2.5th and 97.5th percentiles over 4,000 attempted draws. A draw without any observations for a required category has no defined contrast and is omitted. The valid_draws column records the denominator. This method can be conservative for sparse crossed data. The specificity table includes a second interval using a two-way cluster sandwich variance and a normal multiplier of 1.96. Neither procedure estimates animal-to-animal variability.

The counts column gives single then multiple connections, first for IT then ET in a comparison. The specificity file lists excitatory targets first and inhibitory targets second. The second comparison in each target class is ET. In overlap.csv each row is one Off Policy contact. Figure9 and Column indicate whether the contact identifier is present in the corresponding table. The suffix _I additionally requires the authors’ inhibitory target label. The union counts distinct IDs. Rows in identity.csv are the 12 Figure 9 axons. The last column counts incoming connections from layer 5 IT or ET senders in the Off Policy inhibitory-target analysis.

```python
"""Rebuild the Bodor comparison with Python, pandas, NumPy and PyArrow from the Track 03 directory."""

import hashlib
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

OUT = Path("/tmp/bodor-audit")
OUT.mkdir(exist_ok=True)
REV = "f3c36486ac9596cdb71b62aef3845a2028e734d8"
KEY = ["sender", "receiver"]
rng = np.random.default_rng(365302)
results = []


def release(which, digest):
    """Return one pinned Allen contact table after verifying the download."""
    name = f"ET_{which}_synapse_table_revision.feather"
    path = OUT / name
    if not path.exists():
        url = f"https://raw.githubusercontent.com/AllenInstitute/ET_connectivity/{REV}/{name}"
        path.write_bytes(urlopen(url, timeout=60).read())
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    df = pd.read_feather(path)
    assert df.synapse_id.is_unique and df["size"].min() > 0
    return df


def pairs(contacts):
    """Return one row per connection with observed count and two measures of contact size."""
    c = contacts.assign(logsize=np.log(contacts["size"].astype(float)))
    return (
        c.groupby(KEY)
        .agg(n=("size", "size"), y=("logsize", "mean"), arithmetic=("size", "mean"))
        .reset_index()
    )


def record(label, group, interaction=False):
    """Return the geometric ratio and save a crossed sender and receiver bootstrap interval."""
    g = group.reset_index(drop=True)
    # Within each sender class the coefficients subtract singles from multis.
    code = (g.n.to_numpy() > 1).astype(int)
    signs = np.array([-1, 1])
    if interaction:
        code += 2 * g.et.to_numpy().astype(int)
        signs = np.array([1, -1, -1, 1])
    i, j = [pd.factorize(g[k])[0] for k in KEY]
    y = g.y.to_numpy()
    counts = np.bincount(code)
    assert len(counts) == len(signs) and min(counts) > 0
    ratio = np.exp(signs @ (np.bincount(code, y) / counts))
    draws = []
    for _ in range(4000):
        wi = np.bincount(rng.integers(i.max() + 1, size=i.max() + 1), minlength=i.max() + 1)
        wj = np.bincount(rng.integers(j.max() + 1, size=j.max() + 1), minlength=j.max() + 1)
        weights = wi[i] * wj[j]
        den = np.bincount(code, weights)
        if den.min() > 0:
            draws.append(np.exp(signs @ (np.bincount(code, weights * y) / den)))
    lo, hi = np.quantile(draws, [0.025, 0.975])
    arithmetic = np.exp(signs @ np.log(np.bincount(code, g.arithmetic) / counts))
    results.append(
        [
            label,
            len(g),
            i.max() + 1,
            j.max() + 1,
            "/".join(map(str, counts)),
            ratio,
            lo,
            hi,
            arithmetic,
            len(draws),
        ]
    )
    return ratio


def microns(split):
    """Return the selected layer 5 inhibitory-target pairs and measured contacts from one region."""
    folder = Path(split)
    cols = [
        "pre_nuc_id",
        "post_nuc_id",
        "pre_cell_type",
        "post_cell_type",
        "pre_axon_proofread",
        "post_dendrite_proofread",
        "n_syn_ais",
        "n_syn_soma",
        "mean_soma_distance_um",
        "post_broad_type",
        "pre_broad_type",
        "n_synapses",
    ]
    e = pd.read_parquet(folder / "edges.parquet", columns=cols)
    e = e[
        e.pre_axon_proofread
        & e.post_dendrite_proofread
        & (e.n_syn_soma == 0)
        & (e.n_syn_ais == 0)
        & (e.mean_soma_distance_um >= 25)
        & (e.pre_broad_type == "excitatory")
        & (e.post_broad_type == "inhibitory")
        & e.pre_cell_type.isin(["5P-ET", "5P-IT"])
    ].copy()
    ax = pd.read_parquet(folder / "presynaptic_neurons.parquet", columns=["nuc_id", "axon_strategy"])
    e["strategy"] = e.pre_nuc_id.map(ax.set_index("nuc_id").axon_strategy)
    e["split"] = folder.name
    e["et"] = e.pre_cell_type == "5P-ET"
    e["target"] = e.post_cell_type
    s = pd.read_parquet(
        folder / "synapses.parquet",
        columns=["pre_nuc_id", "post_nuc_id", "cleft_size", "synapse_id", "soma_distance_um"],
    )
    c = e.merge(s[s.cleft_size > 0], on=["pre_nuc_id", "post_nuc_id"], validate="one_to_many")
    c = c.rename(columns={"pre_nuc_id": "sender", "post_nuc_id": "receiver", "cleft_size": "size"})
    df = pairs(c).merge(
        c[KEY + ["split", "strategy", "et", "target", "n_synapses"]].drop_duplicates(),
        on=KEY,
        validate="one_to_one",
    )
    df["observed"] = df.n
    df["n"] = df.n_synapses
    return df, c


def v1dd():
    """Return V1DD layer 5 pairs after excluding contacts closer than 25 micrometres."""
    v = pd.read_parquet("bridge/cache/v1dd_synapses.parquet")
    c = v[
        v.pre_axon_proofread
        & v.post_dendrite_proofread
        & (v.pre_broad_class == "excitatory")
        & (v.post_broad_class == "inhibitory")
        & v.pre_subclass.isin(["L5 ET", "L5 IT"])
        & (v.soma_distance_um >= 25)
        & (v.cleft_size > 0)
    ].copy()
    c["et"] = c.pre_subclass == "L5 ET"
    c["target"] = c.post_subclass
    c = c.rename(columns={"pre_cell_id": "sender", "post_cell_id": "receiver", "cleft_size": "size"})
    return pairs(c).merge(c[KEY + ["et", "target"]].drop_duplicates(), on=KEY, validate="one_to_one")


ext = release("extended", "a5f1b33208f6b72e252fab3cca41aa80a5ff1f126658386068780feefcbf9b5b")
col = release("Column", "534ebae55b5fe55cec98a68cd35b3eddee51a5b83e3b39ab8ed8d4cdfca54c7c")
both = pd.concat([ext, col], ignore_index=True)
frames, contacts = zip(*(microns(d) for d in ("data/cache/discovery", "holdout_vault")))
m = pd.concat(frames, ignore_index=True)
s = pd.concat(contacts, ignore_index=True)
assert not m.duplicated(KEY).any() and s.synapse_id.is_unique
et = s[s.et].copy()
assert len(et) == 516 and len(m[m.et]) == 264
for label, b in [("Figure9", ext), ("Column", col)]:
    b = b.rename(columns={"pre_pt_root_id": "sender", "post_pt_root_id": "receiver"})
    assert b.groupby(KEY).consensus_class.nunique().max() == 1
    for cls in ["inhibitory", "excitatory"]:
        g = pairs(b[b.consensus_class == cls])
        record(label + " " + cls, g)
        if label == "Figure9":
            g["total"] = g.n * g.arithmetic
            table = g.groupby("n").agg(
                connections=("n", "size"),
                mean_total=("total", "mean"),
                per_contact=("arithmetic", "mean"),
                log_mean=("y", "mean"),
            )
            table["geometric"] = np.exp(table.pop("log_mean"))
            table.to_csv(OUT / (cls + ".csv"))
        if cls == "inhibitory":
            record(label + " two vs one", g[g.n <= 2])
            by = g.groupby(["sender", g.n > 1]).y.mean().unstack().dropna()
            within = np.exp(by[True] - by[False])
            print(label, "within sender", len(within), sum(within > 1), np.exp(np.log(within).mean()))
            within.rename("ratio").to_csv(OUT / (label + "_senders.csv"))

for label, b in [("Figure9", ext), ("Column", col), ("union", both)]:
    x = et.merge(b, on="synapse_id")
    assert (x.size_x == x.size_y).all()
    et[label] = et.synapse_id.isin(b.synapse_id)
    et[label + "_I"] = et.synapse_id.isin(b[b.consensus_class == "inhibitory"].synapse_id)
    seen = et.groupby(KEY)[label].sum()
    marked = m[m.et].merge(seen.reset_index(), on=KEY)
    mask = marked[label] > 0
    print(label, et[label].sum(), et[label + "_I"].sum(), mask.sum(), (marked[label] == marked.n).sum())
    record(label + " overlapping OP pairs", marked[mask])
    record(label + " remaining OP pairs", marked[~mask])
    record(label + " exclude published senders", m[~m.sender.isin(b.pre_nucleus_id)], True)
    if label == "Figure9":
        for key in ["all", "published senders"]:
            selected = marked if key == "all" else marked[marked.sender.isin(b.pre_nucleus_id)]
            print(key, selected.groupby("strategy").size())
        common = marked[(marked[label] == marked.n) & (marked.observed == marked.n)]
        record("Figure9 all counted OP contacts matched", common)
et[
    KEY
    + [
        "synapse_id",
        "split",
        "target",
        "strategy",
        "size",
        "n_synapses",
        "Figure9",
        "Figure9_I",
        "Column",
        "Column_I",
        "union",
        "union_I",
    ]
].to_csv(OUT / "overlap.csv", index=False)

for label, g in [("MICrONS", m), ("V1DD", v1dd())]:
    record(label + " IT", g[~g.et])
    record(label + " ET", g[g.et])
    record(label + " ET vs IT", g, True)
    record(label + " two vs one", g[g.n <= 2], True)
    for name, types in [("basket", ["BC", "Pvalb_BC_ChC"]), ("Martinotti", ["MC", "Sst_MC"])]:
        h = g[g.target.isin(types)]
        record(label + " " + name, h, True)
        record(label + " " + name + " two vs one", h[h.n <= 2], True)
    if label == "MICrONS":
        record("MICrONS fully extended", g[g.strategy == "fully_extended"], True)
        record("MICrONS held out", g[g.split == "holdout_vault"], True)
        record("MICrONS observed contacts", g.assign(n=g.observed), True)
        record(
            "MICrONS observed contacts min 25",
            pairs(s[s.soma_distance_um >= 25]).merge(g[KEY + ["et"]], on=KEY),
            True,
        )
        record("MICrONS aligned labels", g[~g.target.isin(["5P-ET", "5P-IT"])], True)


def direct(label, g):
    """Return the sender-class contrast on inhibitory targets relative to excitatory targets."""
    code = (
        (g.n > 1).to_numpy().astype(int)
        + 2 * g.et.to_numpy().astype(int)
        + 4 * g.inh.to_numpy().astype(int)
    )
    signs = np.array([-1, 1, 1, -1, 1, -1, -1, 1])
    y = g.y.to_numpy()
    i, j = [pd.factorize(g[k])[0] for k in KEY]
    counts = np.bincount(code)
    beta = np.bincount(code, y) / counts
    ratios = np.exp(beta[1::2] - beta[::2])
    draws = []
    for _ in range(4000):
        wi = np.bincount(rng.integers(i.max() + 1, size=i.max() + 1), minlength=i.max() + 1)
        wj = np.bincount(rng.integers(j.max() + 1, size=j.max() + 1), minlength=j.max() + 1)
        w = wi[i] * wj[j]
        den = np.bincount(code, w)
        if den.min() > 0:
            draws.append(np.exp(signs @ (np.bincount(code, w * y) / den)))
    # Each connection contributes one residual to the log contrast.
    influence = (y - beta[code]) * signs[code] / counts[code]
    variance = sum(np.sum(np.bincount(k, influence) ** 2) for k in (i, j)) - influence @ influence
    limits = np.exp(signs @ beta + np.array([-1, 1]) * 1.96 * np.sqrt(variance))
    return [
        label,
        "/".join(map(str, counts)),
        *ratios,
        np.exp(signs @ beta),
        *np.quantile(draws, [0.025, 0.975]),
        len(draws),
        *limits,
    ]


def compare_targets():
    """Return sender contrasts by target including the class-by-target-by-count interaction."""
    rows = []
    for split in ("data/cache/discovery", "holdout_vault"):
        folder = Path(split)
        cols = [
            "pre_nuc_id",
            "post_nuc_id",
            "pre_cell_type",
            "post_cell_type",
            "pre_axon_proofread",
            "post_dendrite_proofread",
            "n_syn_ais",
            "n_syn_soma",
            "mean_soma_distance_um",
            "post_broad_type",
            "pre_broad_type",
            "n_synapses",
            "frac_spine",
        ]
        e = pd.read_parquet(folder / "edges.parquet", columns=cols)
        e = e[
            e.pre_axon_proofread
            & e.post_dendrite_proofread
            & (e.n_syn_soma == 0)
            & (e.n_syn_ais == 0)
            & (e.mean_soma_distance_um >= 25)
            & e.pre_cell_type.isin(["5P-IT", "5P-ET"])
        ]
        c = pd.read_parquet(
            folder / "synapses.parquet", columns=["pre_nuc_id", "post_nuc_id", "cleft_size"]
        )
        c = e.merge(c[c.cleft_size > 0], on=["pre_nuc_id", "post_nuc_id"]).rename(
            columns={"pre_nuc_id": "sender", "post_nuc_id": "receiver", "cleft_size": "size"}
        )
        p = pairs(c).merge(
            c[
                KEY
                + [
                    "pre_cell_type",
                    "pre_broad_type",
                    "post_cell_type",
                    "post_broad_type",
                    "frac_spine",
                    "n_synapses",
                ]
            ].drop_duplicates(),
            on=KEY,
            validate="one_to_one",
        )
        p["n"] = p.n_synapses
        p["et"] = p.pre_cell_type == "5P-ET"
        p["inh"] = p.post_broad_type == "inhibitory"
        rows.append(p)
    g = pd.concat(rows, ignore_index=True)
    select = g.pre_broad_type.eq("excitatory")
    paper = g[select & (g.inh | (g.frac_spine >= 0.999))]
    assert len(paper) == 2591
    good = g.inh & g.post_cell_type.isin(["BC", "MC", "BPC", "NGC"])
    record("both labels agree on I", g[select & good], True)
    record("Bodor ET rescued", g[(select | g.sender.isin(ext.pre_nucleus_id)) & good], True)
    record("exclude Bodor ET receivers", g[select & g.inh & ~g.receiver.isin(ext.pre_nucleus_id)], True)
    record(
        "exclude all Bodor cells as senders or receivers",
        g[select & g.inh & ~g.receiver.isin(both.pre_nucleus_id) & ~g.sender.isin(both.pre_nucleus_id)],
        True,
    )
    print("rescued pairs", g[~select & g.sender.isin(ext.pre_nucleus_id) & good].groupby("sender").size())
    v = pd.read_parquet("bridge/cache/v1dd_synapses.parquet")
    v = v[
        v.pre_axon_proofread
        & v.post_dendrite_proofread
        & v.pre_broad_class.eq("excitatory")
        & v.post_broad_class.isin(["inhibitory", "excitatory"])
        & v.pre_subclass.isin(["L5 ET", "L5 IT"])
        & (v.soma_distance_um >= 25)
        & (v.cleft_size > 0)
    ].copy()
    v["et"] = v.pre_subclass == "L5 ET"
    v["inh"] = v.post_broad_class == "inhibitory"
    v = v.rename(columns={"pre_cell_id": "sender", "post_cell_id": "receiver", "cleft_size": "size"})
    vd = pairs(v).merge(v[KEY + ["et", "inh"]].drop_duplicates(), on=KEY, validate="one_to_one")
    return pd.DataFrame(
        [direct("MICrONS", paper), direct("V1DD", vd), direct("V1DD two vs one", vd[vd.n <= 2])],
        columns=[
            "sample",
            "counts",
            "IT_E",
            "ET_E",
            "IT_I",
            "ET_I",
            "interaction",
            "lower",
            "upper",
            "valid_draws",
            "sandwich_low",
            "sandwich_high",
        ],
    )


meta = OUT / "official.gz"
if not meta.exists():
    url = "https://storage.googleapis.com/mat_dbs/public/minnie65_phase3_v1/v1412/aibs_cell_info_merged.csv.gz"
    meta.write_bytes(urlopen(url, timeout=90).read())
assert (
    hashlib.sha256(meta.read_bytes()).hexdigest()
    == "e28fb2dfdf63bbb450fdd2a77c6193964c96300422453966dc58b028b8880968"
)
info = pd.read_csv(meta, header=None, usecols=[0, 1, 4, 5, 6, 7, 8, 9, 13])
info.columns = [
    "nucleus",
    "root",
    "broad",
    "broad_source",
    "fine",
    "fine_source",
    "morphology",
    "morphology_source",
    "strategy",
]
orig = ext[["pre_nucleus_id", "pre_pt_root_id"]].drop_duplicates()
check = orig.merge(info, left_on="pre_nucleus_id", right_on="nucleus", validate="one_to_one")
check["same_root"] = check.pre_pt_root_id == check.root
check["OP_inhibitory_receiver_pairs"] = (
    check.nucleus.map(m.groupby("receiver").size()).fillna(0).astype(int)
)
check.to_csv(OUT / "identity.csv", index=False)
triples = compare_targets()
triples.to_csv(OUT / "specificity.csv", index=False)
print(triples)
for label, b in [("Figure9", ext), ("union", both)]:
    hit = s[s.synapse_id.isin(b.synapse_id)][KEY].drop_duplicates()
    remaining = m.merge(hit, how="left", indicator=True, on=KEY)
    record(
        label + " excluding shared connections, both classes",
        remaining[remaining._merge == "left_only"],
        True,
    )
    print(label, "all shared pairs by class", remaining[remaining._merge == "both"].groupby("et").size())
for k, h in m[m.strategy == "fully_extended"].groupby("et"):
    record("fully extended ET" if k else "fully extended IT", h)
for label, g in [("MICrONS", m), ("V1DD", v1dd())]:
    common = g.groupby("receiver").et.nunique()
    record(label + " shared receivers", g[g.receiver.isin(common[common == 2].index)], True)
    summary = g.groupby(["receiver", "et", g.n > 1]).y.mean().unstack(["et", "n"]).dropna()
    delta = (summary[True, True] - summary[True, False]) - (summary[False, True] - summary[False, False])
    print(label, "complete targets", len(delta), sum(delta > 0), np.exp(delta.mean()))
    np.exp(delta).rename("ratio").to_csv(OUT / (label + "_matched.csv"))


results = pd.DataFrame(
    results,
    columns=[
        "sample",
        "pairs",
        "senders",
        "receivers",
        "counts",
        "geometric",
        "lower",
        "upper",
        "arithmetic",
        "valid_draws",
    ],
)
results.to_csv(OUT / "estimates.csv", index=False)
print(results.round(3).to_string(index=False))
```
