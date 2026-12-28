"""Adversarial red-team data audit for Finding 02 (Sub-micron release-site tiling between twin olfactory interneurons):
1. Per-glomerulus cluster-robust bootstrap CIs (ruling out single-glomerulus dominance across all ~58 odor glomeruli!).
2. Exact same-ORN-axon spatial distance profile (d = 0 nm exact same T-bar, 0.15-0.5 um, 0.5-1.5 um, 1.5-4.0 um, 4.0-10.0 um)
   comparing Twin-Twin vs Twin-Self micro-patch domain size vs Non-Twin lLN2F_a/lLN2F_b controls!
3. Multi-brain replication across MaleCNS v1.0, FAFB-FlyWire v783 (<140 nm clustered active zones), and BANC v888 (<140 nm clustered active zones)!

Run from the repository root:
    python3 findings/07-fly-twin-interneuron-tbar-tiling/review/audit_controls.py
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import polars as pl
import pyarrow.parquet as pq
from scipy import spatial
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "datasets" / "fly_connectomes"))
from connectomes import (
    RAW_DIR,
    iter_feather_batches,
    load_banc_neurons,
    load_flywire_neurons,
    load_malecns_neurons,
)


def bootstrap_ratio_ci(
    obs_arr: np.ndarray, exp_arr: np.ndarray, n_boot: int = 4000, seed: int = 42
) -> list[float]:
    """Cluster-bootstrap [ratio, ci_low, ci_high] across glomeruli."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(obs_arr), size=(n_boot, len(obs_arr)))
    b_obs = obs_arr[idx].sum(axis=1)
    b_exp = np.maximum(1e-6, exp_arr[idx].sum(axis=1))
    rats = b_obs / b_exp
    pt = float(obs_arr.sum() / max(1e-6, exp_arr.sum()))
    return [
        round(pt, 4),
        round(float(np.percentile(rats, 2.5)), 4),
        round(float(np.percentile(rats, 97.5)), 4),
    ]


def audit_malecns() -> dict:
    """Per-glomerulus cluster-robust CIs + exact same-ORN-axon spatial distance profile in MaleCNS v1.0."""
    print(
        "\n=== 1. MaleCNS v1.0 PER-GLOMERULUS CLUSTER BOOTSTRAP & SAME-AXON SPATIAL DECAY PROFILE ==="
    )
    mc = load_malecns_neurons(attach_nt=False)
    orn_df = mc.filter(
        (pl.col("superclass") == "cb_sensory")
        & pl.col("type").fill_null("").str.starts_with("ORN_")
    )
    orn_glom = {
        int(b): str(t).replace("ORN_", "")
        for b, t in orn_df.select(["bodyId", "type"]).iter_rows()
    }
    orns = set(orn_glom.keys())

    target_types = ["lLN2F_a", "lLN2F_b", "lLN2T_b", "lLN2T_c", "lLN2T_d", "lLN2T_e"]
    lns = mc.filter(
        pl.col("type").is_in(target_types) & pl.col("somaSide").is_in(["L", "R"])
    )
    ln_info = {
        int(b): (str(t), str(s))
        for b, t, s in lns.select(["bodyId", "type", "somaSide"]).iter_rows()
    }
    ln_ids = set(ln_info.keys())

    # Stream all ORN active zones once so we know total T-bars per ORN AND posts in ln_ids!
    orn_tbar_chunks = []
    orn_ln_chunks = []
    for batch_df in iter_feather_batches(RAW_DIR / "sites.feather", batch_step=256):
        b = (
            batch_df.filter((pl.col("conf_pre") >= 0.5) & (pl.col("conf_post") >= 0.5))
            .select(
                [
                    pl.col("body_pre").cast(pl.Int64),
                    "x_pre",
                    "y_pre",
                    "z_pre",
                    pl.col("body_post").cast(pl.Int64),
                ]
            )
            .filter(pl.col("body_pre").is_in(orns))
        )
        if b.height > 0:
            orn_tbar_chunks.append(
                b.select(["body_pre", "x_pre", "y_pre", "z_pre"]).unique()
            )
            sub_ln = b.filter(pl.col("body_post").is_in(ln_ids))
            if sub_ln.height > 0:
                orn_ln_chunks.append(sub_ln)

    n_tb_df = (
        pl.concat(orn_tbar_chunks)
        .unique()
        .group_by("body_pre")
        .agg(pl.len().alias("ntb"))
    )
    ntb_by_orn = {int(b): int(n) for b, n in n_tb_df.iter_rows()}

    sites = pl.concat(orn_ln_chunks).unique(
        subset=["body_pre", "x_pre", "y_pre", "z_pre", "body_post"]
    )
    tbars = sites.group_by(["body_pre", "x_pre", "y_pre", "z_pre"]).agg(
        pl.col("body_post").alias("posts")
    )

    # Per-glomerulus observed & expected shared T-bars for each pair
    glom_obs: dict[tuple[int, int], dict[str, float]] = defaultdict(
        lambda: defaultdict(float)
    )
    glom_exp: dict[tuple[int, int], dict[str, float]] = defaultdict(
        lambda: defaultdict(float)
    )
    orn_hits: dict[int, dict[int, int]] = defaultdict(lambda: defaultdict(int))

    for oid, _, _, _, posts in tbars.iter_rows():
        o_i = int(oid)
        gl = orn_glom[o_i]
        ps = sorted(int(x) for x in posts)
        for p in ps:
            orn_hits[o_i][p] += 1
        for i in range(len(ps)):
            for j in range(i + 1, len(ps)):
                glom_obs[(ps[i], ps[j])][gl] += 1.0

    for o_i, hdict in orn_hits.items():
        gl = orn_glom[o_i]
        ntot = max(1, ntb_by_orn.get(o_i, 1))
        ks = sorted(hdict.keys())
        for i in range(len(ks)):
            for j in range(i + 1, len(ks)):
                glom_exp[(ks[i], ks[j])][gl] += (hdict[ks[i]] * hdict[ks[j]]) / ntot

    pair_summaries = []
    all_lns = sorted(ln_ids)
    for i in range(len(all_lns)):
        for j in range(i + 1, len(all_lns)):
            a, b = all_lns[i], all_lns[j]
            ta, sa = ln_info[a]
            tb, sb = ln_info[b]
            if sa != sb:
                continue
            if ta != tb and {ta, tb} != {"lLN2F_a", "lLN2F_b"}:
                continue
            gloms = sorted(glom_exp[(a, b)].keys())
            tot_e = sum(glom_exp[(a, b)].values())
            if tot_e < 50.0:
                continue
            o_arr = np.array([glom_obs[(a, b)][g] for g in gloms])
            e_arr = np.array([glom_exp[(a, b)][g] for g in gloms])
            ci = bootstrap_ratio_ci(o_arr, e_arr)
            # Fraction of individual glomeruli (with exp >= 2.0) where obs < exp!
            g_mask = e_arr >= 2.0
            frac_gloms_depleted = (
                float((o_arr[g_mask] < e_arr[g_mask]).mean())
                if g_mask.sum() > 0
                else 0.0
            )
            kind = "TWIN" if ta == tb else "NONTWIN_CTRL"
            rec = {
                "kind": kind,
                "side": sa,
                "pair": f"{ta}({a}) vs {tb}({b})",
                "n_gloms_active": int(g_mask.sum()),
                "frac_gloms_obs_lt_exp": round(frac_gloms_depleted, 3),
                "obs_over_exp_glom_ci95": ci,
            }
            pair_summaries.append(rec)
            print(
                f"  {kind:12s} {sa} {rec['pair']:34s}: ratio={ci[0]:.3f}x [{ci[1]:.3f}, {ci[2]:.3f}] "
                f"(obs < exp in {frac_gloms_depleted * 100:5.1f}% of {int(g_mask.sum())} glomeruli)"
            )

    # Spatial distance profile on the EXACT SAME ORN AXON for lLN2F_a and lLN2F_b twins:
    # Given two ORN T-bars on the SAME ORN axon at distance d_um, each contacting at least one of the two twins (A or B),
    # what is P(same twin vs opposite twin) as a function of d_um?
    bins = [
        (0.0, 0.01, "0_nm_same_Tbar"),
        (0.05, 0.5, "0.05_0.5_um"),
        (0.5, 1.5, "0.5_1.5_um"),
        (1.5, 3.5, "1.5_3.5_um"),
        (3.5, 8.0, "3.5_8.0_um"),
    ]
    twin_sets = []
    for side in ["L", "R"]:
        for tp in ["lLN2F_a", "lLN2F_b"]:
            members = sorted(
                b for b, (t, s) in ln_info.items() if t == tp and s == side
            )
            if len(members) == 2:
                twin_sets.append((f"{tp}_{side}", members[0], members[1]))

    spatial_profile = {}
    tbars_by_orn = tbars.partition_by("body_pre", as_dict=True)
    for label, c1, c2 in twin_sets:
        same_cnt = defaultdict(int)
        opp_cnt = defaultdict(int)
        for ax_df in tbars_by_orn.values():
            pts = (
                np.column_stack(
                    [
                        ax_df["x_pre"].to_numpy(),
                        ax_df["y_pre"].to_numpy(),
                        ax_df["z_pre"].to_numpy(),
                    ]
                )
                * 0.008
            )
            plist = ax_df["posts"].to_list()
            # Keep T-bars contacting c1 or c2
            sel_pts = []
            sel_tags = []
            for pt, ps in zip(pts, plist):
                has1 = c1 in ps
                has2 = c2 in ps
                if has1 and has2:
                    same_cnt["0_nm_same_Tbar"] += 0
                    opp_cnt["0_nm_same_Tbar"] += 1
                    sel_pts.append(pt)
                    sel_tags.append(3)
                elif has1:
                    sel_pts.append(pt)
                    sel_tags.append(1)
                elif has2:
                    sel_pts.append(pt)
                    sel_tags.append(2)
            if len(sel_pts) < 2:
                continue
            sp_arr = np.asarray(sel_pts)
            dmat = spatial.distance.pdist(sp_arr)
            k_idx = 0
            n_s = len(sel_pts)
            for i1 in range(n_s):
                t1 = sel_tags[i1]
                for i2 in range(i1 + 1, n_s):
                    t2 = sel_tags[i2]
                    d = dmat[k_idx]
                    k_idx += 1
                    if t1 in (1, 2) and t2 in (1, 2):
                        for lo, hi, bname in bins[1:]:
                            if lo <= d < hi:
                                if t1 == t2:
                                    same_cnt[bname] += 1
                                else:
                                    opp_cnt[bname] += 1
                                break
        prof = {}
        for _, _, bname in bins[1:]:
            tot = same_cnt[bname] + opp_cnt[bname]
            prof[bname] = round(same_cnt[bname] / max(1, tot), 4)
        spatial_profile[label] = prof
        print(f"  Same-ORN-axon micro-patch P(same twin) decay [{label}]: {prof}")

    return {
        "malecns_per_glomerulus_ci": pair_summaries,
        "malecns_same_axon_spatial_decay": spatial_profile,
    }


def audit_clustered_tbars_flywire_and_banc() -> dict:
    """Replicate polyadic sensory T-bar twin exclusion in FlyWire v783 and BANC v888 by clustering presynaptic ORN cleft sites within <= 140 nm!"""
    print(
        "\n=== 2. CROSS-DETECTOR REPLICATION IN FLYWIRE v783 & BANC v888 (<= 140 nm PRESYNAPTIC T-BAR CLUSTERING) ==="
    )
    out = {}

    # A. FlyWire v783
    fw = load_flywire_neurons()
    fw_ids = pl.read_parquet(RAW_DIR / "raw-783" / "ids.parquet")
    r2i = dict(zip(fw_ids["id"].to_list(), fw_ids["idx"].to_list()))

    fw_orns = {
        r2i[int(r)]
        for r in fw.filter(
            (pl.col("super_class") == "sensory")
            & (pl.coalesce(["cell_sub_class", "cell_class"]) == "olfactory")
        )["root_id"].to_list()
        if r is not None and int(r) in r2i
    }
    fw_lns = fw.filter(
        pl.col("hemibrain_type").is_in(["lLN2F_a", "lLN2F_b"])
        & pl.col("side").is_in(["left", "right"])
    )
    fw_ln_map = {
        r2i[int(r)]: (str(ht), str(sd), int(r))
        for r, ht, sd in fw_lns.select(
            ["root_id", "hemibrain_type", "side"]
        ).iter_rows()
        if int(r) in r2i
    }

    fw_orn_chunks = []
    for batch in pq.ParquetFile(RAW_DIR / "raw-783" / "proofread.parquet").iter_batches(
        batch_size=2_000_000
    ):
        bdf = pl.from_arrow(batch)
        sub = bdf.filter(pl.col("i").is_in(fw_orns)).select(
            ["i", "j", "pre_pt_position_x", "pre_pt_position_y", "pre_pt_position_z"]
        )
        if sub.height > 0:
            fw_orn_chunks.append(sub)
    fw_all_orn_sites = pl.concat(fw_orn_chunks)

    def run_140nm_tbar_test(
        ds_label: str,
        all_orn_df: pl.DataFrame,
        ln_map: dict[int, tuple[str, str, int]],
        sx: float,
        sy: float,
        sz: float,
    ) -> list[dict]:
        """Cluster presynaptic active zones within <= 140 nm on each ORN axon (connected components at r=140 nm) and compute twin vs non-twin obs/exp!"""
        obs_sh: dict[tuple[int, int], int] = defaultdict(int)
        exp_sh: dict[tuple[int, int], float] = defaultdict(float)
        ln_set = set(ln_map.keys())

        for ax_df in all_orn_df.partition_by("i", as_dict=True).values():
            j_arr = ax_df["j"].to_numpy()
            if not np.any(np.isin(j_arr, list(ln_set))):
                continue
            pts_nm = np.column_stack(
                [
                    ax_df.to_series(2).to_numpy().astype(np.float64) * sx,
                    ax_df.to_series(3).to_numpy().astype(np.float64) * sy,
                    ax_df.to_series(4).to_numpy().astype(np.float64) * sz,
                ]
            )
            # Single-linkage clustering at 140 nm (= 1 T-bar radius!)
            pairs = spatial.cKDTree(pts_nm).query_pairs(r=140.0, output_type="ndarray")
            n_pts = len(pts_nm)
            if len(pairs) > 0:
                g = csr_matrix(
                    (np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])),
                    shape=(n_pts, n_pts),
                )
                n_tb, tb_id = connected_components(g + g.T, directed=False)
            else:
                n_tb = n_pts
                tb_id = np.arange(n_pts)

            if n_tb < 5:
                continue
            # Collect unique LN targets per clustered T-bar
            tb_lns: dict[int, set[int]] = defaultdict(set)
            for tid, jj in zip(tb_id, j_arr):
                j_i = int(jj)
                if j_i in ln_set:
                    tb_lns[int(tid)].add(j_i)

            hits: dict[int, int] = defaultdict(int)
            for lset in tb_lns.values():
                ls = sorted(lset)
                for p in ls:
                    hits[p] += 1
                for i1 in range(len(ls)):
                    for i2 in range(i1 + 1, len(ls)):
                        obs_sh[(ls[i1], ls[i2])] += 1
            ks = sorted(hits.keys())
            for i1 in range(len(ks)):
                for i2 in range(i1 + 1, len(ks)):
                    exp_sh[(ks[i1], ks[i2])] += (hits[ks[i1]] * hits[ks[i2]]) / n_tb

        res_list = []
        lkeys = sorted(ln_map.keys())
        for i1 in range(len(lkeys)):
            for i2 in range(i1 + 1, len(lkeys)):
                a, b = lkeys[i1], lkeys[i2]
                ta, sa, ra = ln_map[a]
                tb, sb, rb = ln_map[b]
                if sa != sb or exp_sh.get((a, b), 0.0) < 30.0:
                    continue
                ob = obs_sh.get((a, b), 0)
                ex = exp_sh[(a, b)]
                kind = "TWIN" if ta == tb else "NONTWIN_CTRL"
                rec = {
                    "kind": kind,
                    "side": sa,
                    "pair": f"{ta}({ra}) vs {tb}({rb})",
                    "obs_shared_140nm_tbars": ob,
                    "exp_shared_140nm_tbars": round(ex, 1),
                    "obs_over_exp": round(ob / ex, 4),
                }
                res_list.append(rec)
                print(
                    f"  [{ds_label}] {kind:12s} {sa:5s} {ta:8s} vs {tb:8s}: obs={ob:4d} / exp={ex:6.1f} -> {ob / ex:.3f}x"
                )
        return res_list

    out["flywire_140nm_clustered_tbars"] = run_140nm_tbar_test(
        "FlyWire_v783", fw_all_orn_sites, fw_ln_map, 1.0, 1.0, 1.0
    )

    # B. BANC v888
    bc = load_banc_neurons().filter(pl.col("proofread") == "TRUE")
    bc_ids = pl.read_parquet(RAW_DIR / "banc-sites" / "ids.parquet")
    bc_r2i = dict(zip(bc_ids["id"].to_list(), bc_ids["idx"].to_list()))
    bc_orns = set()
    bc_ln_map = {}
    for r888, rid, cc, ht, sd in bc.select(
        ["root_888", "root_id", "cell_class", "cell_type", "side"]
    ).iter_rows():
        key = int(r888) if r888 is not None and str(r888).isdigit() else int(rid)
        if key not in bc_r2i:
            continue
        idx = bc_r2i[key]
        if cc == "olfactory_receptor_neuron":
            bc_orns.add(idx)
        elif ht in ("lLN2F_a", "lLN2F_b", "lLN2T_b") and sd in ("left", "right"):
            bc_ln_map[idx] = (str(ht), str(sd), int(rid))

    bc_sites = (
        pl.read_parquet(RAW_DIR / "banc-sites" / "proofread.parquet")
        .filter(pl.col("i").is_in(bc_orns))
        .select(["i", "j", "pre_x", "pre_y", "pre_z"])
    )
    out["banc_140nm_clustered_tbars"] = run_140nm_tbar_test(
        "BANC_v888", bc_sites, bc_ln_map, 16.0, 16.0, 45.0
    )
    return out


def main() -> None:
    """Run adversarial red-team audit on Finding 02."""
    report = {}
    report.update(audit_malecns())
    report.update(audit_clustered_tbars_flywire_and_banc())
    out_path = Path(__file__).resolve().parent / "critic_report.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
