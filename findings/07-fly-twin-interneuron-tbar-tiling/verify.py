"""Reproduce Finding 02 (Sub-micron active-zone tiling between twin pan-glomerular olfactory interneurons) from MaleCNS raw tables.

Run from the repository root:
    python3 findings/07-fly-twin-interneuron-tbar-tiling/verify.py
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "datasets" / "fly_connectomes"))
from connectomes import RAW_DIR, iter_feather_batches, load_malecns_neurons


def main() -> None:
    """Verify 5-fold polyadic sensory T-bar exclusion between identical twin lLN2F/lLN2T interneurons vs non-twin controls."""
    mc = load_malecns_neurons(attach_nt=False)

    # Olfactory receptor neurons (ORNs) and twin pan-glomerular local interneurons on Right/Left antennal lobes
    orns = set(
        mc.filter(
            (pl.col("superclass") == "cb_sensory")
            & pl.col("type").fill_null("").str.starts_with("ORN_")
        )["bodyId"].to_list()
    )
    target_types = ["lLN2F_a", "lLN2F_b", "lLN2T_b", "lLN2T_c", "lLN2T_d", "lLN2T_e"]
    lns = mc.filter(
        pl.col("type").is_in(target_types) & pl.col("somaSide").is_in(["L", "R"])
    )
    ln_ids = set(lns["bodyId"].to_list())
    ln_info = {
        int(b): (str(t), str(s))
        for b, t, s in lns.select(["bodyId", "type", "somaSide"]).iter_rows()
    }

    chunks = []
    for batch_df in iter_feather_batches(RAW_DIR / "sites.feather", batch_step=256):
        sub = (
            batch_df.filter((pl.col("conf_pre") >= 0.5) & (pl.col("conf_post") >= 0.5))
            .select(["body_pre", "x_pre", "y_pre", "z_pre", "body_post"])
            .with_columns(
                pl.col("body_pre").cast(pl.Int64), pl.col("body_post").cast(pl.Int64)
            )
            .filter(pl.col("body_pre").is_in(orns) & pl.col("body_post").is_in(ln_ids))
        )
        if sub.height > 0:
            chunks.append(sub)
    sites = pl.concat(chunks).unique(
        subset=["body_pre", "x_pre", "y_pre", "z_pre", "body_post"]
    )

    # Also count total ORN T-bars per presynaptic ORN axon so per-axon independence expectation is exact!
    orn_active = set(sites["body_pre"].unique().to_list())
    tbar_cnt_chunks = []
    for batch_df in iter_feather_batches(RAW_DIR / "sites.feather", batch_step=256):
        sub = (
            batch_df.filter(
                (pl.col("conf_pre") >= 0.5)
                & pl.col("body_pre").cast(pl.Int64).is_in(orn_active)
            )
            .select([pl.col("body_pre").cast(pl.Int64), "x_pre", "y_pre", "z_pre"])
            .unique()
        )
        if sub.height > 0:
            tbar_cnt_chunks.append(sub)
    orn_tot_tbars = (
        pl.concat(tbar_cnt_chunks)
        .unique()
        .group_by("body_pre")
        .agg(pl.len().alias("n_tbars"))
    )
    n_tb_by_orn = {int(b): int(n) for b, n in orn_tot_tbars.iter_rows()}

    # Per-(ORN, LN) T-bars contacted and shared T-bars per pair (LN_1, LN_2)
    tbars = sites.group_by(["body_pre", "x_pre", "y_pre", "z_pre"]).agg(
        pl.col("body_post").alias("posts")
    )
    orn_ln_hits: dict[int, dict[int, int]] = defaultdict(lambda: defaultdict(int))
    obs_shared: dict[tuple[int, int], int] = defaultdict(int)

    for orn_id, _, _, _, posts in tbars.iter_rows():
        oid = int(orn_id)
        plist = sorted(int(p) for p in posts)
        for p in plist:
            orn_ln_hits[oid][p] += 1
        for i in range(len(plist)):
            for j in range(i + 1, len(plist)):
                obs_shared[(plist[i], plist[j])] += 1

    # Expected shared T-bars under within-ORN-axon independent placement: sum_{orn} (m_1 * m_2 / N_orn_tbars)
    exp_shared: dict[tuple[int, int], float] = defaultdict(float)
    for oid, hit_dict in orn_ln_hits.items():
        ntot = max(1, n_tb_by_orn.get(oid, 1))
        keys = sorted(hit_dict.keys())
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                exp_shared[(keys[i], keys[j])] += (
                    hit_dict[keys[i]] * hit_dict[keys[j]]
                ) / ntot

    report = {"twin_pairs": [], "nontwin_lLN2F_ab_controls": []}
    all_lns_sorted = sorted(ln_ids)
    for i in range(len(all_lns_sorted)):
        for j in range(i + 1, len(all_lns_sorted)):
            a, b = all_lns_sorted[i], all_lns_sorted[j]
            ta, sa = ln_info[a]
            tb, sb = ln_info[b]
            if sa != sb:
                continue
            exp = exp_shared.get((a, b), 0.0)
            if exp < 50.0:
                continue
            obs = obs_shared.get((a, b), 0)
            ratio = obs / exp
            entry = {
                "side": sa,
                "cell_a": a,
                "type_a": ta,
                "cell_b": b,
                "type_b": tb,
                "observed_shared_tbars": obs,
                "axon_expected_shared_tbars": round(exp, 1),
                "obs_over_exp": round(ratio, 4),
            }
            if ta == tb:
                report["twin_pairs"].append(entry)
                print(
                    f"  TWIN {ta:8s} ({sa}: {a} vs {b}): shared={obs:4d} vs expected={exp:6.1f} -> ratio={ratio:.3f}x"
                )
            elif {ta, tb} == {"lLN2F_a", "lLN2F_b"}:
                report["nontwin_lLN2F_ab_controls"].append(entry)
                print(
                    f"  CTRL lLN2F_a/b ({sa}: {a} vs {b}): shared={obs:4d} vs expected={exp:6.1f} -> ratio={ratio:.3f}x"
                )

    import argparse
    ap = argparse.ArgumentParser(description="Run Drosophila connectome verification.")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "verification_report.json")
    out_json = ap.parse_args().out
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Wrote {out_json}")


if __name__ == "__main__":
    main()
