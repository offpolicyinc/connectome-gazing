"""Reproduce Finding 01 (Mushroom Body concentric food-to-reproductive rings & PAM04 sub-channels) from MaleCNS raw tables.

Run from the repository root:
    python3 findings/06-fly-mb-concentric-food-social-rings/verify.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "datasets" / "fly_connectomes"))
from connectomes import (
    RAW_DIR,
    iter_feather_batches,
    load_malecns_edges,
    load_malecns_neurons,
)

PURE_OLFACTORY_FOOD_GLOMS = {"DM1", "DM4", "DM2", "VM2", "VM3", "DP1m", "VA2", "DM3"}
REPRO_GLOMS = {"DA1", "VA1v", "VA1d", "DL3", "DC3"}


def main() -> None:
    """Verify concentric KCab-s food-vs-reproductive sorting and PAM04 radial sub-channel targeting in MaleCNS."""
    mc = load_malecns_neurons(attach_nt=False)
    edges = load_malecns_edges(min_synapses=1)

    # Identify KCab-s (surface) and KCab-c (core) Kenyon cells on Right and Left hemispheres
    kcs = mc.filter(
        pl.col("type").is_in(["KCab-s", "KCab-c"])
        & pl.col("somaSide").is_in(["L", "R"])
    )
    kc_map = {
        int(b): (str(t), str(s))
        for b, t, s in kcs.select(["bodyId", "type", "somaSide"]).iter_rows()
    }

    # Identify uniglomerular olfactory projection neurons (ALPNs) carrying food vs reproductive glomeruli
    pns = mc.filter((pl.col("class") == "ALPN") & pl.col("type").is_not_null())
    food_pns, repro_pns = set(), set()
    for b, t in pns.select(["bodyId", "type"]).iter_rows():
        # Extract glomerular prefix (e.g., 'DM1_lPN' -> 'DM1', 'DA1_lPN' -> 'DA1')
        glom = str(t).split("_")[0]
        if glom in PURE_OLFACTORY_FOOD_GLOMS:
            food_pns.add(int(b))
        elif glom in REPRO_GLOMS:
            repro_pns.add(int(b))

    # Score each KCab-s cell by calyx food vs reproductive PN input weight
    kc_s_ids = {b for b, (t, _) in kc_map.items() if t == "KCab-s"}
    pn_to_kc = edges.filter(
        pl.col("post_id").is_in(kc_s_ids) & pl.col("pre_id").is_in(food_pns | repro_pns)
    )
    food_w = {int(b): 0 for b in kc_s_ids}
    repro_w = {int(b): 0 for b in kc_s_ids}
    for u, v, w in pn_to_kc.select(["pre_id", "post_id", "weight"]).iter_rows():
        if int(u) in food_pns:
            food_w[int(v)] += int(w)
        else:
            repro_w[int(v)] += int(w)

    # Verify radial sorting onto MBON14 (alpha lobe) & MBON02 (beta lobe) + PAM04 radial targeting
    mbons = mc.filter(
        pl.col("type").is_in(["MBON14", "MBON02"])
        & pl.col("somaSide").is_in(["L", "R"])
    )
    pam04 = mc.filter(
        (pl.col("type") == "PAM04") & pl.col("somaSide").is_in(["L", "R"])
    )
    mbon_ids = set(mbons["bodyId"].to_list())
    pam04_ids = set(pam04["bodyId"].to_list())
    kc_all_ids = set(kc_map.keys())

    mbon_chunks = []
    for batch_df in iter_feather_batches(RAW_DIR / "sites.feather", batch_step=256):
        sub = (
            batch_df.filter((pl.col("conf_pre") >= 0.5) & (pl.col("conf_post") >= 0.5))
            .select(["body_pre", "body_post", "x_pre", "y_pre", "z_pre"])
            .with_columns(
                pl.col("body_pre").cast(pl.Int64), pl.col("body_post").cast(pl.Int64)
            )
            .filter(
                pl.col("body_pre").is_in(kc_all_ids)
                & pl.col("body_post").is_in(mbon_ids)
            )
        )
        if sub.height > 0:
            mbon_chunks.append(sub)
    msites = pl.concat(mbon_chunks).with_columns(
        (pl.col("x_pre") * 0.008).alias("x_um"),
        (pl.col("y_pre") * 0.008).alias("y_um"),
        (pl.col("z_pre") * 0.008).alias("z_um"),
    )

    report = {"mbon_arbors": [], "pam04_radial_spread": {}}
    kc_radial_depth_by_side: dict[str, dict[int, float]] = {"L": {}, "R": {}}

    for mid, mtype, mside in (
        mbons.select(["bodyId", "type", "somaSide"])
        .sort(["type", "somaSide", "bodyId"])
        .iter_rows()
    ):
        sub = msites.filter(pl.col("body_post") == mid)
        if sub.height < 200:
            continue
        # Core centroid from KCab-c contacts onto this exact MBON arbor
        core_pts = (
            sub.filter(
                pl.col("body_pre").map_elements(
                    lambda b: kc_map.get(int(b), ("", ""))[0] == "KCab-c",
                    return_dtype=pl.Boolean,
                )
            )
            .select(["x_um", "y_um", "z_um"])
            .to_numpy()
        )
        surf_df = sub.filter(
            pl.col("body_pre").map_elements(
                lambda b: kc_map.get(int(b), ("", ""))[0] == "KCab-s",
                return_dtype=pl.Boolean,
            )
        )
        if len(core_pts) < 20 or surf_df.height < 100:
            continue
        # Project orthogonal to primary bundle axis (SVD PC1 of core_pts)
        c_mean = core_pts.mean(axis=0)
        _, _, vt = np.linalg.svd(core_pts - c_mean, full_matrices=False)
        axis = vt[0]
        s_pts = surf_df.select(["x_um", "y_um", "z_um"]).to_numpy() - c_mean
        ortho = s_pts - np.outer(s_pts @ axis, axis)
        radii = np.linalg.norm(ortho, axis=1)

        per_kc_r = (
            pl.DataFrame({"kc": surf_df["body_pre"].to_numpy(), "r": radii})
            .group_by("kc")
            .agg(pl.col("r").median().alias("med_r"))
            .sort("med_r")
        )
        if mtype == "MBON02":
            for k_i, rv in per_kc_r.iter_rows():
                kc_radial_depth_by_side[str(mside)][int(k_i)] = float(rv)

        q25 = float(per_kc_r["med_r"].quantile(0.25))
        q75 = float(per_kc_r["med_r"].quantile(0.75))
        inner_kcs = per_kc_r.filter(pl.col("med_r") <= q25)["kc"].to_list()
        outer_kcs = per_kc_r.filter(pl.col("med_r") >= q75)["kc"].to_list()

        in_food = np.mean([food_w[int(k)] for k in inner_kcs])
        in_rep = np.mean([repro_w[int(k)] for k in inner_kcs])
        out_food = np.mean([food_w[int(k)] for k in outer_kcs])
        out_rep = np.mean([repro_w[int(k)] for k in outer_kcs])
        enrichment = (in_food / max(1e-6, in_rep)) / max(
            1e-6, out_food / max(1e-6, out_rep)
        )
        r_corr, p_corr = stats.spearmanr(
            per_kc_r["med_r"].to_numpy(),
            np.array(
                [food_w[int(k)] - repro_w[int(k)] for k in per_kc_r["kc"].to_list()]
            ),
        )
        rec = {
            "mbon_bodyId": int(mid),
            "type": str(mtype),
            "side": str(mside),
            "n_kcabs": per_kc_r.height,
            "inner_food_over_repro": round(float(in_food / max(1e-6, in_rep)), 3),
            "outer_food_over_repro": round(float(out_food / max(1e-6, out_rep)), 3),
            "inner_outer_enrichment": round(float(enrichment), 2),
            "spearman_r": round(float(r_corr), 3),
            "p_value": float(p_corr),
        }
        report["mbon_arbors"].append(rec)
        print(
            f"  {mtype} ({mside}, body={mid}): n_KCab-s={per_kc_r.height}, "
            f"inner_F/R={rec['inner_food_over_repro']:.2f} vs outer_F/R={rec['outer_food_over_repro']:.2f} "
            f"({rec['inner_outer_enrichment']:.2f}x), Spearman r={rec['spearman_r']:.3f} (p={p_corr:.2e})"
        )

    # Check PAM04 -> KCab-s radial targeting heterogeneity across individual PAM04 cells
    pam_edges = edges.filter(
        pl.col("pre_id").is_in(pam04_ids) & pl.col("post_id").is_in(kc_s_ids)
    )
    for side in ["L", "R"]:
        rmap = kc_radial_depth_by_side[side]
        if not rmap:
            continue
        p_side_ids = set(pam04.filter(pl.col("somaSide") == side)["bodyId"].to_list())
        cell_means = []
        for pid in sorted(p_side_ids):
            pe = pam_edges.filter(pl.col("pre_id") == pid)
            vals, wts = [], []
            for k_id, w in pe.select(["post_id", "weight"]).iter_rows():
                if int(k_id) in rmap:
                    vals.append(rmap[int(k_id)])
                    wts.append(float(w))
            if sum(wts) >= 30:
                cell_means.append(
                    (int(pid), float(np.average(vals, weights=wts)), int(sum(wts)))
                )
        if cell_means:
            cell_means.sort(key=lambda x: x[1])
            report["pam04_radial_spread"][side] = [
                {
                    "pam04_bodyId": b,
                    "mean_target_radius_um": round(mr, 2),
                    "synapses": sw,
                }
                for b, mr, sw in cell_means
            ]
            print(
                f"  PAM04 ({side}, n={len(cell_means)} cells): weighted target radius spans "
                f"{cell_means[0][1]:.2f} um (inner-biased {cell_means[0][0]}) -> {cell_means[-1][1]:.2f} um (outer-biased {cell_means[-1][0]})"
            )

    import argparse
    ap = argparse.ArgumentParser(description="Run Drosophila connectome verification.")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "verification_report.json")
    out_json = ap.parse_args().out
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Wrote {out_json}")


if __name__ == "__main__":
    main()
