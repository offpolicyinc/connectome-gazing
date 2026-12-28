"""Adversarial red-team data audit for Finding 01 (Mushroom Body concentric valence rings):
1. Remove non-olfactory hygrosensory glomeruli (VP1d, VP4) -> strict pure-olfactory food vs pheromone/reproductive glomeruli!
2. Test unmerged KCab-m (middle ring) vs KCab-s (outer surface rim) AND strictly WITHIN pure KCab-s alone and pure KCab-m alone
   in BOTH Hemibrain v1.2 and FAFB-FlyWire v783 (where KCab-c, KCab-m, and KCab-s are separately typed by Li et al. 2020)!
3. Regress out FULL nonlinear + radial 3D calyx position (x, y, z, r_calyx, x^2, y^2, z^2) in MaleCNS and FlyWire to test whether
   lobe radial sorting exceeds radially symmetric center-vs-periphery calyx organization!
4. Quantify PAM04 (PAM04_a vs PAM04_b / individual cells) food-vs-reproductive valence selectivity under realistic 2.0 um 3D dopamine volume-transmission blur (Takemura et al. 2017)!

Run from the repository root:
    python3 findings/06-fly-mb-concentric-food-social-rings/review/audit_controls.py
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import polars as pl
import pyarrow.parquet as pq
from scipy import spatial, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "datasets" / "fly_connectomes"))
from connectomes import (
    RAW_DIR,
    iter_feather_batches,
    load_flywire_edges,
    load_flywire_neurons,
    load_hemibrain_tables,
    load_malecns_edges,
    load_malecns_neurons,
)

# Strict PURE OLFACTORY food glomeruli (excluding hygrosensory sacculus VP1d & VP4 per Marin et al. 2020 / Thornton-Kolbe et al. 2025!)
PURE_FOOD_GLOMS = {"DM1", "DM4", "DM2", "VM2", "VM3", "DP1m", "VA2", "DM3"}
PURE_REPRO_GLOMS = {"DA1", "VA1v", "VA1d", "DL3", "DC3"}


def test_hemibrain_subtype_decomposition() -> dict:
    """Test whether pure-olfactory Food/Repro ratio shifts across KCab-c -> KCab-m -> KCab-s in Hemibrain v1.2."""
    print(
        "\n=== 1. HEMIBRAIN v1.2 UNMERGED SUBTYPE CHECK (KCab-c vs KCab-m vs KCab-s, Pure Olfactory Only) ==="
    )
    hb_n, hb_e = load_hemibrain_tables()
    food_pns, repro_pns = set(), set()
    for bid, tp in (
        hb_n.filter(pl.col("type").is_not_null()).select(["bodyId", "type"]).iter_rows()
    ):
        t = str(tp)
        if "PN" not in t:
            continue
        g = t.split("_")[0]
        if g in PURE_FOOD_GLOMS:
            food_pns.add(int(bid))
        elif g in PURE_REPRO_GLOMS:
            repro_pns.add(int(bid))

    kcs = hb_n.filter(pl.col("type").is_in(["KCab-c", "KCab-m", "KCab-s", "KCab-p"]))
    kc_ids = set(kcs["bodyId"].to_list())
    fw_map, rw_map = defaultdict(int), defaultdict(int)
    for u, v, w in (
        hb_e.filter(
            pl.col("post_id").is_in(kc_ids)
            & pl.col("pre_id").is_in(food_pns | repro_pns)
        )
        .select(["pre_id", "post_id", "weight"])
        .iter_rows()
    ):
        if int(u) in food_pns:
            fw_map[int(v)] += int(w)
        else:
            rw_map[int(v)] += int(w)

    out = {}
    for ktype in ["KCab-c", "KCab-m", "KCab-s", "KCab-p"]:
        ids = kcs.filter(pl.col("type") == ktype)["bodyId"].to_list()
        mf = float(np.mean([fw_map[int(i)] for i in ids]))
        mr = float(np.mean([rw_map[int(i)] for i in ids]))
        ratio = mf / max(1e-6, mr)
        out[ktype] = {
            "n_cells": len(ids),
            "mean_pure_food_syn": round(mf, 2),
            "mean_pure_repro_syn": round(mr, 2),
            "food_over_repro": round(ratio, 3),
        }
        print(
            f"  Hemibrain {ktype:8s} (n={len(ids):3d}): Food={mf:5.2f} | Repro={mr:5.2f} | Food/Repro = {ratio:.3f}x"
        )

    # Also check PAM04 subtypes (PAM04_a vs PAM04_b) -> KCab-c / KCab-m / KCab-s AND -> Food-vs-Repro weighted KCs!
    pam04 = hb_n.filter(pl.col("type").fill_null("").str.starts_with("PAM04"))
    pam_rows = []
    for pid, ptype, pinst in pam04.select(["bodyId", "type", "instance"]).iter_rows():
        pe = hb_e.filter((pl.col("pre_id") == pid) & pl.col("post_id").is_in(kc_ids))
        f_num, r_num, tot_w = 0.0, 0.0, 0.0
        by_kt = defaultdict(float)
        kt_lookup = {
            int(b): str(t) for b, t in kcs.select(["bodyId", "type"]).iter_rows()
        }
        for kid, w in pe.select(["post_id", "weight"]).iter_rows():
            ki, wf = int(kid), float(w)
            f_num += wf * fw_map[ki]
            r_num += wf * rw_map[ki]
            tot_w += wf
            by_kt[kt_lookup[ki]] += wf
        if tot_w >= 30:
            pam_rows.append(
                {
                    "bodyId": int(pid),
                    "type": str(ptype),
                    "instance": str(pinst),
                    "tot_kc_syn": int(tot_w),
                    "kcabs_share": round(by_kt["KCab-s"] / tot_w, 3),
                    "kcabm_share": round(by_kt["KCab-m"] / tot_w, 3),
                    "target_food_over_repro": round(f_num / max(1e-6, r_num), 3),
                }
            )
    pam_rows.sort(key=lambda r: r["target_food_over_repro"], reverse=True)
    out["hemibrain_pam04_cells"] = pam_rows
    print(
        "  Hemibrain individual PAM04 cells (sorted by target KC pure Food/Repro ratio):"
    )
    for r in pam_rows:
        print(
            f"    {r['bodyId']} ({r['type']:7s} | {r['instance']:14s}): syn={r['tot_kc_syn']:4d} | "
            f"KCab-m={r['kcabm_share'] * 100:4.1f}%, KCab-s={r['kcabs_share'] * 100:4.1f}% | Target F/R={r['target_food_over_repro']:.2f}x"
        )
    return out


def test_flywire_within_unmerged_kcabs_and_kcabm() -> dict:
    """In FlyWire v783 (where hemibrain_type separates KCab-c [403], KCab-m [619], and KCab-s [621]),
    test 3D radial lobe sorting BOTH across (KCab-m + KCab-s) AND STRICTLY WITHIN pure KCab-s alone and pure KCab-m alone!
    """
    print(
        "\n=== 2. FLYWIRE v783 3D RADIAL LOBE CHECK STRICTLY WITHIN UNMERGED KCab-s AND WITHIN UNMERGED KCab-m ==="
    )
    fw = load_flywire_neurons()
    fw_e = load_flywire_edges(min_synapses=1)

    food_pns, repro_pns = set(), set()
    for rid, ct in (
        fw.filter((pl.col("cell_class") == "ALPN") & pl.col("cell_type").is_not_null())
        .select(["root_id", "cell_type"])
        .iter_rows()
    ):
        g = str(ct).split("_")[0]
        if g in PURE_FOOD_GLOMS:
            food_pns.add(int(rid))
        elif g in PURE_REPRO_GLOMS:
            repro_pns.add(int(rid))

    kcs = fw.filter(
        pl.col("hemibrain_type").is_in(["KCab-c", "KCab-m", "KCab-s"])
        & pl.col("side").is_in(["left", "right"])
    )
    kc_ids = set(kcs["root_id"].to_list())
    kc_ht = {
        int(r): (str(ht), str(sd))
        for r, ht, sd in kcs.select(["root_id", "hemibrain_type", "side"]).iter_rows()
    }

    fw_w, rw_w = defaultdict(int), defaultdict(int)
    for u, v, w in (
        fw_e.filter(
            pl.col("post_id").is_in(kc_ids)
            & pl.col("pre_id").is_in(food_pns | repro_pns)
        )
        .select(["pre_id", "post_id", "weight"])
        .iter_rows()
    ):
        if int(u) in food_pns:
            fw_w[int(v)] += int(w)
        else:
            rw_w[int(v)] += int(w)

    for kt in ["KCab-c", "KCab-m", "KCab-s"]:
        sub_ids = [k for k, (h, _) in kc_ht.items() if h == kt]
        mf = np.mean([fw_w[k] for k in sub_ids])
        mr = np.mean([rw_w[k] for k in sub_ids])
        print(
            f"  FlyWire {kt:8s} (n={len(sub_ids):3d}): Pure Food={mf:5.2f} | Pure Repro={mr:5.2f} | F/R={mf / max(1e-6, mr):.3f}x"
        )

    mbons = fw.filter(
        pl.col("hemibrain_type").is_in(["MBON02", "MBON14"])
        & pl.col("side").is_in(["left", "right"])
    )
    mbon_ids = set(mbons["root_id"].to_list())

    ids_df = pl.read_parquet(RAW_DIR / "raw-783" / "ids.parquet")
    r2i = dict(zip(ids_df["id"].to_list(), ids_df["idx"].to_list()))
    i2r = dict(zip(ids_df["idx"].to_list(), ids_df["id"].to_list()))

    kc_idx_set = {r2i[k] for k in kc_ids if k in r2i}
    mb_idx_set = {r2i[m] for m in mbon_ids if m in r2i}

    chunks = []
    for batch in pq.ParquetFile(RAW_DIR / "raw-783" / "proofread.parquet").iter_batches(
        batch_size=2_000_000
    ):
        bdf = pl.from_arrow(batch)
        sub = bdf.filter(
            pl.col("i").is_in(kc_idx_set) & pl.col("j").is_in(mb_idx_set)
        ).select(
            ["i", "j", "pre_pt_position_x", "pre_pt_position_y", "pre_pt_position_z"]
        )
        if sub.height > 0:
            chunks.append(sub)
    sites = pl.concat(chunks).with_columns(
        (pl.col("pre_pt_position_x").cast(pl.Float64) * 0.001).alias("x"),
        (pl.col("pre_pt_position_y").cast(pl.Float64) * 0.001).alias("y"),
        (pl.col("pre_pt_position_z").cast(pl.Float64) * 0.001).alias("z"),
    )

    out_arbors = []
    for mrid, mht, mside in (
        mbons.select(["root_id", "hemibrain_type", "side"])
        .sort(["hemibrain_type", "side"])
        .iter_rows()
    ):
        midx = r2i.get(int(mrid))
        if midx is None:
            continue
        sub = sites.filter(pl.col("j") == midx)
        if sub.height < 200:
            continue
        k_roots = [i2r[int(ii)] for ii in sub["i"].to_list()]
        k_types = [kc_ht[kr][0] for kr in k_roots]
        sub = sub.with_columns(
            pl.Series("kc_id", k_roots), pl.Series("kc_type", k_types)
        )

        core_pts = (
            sub.filter(pl.col("kc_type") == "KCab-c").select(["x", "y", "z"]).to_numpy()
        )
        if len(core_pts) < 20:
            continue
        c_mean = core_pts.mean(axis=0)
        _, _, vt = np.linalg.svd(core_pts - c_mean, full_matrices=False)
        axis = vt[0]

        arbor_res = {
            "mbon": str(mht),
            "side": str(mside),
            "root_id": int(mrid),
            "strata": {},
        }
        for label, allowed in [
            ("pooled_KCab_m_plus_s", ["KCab-m", "KCab-s"]),
            ("PURE_KCab_m_only", ["KCab-m"]),
            ("PURE_KCab_s_only", ["KCab-s"]),
        ]:
            sdf = sub.filter(pl.col("kc_type").is_in(allowed))
            if sdf.height < 60:
                continue
            s_pts = sdf.select(["x", "y", "z"]).to_numpy() - c_mean
            radii = np.linalg.norm(s_pts - np.outer(s_pts @ axis, axis), axis=1)
            pk = (
                pl.DataFrame({"kc": sdf["kc_id"].to_numpy(), "r": radii})
                .group_by("kc")
                .agg(pl.col("r").median().alias("mr"))
            )
            if pk.height < 30:
                continue
            val = np.array([fw_w[int(k)] - rw_w[int(k)] for k in pk["kc"].to_list()])
            r_sp, p_sp = stats.spearmanr(pk["mr"].to_numpy(), val)
            q33, q67 = float(pk["mr"].quantile(0.33)), float(pk["mr"].quantile(0.67))
            ink = pk.filter(pl.col("mr") <= q33)["kc"].to_list()
            outk = pk.filter(pl.col("mr") >= q67)["kc"].to_list()
            in_fr = np.mean([fw_w[int(k)] for k in ink]) / max(
                1e-6, np.mean([rw_w[int(k)] for k in ink])
            )
            out_fr = np.mean([fw_w[int(k)] for k in outk]) / max(
                1e-6, np.mean([rw_w[int(k)] for k in outk])
            )
            arbor_res["strata"][label] = {
                "n_kcs": pk.height,
                "median_radius_um": round(float(pk["mr"].median()), 2),
                "spearman_r": round(float(r_sp), 3),
                "p_val": float(p_sp),
                "inner_tertile_FR": round(float(in_fr), 2),
                "outer_tertile_FR": round(float(out_fr), 2),
            }
        out_arbors.append(arbor_res)
        print(f"  [{mht} {mside}]")
        for k_lbl, st in arbor_res["strata"].items():
            print(
                f"    {k_lbl:22s}: n={st['n_kcs']:3d}, med_r={st['median_radius_um']:4.2f} um | "
                f"Spearman r={st['spearman_r']:+.3f} (p={st['p_val']:.2e}) | in_F/R={st['inner_tertile_FR']:.2f} vs out_F/R={st['outer_tertile_FR']:.2f}"
            )
    return {"flywire_arbors": out_arbors}


def test_malecns_nonlinear_calyx_and_2um_dopamine_diffusion() -> dict:
    """In MaleCNS v1.0:
    1. Pure olfactory glomeruli (VP1d & VP4 removed!).
    2. Regress out FULL quadratic + radial 3D calyx centroid (x, y, z, r_calyx, x^2, y^2, z^2) of every KC's PN inputs!
    3. Simulate realistic 2.0-um Gaussian 3D dopamine volume diffusion (sigma = 2.0 um, Takemura et al. 2017) from each PAM04 neuron's
       exact 3D release sites onto every KCab-s -> MBON02 synapse to test whether PAM04 valence sub-channels survive 2-um volume blur!
    """
    print(
        "\n=== 3. MaleCNS PURE-OLFACTORY + QUADRATIC/RADIAL CALYX REGRESSION + 2.0-um DOPAMINE DIFFUSION BLUR ==="
    )
    mc = load_malecns_neurons(attach_nt=False)
    edges = load_malecns_edges(min_synapses=1)

    pns = mc.filter((pl.col("class") == "ALPN") & pl.col("type").is_not_null())
    all_upns = set(pns["bodyId"].to_list())
    food_pns, repro_pns = set(), set()
    for b, t in pns.select(["bodyId", "type"]).iter_rows():
        g = str(t).split("_")[0]
        if g in PURE_FOOD_GLOMS:
            food_pns.add(int(b))
        elif g in PURE_REPRO_GLOMS:
            repro_pns.add(int(b))

    kcs = mc.filter(
        pl.col("type").is_in(["KCab-s", "KCab-c"])
        & pl.col("somaSide").is_in(["L", "R"])
    )
    kc_map = {
        int(b): (str(t), str(s))
        for b, t, s in kcs.select(["bodyId", "type", "somaSide"]).iter_rows()
    }
    kc_s_ids = {b for b, (t, _) in kc_map.items() if t == "KCab-s"}
    kc_all_ids = set(kc_map.keys())

    fw_w, rw_w = defaultdict(int), defaultdict(int)
    for u, v, w in (
        edges.filter(
            pl.col("post_id").is_in(kc_s_ids)
            & pl.col("pre_id").is_in(food_pns | repro_pns)
        )
        .select(["pre_id", "post_id", "weight"])
        .iter_rows()
    ):
        if int(u) in food_pns:
            fw_w[int(v)] += int(w)
        else:
            rw_w[int(v)] += int(w)

    mbons = mc.filter(
        pl.col("type").is_in(["MBON14", "MBON02"])
        & pl.col("somaSide").is_in(["L", "R"])
    )
    pam04 = mc.filter(
        (pl.col("type") == "PAM04") & pl.col("somaSide").is_in(["L", "R"])
    )
    mbon_ids = set(mbons["bodyId"].to_list())
    pam04_ids = set(pam04["bodyId"].to_list())

    calyx_chunks, mbon_chunks, pam_chunks = [], [], []
    for batch_df in iter_feather_batches(RAW_DIR / "sites.feather", batch_step=256):
        b = batch_df.filter(
            (pl.col("conf_pre") >= 0.5) & (pl.col("conf_post") >= 0.5)
        ).select(
            [
                pl.col("body_pre").cast(pl.Int64),
                pl.col("body_post").cast(pl.Int64),
                "x_pre",
                "y_pre",
                "z_pre",
            ]
        )
        c_sub = b.filter(
            pl.col("body_pre").is_in(all_upns) & pl.col("body_post").is_in(kc_s_ids)
        )
        if c_sub.height > 0:
            calyx_chunks.append(c_sub)
        m_sub = b.filter(
            pl.col("body_pre").is_in(kc_all_ids) & pl.col("body_post").is_in(mbon_ids)
        )
        if m_sub.height > 0:
            mbon_chunks.append(m_sub)
        p_sub = b.filter(pl.col("body_pre").is_in(pam04_ids))
        if p_sub.height > 0:
            pam_chunks.append(p_sub)

    calyx_df = (
        pl.concat(calyx_chunks)
        .group_by("body_post")
        .agg(
            (pl.col("x_pre").mean() * 0.008).alias("cx"),
            (pl.col("y_pre").mean() * 0.008).alias("cy"),
            (pl.col("z_pre").mean() * 0.008).alias("cz"),
        )
    )
    calyx_pos = {
        int(k): (float(x), float(y), float(z)) for k, x, y, z in calyx_df.iter_rows()
    }

    msites = pl.concat(mbon_chunks).with_columns(
        (pl.col("x_pre") * 0.008).alias("x"),
        (pl.col("y_pre") * 0.008).alias("y"),
        (pl.col("z_pre") * 0.008).alias("z"),
    )
    psites = pl.concat(pam_chunks).with_columns(
        (pl.col("x_pre") * 0.008).alias("x"),
        (pl.col("y_pre") * 0.008).alias("y"),
        (pl.col("z_pre") * 0.008).alias("z"),
    )

    out_reg = []
    for mid, mtype, mside in (
        mbons.select(["bodyId", "type", "somaSide"])
        .sort(["type", "somaSide", "bodyId"])
        .iter_rows()
    ):
        sub = msites.filter(pl.col("body_post") == mid)
        if sub.height < 200:
            continue
        core_pts = (
            sub.filter(
                pl.col("body_pre").is_in(
                    {k for k, (t, _) in kc_map.items() if t == "KCab-c"}
                )
            )
            .select(["x", "y", "z"])
            .to_numpy()
        )
        surf_df = sub.filter(pl.col("body_pre").is_in(kc_s_ids))
        if len(core_pts) < 20 or surf_df.height < 100:
            continue
        c_mean = core_pts.mean(axis=0)
        _, _, vt = np.linalg.svd(core_pts - c_mean, full_matrices=False)
        axis = vt[0]
        s_pts = surf_df.select(["x", "y", "z"]).to_numpy() - c_mean
        radii = np.linalg.norm(s_pts - np.outer(s_pts @ axis, axis), axis=1)
        pk = (
            pl.DataFrame({"kc": surf_df["body_pre"].to_numpy(), "r": radii})
            .group_by("kc")
            .agg(pl.col("r").median().alias("mr"))
        )
        # Filter to KCs with valid calyx centroid
        valid_rows = [
            (int(k), float(rv)) for k, rv in pk.iter_rows() if int(k) in calyx_pos
        ]
        k_list = [k for k, _ in valid_rows]
        r_lobe = np.array([rv for _, rv in valid_rows])
        val = np.array([float(fw_w[k] - rw_w[k]) for k in k_list])

        c_xyz = np.array([calyx_pos[k] for k in k_list])
        c_ctr = c_xyz - c_xyz.mean(axis=0)
        r_calyx = np.linalg.norm(c_ctr, axis=1)
        # Design matrix with linear, radial, quadratic, and cross terms of 3D calyx position!
        X_quad = np.column_stack(
            [
                np.ones(len(k_list)),
                c_ctr,
                r_calyx,
                c_ctr[:, 0] ** 2,
                c_ctr[:, 1] ** 2,
                c_ctr[:, 2] ** 2,
                c_ctr[:, 0] * c_ctr[:, 1],
                c_ctr[:, 1] * c_ctr[:, 2],
                c_ctr[:, 0] * c_ctr[:, 2],
            ]
        )
        # Residualize BOTH r_lobe and valence on full quadratic + radial 3D calyx coordinates!
        r_res = r_lobe - X_quad @ np.linalg.lstsq(X_quad, r_lobe, rcond=None)[0]
        v_res = val - X_quad @ np.linalg.lstsq(X_quad, val, rcond=None)[0]
        r_raw, p_raw = stats.spearmanr(r_lobe, val)
        r_partial, p_partial = stats.spearmanr(r_res, v_res)
        rec = {
            "mbon": str(mtype),
            "side": str(mside),
            "bodyId": int(mid),
            "n_kcs": len(k_list),
            "pure_olf_spearman_r": round(float(r_raw), 3),
            "pure_olf_p": float(p_raw),
            "after_quadratic_radial_calyx_spearman_r": round(float(r_partial), 3),
            "after_quadratic_radial_calyx_p": float(p_partial),
        }
        out_reg.append(rec)
        print(
            f"  {mtype} ({mside}, {mid}): Pure-Olf Spearman r={r_raw:+.3f} (p={p_raw:.2e}) -> "
            f"After Full Quadratic+Radial Calyx Regression: partial r={r_partial:+.3f} (p={p_partial:.2e})"
        )

    # 3. 2.0-um and 2.5-um 3D Gaussian Dopamine Volume-Transmission Blur onto KCab-s -> MBON02 synapses!
    blur_out = {}
    for mside in ["L", "R"]:
        m02_ids = mbons.filter(
            (pl.col("type") == "MBON02") & (pl.col("somaSide") == mside)
        )["bodyId"].to_list()
        if not m02_ids:
            continue
        k2m = msites.filter(
            (pl.col("body_post") == m02_ids[0]) & pl.col("body_pre").is_in(kc_s_ids)
        )
        syn_xyz = k2m.select(["x", "y", "z"]).to_numpy()
        syn_f = np.array([float(fw_w[int(k)]) for k in k2m["body_pre"].to_list()])
        syn_r = np.array([float(rw_w[int(k)]) for k in k2m["body_pre"].to_list()])

        p_side = pam04.filter(pl.col("somaSide") == mside)["bodyId"].to_list()
        cell_ratios_2um = []
        for pid in sorted(p_side):
            p_pts = (
                psites.filter(pl.col("body_pre") == pid)
                .unique(subset=["x", "y", "z"])
                .select(["x", "y", "z"])
                .to_numpy()
            )
            if len(p_pts) < 30:
                continue
            # Filter PAM04 T-bars within 10 um of MBON02 beta2 compartment
            d_near, _ = spatial.cKDTree(syn_xyz).query(p_pts, k=1)
            p_lobe = p_pts[d_near <= 8.0]
            if len(p_lobe) < 20:
                continue
            # Sum 3D Gaussian dopamine concentration exp(-d^2 / (2 * sigma^2)) at sigma = 2.0 um and 2.5 um!
            dmat = spatial.distance.cdist(syn_xyz, p_lobe)
            da_20 = np.exp(-0.5 * (dmat / 2.0) ** 2).sum(axis=1)
            da_25 = np.exp(-0.5 * (dmat / 2.5) ** 2).sum(axis=1)
            fr_20 = float((da_20 * syn_f).sum() / max(1e-6, (da_20 * syn_r).sum()))
            fr_25 = float((da_25 * syn_f).sum() / max(1e-6, (da_25 * syn_r).sum()))
            cell_ratios_2um.append(
                {
                    "pam04_id": int(pid),
                    "n_tbars_beta2": len(p_lobe),
                    "FR_at_sigma_2.0um": round(fr_20, 3),
                    "FR_at_sigma_2.5um": round(fr_25, 3),
                }
            )
        cell_ratios_2um.sort(key=lambda x: x["FR_at_sigma_2.0um"], reverse=True)
        blur_out[mside] = cell_ratios_2um
        if cell_ratios_2um:
            print(
                f"  PAM04 ({mside}) under 2.0-um 3D Gaussian Dopamine Volume Blur: "
                f"Food/Repro drive spans {cell_ratios_2um[-1]['FR_at_sigma_2.0um']:.2f}x -> {cell_ratios_2um[0]['FR_at_sigma_2.0um']:.2f}x "
                f"({cell_ratios_2um[0]['FR_at_sigma_2.0um'] / max(1e-6, cell_ratios_2um[-1]['FR_at_sigma_2.0um']):.2f}-fold spread even after 2.0-um diffusion!; "
                f"at sigma=2.5 um: {cell_ratios_2um[-1]['FR_at_sigma_2.5um']:.2f}x -> {cell_ratios_2um[0]['FR_at_sigma_2.5um']:.2f}x)"
            )
    return {
        "malecns_calyx_regression": out_reg,
        "pam04_volume_diffusion_blur": blur_out,
    }


def main() -> None:
    """Run Finding 01 adversarial data controls."""
    report = {}
    report.update(test_hemibrain_subtype_decomposition())
    report.update(test_flywire_within_unmerged_kcabs_and_kcabm())
    report.update(test_malecns_nonlinear_calyx_and_2um_dopamine_diffusion())
    out_path = Path(__file__).resolve().parent / "critic_report.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
