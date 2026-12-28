"""Generate minimal, clean, unified 880px inline SVG figures for Drosophila Findings 3 and 4.

Reads precomputed summary tables and 3D electron-microscopy slice coordinates from
fly_plot_data.json. Imported by build_open_neuroscience_conjectures.py.
"""

from __future__ import annotations

import html
import math


def esc(text: str) -> str:
    """Return HTML-escaped text safe for SVG text nodes and attributes."""
    return html.escape(str(text), quote=True)


def diamond_pts(cx: float, cy: float, r: float = 4.3) -> str:
    """Return SVG polygon points for a centered diamond of radius r."""
    return f"{cx:.1f},{cy - r:.1f} {cx + r:.1f},{cy:.1f} {cx:.1f},{cy + r:.1f} {cx - r:.1f},{cy:.1f}"


# ==============================================================================
# FINDING 3 FIGURES (Mushroom Body concentric valence map + PAM04 sub-channels)
# ==============================================================================


def f3_fig1_hero_html(mb: dict) -> str:
    """Return Finding 3 unified 880x628 minimal white-paper two-tier hero SVG."""
    sl = mb["mbon17946_slice"]

    # Right half of Panel a: Real 4 um EM cross-section of MBON14 (cell 17946, 1,472 synapses)
    # MaleCNS x in [302, 331] (29 um), z in [156, 182] (26 um) -> scale 7.8 px/um -> 226 x 203 px
    scale = 7.8
    ox, oz = 462.0, 304.0

    def sx(xv: float) -> float:
        return ox + (xv - 302.0) * scale

    def sz(zv: float) -> float:
        return oz - (zv - 156.0) * scale

    dots: list[str] = []
    for xv, zv in sl["core"]:
        dots.append(
            f'<circle cx="{sx(xv):.1f}" cy="{sz(zv):.1f}" r="1.95" fill="#9da7b0" fill-opacity="0.56"/>'
        )
    for xv, zv in sl["tie"]:
        dots.append(
            f'<circle cx="{sx(xv):.1f}" cy="{sz(zv):.1f}" r="1.95" fill="#dbdfdd" fill-opacity="0.72"/>'
        )
    for xv, zv in sl["food"]:
        dots.append(
            f'<circle cx="{sx(xv):.1f}" cy="{sz(zv):.1f}" r="2.35" fill="#08735f" fill-opacity="0.88"/>'
        )
    for xv, zv in sl["repro"]:
        dots.append(
            f'<circle cx="{sx(xv):.1f}" cy="{sz(zv):.1f}" r="2.35" fill="#b4432c" fill-opacity="0.88"/>'
        )

    cx_core, cz_core = sx(315.8), sz(169.6)
    sb_x0 = 716.0
    sb_x1 = sb_x0 + 5.0 * scale

    # Panel b: Radial quarters (Inner, Q2, Q3, Outer) across 1,497 KCab-s cells
    q_vert = mb["quarters"]["MBON14"]
    q_horz = mb["quarters"]["MBON02"]

    def yb(val: float) -> float:
        return 576.0 - (val / 2.48) * 164.0

    xs_q = [104.0, 192.0, 280.0, 368.0]
    pb: list[str] = []
    for gv in [0.0, 1.0, 2.0]:
        yy = yb(gv)
        pb.append(
            f'<line x1="60" y1="{yy:.1f}" x2="408" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="52" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{gv:.0f}</text>'
        )

    for key, col in [("mean_food", "#08735f"), ("mean_repro", "#b4432c")]:
        pts_v = " ".join(f"{xs_q[i]:.1f},{yb(q_vert[i][key]):.1f}" for i in range(4))
        pts_h = " ".join(f"{xs_q[i]:.1f},{yb(q_horz[i][key]):.1f}" for i in range(4))
        pb.append(
            f'<polyline points="{pts_v}" fill="none" stroke="{col}" stroke-width="1.7" stroke-dasharray="4,3" stroke-opacity="0.6"/>'
        )
        pb.append(
            f'<polyline points="{pts_h}" fill="none" stroke="{col}" stroke-width="2.5"/>'
        )
        for i in range(4):
            vh = q_horz[i][key]
            if key == "mean_food":
                pb.append(
                    f'<circle cx="{xs_q[i]:.1f}" cy="{yb(vh):.1f}" r="4.6" fill="{col}"/>'
                )
            else:
                pb.append(
                    f'<rect x="{xs_q[i] - 4.1:.1f}" y="{yb(vh) - 4.1:.1f}" width="8.2" height="8.2" rx="1.4" fill="{col}"/>'
                )

    f0_top = min(yb(q_horz[0]["mean_food"]), yb(q_vert[0]["mean_food"]))
    f3_bot = max(yb(q_horz[3]["mean_food"]), yb(q_vert[3]["mean_food"]))
    r0_bot = max(yb(q_horz[0]["mean_repro"]), yb(q_vert[0]["mean_repro"]))
    r3_top = min(yb(q_horz[3]["mean_repro"]), yb(q_vert[3]["mean_repro"]))

    pb.append(
        f'<text class="oc-val" x="{xs_q[0] + 10:.1f}" y="{f0_top - 8:.1f}" text-anchor="start" font-size="11.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{q_horz[0]["mean_food"]:.2f} food</text>'
    )
    pb.append(
        f'<text class="oc-val" x="{xs_q[3]:.1f}" y="{f3_bot + 16:.1f}" text-anchor="middle" font-size="11.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{q_horz[3]["mean_food"]:.2f}</text>'
    )
    pb.append(
        f'<text class="oc-val" x="{xs_q[0]:.1f}" y="{r0_bot + 16:.1f}" text-anchor="middle" font-size="11.0" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{q_horz[0]["mean_repro"]:.2f}</text>'
    )
    pb.append(
        f'<text class="oc-val" x="{xs_q[3] - 8:.1f}" y="{r3_top - 9:.1f}" text-anchor="end" font-size="11.0" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{q_horz[3]["mean_repro"]:.2f} repro</text>'
    )

    q_labels = ["Inner ring", "Quarter 2", "Quarter 3", "Outer rim"]
    for i, ql in enumerate(q_labels):
        pb.append(
            f'<text x="{xs_q[i]:.1f}" y="596" text-anchor="middle" font-size="11.4" font-weight="500" fill="#111111">{ql}</text>'
        )
    pb.append(
        '<text x="20" y="494" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 20 494)">Mean odor channels per KC</text>'
    )
    pb.append(
        '<text x="234" y="617" text-anchor="middle" font-size="11.2" fill="#626a68">Radial depth inside KCab-s (solid = β lobe, dashed = α lobe)</text>'
    )

    # Panel c: Two PAM04 reward neurons in right beta2 compartment (75 contacts each)
    c_in = mb["pam04_examples"]["46794"]["quarter_contacts"]
    c_out = mb["pam04_examples"]["297139"]["quarter_contacts"]
    xs_c = [554.0, 640.0, 726.0, 812.0]

    def yc(cnt: float) -> float:
        return 576.0 - (cnt / 42.0) * 164.0

    pc: list[str] = []
    for gv in [0, 10, 20, 30, 40]:
        yy = yc(gv)
        pc.append(
            f'<line x1="510" y1="{yy:.1f}" x2="860" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pc.append(
            f'<text x="502" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{gv}</text>'
        )
    pc.append(
        '<text x="462" y="494" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 462 494)">PAM04 → KCab-s synapses</text>'
    )

    for i in range(4):
        xc = xs_c[i]
        v1, v2 = c_in[i], c_out[i]
        h1 = 576.0 - yc(v1)
        h2 = 576.0 - yc(v2)
        if h1 > 0.5:
            pc.append(
                f'<rect x="{xc - 19.5:.1f}" y="{yc(v1):.1f}" width="17.5" height="{h1:.1f}" rx="1.8" fill="#08735f"/>'
            )
        pc.append(
            f'<text class="oc-val" x="{xc - 10.8:.1f}" y="{yc(v1) - 5.5:.1f}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{v1}</text>'
        )
        if h2 > 0.5:
            pc.append(
                f'<rect x="{xc + 2.0:.1f}" y="{yc(v2):.1f}" width="17.5" height="{h2:.1f}" rx="1.8" fill="#b4432c"/>'
            )
        pc.append(
            f'<text class="oc-val" x="{xc + 10.8:.1f}" y="{yc(v2) - 5.5:.1f}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{v2}</text>'
        )
        pc.append(
            f'<text x="{xc:.1f}" y="596" text-anchor="middle" font-size="11.4" font-weight="500" fill="#111111">{q_labels[i]}</text>'
        )
    pc.append(
        '<text x="680" y="617" text-anchor="middle" font-size="11.2" fill="#626a68">PAM04 → KCab-s synapses across radial quarters (75 contacts/cell)</text>'
    )

    return f"""<svg viewBox="0 0 880 628" width="100%" role="img" aria-label="Minimal schematic and real 4 micrometer 3D EM slice of concentric food-to-reproductive odor rings inside KCab-s targeted by PAM04 dopamine neurons">
  <rect x="0" y="0" width="880" height="628" fill="#ffffff"/>

  <!-- ================= PANEL A: MINIMAL WHITE-PAPER ARCHITECTURE + REAL 4 UM EM SLICE ================= -->
  <text x="12" y="20" font-size="14.2" font-weight="600" fill="#111111">a  One Kenyon cell layer forms concentric food-to-reproductive rings targeted by different PAM04 neurons</text>

  <!-- Left zone: Minimal architectural schematic on white canvas -->
  <text x="218" y="48" text-anchor="middle" font-size="12.6" font-weight="600" fill="#111111">Concentric map inside KCab-s</text>
  <text x="218" y="64" text-anchor="middle" font-size="10.8" fill="#737b79">vs. standard model: scrambled odors + 1 uniform reward</text>
  <line x1="22" y1="74" x2="414" y2="74" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Concentric KCab axon bundle cross-section -->
  <circle cx="112" cy="198" r="68" fill="#fdf3ef" stroke="#b4432c" stroke-width="1.8"/>
  <circle cx="112" cy="198" r="44" fill="#e8f5f1" stroke="#08735f" stroke-width="1.8"/>
  <circle cx="112" cy="198" r="20" fill="#f1f3f4" stroke="#9aa3a0" stroke-width="1.3"/>
  <text x="112" y="202" text-anchor="middle" font-size="10.0" font-weight="600" fill="#525b61">Core</text>

  <!-- Single MBON dendrite passing across all rings -->
  <line x1="26" y1="198" x2="198" y2="198" stroke="#111111" stroke-width="2.4" stroke-opacity="0.3" stroke-linecap="round"/>
  <text x="112" y="286" text-anchor="middle" font-size="10.8" fill="#737b79">1 MBON dendrite crosses all rings</text>

  <!-- Clean unboxed callouts & smooth curved PAM04 dopamine arrows -->
  <text x="220" y="138" font-size="12.0" font-weight="600" fill="#08735f">Inner ring · Food odors</text>
  <text x="220" y="155" font-size="10.8" fill="#3b3b3b">DM1, DM4, VM2 glomeruli</text>
  <text x="220" y="171" font-size="10.8" font-weight="500" fill="#08735f">Targeted by PAM04 #1</text>
  <path d="M 212 152 C 188 152, 168 162, 148 175" fill="none" stroke="#08735f" stroke-width="1.6" stroke-linecap="round"/>
  <polygon points="143,178.5 147.5,171 151.8,176.8" fill="#08735f"/>

  <text x="220" y="222" font-size="12.0" font-weight="600" fill="#b4432c">Outer rim · Reproductive</text>
  <text x="220" y="239" font-size="10.8" fill="#3b3b3b">DA1, VA1v, DL3 glomeruli</text>
  <text x="220" y="255" font-size="10.8" font-weight="500" fill="#b4432c">Targeted by PAM04 #2</text>
  <path d="M 212 234 C 198 234, 190 226, 180 216" fill="none" stroke="#b4432c" stroke-width="1.6" stroke-linecap="round"/>
  <polygon points="175.5,212 183,214.2 178.2,219.5" fill="#b4432c"/>

  <text x="220" y="294" font-size="10.8" fill="#737b79">2.4–11.6× inner/outer gradient across</text>
  <text x="220" y="309" font-size="10.8" font-weight="500" fill="#111111">all 20 single MBON02 &amp; MBON14 arbors</text>

  <!-- Vertical hairline divider -->
  <line x1="436" y1="42" x2="436" y2="322" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Right zone: REAL 4 UM 3D EM SLICE OF MBON14 (17946) on pure white canvas -->
  <text x="656" y="48" text-anchor="middle" font-size="12.6" font-weight="600" fill="#111111">Real 4 µm 3D EM slice · MBON14 (MaleCNS)</text>
  <text x="656" y="64" text-anchor="middle" font-size="10.8" fill="#737b79">1,472 reconstructed Kenyon cell output synapses onto cell 17946</text>
  <line x1="454" y1="74" x2="862" y2="74" stroke="#e5e8e7" stroke-width="1"/>

  {"".join(dots)}

  <!-- Minimal clean leader-line callouts in open right margin (x = 716..866) -->
  <line x1="{cx_core + 6:.1f}" y1="{cz_core - 4:.1f}" x2="710" y2="128" stroke="#7c8583" stroke-width="1.1"/>
  <circle cx="718" cy="124" r="3.8" fill="#9da7b0"/>
  <text x="728" y="128" font-size="11.2" font-weight="600" fill="#525b61">KCab-c core</text>
  <text x="728" y="143" font-size="10.4" fill="#737b79">central axis</text>

  <line x1="{cx_core + 38:.1f}" y1="{cz_core + 12:.1f}" x2="710" y2="188" stroke="#08735f" stroke-width="1.2"/>
  <circle cx="718" cy="184" r="4.0" fill="#08735f"/>
  <text x="728" y="188" font-size="11.2" font-weight="600" fill="#08735f">Food KCab-s</text>
  <text x="728" y="203" font-size="10.4" fill="#737b79">inner ring around core</text>

  <line x1="{cx_core + 68:.1f}" y1="{cz_core + 38:.1f}" x2="710" y2="248" stroke="#b4432c" stroke-width="1.2"/>
  <circle cx="718" cy="244" r="4.0" fill="#b4432c"/>
  <text x="728" y="248" font-size="11.2" font-weight="600" fill="#b4432c">Repro KCab-s</text>
  <text x="728" y="263" font-size="10.4" fill="#737b79">outer rim of bundle</text>

  <!-- 5 um scale bar in open lower-right margin -->
  <line x1="{sb_x0:.1f}" y1="304" x2="{sb_x1:.1f}" y2="304" stroke="#111111" stroke-width="2.2"/>
  <text x="{0.5 * (sb_x0 + sb_x1):.1f}" y="296" text-anchor="middle" font-size="10.8" font-weight="500" fill="#111111" font-family="Geist Mono, monospace">5 µm</text>

  <!-- ================= PANEL B & C: BOTTOM 2-UP QUANTITATIVE PILLARS ================= -->
  <line x1="12" y1="344" x2="868" y2="344" stroke="#e5e8e7" stroke-width="1"/>

  <text x="12" y="370" font-size="14.2" font-weight="600" fill="#111111">b  Food inputs drop 5× outward; reproductive inputs triple</text>
  <circle cx="18" cy="392" r="4.4" fill="#08735f"/>
  <text x="28" y="396" font-size="11.6" font-weight="500" fill="#08735f">Food channels / KC</text>
  <rect x="172" y="388" width="8.2" height="8.2" rx="1.4" fill="#b4432c"/>
  <text x="186" y="396" font-size="11.6" font-weight="600" fill="#b4432c">Reproductive channels / KC</text>
  {"".join(pb)}

  <line x1="442" y1="356" x2="442" y2="616" stroke="#e5e8e7" stroke-width="1"/>

  <text x="458" y="370" font-size="14.2" font-weight="600" fill="#111111">c  Two β2 PAM04 dopamine neurons split the rings</text>
  <rect x="458" y="387.5" width="8.8" height="8.8" rx="1.4" fill="#08735f"/>
  <text x="472" y="396" font-size="11.6" font-weight="600" fill="#08735f">PAM04 #1 (cell 46794, inner)</text>
  <rect x="668" y="387.5" width="8.8" height="8.8" rx="1.4" fill="#b4432c"/>
  <text x="682" y="396" font-size="11.6" font-weight="600" fill="#b4432c">PAM04 #2 (cell 297139, outer)</text>
  {"".join(pc)}
</svg>"""


def f3_fig2_transfer_and_local_html(mb: dict) -> str:
    """Return Finding 3 Fig. 2 unified 880x404 SVG with non-overlapping empty-corner callouts."""
    chs = mb["channels_36"]

    def xa(rk: float) -> float:
        return 66.0 + (rk - 0.12) / (0.84 - 0.12) * 344.0

    def ya(rk: float) -> float:
        return 346.0 - (rk - 0.12) / (0.84 - 0.12) * 264.0

    pa: list[str] = []
    for tv in [0.2, 0.4, 0.6, 0.8]:
        pa.append(
            f'<line x1="{xa(tv):.1f}" y1="80" x2="{xa(tv):.1f}" y2="346" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<line x1="66" y1="{ya(tv):.1f}" x2="410" y2="{ya(tv):.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<text x="{xa(tv):.1f}" y="366" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{tv:.1f}</text>'
        )
        pa.append(
            f'<text x="58" y="{ya(tv) + 4:.1f}" text-anchor="end" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{tv:.1f}</text>'
        )
    pa.append(
        f'<line x1="{xa(0.15):.1f}" y1="{ya(0.15):.1f}" x2="{xa(0.81):.1f}" y2="{ya(0.81):.1f}" stroke="#111111" stroke-width="1.1" stroke-dasharray="3,3" stroke-opacity="0.45"/>'
    )

    # Off-diagonal corners (upper-left & lower-right) are completely free of diagonal scatter points!
    callouts = {
        "DA1": (82.0, 102.0, "start"),
        "VA1v": (82.0, 122.0, "start"),
        "DM4": (398.0, 294.0, "end"),
        "VM2": (398.0, 314.0, "end"),
        "DM1": (398.0, 334.0, "end"),
    }

    # Draw leader lines behind circles
    for c in chs:
        if c["channel"] in callouts:
            xx, yy = xa(c["train_MF"]), ya(c["Hemibrain"])
            lx, ly, anc = callouts[c["channel"]]
            col = "#08735f" if c["category"] == "food" else "#b4432c"
            x_anc = lx + 34.0 if anc == "start" else lx - 32.0
            pa.append(
                f'<line x1="{xx:.1f}" y1="{yy:.1f}" x2="{x_anc:.1f}" y2="{ly - 3.5:.1f}" stroke="{col}" stroke-width="1.0" stroke-opacity="0.48"/>'
            )

    for c in chs:
        xx, yy = xa(c["train_MF"]), ya(c["Hemibrain"])
        cat = c["category"]
        if cat == "food":
            pa.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="5.0" fill="#08735f" stroke="#ffffff" stroke-width="1.1"/>'
            )
        elif cat == "repro":
            pa.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="5.0" fill="#b4432c" stroke="#ffffff" stroke-width="1.1"/>'
            )
        else:
            pa.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.1" fill="#ffffff" stroke="#8b9391" stroke-width="1.5"/>'
            )

    for c in chs:
        if c["channel"] in callouts:
            lx, ly, anc = callouts[c["channel"]]
            col = "#08735f" if c["category"] == "food" else "#b4432c"
            pa.append(
                f'<text class="oc-val" x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anc}" font-size="11.0" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{esc(c["channel"])}</text>'
            )

    pa.append(
        '<text x="238" y="390" text-anchor="middle" font-size="11.2" fill="#626a68">Mean radial depth rank in MaleCNS &amp; FlyWire (0 = core, 1 = outer rim)</text>'
    )
    pa.append(
        '<text x="18" y="213" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 18 213)">Held-out Hemibrain radial rank</text>'
    )

    # Group all 20 single MBON dendritic trees cleanly by brain (MaleCNS, FlyWire, Hemibrain), using one unified teal palette
    ds_order = [
        ("MaleCNS", "male · 8 trees"),
        ("FlyWire", "female · 8 trees"),
        ("Hemibrain", "female · 4 trees"),
    ]

    def xb(ratio: float) -> float:
        lr = math.log10(max(0.85, min(13.5, ratio)))
        l0, l1 = math.log10(0.85), math.log10(13.5)
        return 578.0 + (lr - l0) / (l1 - l0) * 236.0

    pb: list[str] = []
    for rv in [1.0, 2.0, 5.0, 10.0]:
        xx = xb(rv)
        st = "#111111" if abs(rv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(rv - 1.0) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="76" x2="{xx:.1f}" y2="352" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="368" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{rv:.0f}×</text>'
        )

    cur_y = 86.0
    for g_idx, (ds_name, ds_sub) in enumerate(ds_order):
        grp = sorted(
            [r for r in mb["local_mbons"] if r["dataset"] == ds_name],
            key=lambda r: r["contrast"],
            reverse=True,
        )
        y_top = cur_y
        for i_row, r in enumerate(grp):
            yy = cur_y
            pb.append(
                f'<line x1="{xb(1.0):.1f}" y1="{yy:.1f}" x2="{xb(r["contrast"]):.1f}" y2="{yy:.1f}" stroke="#08735f" stroke-width="1.8" stroke-opacity="0.55"/>'
            )
            fill = "#08735f" if r["reader"] == "MBON02" else "#ffffff"
            pb.append(
                f'<circle cx="{xb(r["contrast"]):.1f}" cy="{yy:.1f}" r="3.6" fill="{fill}" stroke="#08735f" stroke-width="1.6"/>'
            )
            if i_row in (0, len(grp) - 1):
                pb.append(
                    f'<text class="oc-val" x="868" y="{yy + 3.5:.1f}" text-anchor="end" font-size="10.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{r["contrast"]:.1f}×</text>'
                )
            cur_y += 12.2
        y_mid = 0.5 * (y_top + cur_y - 12.2)
        pb.append(
            f'<text x="566" y="{y_mid - 2:.1f}" text-anchor="end" font-size="11.8" font-weight="600" fill="#111111">{ds_name}</text>'
        )
        pb.append(
            f'<text x="566" y="{y_mid + 12:.1f}" text-anchor="end" font-size="10.3" fill="#737b79">{ds_sub}</text>'
        )
        if g_idx < len(ds_order) - 1:
            y_div = cur_y - 2.0
            pb.append(
                f'<line x1="464" y1="{y_div:.1f}" x2="868" y2="{y_div:.1f}" stroke="#eef1f0" stroke-width="1"/>'
            )
            cur_y += 8.5

    pb.append(
        '<text x="696" y="390" text-anchor="middle" font-size="11.2" fill="#626a68">Inner / outer food-to-reproductive ratio on single dendrite</text>'
    )

    return f"""<svg viewBox="0 0 880 404" width="100%" role="img" aria-label="Cross-brain radial rank transfer across 36 odor channels and inner-to-outer enrichment across all 20 individual MBON dendrites">
  <rect x="0" y="0" width="880" height="404" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Conserved 36-odor radial order across flies</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Every single output dendrite sees the gradient (20/20)</text>

  <circle cx="18" cy="44" r="4.6" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" font-weight="500" fill="#08735f">Food glomeruli (9)</text>
  <circle cx="164" cy="44" r="4.6" fill="#b4432c"/>
  <text x="174" y="48" font-size="11.6" font-weight="500" fill="#b4432c">Reproductive (7)</text>
  <circle cx="298" cy="44" r="4.1" fill="#ffffff" stroke="#8b9391" stroke-width="1.5"/>
  <text x="308" y="48" font-size="11.6" fill="#626a68">Other channels (20)</text>

  <circle cx="462" cy="44" r="4.0" fill="#08735f" stroke="#08735f" stroke-width="1.6"/>
  <text x="473" y="48" font-size="11.4" fill="#111111">β-lobe MBON02 dendrite</text>
  <circle cx="644" cy="44" r="4.0" fill="#ffffff" stroke="#08735f" stroke-width="1.6"/>
  <text x="655" y="48" font-size="11.4" fill="#111111">α-lobe MBON14 dendrite</text>

  <line x1="440" y1="64" x2="440" y2="392" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f3_fig3_pam04_html(mb: dict) -> str:
    """Return Finding 3 Fig. 3 unified 880x416 SVG: 137 PAM04 cells & cross-fly upstream input prediction."""
    pcells = mb["pam04_cells"]

    def xa(rk: float) -> float:
        r = min(0.84, max(0.22, rk))
        return 72.0 + (r - 0.22) / (0.84 - 0.22) * 342.0

    def ya(pct: float) -> float:
        p = min(31.0, max(-19.0, pct))
        return 350.0 - (p - (-19.0)) / (31.0 - (-19.0)) * 256.0

    pa: list[str] = []
    for pv in [-15.0, 0.0, 15.0, 30.0]:
        yy = ya(pv)
        st = "#111111" if abs(pv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(pv) < 1e-6 else ""
        pa.append(
            f'<line x1="72" y1="{yy:.1f}" x2="414" y2="{yy:.1f}" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="64" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{pv:+.0f}%</text>'
        )
    for rv, rlbl in [(0.3, "0.3 (inner)"), (0.5, "0.5"), (0.7, "0.7 (outer)")]:
        xx = xa(rv)
        pa.append(
            f'<line x1="{xx:.1f}" y1="92" x2="{xx:.1f}" y2="350" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="370" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{rlbl}</text>'
        )

    # Pooled OLS trend line across all 137 PAM04 neurons
    rks = [c["rank"] for c in pcells]
    pfs = [c["pref_pct"] for c in pcells]
    mrk = sum(rks) / len(rks)
    mpf = sum(pfs) / len(pfs)
    slp_a = sum((x - mrk) * (y - mpf) for x, y in zip(rks, pfs)) / sum(
        (x - mrk) ** 2 for x in rks
    )
    x0_t, x1_t = 0.27, 0.79
    y0_t = mpf + slp_a * (x0_t - mrk)
    y1_t = mpf + slp_a * (x1_t - mrk)
    pa.append(
        f'<line x1="{xa(x0_t):.1f}" y1="{ya(y0_t):.1f}" x2="{xa(x1_t):.1f}" y2="{ya(y1_t):.1f}" stroke="#111111" stroke-width="1.4" stroke-dasharray="5,4" stroke-opacity="0.45"/>'
    )

    hi_pts = []
    for c in pcells:
        xx, yy = xa(c["rank"]), ya(c["pref_pct"])
        if c["pre"] == 46794 and c.get("side") == "R":
            hi_pts.append((xx, yy, "#08735f", "PAM04 #1 (inner)"))
            continue
        if c["pre"] == 297139 and c.get("side") == "R":
            hi_pts.append((xx, yy, "#b4432c", "PAM04 #2 (outer)"))
            continue
        pa.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.9" fill="#687270" fill-opacity="0.54" stroke="#ffffff" stroke-width="0.6"/>'
        )

    for xx, yy, col, lbl in hi_pts:
        if col == "#08735f":
            lx, ly, anc, x_line = 408.0, 112.0, "end", 302.0
        else:
            lx, ly, anc, x_line = 82.0, 336.0, "start", 190.0
        pa.append(
            f'<line x1="{xx:.1f}" y1="{yy:.1f}" x2="{x_line:.1f}" y2="{ly - 3.5:.1f}" stroke="{col}" stroke-width="1.2" stroke-opacity="0.7"/>'
        )
        pa.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="6.0" fill="{col}" stroke="#ffffff" stroke-width="1.5"/>'
        )
        pa.append(
            f'<text class="oc-val" x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anc}" font-size="11.0" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{lbl}</text>'
        )

    pa.append(
        '<text x="243" y="396" text-anchor="middle" font-size="11.2" fill="#626a68">Where each PAM04 neuron synapses (radial depth from core)</text>'
    )
    pa.append(
        '<text x="18" y="221" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 18 221)">Target KC odor bias (+food / −repro %)</text>'
    )

    tcells = mb["teacher_cells"]
    facets = [
        ("MaleCNS", 520.0, 620.0, "r = 0.68"),
        ("Hemibrain", 638.0, 738.0, "r = 0.37"),
        ("FlyWire", 756.0, 856.0, "r = 0.66"),
    ]

    def yb(pct: float) -> float:
        p = min(30.0, max(-18.0, pct))
        return 350.0 - (p - (-18.0)) / (30.0 - (-18.0)) * 246.0

    pb: list[str] = []
    for _, x0, x1, _ in facets:
        pb.append(
            f'<rect x="{x0:.1f}" y="104" width="{x1 - x0:.1f}" height="246" fill="#fafbfb" stroke="#ecefee" stroke-width="1"/>'
        )
    for pv in [-15.0, 0.0, 15.0, 30.0]:
        yy = yb(pv)
        st = "#111111" if abs(pv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(pv) < 1e-6 else ""
        for _, x0, x1, _ in facets:
            pb.append(
                f'<line x1="{x0:.1f}" y1="{yy:.1f}" x2="{x1:.1f}" y2="{yy:.1f}" stroke="{st}" stroke-width="1.1"{da}/>'
            )
        pb.append(
            f'<text x="512" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{pv:+.0f}%</text>'
        )
    pb.append(
        '<text x="462" y="227" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 462 227)">Actual target KC odor bias (%)</text>'
    )

    for ds, x0, x1, r_txt in facets:
        xc = 0.5 * (x0 + x1)
        pb.append(
            f'<text x="{xc:.1f}" y="82" text-anchor="middle" font-size="11.6" font-weight="600" fill="#111111">{ds}</text>'
        )
        pb.append(
            f'<text x="{xc:.1f}" y="97" text-anchor="middle" font-size="10.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{r_txt}</text>'
        )

        def x_pred(pr: float, left: float = x0, right: float = x1) -> float:
            return (
                left
                + 8.0
                + (min(1.15, max(-1.15, pr)) + 1.15) / 2.30 * (right - left - 16.0)
            )

        sub = [c for c in tcells if c["dataset"] == ds]
        xs_s = [min(1.15, max(-1.15, c["pred"])) for c in sub]
        ys_s = [c["pref_pct"] for c in sub]
        mx_s = sum(xs_s) / len(xs_s)
        my_s = sum(ys_s) / len(ys_s)
        denom = sum((x - mx_s) ** 2 for x in xs_s) or 1.0
        slp_b = sum((x - mx_s) * (y - my_s) for x, y in zip(xs_s, ys_s)) / denom
        p0, p1 = -0.95, 0.95
        pb.append(
            f'<line x1="{x_pred(p0):.1f}" y1="{yb(my_s + slp_b * (p0 - mx_s)):.1f}" x2="{x_pred(p1):.1f}" y2="{yb(my_s + slp_b * (p1 - mx_s)):.1f}" stroke="#08735f" stroke-width="1.5" stroke-dasharray="4,3" stroke-opacity="0.65"/>'
        )

        for c in sub:
            xp = x_pred(c["pred"])
            yp = yb(c["pref_pct"])
            if c["pre"] == 46794:
                pb.append(
                    f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="5.8" fill="#08735f" stroke="#ffffff" stroke-width="1.4"/>'
                )
            elif c["pre"] == 297139:
                pb.append(
                    f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="5.8" fill="#b4432c" stroke="#ffffff" stroke-width="1.4"/>'
                )
            else:
                pb.append(
                    f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="3.6" fill="#687270" fill-opacity="0.58" stroke="#ffffff" stroke-width="0.5"/>'
                )

        pb.append(
            f'<text x="{x0 + 4:.1f}" y="368" font-size="9.8" fill="#b4432c" font-family="Geist Mono, monospace">repro</text>'
        )
        pb.append(
            f'<text x="{x1 - 4:.1f}" y="368" text-anchor="end" font-size="9.8" fill="#08735f" font-family="Geist Mono, monospace">food</text>'
        )

    pb.append(
        '<text x="688" y="396" text-anchor="middle" font-size="11.2" fill="#626a68">Predicted bias in held-out fly from upstream brain inputs alone</text>'
    )

    return f"""<svg viewBox="0 0 880 416" width="100%" role="img" aria-label="All 137 PAM04 dopamine neurons span inner-food to outer-reproductive rings and their upstream brain inputs predict target ring in a held-out fly">
  <rect x="0" y="0" width="880" height="416" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  All 137 PAM04 dopamine cells span the radial map</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Upstream brain inputs predict which ring they target</text>

  <circle cx="18" cy="44" r="4.0" fill="#687270" fill-opacity="0.7"/>
  <text x="28" y="48" font-size="11.4" fill="#111111">1 PAM04 neuron (5 hemispheres · r = −0.39 to −0.77)</text>

  <text x="456" y="48" font-size="11.4" fill="#626a68">Trained on 2 flies’ upstream brain inputs → tested on 3rd unseen fly</text>

  <line x1="440" y1="64" x2="440" y2="402" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f3_fig4_controls_html(mb: dict) -> str:
    """Return Finding 3 Fig. 4 unified 880x422 SVG: Stem-cell lineage shuffles, drop-top-4, & calyx 3D subtraction."""
    ds_full = {"FlyWire": "FlyWire", "Hemibrain": "Hemibrain", "MaleCNS": "MaleCNS"}
    order_key = {"MaleCNS": 0, "FlyWire": 1, "Hemibrain": 2}
    ctrls = sorted(
        mb["controls_5hemi"],
        key=lambda r: (
            order_key[r["dataset"]],
            r["side"],
            0 if r["reader"] == "MBON02" else 1,
        ),
    )
    calyx_map = {
        (r["dataset"], r["side"], r["reader"]): r for r in mb["calyx_controls"]
    }

    def xa(ratio: float) -> float:
        lr = math.log10(max(0.85, min(28.0, ratio)))
        l0, l1 = math.log10(0.85), math.log10(28.0)
        return 162.0 + (lr - l0) / (l1 - l0) * 214.0

    def xb(align_r: float) -> float:
        c = min(0.72, max(-0.04, align_r))
        return 602.0 + (c - (-0.04)) / (0.72 - (-0.04)) * 214.0

    pa: list[str] = []
    for rv in [1.0, 3.0, 10.0, 25.0]:
        xx = xa(rv)
        st = "#111111" if abs(rv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(rv - 1.0) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="366" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        lbl_t = "1× (mixed)" if abs(rv - 1.0) < 1e-6 else f"{rv:.0f}×"
        pa.append(
            f'<text x="{xx:.1f}" y="384" text-anchor="middle" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{lbl_t}</text>'
        )

    pb: list[str] = []
    for cv in [0.0, 0.2, 0.4, 0.6]:
        xx = xb(cv)
        st = "#111111" if abs(cv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(cv) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="366" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        lbl_c = "0.0 (none)" if abs(cv) < 1e-6 else f"+{cv:.1f}"
        pb.append(
            f'<text x="{xx:.1f}" y="384" text-anchor="middle" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{lbl_c}</text>'
        )

    cur_y = 92.0
    prev_ds = None
    for r in ctrls:
        if prev_ds is not None and r["dataset"] != prev_ds:
            y_div = cur_y - 13.5
            pa.append(
                f'<line x1="16" y1="{y_div:.1f}" x2="424" y2="{y_div:.1f}" stroke="#eef1f0" stroke-width="1"/>'
            )
            pb.append(
                f'<line x1="458" y1="{y_div:.1f}" x2="868" y2="{y_div:.1f}" stroke="#eef1f0" stroke-width="1"/>'
            )
            cur_y += 6.0
        prev_ds = r["dataset"]
        yy = cur_y

        sd = "R" if r["side"] == "partial" else r["side"]
        lobe_txt = "β lobe" if r["reader"] == "MBON02" else "α lobe"
        lbl = f"{ds_full[r['dataset']]} {sd} · {lobe_txt}"

        pa.append(
            f'<text x="152" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#111111">{esc(lbl)}</text>'
        )
        pa.append(
            f'<line x1="{xa(1.0):.1f}" y1="{yy:.1f}" x2="{xa(r["null_upper"]):.1f}" y2="{yy:.1f}" stroke="#9aa3a0" stroke-width="3.6"/>'
        )
        x_w4 = xa(r["without_four"])
        x_rw = xa(r["raw_ratio"])
        yw4 = yy + 3.6 if abs(x_w4 - x_rw) < 9.5 else yy
        yrw = yy - 3.6 if abs(x_w4 - x_rw) < 9.5 else yy
        pa.append(
            f'<circle cx="{x_w4:.1f}" cy="{yw4:.1f}" r="4.2" fill="#ffffff" stroke="#08735f" stroke-width="1.9"/>'
        )
        pa.append(f'<circle cx="{x_rw:.1f}" cy="{yrw:.1f}" r="4.5" fill="#08735f"/>')
        pa.append(
            f'<text class="oc-val" x="424" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{r["raw_ratio"]:.1f}×</text>'
        )

        rc = calyx_map[(r["dataset"], r["side"], r["reader"])]
        # Core proximity = (1 - radial_rank), so positive r = inner core enriched for food odors
        r_raw_pos = -rc["r_raw"]
        r_cal_pos = -rc["r_partial_xyz"]
        x_r = xb(r_raw_pos)
        x_p = xb(r_cal_pos)
        pb.append(
            f'<text x="592" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#111111">{esc(lbl)}</text>'
        )
        pb.append(
            f'<line x1="{x_p:.1f}" y1="{yy:.1f}" x2="{x_r:.1f}" y2="{yy:.1f}" stroke="#dce1df" stroke-width="2.0"/>'
        )
        yr_pt = yy - 3.6 if abs(x_r - x_p) < 9.5 else yy
        yp_pt = yy + 3.6 if abs(x_r - x_p) < 9.5 else yy
        pb.append(f'<circle cx="{x_r:.1f}" cy="{yr_pt:.1f}" r="4.4" fill="#08735f"/>')
        pb.append(
            f'<circle cx="{x_p:.1f}" cy="{yp_pt:.1f}" r="4.3" fill="#ffffff" stroke="#b4432c" stroke-width="2.0"/>'
        )
        pb.append(
            f'<text class="oc-val" x="868" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">+{r_cal_pos:.2f}</text>'
        )

        cur_y += 27.0

    pa.append(
        '<text x="269" y="408" text-anchor="middle" font-size="11.2" fill="#626a68">Inner / outer food-over-reproductive ratio (all 10 lobes)</text>'
    )
    pb.append(
        '<text x="709" y="408" text-anchor="middle" font-size="11.2" fill="#626a68">Core-proximity vs. food bias correlation (10/10 &gt; 0)</text>'
    )

    return f"""<svg viewBox="0 0 880 422" width="100%" role="img" aria-label="Stem-cell lineage shuffle nulls, top-4 food odor removal, and input-calyx 3D dendrite position subtraction across all 10 lobes">
  <rect x="0" y="0" width="880" height="422" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Not driven by stem-cell clones or 4 main food odors</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Not passive carryover from 3D input-cup (calyx) position</text>

  <circle cx="18" cy="44" r="4.5" fill="#08735f"/>
  <text x="28" y="48" font-size="11.4" fill="#111111">All 36 odors</text>
  <circle cx="118" cy="44" r="4.2" fill="#ffffff" stroke="#08735f" stroke-width="1.9"/>
  <text x="128" y="48" font-size="11.4" fill="#111111">Drop top 4 food</text>
  <line x1="242" y1="44" x2="260" y2="44" stroke="#9aa3a0" stroke-width="3.6"/>
  <text x="267" y="48" font-size="11.4" fill="#626a68">Same-lineage shuffle (97.5%)</text>

  <circle cx="462" cy="44" r="4.4" fill="#08735f"/>
  <text x="472" y="48" font-size="11.4" fill="#111111">Raw axon gradient</text>
  <circle cx="604" cy="44" r="4.3" fill="#ffffff" stroke="#b4432c" stroke-width="2.0"/>
  <text x="615" y="48" font-size="11.4" font-weight="500" fill="#b4432c">After subtracting 3D calyx dendrite position</text>

  <line x1="440" y1="64" x2="440" y2="408" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f3_fig5_compartments_html(mb: dict) -> str:
    """Return Finding 3 Fig. 5 unified 880x446 SVG contrasting long-term alpha/beta coax compartments against short-term gamma compartments."""
    cs = mb["compartment_survey"]
    stations = cs["lobe_stations"]
    pams = cs["pam_compartments"]

    def xa(val: float) -> float:
        v = min(0.76, max(-0.18, val))
        return 172.0 + (v - (-0.18)) / (0.76 - (-0.18)) * 204.0

    pa: list[str] = []
    for gv in [0.0, 0.3, 0.6]:
        xx = xa(gv)
        st = "#111111" if abs(gv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(gv) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="76" x2="{xx:.1f}" y2="390" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        lbl = "0.0" if abs(gv) < 1e-6 else f"+{gv:.1f}"
        pa.append(
            f'<text x="{xx:.1f}" y="408" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{lbl}</text>'
        )

    cur_y = 92.0
    prev_grp = stations[0]["group"]
    for r in stations:
        if r["group"] != prev_grp:
            y_div = cur_y - 12.5
            pa.append(
                f'<line x1="16" y1="{y_div:.1f}" x2="424" y2="{y_div:.1f}" stroke="#e5e8e7" stroke-width="1"/>'
            )
            cur_y += 7.0
            prev_grp = r["group"]
        yy = cur_y
        is_ab = r["group"] == "ab"
        col = "#08735f" if is_ab else "#626a68"
        fw = "600" if is_ab else "400"
        pa.append(
            f'<text x="160" y="{yy + 4:.1f}" text-anchor="end" font-size="11.4" font-weight="{fw}" fill="{col if is_ab else "#111111"}">{esc(r["label"])}</text>'
        )
        rl, rr = r["r_L"], r["r_R"]
        vals = [v for v in (rl, rr) if v is not None]
        mean_v = sum(vals) / len(vals)
        pa.append(
            f'<line x1="{xa(0.0):.1f}" y1="{yy:.1f}" x2="{xa(mean_v):.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.8" stroke-opacity="0.45"/>'
        )
        if rl is not None and rr is not None:
            close = abs(xa(rl) - xa(rr)) < 9.5
            yl = yy - 3.3 if close else yy
            yr = yy + 3.3 if close else yy
            pa.append(f'<circle cx="{xa(rl):.1f}" cy="{yl:.1f}" r="4.0" fill="{col}"/>')
            pa.append(
                f'<circle cx="{xa(rr):.1f}" cy="{yr:.1f}" r="3.9" fill="#ffffff" stroke="{col}" stroke-width="1.7"/>'
            )
        elif rr is not None:
            pa.append(
                f'<circle cx="{xa(rr):.1f}" cy="{yy:.1f}" r="4.0" fill="#ffffff" stroke="{col}" stroke-width="1.7"/>'
            )
        pa.append(
            f'<text class="oc-val" x="424" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" font-weight="{fw}" fill="{col}" font-family="Geist Mono, monospace">{mean_v:+.2f}</text>'
        )
        cur_y += 26.8

    pa.append(
        '<text x="274" y="430" text-anchor="middle" font-size="11.2" fill="#626a68">Inner-food radial correlation across cross-sections (−r)</text>'
    )

    def xb(val: float) -> float:
        v = min(0.95, max(-0.42, val))
        return 574.0 + (v - (-0.42)) / (0.95 - (-0.42)) * 238.0

    pb: list[str] = []
    for gv in [-0.3, 0.0, 0.3, 0.6, 0.9]:
        xx = xb(gv)
        st = "#111111" if abs(gv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(gv) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="76" x2="{xx:.1f}" y2="390" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        lbl = "0.0" if abs(gv) < 1e-6 else f"{gv:+.1f}"
        pb.append(
            f'<text x="{xx:.1f}" y="408" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{lbl}</text>'
        )

    cur_yb = 94.0
    prev_gb = pams[0]["group"]
    for r in pams:
        g_cat = "ab" if r["group"].startswith("ab") else r["group"]
        prev_cat = "ab" if prev_gb.startswith("ab") else prev_gb
        if g_cat != prev_cat:
            y_div = cur_yb - 15.0
            pb.append(
                f'<line x1="458" y1="{y_div:.1f}" x2="868" y2="{y_div:.1f}" stroke="#e5e8e7" stroke-width="1"/>'
            )
            cur_yb += 8.0
        prev_gb = r["group"]
        yy = cur_yb
        is_ltm = r["group"] == "ab_ltm"
        col = "#b4432c" if is_ltm else "#626a68"
        fw = "600" if is_ltm else "400"
        if is_ltm:
            pb.append(
                f'<rect x="458" y="{yy - 14.5:.1f}" width="410" height="29" rx="2" fill="#fcf3f0"/>'
            )
        pb.append(
            f'<text x="562" y="{yy + 4:.1f}" text-anchor="end" font-size="11.5" font-weight="{fw}" fill="{col if is_ltm else "#111111"}" font-family="Geist Mono, monospace">{esc(r["label"])}</text>'
        )

        ym = yy - 4.6
        yh = yy + 5.4
        ml_lo, ml_hi = (
            min(r["MaleCNS_L"], r["MaleCNS_R"]),
            max(r["MaleCNS_L"], r["MaleCNS_R"]),
        )
        fw_lo, fw_hi = (
            min(r["FlyWire_L"], r["FlyWire_R"]),
            max(r["FlyWire_L"], r["FlyWire_R"]),
        )
        pb.append(
            f'<line x1="{xb(ml_lo):.1f}" y1="{ym:.1f}" x2="{xb(ml_hi):.1f}" y2="{ym:.1f}" stroke="{col}" stroke-width="2.0"/>'
        )
        pb.append(
            f'<circle cx="{xb(r["MaleCNS_mean"]):.1f}" cy="{ym:.1f}" r="4.3" fill="{col if is_ltm else "#ffffff"}" stroke="{col}" stroke-width="1.8"/>'
        )
        pb.append(
            f'<line x1="{xb(fw_lo):.1f}" y1="{yh:.1f}" x2="{xb(fw_hi):.1f}" y2="{yh:.1f}" stroke="#111111" stroke-width="1.3" stroke-opacity="0.45"/>'
        )
        pb.append(
            f'<polygon points="{diamond_pts(xb(r["FlyWire_mean"]), yh, 4.1)}" fill="#ffffff" stroke="#111111" stroke-width="1.4"/>'
        )
        mean_b = 0.5 * (r["MaleCNS_mean"] + r["FlyWire_mean"])
        if abs(mean_b) < 0.005:
            mean_b = 0.0
        pb.append(
            f'<text class="oc-val" x="868" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" font-weight="{fw}" fill="{col}" font-family="Geist Mono, monospace">{mean_b:+.2f}</text>'
        )
        cur_yb += 32.5

    pb.append(
        '<text x="693" y="430" text-anchor="middle" font-size="11.2" fill="#626a68">DAN → KC split-half food-vs-reproductive sorting (r)</text>'
    )

    return f"""<svg viewBox="0 0 880 446" width="100%" role="img" aria-label="Whole-Mushroom-Body compartment survey contrasting concentric radial sorting and PAM dopamine splitting in the long-term alpha/beta lobe against the scrambled short-term gamma lobe">
  <rect x="0" y="0" width="880" height="446" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Long-term α/β forms a coax cable; short-term γ is flat</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Only α1 &amp; β2 long-term reward DANs split odors</text>

  <circle cx="18" cy="44" r="4.1" fill="#08735f"/>
  <text x="28" y="48" font-size="11.5" font-weight="500" fill="#08735f">α/β lobe (● L  ○ R)</text>
  <circle cx="164" cy="44" r="4.0" fill="#626a68"/>
  <text x="174" y="48" font-size="11.5" fill="#626a68">Peduncle &amp; short-term γ lobe</text>

  <circle cx="462" cy="44" r="4.3" fill="#b4432c"/>
  <text x="473" y="48" font-size="11.5" font-weight="500" fill="#b4432c">MaleCNS (L–R span)</text>
  <polygon points="{diamond_pts(620, 44, 4.1)}" fill="#ffffff" stroke="#111111" stroke-width="1.4"/>
  <text x="631" y="48" font-size="11.5" fill="#111111">FlyWire (lower track)</text>

  <line x1="440" y1="64" x2="440" y2="432" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


# ==============================================================================
# FINDING 4 FIGURES (Twin olfactory interneuron <0.5 um release-site tiling)
# ==============================================================================


def f4_fig1_hero_html(od: dict) -> str:
    """Return Finding 4 unified 880x664 minimal white-paper hero SVG with clear EM legend and twin-exclusion decay."""
    sl = od["dc4_slice"]
    sc = 8.8

    def render_dc4_panel(
        ox: float,
        oy_bottom: float,
        cell_a: tuple[str, str],
        cell_b: tuple[str, str],
        shared_pts: list[list[float]],
    ) -> str:
        def mx(yum: float) -> float:
            return ox + (yum - 185.0) * sc

        def my(xum: float) -> float:
            return oy_bottom - (xum - 424.0) * sc

        out: list[str] = []
        for cid, col in [cell_a, cell_b]:
            for loop in sl[cid]["loops"]:
                pts = " ".join(f"{mx(p[0]):.1f},{my(p[1]):.1f}" for p in loop)
                out.append(
                    f'<polygon points="{pts}" fill="{col}" fill-opacity="0.48" stroke="{col}" stroke-width="0.6"/>'
                )
        for cid, col in [cell_a, cell_b]:
            for yum, xum in sl[cid]["synapses"]:
                if 185.0 <= yum <= 213.0 and 424.0 <= xum <= 442.0:
                    out.append(
                        f'<circle cx="{mx(yum):.1f}" cy="{my(xum):.1f}" r="2.2" fill="{col}" stroke="#ffffff" stroke-width="0.65"/>'
                    )
        for yum, xum in shared_pts:
            if 185.0 <= yum <= 213.0 and 424.0 <= xum <= 442.0:
                out.append(
                    f'<circle cx="{mx(yum):.1f}" cy="{my(xum):.1f}" r="4.3" fill="#f5e23b" fill-opacity="0.96" stroke="#111111" stroke-width="1.4"/>'
                )
        return "".join(out)

    em_twins = render_dc4_panel(
        308.0,
        290.0,
        ("10096", "#08735f"),
        ("10459", "#b4432c"),
        sl["shared_10096_10459"],
    )
    em_nontwins = render_dc4_panel(
        604.0,
        290.0,
        ("10133", "#2b5c8f"),
        ("10459", "#b4432c"),
        sl["shared_10459_10133"],
    )
    sb_len = 5.0 * sc
    # Exact SVG coordinates of the 1 lonely shared T-bar in the twin DC4 slice ([189.85, 429.02])
    sh1_x = 308.0 + (189.85 - 185.0) * sc
    sh1_y = 290.0 - (429.02 - 424.0) * sc

    # Panel b: Horizontal grouped bars of Polyadic T-bar co-occupancy (Observed / Expected)
    sh = od["site_sharing"]
    rows_b = [
        ("Identical twins (lLN2F_a)", "Twin 1 + Twin 2", "aa", "#08735f"),
        ("Identical twins (lLN2F_b)", "Twin 1 + Twin 2", "bb", "#08735f"),
        ("Non-twin control (a + b)", "different subtypes, same axons", "ab", "#2b5c8f"),
    ]

    def xb(rat: float) -> float:
        r = min(1.18, max(0.0, rat))
        return 196.0 + (r / 1.18) * 196.0

    pb: list[str] = []
    for gv in [0.0, 0.25, 0.5, 0.75, 1.0]:
        xx = xb(gv)
        st = "#111111" if abs(gv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(gv - 1.0) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="448" x2="{xx:.1f}" y2="608" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="626" text-anchor="middle" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{gv:.2g}×</text>'
        )
    pb.append(
        f'<text x="{xb(1.0):.1f}" y="442" text-anchor="middle" font-size="10.4" fill="#111111" font-family="Geist Mono, monospace">chance</text>'
    )

    for idx, (lbl, sub, pk, col) in enumerate(rows_b):
        yy = 472.0 + idx * 55.0
        rm = sh["MaleCNS"][pk]["ratio"]
        rh = sh["Hemibrain"][pk]["ratio"]
        pb.append(
            f'<text x="186" y="{yy - 1:.1f}" text-anchor="end" font-size="11.8" font-weight="500" fill="#111111">{esc(lbl)}</text>'
        )
        pb.append(
            f'<text x="186" y="{yy + 13:.1f}" text-anchor="end" font-size="10.4" fill="#737b79">{esc(sub)}</text>'
        )
        pb.append(
            f'<rect x="{xb(0):.1f}" y="{yy - 13:.1f}" width="{xb(rm) - xb(0):.1f}" height="9.2" rx="1.8" fill="{col}"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb(rm) + 6:.1f}" y="{yy - 4.8:.1f}" font-size="10.6" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{rm:.2f}×</text>'
        )
        pb.append(
            f'<rect x="{xb(0):.1f}" y="{yy + 2.5:.1f}" width="{xb(rh) - xb(0):.1f}" height="9.2" rx="1.8" fill="{col}" fill-opacity="0.36" stroke="{col}" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb(rh) + 6:.1f}" y="{yy + 11.2:.1f}" font-size="10.6" font-weight="500" fill="{col}" font-family="Geist Mono, monospace">{rh:.2f}×</text>'
        )
    pb.append(
        '<text x="294" y="648" text-anchor="middle" font-size="11.2" fill="#626a68">Observed / expected sharing of single sensory T-bars</text>'
    )

    # Panel c: Plot OTHER-TWIN probability (1 - same_twin), so LOW = twin excluded (< 0.5 um), ~48% = random mixing!
    nc = od["neighbor_curves"]

    def xc_d(um: float) -> float:
        return 518.0 + (um / 4.6) * 338.0

    def yc_other(other_rate: float) -> float:
        r = min(0.56, max(-0.02, other_rate))
        return 606.0 - (r - (-0.02)) / (0.56 - (-0.02)) * 160.0

    pc: list[str] = []
    pc.append(
        f'<rect x="{xc_d(0.0):.1f}" y="446" width="{xc_d(0.5) - xc_d(0.0):.1f}" height="160" fill="#eef7f4"/>'
    )
    for rv in [0.0, 0.15, 0.30, 0.48]:
        yy = yc_other(rv)
        pc.append(
            f'<line x1="518" y1="{yy:.1f}" x2="856" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pc.append(
            f'<text x="510" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{round(rv * 100)}%</text>'
        )
    pc.append(
        '<text x="460" y="526" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 460 526)">Hits other twin (%)</text>'
    )
    for dv in [0, 0.5, 1, 2, 3, 4]:
        xx = xc_d(float(dv))
        pc.append(
            f'<text x="{xx:.1f}" y="626" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{dv:g}</text>'
        )

    pts_null = " ".join(
        f"{xc_d(pt[0]):.1f},{yc_other(1.0 - pt[1]):.1f}" for pt in nc["axon_null"]
    )
    pc.append(
        f'<polyline points="{pts_null}" fill="none" stroke="#737b79" stroke-width="1.6" stroke-dasharray="4,3"/>'
    )
    pc.append(
        f'<text class="oc-val" x="{xc_d(2.35):.1f}" y="{yc_other(0.525):.1f}" text-anchor="middle" font-size="10.6" fill="#626a68">~48% random 50/50 mixing</text>'
    )

    curve_styles = [
        ("MaleCNS", "#08735f"),
        ("FlyWire", "#b4432c"),
        ("Hemibrain", "#2b5c8f"),
        ("BANC", "#7a5c9e"),
    ]
    for ds, col in curve_styles:
        pts = " ".join(
            f"{xc_d(pt[0]):.1f},{yc_other(1.0 - pt[1]):.1f}" for pt in nc[ds]
        )
        pc.append(
            f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.2"/>'
        )
        for pt in nc[ds]:
            pc.append(
                f'<circle cx="{xc_d(pt[0]):.1f}" cy="{yc_other(1.0 - pt[1]):.1f}" r="3.0" fill="{col}"/>'
            )

    pc.append(
        f'<line x1="{xc_d(0.52):.1f}" y1="{yc_other(0.035):.1f}" x2="{xc_d(0.96):.1f}" y2="{yc_other(0.035):.1f}" stroke="#08735f" stroke-width="1.1" stroke-opacity="0.7"/>'
    )
    pc.append(
        f'<polygon points="{xc_d(0.49):.1f},{yc_other(0.035):.1f} {xc_d(0.56):.1f},{yc_other(0.035) - 2.8:.1f} {xc_d(0.56):.1f},{yc_other(0.035) + 2.8:.1f}" fill="#08735f"/>'
    )
    pc.append(
        f'<text class="oc-val" x="{xc_d(1.02):.1f}" y="{yc_other(0.02):.1f}" font-size="10.8" font-weight="600" fill="#08735f">&lt; 0.5 µm: other twin excluded (1–6%)</text>'
    )
    pc.append(
        '<text x="687" y="648" text-anchor="middle" font-size="11.2" fill="#626a68">3D distance to synapse on neighboring sensory axon (µm)</text>'
    )

    return f"""<svg viewBox="0 0 880 664" width="100%" role="img" aria-label="Minimal architectural diagram and side-by-side 2 micrometer DC4 3D EM slices contrasting identical twin interneurons against non-twin interneurons">
  <rect x="0" y="0" width="880" height="664" fill="#ffffff"/>

  <!-- ================= PANEL A: MINIMAL WHITE-PAPER SCHEMATIC + SIDE-BY-SIDE REAL 2 UM DC4 SLICES ================= -->
  <text x="12" y="20" font-size="14.2" font-weight="600" fill="#111111">a  Twin interneurons share every glomerulus &amp; axon, yet partition single release sites (&lt; 0.5 µm)</text>

  <!-- Column 1: Minimal architectural active-zone diagram on white canvas -->
  <text x="144" y="48" text-anchor="middle" font-size="12.4" font-weight="600" fill="#111111">Along one sensory axon</text>
  <text x="144" y="64" text-anchor="middle" font-size="10.6" fill="#737b79">1 sensory T-bar can hit multiple dendrites</text>
  <line x1="18" y1="74" x2="270" y2="74" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Top sub-row: Identical twins partition T-bars -->
  <text x="20" y="100" font-size="11.3" font-weight="600" fill="#08735f">Identical twins (Twin 1 vs Twin 2)</text>
  <text x="20" y="118" font-size="9.8" fill="#8b9391" font-family="Geist Mono, monospace">ORN sensory axon →</text>
  <line x1="20" y1="126" x2="266" y2="126" stroke="#111111" stroke-width="2.4" stroke-linecap="round"/>

  <line x1="60" y1="126" x2="60" y2="137" stroke="#111111" stroke-width="1.8"/><line x1="52" y1="137" x2="68" y2="137" stroke="#111111" stroke-width="2.0"/>
  <ellipse cx="60" cy="148" rx="7.2" ry="4.4" fill="#d9efe9" stroke="#08735f" stroke-width="1.5"/>

  <line x1="114" y1="126" x2="114" y2="137" stroke="#111111" stroke-width="1.8"/><line x1="106" y1="137" x2="122" y2="137" stroke="#111111" stroke-width="2.0"/>
  <ellipse cx="114" cy="148" rx="7.2" ry="4.4" fill="#d9efe9" stroke="#08735f" stroke-width="1.5"/>

  <line x1="176" y1="126" x2="176" y2="137" stroke="#111111" stroke-width="1.8"/><line x1="168" y1="137" x2="184" y2="137" stroke="#111111" stroke-width="2.0"/>
  <ellipse cx="176" cy="148" rx="7.2" ry="4.4" fill="#f7dfd8" stroke="#b4432c" stroke-width="1.5"/>

  <line x1="230" y1="126" x2="230" y2="137" stroke="#111111" stroke-width="1.8"/><line x1="222" y1="137" x2="238" y2="137" stroke="#111111" stroke-width="2.0"/>
  <ellipse cx="230" cy="148" rx="7.2" ry="4.4" fill="#f7dfd8" stroke="#b4432c" stroke-width="1.5"/>

  <text x="87" y="168" text-anchor="middle" font-size="10.4" font-weight="600" fill="#08735f">Twin 1 only</text>
  <text x="203" y="168" text-anchor="middle" font-size="10.4" font-weight="600" fill="#b4432c">Twin 2 only</text>
  <text x="20" y="189" font-size="10.6" fill="#737b79">Twins take separate T-bars (5× avoidance)</text>

  <line x1="20" y1="206" x2="268" y2="206" stroke="#ecefee" stroke-width="1"/>

  <!-- Bottom sub-row: Non-twin control co-occupies T-bars -->
  <text x="20" y="228" font-size="11.3" font-weight="600" fill="#2b5c8f">Non-twin control (Twin 2 vs subtype B)</text>
  <line x1="20" y1="250" x2="266" y2="250" stroke="#111111" stroke-width="2.4" stroke-linecap="round"/>

  <line x1="68" y1="250" x2="68" y2="261" stroke="#111111" stroke-width="1.8"/><line x1="59" y1="261" x2="77" y2="261" stroke="#111111" stroke-width="2.0"/>
  <circle cx="68" cy="273" r="10.2" fill="#f5e23b" fill-opacity="0.38" stroke="#8a7416" stroke-width="1.1"/>
  <circle cx="63.2" cy="273" r="4.4" fill="#b4432c"/><circle cx="72.8" cy="273" r="4.4" fill="#2b5c8f"/>

  <line x1="144" y1="250" x2="144" y2="261" stroke="#111111" stroke-width="1.8"/><line x1="135" y1="261" x2="153" y2="261" stroke="#111111" stroke-width="2.0"/>
  <circle cx="144" cy="273" r="10.2" fill="#f5e23b" fill-opacity="0.38" stroke="#8a7416" stroke-width="1.1"/>
  <circle cx="139.2" cy="273" r="4.4" fill="#b4432c"/><circle cx="148.8" cy="273" r="4.4" fill="#2b5c8f"/>

  <line x1="220" y1="250" x2="220" y2="261" stroke="#111111" stroke-width="1.8"/><line x1="211" y1="261" x2="229" y2="261" stroke="#111111" stroke-width="2.0"/>
  <circle cx="220" cy="273" r="10.2" fill="#f5e23b" fill-opacity="0.38" stroke="#8a7416" stroke-width="1.1"/>
  <circle cx="215.2" cy="273" r="4.4" fill="#b4432c"/><circle cx="224.8" cy="273" r="4.4" fill="#2b5c8f"/>

  <text x="20" y="304" font-size="10.6" fill="#3b3b3b">Different subtypes share T-bars freely (0.98×)</text>
  <circle cx="25" cy="324" r="4.2" fill="#f5e23b" stroke="#111111" stroke-width="1.3"/>
  <text x="36" y="328" font-size="10.5" font-weight="500" fill="#111111">= 1 T-bar shared by BOTH cells at once</text>

  <!-- Vertical hairline divider 1 -->
  <line x1="286" y1="42" x2="286" y2="362" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Shared visual key across both 2 um EM slice panels -->
  <rect x="304" y="79" width="12" height="8" rx="1.5" fill="#08735f" fill-opacity="0.45" stroke="#08735f" stroke-width="0.7"/>
  <text x="321" y="87" font-size="10.2" fill="#626a68">3D dendrite branch</text>
  <circle cx="446" cy="83" r="2.6" fill="#08735f"/>
  <circle cx="454" cy="83" r="2.6" fill="#b4432c"/>
  <circle cx="462" cy="83" r="2.6" fill="#2b5c8f"/>
  <text x="470" y="87" font-size="10.2" fill="#626a68">T-bar onto 1 cell only</text>
  <circle cx="608" cy="83" r="4.2" fill="#f5e23b" stroke="#111111" stroke-width="1.3"/>
  <text x="618" y="87" font-size="10.2" font-weight="600" fill="#111111">Shared T-bar (hits BOTH cells)</text>

  <!-- Column 2: REAL 2 UM DC4 SLICE — IDENTICAL TWINS (10096 vs 10459) -->
  <text x="431" y="48" text-anchor="middle" font-size="12.4" font-weight="600" fill="#08735f">Identical twins · 2 µm DC4 EM slice</text>
  <text x="431" y="64" text-anchor="middle" font-size="10.6" fill="#737b79">Twin 1 (green, 10096) vs Twin 2 (red, 10459)</text>
  <rect x="300" y="98" width="262" height="202" fill="#fcfdfd" stroke="#dfe4e2" stroke-width="1"/>
  {em_twins}
  <!-- Direct short callout in open lower-left corner right below the single shared T-bar -->
  <line x1="{sh1_x - 1:.1f}" y1="{sh1_y + 6:.1f}" x2="{sh1_x - 6:.1f}" y2="277" stroke="#111111" stroke-width="1.1" stroke-opacity="0.7"/>
  <text x="310" y="290" font-size="10.2" font-weight="600" fill="#111111">Only 1 shared T-bar</text>

  <circle cx="306" cy="318" r="3.6" fill="#08735f"/>
  <text x="314" y="322" font-size="10.4" fill="#111111">Twin 1 only (36)</text>
  <circle cx="408" cy="318" r="3.6" fill="#b4432c"/>
  <text x="416" y="322" font-size="10.4" fill="#111111">Twin 2 only (75)</text>
  <line x1="{558.0 - sb_len:.1f}" y1="318" x2="558.0" y2="318" stroke="#111111" stroke-width="2.0"/>
  <text x="{558.0 - 0.5 * sb_len:.1f}" y="332" text-anchor="middle" font-size="9.8" fill="#626a68" font-family="Geist Mono, monospace">5 µm</text>
  <text x="302" y="350" font-size="11.2" font-weight="600" fill="#08735f">Separate pockets · 1 shared T-bar</text>

  <!-- Vertical hairline divider 2 -->
  <line x1="580" y1="98" x2="580" y2="362" stroke="#e5e8e7" stroke-width="1"/>
  <line x1="580" y1="42" x2="580" y2="70" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Column 3: REAL 2 UM DC4 SLICE — NON-TWIN CONTROL IN EXACT SAME SLICE (10459 vs 10133) -->
  <text x="727" y="48" text-anchor="middle" font-size="12.4" font-weight="600" fill="#2b5c8f">Non-twin control · same 2 µm DC4 slice</text>
  <text x="727" y="64" text-anchor="middle" font-size="10.6" fill="#737b79">Same Twin 2 (red, 10459) vs subtype B (blue, 10133)</text>
  <rect x="596" y="98" width="262" height="202" fill="#fcfdfd" stroke="#dfe4e2" stroke-width="1"/>
  {em_nontwins}
  <circle cx="602" cy="318" r="3.6" fill="#b4432c"/>
  <text x="610" y="322" font-size="10.4" fill="#111111">Twin 2 only (75)</text>
  <circle cx="702" cy="318" r="3.6" fill="#2b5c8f"/>
  <text x="710" y="322" font-size="10.4" fill="#111111">Subtype B only (132)</text>
  <text x="598" y="350" font-size="11.2" font-weight="600" fill="#111111">Overlapping branches · 26 shared T-bars</text>

  <!-- ================= PANEL B & C: BOTTOM 2-UP QUANTITATIVE PILLARS ================= -->
  <line x1="12" y1="380" x2="868" y2="380" stroke="#e5e8e7" stroke-width="1"/>

  <text x="12" y="406" font-size="14.2" font-weight="600" fill="#111111">b  Twins avoid sharing single T-bars; non-twins share freely</text>
  <rect x="14" y="420" width="11" height="8.8" rx="1.5" fill="#08735f"/>
  <text x="30" y="428.5" font-size="11.6" fill="#111111">MaleCNS (whole brain)</text>
  <rect x="184" y="420" width="11" height="8.8" rx="1.5" fill="#08735f" fill-opacity="0.36" stroke="#08735f" stroke-width="1.1"/>
  <text x="200" y="428.5" font-size="11.6" fill="#626a68">Hemibrain</text>
  {"".join(pb)}

  <line x1="442" y1="392" x2="442" y2="652" stroke="#e5e8e7" stroke-width="1"/>

  <text x="458" y="406" font-size="14.2" font-weight="600" fill="#111111">c  3D &lt; 0.5 µm pockets exclude Twin 2 even on neighbor axons</text>
  <line x1="458" y1="425" x2="474" y2="425" stroke="#08735f" stroke-width="2.4"/>
  <text x="479" y="429" font-size="11.6" fill="#111111">MaleCNS</text>
  <line x1="548" y1="425" x2="564" y2="425" stroke="#b4432c" stroke-width="2.4"/>
  <text x="569" y="429" font-size="11.6" fill="#111111">FlyWire</text>
  <line x1="630" y1="425" x2="646" y2="425" stroke="#2b5c8f" stroke-width="2.4"/>
  <text x="651" y="429" font-size="11.6" fill="#111111">Hemibrain</text>
  <line x1="728" y1="425" x2="744" y2="425" stroke="#7a5c9e" stroke-width="2.4"/>
  <text x="749" y="429" font-size="11.6" fill="#111111">BANC</text>
  {"".join(pc)}
</svg>"""


def f4_fig2_blind_matching_html(od: dict) -> str:
    """Return Finding 4 Fig. 2 unified 880x390 SVG: 302/306 single-glomerulus & 12-16 cell blind pairing."""
    gcls = od["glom_class"]
    mm = od["multi_type_match"]

    def xa(pct: float) -> float:
        return 146.0 + (pct / 100.0) * 224.0

    pa: list[str] = []
    for pv in [0, 33.3, 66.7, 100]:
        xx = xa(pv)
        st = "#111111" if abs(pv - 33.3) < 0.2 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(pv - 33.3) < 0.2 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="82" x2="{xx:.1f}" y2="332" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        lbl = "33% chance" if abs(pv - 33.3) < 0.2 else f"{round(pv)}%"
        pa.append(
            f'<text x="{xx:.1f}" y="352" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{lbl}</text>'
        )

    for idx, r in enumerate(gcls):
        yy = 110.0 + idx * 58.0
        pct = 100.0 * r["correct"] / r["total"]
        pa.append(
            f'<text x="136" y="{yy - 1:.1f}" text-anchor="end" font-size="12.2" font-weight="500" fill="#111111">{esc(r["dataset"])}</text>'
        )
        pa.append(
            f'<text x="136" y="{yy + 14:.1f}" text-anchor="end" font-size="10.5" fill="#737b79">Lobes: {esc(r["lobes"])}</text>'
        )
        pa.append(
            f'<rect x="{xa(0):.1f}" y="{yy - 10:.1f}" width="{xa(pct) - xa(0):.1f}" height="19" rx="2" fill="#08735f"/>'
        )
        pa.append(
            f'<text class="oc-val" x="424" y="{yy + 4:.1f}" text-anchor="end" font-size="11.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{r["correct"]}/{r["total"]}</text>'
        )
    pa.append(
        '<text x="258" y="376" text-anchor="middle" font-size="11.2" fill="#626a68">Single-glomerulus blind twin accuracy (302 / 306 = 98.7%)</text>'
    )

    methods = [
        ("&lt; 0.5 µm release-site avoidance", "positions", "#08735f"),
        ("Total synapse count similarity", "counts", "#626a68"),
        ("Single-axon contact similarity", "axon", "#626a68"),
        ("Whole-lobe odor-channel tuning", "channel", "#626a68"),
    ]

    def xb(pct: float) -> float:
        return 632.0 + (pct / 100.0) * 182.0

    pb: list[str] = []
    for pv in [0, 50, 100]:
        xx = xb(float(pv))
        pb.append(
            f'<line x1="{xx:.1f}" y1="82" x2="{xx:.1f}" y2="332" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="352" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{pv}%</text>'
        )

    for idx, (lbl_html, mk, col) in enumerate(methods):
        yy = 110.0 + idx * 58.0
        c6 = mm["six_types_4brains"][mk]
        c8 = mm["eight_types_3brains"][mk]
        p6 = 100.0 * c6 / 42.0
        p8 = 100.0 * c8 / 48.0
        fw = "600" if mk == "positions" else "400"
        pb.append(
            f'<text x="622" y="{yy + 4:.1f}" text-anchor="end" font-size="11.8" font-weight="{fw}" fill="{col if mk == "positions" else "#111111"}">{lbl_html}</text>'
        )
        pb.append(
            f'<rect x="{xb(0):.1f}" y="{yy - 12:.1f}" width="{xb(p6) - xb(0):.1f}" height="9.5" rx="1.8" fill="{col}"/>'
        )
        pb.append(
            f'<rect x="{xb(0):.1f}" y="{yy + 2.5:.1f}" width="{xb(p8) - xb(0):.1f}" height="9.5" rx="1.8" fill="{col}" fill-opacity="0.40"/>'
        )
        pb.append(
            f'<text class="oc-val" x="868" y="{yy - 3:.1f}" text-anchor="end" font-size="10.8" font-weight="{fw}" fill="{col}" font-family="Geist Mono, monospace">{c6}/42</text>'
        )
        pb.append(
            f'<text class="oc-val" x="868" y="{yy + 12:.1f}" text-anchor="end" font-size="10.8" fill="{col}" font-family="Geist Mono, monospace">{c8}/48</text>'
        )
    pb.append(
        '<text x="723" y="376" text-anchor="middle" font-size="11.2" fill="#626a68">Simultaneous twin-pair recovery out of 10,395+ pairings</text>'
    )

    return f"""<svg viewBox="0 0 880 390" width="100%" role="img" aria-label="Blind twin identification from sub-micron release-site avoidance in single glomeruli and across 6 to 8 interneuron subtypes at once">
  <rect x="0" y="0" width="880" height="390" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Blind twin ID in single glomeruli (302 / 306)</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Matching 12–16 cells across 6–8 subtypes</text>

  <text x="12" y="47" font-size="11.6" fill="#626a68">Pairing 4 unlabeled lLN2F cells per lobe from one glomerulus alone</text>
  <rect x="456" y="38.5" width="11" height="8.8" rx="1.5" fill="#08735f"/>
  <text x="472" y="47" font-size="11.6" fill="#111111">6 subtypes (4 brains)</text>
  <rect x="614" y="38.5" width="11" height="8.8" rx="1.5" fill="#08735f" fill-opacity="0.40"/>
  <text x="630" y="47" font-size="11.6" fill="#626a68">8 subtypes (3 complete brains)</text>

  <line x1="440" y1="64" x2="440" y2="378" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f4_fig3_surface_and_macro_html(od: dict) -> str:
    """Return Finding 4 Fig. 3 unified 880x398 SVG: 3D dendritic mesh proximity & matched global odor tuning."""
    sp = od["surface_proximity"]["neither"]
    by_pair: dict[str, list[tuple[float, float]]] = {"aa": [], "bb": [], "ab": []}
    for r in sp:
        if 250 <= r["nm"] <= 2000:
            by_pair[r["pair"]].append((r["nm"] / 1000.0, r["ratio"]))

    def xa(um: float) -> float:
        return 74.0 + ((um - 0.15) / (2.10 - 0.15)) * 340.0

    def ya(rat: float) -> float:
        return 342.0 - (rat / 1.28) * 260.0

    pa: list[str] = []
    pa.append(
        f'<rect x="74" y="82" width="{xa(0.5) - 74.0:.1f}" height="260" fill="#eef7f4"/>'
    )
    for rv in [0.0, 0.5, 1.0]:
        yy = ya(rv)
        st = "#111111" if abs(rv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(rv - 1.0) < 1e-6 else ""
        pa.append(
            f'<line x1="74" y1="{yy:.1f}" x2="414" y2="{yy:.1f}" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="66" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{rv:.1f}×</text>'
        )
    pa.append(
        '<text x="20" y="212" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 20 212)">Both dendrites within radius r (obs/exp)</text>'
    )
    for uv in [0.25, 0.5, 1.0, 2.0]:
        xx = xa(uv)
        pa.append(
            f'<text x="{xx:.1f}" y="362" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{uv:g}</text>'
        )

    for pk, col, dash in [
        ("ab", "#2b5c8f", ""),
        ("aa", "#08735f", ""),
        ("bb", "#b4432c", "5,3"),
    ]:
        pts = " ".join(f"{xa(u):.1f},{ya(rt):.1f}" for u, rt in by_pair[pk])
        da = f' stroke-dasharray="{dash}"' if dash else ""
        pa.append(
            f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.4"{da}/>'
        )
        for u, rt in by_pair[pk]:
            if pk == "bb":
                pa.append(
                    f'<rect x="{xa(u) - 3.8:.1f}" y="{ya(rt) - 3.8:.1f}" width="7.6" height="7.6" rx="1.3" fill="#ffffff" stroke="{col}" stroke-width="1.8"/>'
                )
            else:
                pa.append(
                    f'<circle cx="{xa(u):.1f}" cy="{ya(rt):.1f}" r="4.3" fill="{col}"/>'
                )

    pa.append(
        '<text x="240" y="386" text-anchor="middle" font-size="11.2" fill="#626a68">3D radius r around non-contacted sensory boutons (µm)</text>'
    )

    tm = od["twin_macro"]
    aa = {(r["dataset"], r["lobe"], r["pair"]): r["bal_acc"] for r in od["antenna_acc"]}

    def xb(val: float) -> float:
        return 586.0 + (val - 0.38) / (0.98 - 0.38) * 266.0

    pb: list[str] = []
    for vv in [0.5, 0.7, 0.9]:
        xx = xb(vv)
        st = "#111111" if abs(vv - 0.5) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(vv - 0.5) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="344" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        lbl = "0.50 (50/50)" if abs(vv - 0.5) < 1e-6 else f"{vv:.2f}"
        pb.append(
            f'<text x="{xx:.1f}" y="362" text-anchor="middle" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{lbl}</text>'
        )

    for idx, r in enumerate(tm):
        yy = 88.0 + idx * 19.0
        acc = aa[(r["dataset"], r["lobe"], r["pair"])]
        short = f"{r['dataset']} {r['lobe']} · {r['pair'][-1].upper()}"
        pb.append(
            f'<text x="576" y="{yy + 3.5:.1f}" text-anchor="end" font-size="10.6" fill="#626a68">{esc(short)}</text>'
        )
        pb.append(
            f'<line x1="{xb(acc):.1f}" y1="{yy:.1f}" x2="{xb(r["odor_corr"]):.1f}" y2="{yy:.1f}" stroke="#dce1df" stroke-width="1.8"/>'
        )
        pb.append(
            f'<circle cx="{xb(acc):.1f}" cy="{yy:.1f}" r="3.9" fill="#ffffff" stroke="#626a68" stroke-width="1.7"/>'
        )
        pb.append(
            f'<circle cx="{xb(r["odor_corr"]):.1f}" cy="{yy:.1f}" r="4.1" fill="#08735f"/>'
        )
    pb.append(
        '<text x="706" y="386" text-anchor="middle" font-size="11.2" fill="#626a68">Odor-tuning correlation vs. left/right antenna split</text>'
    )

    return f"""<svg viewBox="0 0 880 398" width="100%" role="img" aria-label="3D dendritic membrane partitioning below 0.5 micrometers paired with identical global odor tuning across 14 antennal lobes">
  <rect x="0" y="0" width="880" height="398" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Twin 3D dendrite branches physically repel &lt; 0.5 µm</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Twins keep identical odor tuning &amp; 50/50 antenna mix</text>

  <circle cx="18" cy="44" r="4.3" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" fill="#111111">Twin A1+A2</text>
  <rect x="118.2" y="40.2" width="7.6" height="7.6" rx="1.3" fill="#ffffff" stroke="#b4432c" stroke-width="1.8"/>
  <text x="132" y="48" font-size="11.6" fill="#111111">Twin B1+B2</text>
  <circle cx="226" cy="44" r="4.3" fill="#2b5c8f"/>
  <text x="236" y="48" font-size="11.6" font-weight="500" fill="#2b5c8f">Non-twin A+B control</text>

  <circle cx="462" cy="44" r="4.2" fill="#08735f"/>
  <text x="472" y="48" font-size="11.4" font-weight="500" fill="#08735f">Same odor tuning (r = 0.71–0.90)</text>
  <circle cx="678" cy="44" r="4.0" fill="#ffffff" stroke="#626a68" stroke-width="1.7"/>
  <text x="688" y="48" font-size="11.4" fill="#626a68">L/R antenna (50% = equal)</text>

  <line x1="440" y1="64" x2="440" y2="386" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f4_fig4_census_html(od: dict) -> str:
    """Return Finding 4 Fig. 4 unified 880x442 SVG with vertically separated MaleCNS & Hemibrain tracks."""
    subs = sorted(od["subtype_ratios"], key=lambda r: r["MaleCNS_ratio"] or 9.0)
    cen = od["ln_vs_pn_census"]

    def xa(rat: float) -> float:
        r = min(1.58, max(0.0, rat))
        return 118.0 + (r / 1.58) * 252.0

    pa: list[str] = []
    for rv in [0.0, 0.5, 1.0, 1.5]:
        xx = xa(rv)
        st = "#111111" if abs(rv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(rv - 1.0) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="76" x2="{xx:.1f}" y2="388" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        lbl = "1.0× chance" if abs(rv - 1.0) < 1e-6 else f"{rv:.1f}×"
        pa.append(
            f'<text x="{xx:.1f}" y="406" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{lbl}</text>'
        )

    for idx, r in enumerate(subs):
        yy = 94.0 + idx * 34.5
        mr = r["MaleCNS_ratio"]
        hr = r["Hemibrain_ratio"]
        is_hi = mr is not None and mr > 1.0
        col = "#b4432c" if is_hi else "#08735f"
        fw = "600" if is_hi else "500"
        if is_hi:
            pa.append(
                f'<rect x="12" y="{yy - 15:.1f}" width="416" height="30" rx="2" fill="#fcf3f0"/>'
            )
        pa.append(
            f'<text x="108" y="{yy + 4:.1f}" text-anchor="end" font-size="11.6" font-weight="{fw}" fill="{col if is_hi else "#111111"}" font-family="Geist Mono, monospace">{esc(r["type"])}</text>'
        )
        ym = yy - 4.8 if hr is not None else yy
        if mr is not None:
            pa.append(
                f'<line x1="{xa(1.0):.1f}" y1="{ym:.1f}" x2="{xa(mr):.1f}" y2="{ym:.1f}" stroke="{col}" stroke-width="2.0" stroke-opacity="0.55"/>'
            )
            pa.append(f'<circle cx="{xa(mr):.1f}" cy="{ym:.1f}" r="4.4" fill="{col}"/>')
            pa.append(
                f'<text class="oc-val" x="424" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{mr:.2f}×</text>'
            )
        if hr is not None:
            yh = yy + 5.8
            pa.append(
                f'<line x1="{xa(1.0):.1f}" y1="{yh:.1f}" x2="{xa(hr):.1f}" y2="{yh:.1f}" stroke="#111111" stroke-width="1.2" stroke-opacity="0.32"/>'
            )
            pa.append(
                f'<polygon points="{diamond_pts(xa(hr), yh, 4.2)}" fill="#ffffff" stroke="#111111" stroke-width="1.4"/>'
            )
    pa.append(
        '<text x="244" y="428" text-anchor="middle" font-size="11.2" fill="#626a68">Observed / expected shared sensory T-bars across 9 twin LN subtypes</text>'
    )

    bars = [
        (
            "Local interneurons (MaleCNS)",
            "broadly branching inhibitory LNs",
            cen["MaleCNS"]["LN_under_half"],
            cen["MaleCNS"]["LN_total"],
            "#08735f",
        ),
        (
            "Projection neurons (MaleCNS)",
            "sister output PNs (control class)",
            cen["MaleCNS"]["PN_under_half"],
            cen["MaleCNS"]["PN_total"],
            "#626a68",
        ),
        (
            "Local interneurons (Hemibrain)",
            "partial volume LN pairs",
            cen["Hemibrain"]["LN_under_half"],
            cen["Hemibrain"]["LN_total"],
            "#08735f",
        ),
        (
            "Projection neurons (Hemibrain)",
            "sister output PNs (control class)",
            cen["Hemibrain"]["PN_under_half"],
            cen["Hemibrain"]["PN_total"],
            "#626a68",
        ),
    ]

    def xb(pct: float) -> float:
        return 642.0 + (pct / 65.0) * 168.0

    pb: list[str] = []
    for pv in [0, 20, 40, 60]:
        xx = xb(float(pv))
        pb.append(
            f'<line x1="{xx:.1f}" y1="76" x2="{xx:.1f}" y2="388" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="406" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{pv}%</text>'
        )

    for idx, (lbl, sub, num, den, col) in enumerate(bars):
        yy = 120.0 + idx * 72.0
        pct = 100.0 * num / den
        fw = "600" if col == "#08735f" else "500"
        pb.append(
            f'<text x="632" y="{yy - 1:.1f}" text-anchor="end" font-size="11.8" font-weight="{fw}" fill="#111111">{esc(lbl)}</text>'
        )
        pb.append(
            f'<text x="632" y="{yy + 14:.1f}" text-anchor="end" font-size="10.4" fill="#737b79">{esc(sub)}</text>'
        )
        pb.append(
            f'<rect x="{xb(0):.1f}" y="{yy - 9:.1f}" width="{xb(pct) - xb(0):.1f}" height="18" rx="2" fill="{col}"/>'
        )
        pb.append(
            f'<text class="oc-val" x="868" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="{fw}" fill="{col}" font-family="Geist Mono, monospace">{num}/{den}</text>'
        )
    pb.append(
        '<text x="706" y="428" text-anchor="middle" font-size="11.2" fill="#626a68">Same-type pairs with &lt; 0.5× T-bar sharing (%)</text>'
    )

    return f"""<svg viewBox="0 0 880 442" width="100%" role="img" aria-label="Eight of nine multi-copy local interneuron subtypes tile sensory release sites while lLN2X11 co-clusters and projection neurons rarely tile">
  <rect x="0" y="0" width="880" height="442" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  8 of 9 twin LN subtypes tile; lLN2X11 co-clusters</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Tiling is common in LNs, rare in sister PNs</text>

  <circle cx="18" cy="44" r="4.4" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" fill="#111111">MaleCNS</text>
  <polygon points="{diamond_pts(110, 44, 4.2)}" fill="#ffffff" stroke="#111111" stroke-width="1.4"/>
  <text x="121" y="48" font-size="11.6" fill="#626a68">Hemibrain (lower track)</text>
  <circle cx="282" cy="44" r="4.4" fill="#b4432c"/>
  <text x="292" y="48" font-size="11.6" font-weight="500" fill="#b4432c">lLN2X11 (1.47×)</text>

  <text x="456" y="48" font-size="11.6" fill="#626a68">All same-type pairs in the antennal lobe with ≥ 30 expected shared sites</text>

  <line x1="440" y1="64" x2="440" y2="428" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""
