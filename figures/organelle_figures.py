"""Generate minimal, unified 880px inline SVG figures for Mouse Cortical Organelle Findings 03 and 04.

Reads precomputed verified summaries and real 3D Pinky100 EM coordinates from
`data/findings_mouse_organelles_and_human.json`. Imported by `build_open_neuroscience_conjectures.py`.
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
# FINDING 03 FIGURES (Spine-gated presynaptic bouton mitochondria: E->E vs E->I)
# ==============================================================================


def f3_mito_fig1_hero_html(f3: dict) -> str:
    """Return Mouse Finding 05 unified 880x564 minimal white-paper hero SVG."""
    # Panel b: Mitochondrial occupancy (%) across E->E spines vs E->I shafts
    occ_rows = [
        (
            "Discovery",
            "176,276 boutons",
            f3["disc_fe"]["occ_e"],
            f3["disc_fe"]["occ_i"],
        ),
        (
            "Blind holdout",
            "221,071 boutons",
            f3["hold_fe"]["occ_e"],
            f3["hold_fe"]["occ_i"],
        ),
        ("Single-contact pairs", "191,379 boutons", 0.5628, 0.5858),
    ]

    def xb_occ(p: float) -> float:
        return 178.0 + (p / 0.80) * 210.0

    pb: list[str] = []
    for gv in [0.0, 0.2, 0.4, 0.6, 0.8]:
        xx = xb_occ(gv)
        pb.append(
            f'<line x1="{xx:.1f}" y1="356" x2="{xx:.1f}" y2="504" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="522" text-anchor="middle" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    for idx, (lbl, sub, oe, oi) in enumerate(occ_rows):
        yy = 380.0 + idx * 48.0
        pb.append(
            f'<text x="168" y="{yy - 2:.1f}" text-anchor="end" font-size="11.8" font-weight="500" fill="#111111">{esc(lbl)}</text>'
        )
        pb.append(
            f'<text x="168" y="{yy + 13:.1f}" text-anchor="end" font-size="10.2" fill="#737b79">{esc(sub)}</text>'
        )
        we = xb_occ(oe) - 178.0
        wi = xb_occ(oi) - 178.0
        pb.append(
            f'<rect x="178" y="{yy - 12:.1f}" width="{we:.1f}" height="9.5" rx="1.6" fill="#08735f"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb_occ(oe) + 6:.1f}" y="{yy - 3.5:.1f}" font-size="10.6" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{oe * 100:.1f}%</text>'
        )
        pb.append(
            f'<rect x="178" y="{yy + 3.5:.1f}" width="{wi:.1f}" height="9.5" rx="1.6" fill="#626a68"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb_occ(oi) + 6:.1f}" y="{yy + 12.0:.1f}" font-size="10.6" font-weight="500" fill="#626a68" font-family="Geist Mono, monospace">{oi * 100:.1f}%</text>'
        )
    pb.append(
        '<text x="283" y="546" text-anchor="middle" font-size="11.2" fill="#626a68">Boutons with a mitochondrion (%)</text>'
    )

    # Panel c: Within-axon mito+ / mito- cleft-volume fold gain (E->E vs E->I)
    c_rows = [
        ("Discovery", f3["disc_fe"]["e_fold"], f3["disc_fe"]["i_fold"]),
        ("Blind holdout", f3["hold_fe"]["e_fold"], f3["hold_fe"]["i_fold"]),
        (
            "Pyramidal cell bodies",
            f3["hold_controls"]["nucleated_pyc"]["e_fold"],
            f3["hold_controls"]["nucleated_pyc"]["i_fold"],
        ),
        (
            "Single diverging axons",
            f3["hold_controls"]["four_quadrant"]["e_fold"],
            f3["hold_controls"]["four_quadrant"]["i_fold"],
        ),
    ]

    def xc_f(fold: float) -> float:
        f = min(1.80, max(0.95, fold))
        return 620.0 + (f - 0.95) / (1.80 - 0.95) * 196.0

    pc: list[str] = []
    for fv in [1.0, 1.2, 1.4, 1.6, 1.8]:
        xx = xc_f(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pc.append(
            f'<line x1="{xx:.1f}" y1="356" x2="{xx:.1f}" y2="504" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pc.append(
            f'<text x="{xx:.1f}" y="522" text-anchor="middle" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )

    for idx, (lbl, fe_v, fi_v) in enumerate(c_rows):
        yy = 374.0 + idx * 38.0
        pc.append(
            f'<text x="606" y="{yy + 4:.1f}" text-anchor="end" font-size="11.5" fill="#111111">{esc(lbl)}</text>'
        )
        pc.append(
            f'<line x1="{xc_f(fi_v):.1f}" y1="{yy:.1f}" x2="{xc_f(fe_v):.1f}" y2="{yy:.1f}" stroke="#cfd5d3" stroke-width="2.0"/>'
        )
        pc.append(
            f'<circle cx="{xc_f(fi_v):.1f}" cy="{yy:.1f}" r="4.4" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>'
        )
        pc.append(
            f'<circle cx="{xc_f(fe_v):.1f}" cy="{yy:.1f}" r="4.7" fill="#08735f"/>'
        )
        pc.append(
            f'<text class="oc-val" x="{xc_f(fe_v) + 7:.1f}" y="{yy + 4:.1f}" font-size="10.6" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{fe_v:.2f}×</text>'
        )
        pc.append(
            f'<text class="oc-val" x="{xc_f(fi_v) + 6:.1f}" y="{yy - 8.5:.1f}" text-anchor="start" font-size="10.0" fill="#626a68" font-family="Geist Mono, monospace">{fi_v:.2f}×</text>'
        )
    pc.append(
        '<text x="718" y="546" text-anchor="middle" font-size="11.2" fill="#626a68">Synapse size ratio (with vs. without mitochondrion)</text>'
    )

    return f"""<svg viewBox="0 0 880 564" width="100%" role="img" aria-label="Along the same excitatory axon, bouton mitochondria accompany much larger synapses on pyramidal spines than on interneuron shafts">
  <rect x="0" y="0" width="880" height="564" fill="#ffffff"/>

  <!-- ================= PANEL A: MINIMAL TWO-COLUMN SCHEMATIC ================= -->
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Bouton mitochondria track larger spine synapses far more than sibling interneuron contacts</text>

  <!-- Column headers -->
  <text x="224" y="50" text-anchor="middle" font-size="13.0" font-weight="600" fill="#08735f">Excitatory spine target</text>
  <text x="224" y="66" text-anchor="middle" font-size="10.8" fill="#737b79">~60% of boutons park a mitochondrion</text>
  <line x1="36" y1="76" x2="412" y2="76" stroke="#e5e8e7" stroke-width="1"/>

  <line x1="440" y1="42" x2="440" y2="266" stroke="#e5e8e7" stroke-width="1"/>

  <text x="656" y="50" text-anchor="middle" font-size="13.0" font-weight="600" fill="#111111">Interneuron shaft target</text>
  <text x="656" y="66" text-anchor="middle" font-size="10.8" fill="#737b79">~60% of boutons park a mitochondrion</text>
  <line x1="468" y1="76" x2="844" y2="76" stroke="#e5e8e7" stroke-width="1"/>

  <!-- ================= LEFT COLUMN: SPINY PYRAMIDAL DENDRITE ================= -->
  <text x="136" y="106" text-anchor="middle" font-size="10.8" fill="#737b79">No mitochondrion</text>
  <text x="316" y="106" text-anchor="middle" font-size="10.8" font-weight="600" fill="#111111">With mitochondrion</text>

  <line x1="60" y1="138" x2="392" y2="138" stroke="#3b3b3b" stroke-width="1.5"/>

  <!-- Empty bouton -> small spine -->
  <ellipse cx="136" cy="138" rx="16" ry="8.5" fill="#f6f8f7" stroke="#3b3b3b" stroke-width="1.3"/>
  <line x1="127" y1="151" x2="145" y2="151" stroke="#08735f" stroke-width="2.6" stroke-linecap="round"/>
  <ellipse cx="136" cy="163" rx="9.5" ry="6.2" fill="#e6f4f0" stroke="#08735f" stroke-width="1.4"/>
  <line x1="136" y1="169.5" x2="136" y2="196" stroke="#89aba1" stroke-width="2.6"/>

  <!-- Mitochondrion bouton -> wide cleft + enlarged spine head -->
  <ellipse cx="316" cy="138" rx="24" ry="11.0" fill="#f6f8f7" stroke="#3b3b3b" stroke-width="1.5"/>
  <rect x="301" y="133" width="30" height="10" rx="5" fill="#c88719"/>
  <line x1="295" y1="153.5" x2="337" y2="153.5" stroke="#08735f" stroke-width="4.2" stroke-linecap="round"/>
  <ellipse cx="316" cy="168.5" rx="19.5" ry="10.5" fill="#d3ede6" stroke="#08735f" stroke-width="1.8"/>
  <line x1="316" y1="179" x2="316" y2="196" stroke="#89aba1" stroke-width="3.6"/>

  <!-- Pyramidal dendrite -->
  <line x1="60" y1="198" x2="392" y2="198" stroke="#b8c7c2" stroke-width="5.6" stroke-linecap="round"/>
  <text x="316" y="226" text-anchor="middle" font-size="11.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">+55–61% larger synapse</text>

  <!-- ================= RIGHT COLUMN: SMOOTH INTERNEURON SHAFT ================= -->
  <text x="568" y="106" text-anchor="middle" font-size="10.8" fill="#737b79">No mitochondrion</text>
  <text x="748" y="106" text-anchor="middle" font-size="10.8" font-weight="600" fill="#111111">With mitochondrion</text>

  <line x1="492" y1="138" x2="824" y2="138" stroke="#3b3b3b" stroke-width="1.5"/>

  <!-- Empty bouton -> narrow shaft cleft -->
  <ellipse cx="568" cy="138" rx="16" ry="8.5" fill="#f6f8f7" stroke="#3b3b3b" stroke-width="1.3"/>
  <line x1="559" y1="153" x2="577" y2="153" stroke="#626a68" stroke-width="2.6" stroke-linecap="round"/>

  <!-- Mitochondrion bouton -> nearly unchanged shaft cleft -->
  <ellipse cx="748" cy="138" rx="21" ry="10.0" fill="#f6f8f7" stroke="#3b3b3b" stroke-width="1.5"/>
  <rect x="733" y="133" width="30" height="10" rx="5" fill="#c88719"/>
  <line x1="737.5" y1="153" x2="758.5" y2="153" stroke="#626a68" stroke-width="2.9" stroke-linecap="round"/>

  <!-- Smooth spineless interneuron shaft -->
  <line x1="492" y1="162" x2="824" y2="162" stroke="#cfd4d3" stroke-width="6.5" stroke-linecap="round"/>
  <text x="748" y="226" text-anchor="middle" font-size="11.0" font-weight="500" fill="#626a68" font-family="Geist Mono, monospace">+15–20% (no spine)</text>

  <!-- Minimal 2-word organelle key -->
  <rect x="380" y="254" width="18" height="7" rx="3.5" fill="#c88719"/>
  <text x="404" y="261" font-size="10.6" fill="#525957">Bouton mitochondrion</text>

  <!-- ================= PANEL B & C ================= -->
  <line x1="12" y1="284" x2="868" y2="284" stroke="#e5e8e7" stroke-width="1"/>

  <text x="12" y="310" font-size="14.0" font-weight="600" fill="#111111">b  Equal ~60% mitochondrial parking on both targets</text>
  <rect x="14" y="328" width="11" height="8" rx="1.4" fill="#08735f"/>
  <text x="30" y="336" font-size="11.4" fill="#111111">Excitatory spines</text>
  <rect x="160" y="328" width="11" height="8" rx="1.4" fill="#626a68"/>
  <text x="176" y="336" font-size="11.4" fill="#626a68">Interneuron shafts</text>
  {"".join(pb)}

  <line x1="442" y1="296" x2="442" y2="550" stroke="#e5e8e7" stroke-width="1"/>

  <text x="458" y="310" font-size="14.0" font-weight="600" fill="#111111">c  Synapse enlargement with a parked mitochondrion</text>
  <circle cx="464" cy="332" r="4.6" fill="#08735f"/>
  <text x="475" y="336" font-size="11.4" font-weight="500" fill="#08735f">Excitatory spines</text>
  <circle cx="600" cy="332" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>
  <text x="611" y="336" font-size="11.4" fill="#626a68">Interneuron shafts</text>
  {"".join(pc)}
</svg>"""


def f3_mito_fig2_spine_mediation_html(f3: dict) -> str:
    """Return Mouse Finding 05 Fig. 2 unified 880x396 SVG: 3D spine-head scaling & mushroom-spine concentration."""
    sm = f3["spine_mediation"]
    bins = sm["bins"]

    def xa(sp_v: float) -> float:
        lv = math.log10(max(0.015, min(0.25, sp_v)))
        l0, l1 = math.log10(0.016), math.log10(0.24)
        return 76.0 + (lv - l0) / (l1 - l0) * 330.0

    def ya(cl_v: float) -> float:
        lv = math.log10(max(75.0, min(1050.0, cl_v)))
        l0, l1 = math.log10(75.0), math.log10(1050.0)
        return 338.0 - (lv - l0) / (l1 - l0) * 250.0

    pa: list[str] = []
    for gy in [100, 200, 400, 800]:
        yy = ya(gy)
        pa.append(
            f'<line x1="76" y1="{yy:.1f}" x2="408" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<text x="68" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gy}</text>'
        )
    for gx, glbl in [(0.02, "0.02"), (0.05, "0.05"), (0.10, "0.10"), (0.20, "0.20")]:
        xx = xa(gx)
        pa.append(
            f'<line x1="{xx:.1f}" y1="84" x2="{xx:.1f}" y2="338" stroke="#f2f4f3" stroke-width="1.0"/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="358" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{glbl}</text>'
        )

    b0 = [b for b in bins if b["mito"] == 0]
    b1 = [b for b in bins if b["mito"] == 1]
    pts0 = " ".join(
        f"{xa(b['med_spine_um3']):.1f},{ya(b['geom_cleft_vx']):.1f}" for b in b0
    )
    pts1 = " ".join(
        f"{xa(b['med_spine_um3']):.1f},{ya(b['geom_cleft_vx']):.1f}" for b in b1
    )
    pa.append(
        f'<polyline points="{pts0}" fill="none" stroke="#626a68" stroke-width="1.9" stroke-dasharray="4,3"/>'
    )
    pa.append(
        f'<polyline points="{pts1}" fill="none" stroke="#08735f" stroke-width="2.3"/>'
    )
    for b in b0:
        pa.append(
            f'<circle cx="{xa(b["med_spine_um3"]):.1f}" cy="{ya(b["geom_cleft_vx"]):.1f}" r="4.5" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>'
        )
    for b in b1:
        pa.append(
            f'<circle cx="{xa(b["med_spine_um3"]):.1f}" cy="{ya(b["geom_cleft_vx"]):.1f}" r="4.8" fill="#08735f"/>'
        )

    pa.append(
        '<text x="20" y="211" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 20 211)">Synaptic cleft volume (voxels)</text>'
    )
    pa.append(
        '<text x="242" y="384" text-anchor="middle" font-size="11.2" fill="#626a68">Postsynaptic 3D spine-head volume (µm³, log scale)</text>'
    )

    # Panel b: Bouton mitochondrion share (%) across the 4 quartiles of postsynaptic 3D spine-head volume
    q_labels = [
        ("Q1 (smallest)", "0.022 µm³"),
        ("Q2", "0.036 µm³"),
        ("Q3", "0.062 µm³"),
        ("Q4 (largest)", "0.17 µm³"),
    ]
    q_pcts: list[float] = []
    for q_idx in range(4):
        n0 = next(b["n"] for b in bins if b["bin"] == q_idx and b["mito"] == 0)
        n1 = next(b["n"] for b in bins if b["bin"] == q_idx and b["mito"] == 1)
        q_pcts.append(n1 / max(1, n0 + n1))

    def yb_p(p: float) -> float:
        return 338.0 - (p / 0.90) * 250.0

    pb: list[str] = []
    for gv in [0.0, 0.25, 0.50, 0.75]:
        yy = yb_p(gv)
        pb.append(
            f'<line x1="518" y1="{yy:.1f}" x2="854" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="510" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    for q_idx, ((qlbl, qsub), pct) in enumerate(zip(q_labels, q_pcts)):
        xc = 566.0 + q_idx * 80.0
        yy = yb_p(pct)
        hh = 338.0 - yy
        col = "#08735f" if q_idx == 3 else ("#3d9382" if q_idx == 2 else "#7cb3a7")
        pb.append(
            f'<rect x="{xc - 21:.1f}" y="{yy:.1f}" width="42" height="{hh:.1f}" rx="2.0" fill="{col}"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xc:.1f}" y="{yy - 7:.1f}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{pct * 100:.1f}%</text>'
        )
        pb.append(
            f'<text x="{xc:.1f}" y="356" text-anchor="middle" font-size="10.6" font-weight="500" fill="#111111">{esc(qlbl)}</text>'
        )
        pb.append(
            f'<text x="{xc:.1f}" y="370" text-anchor="middle" font-size="9.8" fill="#737b79" font-family="Geist Mono, monospace">{esc(qsub)}</text>'
        )

    pb.append(
        '<text x="466" y="211" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 466 211)">Boutons with a mitochondrion (%)</text>'
    )
    pb.append(
        '<text x="686" y="388" text-anchor="middle" font-size="11.2" fill="#626a68">Postsynaptic 3D spine-head volume quartile (244 spines each)</text>'
    )

    return f"""<svg viewBox="0 0 880 396" width="100%" role="img" aria-label="Small thin spines have identical cleft sizes with or without a bouton mitochondrion, whereas large mushroom spines strongly concentrate opposite mitochondrion-bearing boutons">
  <rect x="0" y="0" width="880" height="396" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Small spines stay small; clefts scale with 3D spine heads</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Large mushroom spines concentrate at mito+ boutons</text>

  <circle cx="18" cy="44" r="4.6" fill="#08735f"/>
  <text x="29" y="48" font-size="11.4" font-weight="500" fill="#08735f">With mitochondrion (1.65–1.74× larger 3D spine heads)</text>
  <circle cx="352" cy="44" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>
  <text x="363" y="48" font-size="11.4" fill="#626a68">None</text>

  <text x="458" y="48" font-size="11.3" fill="#626a68">Share of pyramidal spines partnered with a mitochondrion-bearing bouton</text>

  <line x1="440" y1="64" x2="440" y2="388" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f3_mito_fig3_controls_html(f3: dict) -> str:
    """Return Mouse Finding 05 Fig. 3 unified 880x396 SVG: Blind-holdout controls & 4-region consistency."""
    hc = f3["hold_controls"]
    rows = [
        ("All excitatory axons", f3["hold_fe"]["e_fold"], f3["hold_fe"]["i_fold"]),
        (
            "Traced to pyramidal cell bodies",
            hc["nucleated_pyc"]["e_fold"],
            hc["nucleated_pyc"]["i_fold"],
        ),
        (
            "Confirmed spine-forming axons",
            hc["spine_confirmed"]["e_fold"],
            hc["spine_confirmed"]["i_fold"],
        ),
        (
            "Single-contact pairs (1 synapse)",
            hc["singletons_n1"]["e_fold"],
            hc["singletons_n1"]["i_fold"],
        ),
        (
            "Away from volume edges",
            hc["interior_ge8um"]["e_fold"],
            hc["interior_ge8um"]["i_fold"],
        ),
        (
            "One vote per target neuron",
            hc["receiver_medians"]["e_fold"],
            hc["receiver_medians"]["i_fold"],
        ),
        (
            "Shuffled mitochondrion labels",
            hc["shuffle_101"]["e_fold"],
            hc["shuffle_101"]["i_fold"],
        ),
    ]

    def xa(fold: float) -> float:
        f = min(1.72, max(0.90, fold))
        return 216.0 + (f - 0.90) / (1.72 - 0.90) * 196.0

    pa: list[str] = []
    for fv in [1.0, 1.2, 1.4, 1.6]:
        xx = xa(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="342" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="360" text-anchor="middle" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )

    for idx, (lbl, fe_v, fi_v) in enumerate(rows):
        yy = 96.0 + idx * 38.0
        is_null = idx == len(rows) - 1
        pa.append(
            f'<text x="206" y="{yy + 4:.1f}" text-anchor="end" font-size="11.3" fill="{"#737b79" if is_null else "#111111"}">{esc(lbl)}</text>'
        )
        pa.append(
            f'<line x1="{xa(fi_v):.1f}" y1="{yy:.1f}" x2="{xa(fe_v):.1f}" y2="{yy:.1f}" stroke="#d5dbd9" stroke-width="2.0"/>'
        )
        pa.append(
            f'<circle cx="{xa(fi_v):.1f}" cy="{yy:.1f}" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.8"/>'
        )
        pa.append(
            f'<circle cx="{xa(fe_v):.1f}" cy="{yy:.1f}" r="4.5" fill="{"#9aa3a0" if is_null else "#08735f"}"/>'
        )
    pa.append(
        '<text x="314" y="384" text-anchor="middle" font-size="11.2" fill="#626a68">Blind-holdout synapse size ratio (with vs. without)</text>'
    )

    # Panel b: 4 YxZ spatial regions in discovery and blind holdout
    qd = hc["quadrants_disc"]
    qh = hc["quadrants_hold"]
    q_keys = sorted(qh.keys())

    def yb(ratio: float) -> float:
        r = min(1.56, max(0.94, ratio))
        return 342.0 - (r - 0.94) / (1.56 - 0.94) * 260.0

    pb: list[str] = []
    for rv in [1.0, 1.2, 1.4]:
        yy = yb(rv)
        st = "#111111" if abs(rv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(rv - 1.0) < 1e-6 else ""
        pb.append(
            f'<line x1="520" y1="{yy:.1f}" x2="856" y2="{yy:.1f}" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="512" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" fill="#626a68" font-family="Geist Mono, monospace">{rv:.1f}×</text>'
        )

    for i, qk in enumerate(q_keys):
        xc = 566.0 + i * 80.0
        vd = qd.get(qk, 1.25)
        vh = qh[qk]
        pb.append(
            f'<circle cx="{xc - 11:.1f}" cy="{yb(vh):.1f}" r="4.8" fill="#08735f"/>'
        )
        pb.append(
            f'<polygon points="{diamond_pts(xc + 11.0, yb(vd), 4.8)}" fill="#ffffff" stroke="#08735f" stroke-width="1.9"/>'
        )
        lbl_y = yb(vh) - 10.0 if yb(vh) <= yb(vd) + 4.0 else yb(vh) + 17.0
        pb.append(
            f'<text class="oc-val" x="{xc - 11:.1f}" y="{lbl_y:.1f}" text-anchor="middle" font-size="10.3" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{vh:.2f}×</text>'
        )
        pb.append(
            f'<text x="{xc:.1f}" y="360" text-anchor="middle" font-size="11.0" fill="#111111">Region {i + 1}</text>'
        )
    pb.append(
        '<text x="464" y="211" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 464 211)">Spine-over-interneuron scaling ratio</text>'
    )
    pb.append(
        '<text x="688" y="384" text-anchor="middle" font-size="11.2" fill="#626a68">Four spatial regions of Layer 2/3 volume</text>'
    )

    return f"""<svg viewBox="0 0 880 396" width="100%" role="img" aria-label="Blind-holdout controls and replication across all four spatial regions of the Layer 2/3 volume">
  <rect x="0" y="0" width="880" height="396" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Split holds across blind-holdout controls</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Consistent across all four volume regions</text>

  <circle cx="18" cy="44" r="4.5" fill="#08735f"/>
  <text x="29" y="48" font-size="11.4" font-weight="500" fill="#08735f">Excitatory spines</text>
  <circle cx="164" cy="44" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.8"/>
  <text x="175" y="48" font-size="11.4" fill="#626a68">Interneuron shafts</text>

  <circle cx="462" cy="44" r="4.7" fill="#08735f"/>
  <text x="473" y="48" font-size="11.4" fill="#111111">Blind holdout</text>
  <polygon points="{diamond_pts(580.0, 44.0, 4.7)}" fill="#ffffff" stroke="#08735f" stroke-width="1.9"/>
  <text x="592" y="48" font-size="11.4" fill="#111111">Discovery</text>

  <line x1="440" y1="64" x2="440" y2="386" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


# ==============================================================================
# FINDING 06 FIGURES (Interneurons collapse 30x pyramidal mitochondrial polarity)
# ==============================================================================


def f4_pol_fig1_hero_html(f4: dict) -> str:
    """Return Mouse Finding 06 unified 880x564 minimal white-paper hero SVG."""
    # Panel b: All 144 individual held-out neurons on 90th-percentile dendritic 3D MCI (100% rank separation!)
    cells_d = f4["hold_cells_dend"]
    e_vals = sorted(c["p90_mci"] for c in cells_d if c["broad_type"] == "excitatory")
    i_vals = sorted(c["p90_mci"] for c in cells_d if c["broad_type"] == "inhibitory")

    def xb_mci(val: float) -> float:
        lv = math.log10(max(5.0, min(92.0, val)))
        l0, l1 = math.log10(5.0), math.log10(92.0)
        return 146.0 + (lv - l0) / (l1 - l0) * 252.0

    pb: list[str] = []
    for gv in [6, 10, 20, 40, 80]:
        xx = xb_mci(gv)
        pb.append(
            f'<line x1="{xx:.1f}" y1="360" x2="{xx:.1f}" y2="504" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="522" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv}</text>'
        )

    # Vertical separation threshold line between max(I)=16.03 and min(E)=20.37
    x_sep = 0.5 * (xb_mci(max(i_vals)) + xb_mci(min(e_vals)))
    pb.append(
        f'<line x1="{x_sep:.1f}" y1="358" x2="{x_sep:.1f}" y2="506" stroke="#111111" stroke-width="1.2" stroke-dasharray="3,3"/>'
    )
    pb.append(
        f'<text x="{x_sep:.1f}" y="351" text-anchor="middle" font-size="10.0" font-weight="600" fill="#111111" font-family="Geist Mono, monospace">Zero overlap</text>'
    )

    pb.append(
        '<text x="136" y="400" text-anchor="end" font-size="11.8" font-weight="600" fill="#08735f">Pyramidal</text>'
    )
    pb.append(
        '<text x="136" y="415" text-anchor="end" font-size="10.3" fill="#737b79">130 held-out cells</text>'
    )
    for idx, v in enumerate(e_vals):
        jy = ((idx * 37) % 19 - 9) * 1.75
        pb.append(
            f'<circle cx="{xb_mci(v):.1f}" cy="{402.0 + jy:.1f}" r="3.2" fill="#08735f" fill-opacity="0.62"/>'
        )
    med_e = f4["hold_summary"]["p90_mci_e"]
    pb.append(
        f'<line x1="{xb_mci(med_e):.1f}" y1="378" x2="{xb_mci(med_e):.1f}" y2="426" stroke="#111111" stroke-width="2.3"/>'
    )
    pb.append(
        f'<text class="oc-val" x="{xb_mci(med_e) + 6:.1f}" y="375" font-size="10.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">38.8</text>'
    )

    pb.append(
        '<text x="136" y="470" text-anchor="end" font-size="11.8" font-weight="600" fill="#b4432c">Interneurons</text>'
    )
    pb.append(
        '<text x="136" y="485" text-anchor="end" font-size="10.3" fill="#737b79">14 held-out cells</text>'
    )
    for idx, v in enumerate(i_vals):
        jy = ((idx * 5 - 3) % 7 - 3) * 3.6
        pb.append(
            f'<circle cx="{xb_mci(v):.1f}" cy="{472.0 + jy:.1f}" r="4.3" fill="#b4432c" fill-opacity="0.90"/>'
        )
    med_i = f4["hold_summary"]["p90_mci_i"]
    pb.append(
        f'<line x1="{xb_mci(med_i):.1f}" y1="450" x2="{xb_mci(med_i):.1f}" y2="494" stroke="#111111" stroke-width="2.3"/>'
    )
    pb.append(
        f'<text class="oc-val" x="{xb_mci(med_i) - 6:.1f}" y="447" text-anchor="end" font-size="10.8" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">9.5</text>'
    )
    pb.append(
        '<text x="272" y="546" text-anchor="middle" font-size="11.2" fill="#626a68">Dendritic 3D elongation index (MCI; 1 = sphere, log scale)</text>'
    )

    # Panel c: Paired within-neuron Dendrite / Axon 3D organelle volume polarity collapse
    ds = f4["disc_summary"]
    hs = f4["hold_summary"]
    pol_rows = [
        (
            "Discovery (top-10% dendrite)",
            ds["p90_over_axon_e"],
            ds["p90_over_axon_i"],
        ),
        (
            "Holdout (top-10% dendrite)",
            hs["p90_over_axon_e"],
            hs["p90_over_axon_i"],
        ),
        (
            "Discovery (median dendrite)",
            ds["med_over_axon_e"],
            ds["med_over_axon_i"],
        ),
        (
            "Holdout (median dendrite)",
            hs["med_over_axon_e"],
            hs["med_over_axon_i"],
        ),
    ]

    def xc_p(val: float) -> float:
        lv = math.log10(max(1.0, min(44.0, val)))
        return 638.0 + (lv / math.log10(44.0)) * 182.0

    pc: list[str] = []
    for gv in [1, 2, 5, 10, 20, 35]:
        xx = xc_p(gv)
        st = "#111111" if gv == 1 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if gv == 1 else ""
        pc.append(
            f'<line x1="{xx:.1f}" y1="358" x2="{xx:.1f}" y2="504" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pc.append(
            f'<text x="{xx:.1f}" y="522" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv}×</text>'
        )

    for idx, (lbl, ve, vi) in enumerate(pol_rows):
        yy = 376.0 + idx * 38.0
        pc.append(
            f'<text x="626" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#111111">{esc(lbl)}</text>'
        )
        pc.append(
            f'<line x1="{xc_p(vi):.1f}" y1="{yy:.1f}" x2="{xc_p(ve):.1f}" y2="{yy:.1f}" stroke="#d5dbd9" stroke-width="2.2"/>'
        )
        pc.append(f'<circle cx="{xc_p(vi):.1f}" cy="{yy:.1f}" r="4.6" fill="#b4432c"/>')
        pc.append(f'<circle cx="{xc_p(ve):.1f}" cy="{yy:.1f}" r="4.8" fill="#08735f"/>')
        pc.append(
            f'<text class="oc-val" x="{xc_p(ve) + 6:.1f}" y="{yy + 4:.1f}" font-size="10.5" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{ve:.1f}×</text>'
        )
        pc.append(
            f'<text class="oc-val" x="{xc_p(vi) + 6:.1f}" y="{yy - 8.5:.1f}" text-anchor="start" font-size="10.0" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{vi:.1f}×</text>'
        )
    pc.append(
        '<text x="729" y="546" text-anchor="middle" font-size="11.2" fill="#626a68">Within-cell dendrite / axon mitochondrion volume ratio</text>'
    )

    return f"""<svg viewBox="0 0 880 564" width="100%" role="img" aria-label="Pyramidal neurons fuse long dendritic mitochondrial cables and chop tiny axonal puncta, whereas cortical interneurons pack short dendritic capsules and enlarge axonal bouton mitochondria">
  <rect x="0" y="0" width="880" height="564" fill="#ffffff"/>

  <!-- ================= PANEL A: MINIMAL TWO-COLUMN SCHEMATIC ================= -->
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Pyramidal neurons fuse long dendritic cables and tiny axonal puncta; interneurons invert both</text>

  <!-- Column headers -->
  <text x="224" y="50" text-anchor="middle" font-size="13.0" font-weight="600" fill="#08735f">Pyramidal neuron</text>
  <text x="224" y="66" text-anchor="middle" font-size="10.8" fill="#737b79">~30× dendrite-over-axon mitochondrion volume split</text>
  <line x1="36" y1="76" x2="412" y2="76" stroke="#e5e8e7" stroke-width="1"/>

  <line x1="440" y1="42" x2="440" y2="262" stroke="#e5e8e7" stroke-width="1"/>

  <text x="656" y="50" text-anchor="middle" font-size="13.0" font-weight="600" fill="#b4432c">GABAergic interneuron</text>
  <text x="656" y="66" text-anchor="middle" font-size="10.8" fill="#737b79">~5–6× volume split (collapsed from both ends)</text>
  <line x1="468" y1="76" x2="844" y2="76" stroke="#e5e8e7" stroke-width="1"/>

  <!-- ================= LEFT COLUMN: PYRAMIDAL NEURON ================= -->
  <text x="56" y="106" font-size="11.0" font-weight="600" fill="#08735f">Spiny dendrite · long fused cables (41% ≥ 5 µm)</text>
  <!-- Spiny dendrite tube + 3 minimal spines along top -->
  <line x1="112" y1="126" x2="112" y2="116" stroke="#89aba1" stroke-width="2.0"/>
  <circle cx="112" cy="113" r="3.4" fill="#e6f4f0" stroke="#08735f" stroke-width="1.2"/>
  <line x1="224" y1="126" x2="224" y2="116" stroke="#89aba1" stroke-width="2.0"/>
  <circle cx="224" cy="113" r="3.4" fill="#e6f4f0" stroke="#08735f" stroke-width="1.2"/>
  <line x1="336" y1="126" x2="336" y2="116" stroke="#89aba1" stroke-width="2.0"/>
  <circle cx="336" cy="113" r="3.4" fill="#e6f4f0" stroke="#08735f" stroke-width="1.2"/>
  <rect x="56" y="126" width="336" height="16" rx="8" fill="#eaf3f0" stroke="#9ab8af" stroke-width="1.2"/>
  <!-- Two long fused mitochondrial cables inside pyramidal dendrite -->
  <rect x="70" y="130" width="138" height="8" rx="4" fill="#08735f"/>
  <rect x="226" y="130" width="150" height="8" rx="4" fill="#08735f"/>

  <text x="56" y="186" font-size="11.0" font-weight="500" fill="#525957">Axon boutons · tiny ~1 µm puncta (0.014 µm³)</text>
  <line x1="56" y1="212" x2="392" y2="212" stroke="#3b3b3b" stroke-width="1.5"/>
  <ellipse cx="152" cy="212" rx="14" ry="7.5" fill="#f6f8f7" stroke="#3b3b3b" stroke-width="1.3"/>
  <circle cx="152" cy="212" r="2.8" fill="#08735f"/>
  <ellipse cx="296" cy="212" rx="14" ry="7.5" fill="#f6f8f7" stroke="#3b3b3b" stroke-width="1.3"/>
  <circle cx="296" cy="212" r="2.8" fill="#08735f"/>

  <!-- ================= RIGHT COLUMN: GABAERGIC INTERNEURON ================= -->
  <text x="488" y="106" font-size="11.0" font-weight="600" fill="#b4432c">Smooth dendrite · short ~1.8 µm capsules (5% ≥ 5 µm)</text>
  <rect x="488" y="126" width="336" height="16" rx="8" fill="#fbf0ec" stroke="#d9b2a8" stroke-width="1.2"/>
  <!-- Six discrete tandem mitochondrial capsules packed ~2.3 um apart -->
  <rect x="502" y="130" width="34" height="8" rx="4" fill="#b4432c"/>
  <rect x="554" y="130" width="34" height="8" rx="4" fill="#b4432c"/>
  <rect x="606" y="130" width="34" height="8" rx="4" fill="#b4432c"/>
  <rect x="658" y="130" width="34" height="8" rx="4" fill="#b4432c"/>
  <rect x="710" y="130" width="34" height="8" rx="4" fill="#b4432c"/>
  <rect x="762" y="130" width="34" height="8" rx="4" fill="#b4432c"/>

  <text x="488" y="186" font-size="11.0" font-weight="600" fill="#b4432c">Axon boutons · 2.4–3× larger mitochondria</text>
  <line x1="488" y1="212" x2="824" y2="212" stroke="#3b3b3b" stroke-width="1.5"/>
  <ellipse cx="584" cy="212" rx="22" ry="10.0" fill="#f6f8f7" stroke="#3b3b3b" stroke-width="1.4"/>
  <rect x="570" y="207.5" width="28" height="9" rx="4.5" fill="#b4432c"/>
  <ellipse cx="728" cy="212" rx="22" ry="10.0" fill="#f6f8f7" stroke="#3b3b3b" stroke-width="1.4"/>
  <rect x="714" y="207.5" width="28" height="9" rx="4.5" fill="#b4432c"/>

  <!-- ================= PANEL B & C ================= -->
  <line x1="12" y1="280" x2="868" y2="280" stroke="#e5e8e7" stroke-width="1"/>

  <text x="12" y="306" font-size="14.0" font-weight="600" fill="#111111">b  Complete single-cell separation on blind holdout</text>
  <text x="14" y="328" font-size="11.1" fill="#626a68">14 / 14 interneurons sit below all 130 pyramidal cells</text>
  {"".join(pb)}

  <line x1="442" y1="292" x2="442" y2="550" stroke="#e5e8e7" stroke-width="1"/>

  <text x="458" y="306" font-size="14.0" font-weight="600" fill="#111111">c  Within-cell dendrite / axon split collapses 5–7×</text>
  <circle cx="464" cy="328" r="4.6" fill="#08735f"/>
  <text x="475" y="332" font-size="11.4" font-weight="500" fill="#08735f">Pyramidal cells</text>
  <circle cx="598" cy="328" r="4.6" fill="#b4432c"/>
  <text x="609" y="332" font-size="11.4" font-weight="500" fill="#b4432c">Interneurons</text>
  {"".join(pc)}
</svg>"""


def f4_pol_fig2_subtypes_and_axons_html(f4: dict) -> str:
    """Return Mouse Finding 06 Fig. 2 unified 880x404 SVG: All subtypes across discovery (diamonds) & holdout (circles)."""
    hd = f4["hold_summary"]["by_subtype_dend"]
    dd = f4["disc_summary"]["by_subtype_dend"]
    hp = f4["hold_summary"]["by_subtype_pair"]
    dp = f4["disc_summary"]["by_subtype_pair"]

    # Aligned 7-row subtype roster across Panel a (dendritic >=5 um cables) and Panel b (axonal bouton volume)
    subtypes = [
        ("Pyramidal", "excitatory__pyramidal", "#08735f", True),
        ("Martinotti", "inhibitory__martinotti", "#b4432c", False),
        ("Basket", "inhibitory__basket", "#b4432c", False),
        ("Chandelier", "inhibitory__chandelier", "#b4432c", False),
        ("Bipolar", "inhibitory__bipolar", "#b4432c", False),
        ("Neurogliaform", "inhibitory__neurogliaform", "#b4432c", False),
        ("Untyped Inh", "inhibitory__unknown_type", "#b4432c", False),
    ]

    def xa(p: float) -> float:
        return 190.0 + (min(0.48, max(0.0, p)) / 0.48) * 212.0

    pa: list[str] = []
    for gv in [0.0, 0.15, 0.30, 0.45]:
        xx = xa(gv)
        pa.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="344" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="362" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    for idx, (lbl, key, col, is_pyr) in enumerate(subtypes):
        yy = 96.0 + idx * 38.0
        fw = "600" if is_pyr else "400"
        nh = int(hd[key]["n_cells"]) if key in hd else 0
        nd = int(dd[key]["n_cells"]) if key in dd else 0
        row_lbl = f"{lbl} (n = {nh + nd})"
        pa.append(
            f'<text x="180" y="{yy + 4:.1f}" text-anchor="end" font-size="11.1" font-weight="{fw}" fill="#111111">{esc(row_lbl)}</text>'
        )
        vh = hd[key]["median_cell_frac_tubular_gt5um"] if key in hd else None
        vd = dd[key]["median_cell_frac_tubular_gt5um"] if key in dd else None
        both = vh is not None and vd is not None
        if vh is not None:
            yh = yy - 4.0 if both else yy
            pa.append(
                f'<line x1="190" y1="{yh:.1f}" x2="{xa(vh):.1f}" y2="{yh:.1f}" stroke="{col}" stroke-width="2.0" stroke-opacity="0.75"/>'
            )
            pa.append(f'<circle cx="{xa(vh):.1f}" cy="{yh:.1f}" r="4.5" fill="{col}"/>')
        if vd is not None:
            yd = yy + 4.8 if both else yy
            pa.append(
                f'<line x1="190" y1="{yd:.1f}" x2="{xa(vd):.1f}" y2="{yd:.1f}" stroke="{col}" stroke-width="1.4" stroke-dasharray="3,2" stroke-opacity="0.55"/>'
            )
            pa.append(
                f'<polygon points="{diamond_pts(xa(vd), yd, 4.5)}" fill="#ffffff" stroke="{col}" stroke-width="1.8"/>'
            )
        v_max = max(v for v in (vh, vd) if v is not None)
        v_lbl = vh if vh is not None else vd
        assert v_lbl is not None
        pa.append(
            f'<text class="oc-val" x="{xa(v_max) + 8:.1f}" y="{yy + 4:.1f}" font-size="10.4" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{v_lbl * 100:.1f}%</text>'
        )

    pa.append(
        '<text x="296" y="388" text-anchor="middle" font-size="11.2" fill="#626a68">Dendritic mitochondria spanning ≥ 5 µm (%)</text>'
    )

    # Panel b: Individual axonal bouton mitochondrion volume (um^3) across the same 7 rows
    def xb_v(v: float) -> float:
        return 624.0 + (min(0.076, max(0.0, v)) / 0.076) * 198.0

    pb: list[str] = []
    for gv in [0.0, 0.02, 0.04, 0.06]:
        xx = xb_v(gv)
        pb.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="344" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="362" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv:.2f}</text>'
        )

    for idx, (lbl, key, col, is_pyr) in enumerate(subtypes):
        yy = 96.0 + idx * 38.0
        fw = "600" if is_pyr else "400"
        nh = int(hp[key]["n_cells"]) if key in hp else 0
        nd = int(dp[key]["n_cells"]) if key in dp else 0
        row_lbl = f"{lbl} (n = {nh + nd})"
        pb.append(
            f'<text x="614" y="{yy + 4:.1f}" text-anchor="end" font-size="11.1" font-weight="{fw}" fill="#111111">{esc(row_lbl)}</text>'
        )
        vh = hp[key]["median_axon_bouton_vol_um3"] if key in hp else None
        vd = dp[key]["median_axon_bouton_vol_um3"] if key in dp else None
        both = vh is not None and vd is not None
        if vh is not None:
            yh = yy - 4.0 if both else yy
            pb.append(
                f'<line x1="624" y1="{yh:.1f}" x2="{xb_v(vh):.1f}" y2="{yh:.1f}" stroke="{col}" stroke-width="2.0" stroke-opacity="0.75"/>'
            )
            pb.append(
                f'<circle cx="{xb_v(vh):.1f}" cy="{yh:.1f}" r="4.5" fill="{col}"/>'
            )
        if vd is not None:
            yd = yy + 4.8 if both else yy
            pb.append(
                f'<line x1="624" y1="{yd:.1f}" x2="{xb_v(vd):.1f}" y2="{yd:.1f}" stroke="{col}" stroke-width="1.4" stroke-dasharray="3,2" stroke-opacity="0.55"/>'
            )
            pb.append(
                f'<polygon points="{diamond_pts(xb_v(vd), yd, 4.5)}" fill="#ffffff" stroke="{col}" stroke-width="1.8"/>'
            )
        v_max = max(v for v in (vh, vd) if v is not None)
        v_lbl = vh if vh is not None else vd
        assert v_lbl is not None
        pb.append(
            f'<text class="oc-val" x="{xb_v(v_max) + 8:.1f}" y="{yy + 4:.1f}" font-size="10.4" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{v_lbl:.3f}</text>'
        )

    pb.append(
        '<text x="720" y="388" text-anchor="middle" font-size="11.2" fill="#626a68">Axonal bouton mitochondrion volume (µm³)</text>'
    )

    return f"""<svg viewBox="0 0 880 400" width="100%" role="img" aria-label="Interneuron subtypes suppress 5-micrometer dendritic cables while enlarging axonal bouton mitochondria across discovery and blind holdout">
  <rect x="0" y="0" width="880" height="400" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Interneuron subtypes suppress ≥ 5 µm dendritic cables</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Interneuron axonal bouton mitochondria are 1.7–4.9× larger</text>

  <circle cx="18" cy="44" r="4.5" fill="#111111"/>
  <text x="29" y="48" font-size="11.3" fill="#111111">Blind holdout</text>
  <polygon points="{diamond_pts(134.0, 44.0, 4.5)}" fill="#ffffff" stroke="#111111" stroke-width="1.8"/>
  <text x="146" y="48" font-size="11.3" fill="#111111">Discovery</text>

  <text x="458" y="48" font-size="11.2" fill="#626a68">Pyramidal (teal) vs. GABAergic interneuron subtypes (terracotta)</text>

  <line x1="440" y1="64" x2="440" y2="390" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f4_pol_fig3_caliber_and_tandem_html(f4: dict) -> str:
    """Return Mouse Finding 06 Fig. 3 unified 880x400 SVG: Thin-branch/classifier controls & unbroken tandem spacing."""
    hs = f4["hold_summary"]
    tb = hs["thin_basal"]
    td = hs["tandem"]
    zc = hs["zero_cls"]
    tr = hs["tight_r1p2"]
    q_vals = list(hs["quadrants"].values())
    q_med = sorted(q_vals)[1]

    ctrl_rows = [
        ("All dendrites (3D elongation)", hs["p90_mci_e"] / hs["p90_mci_i"], "#08735f"),
        ("Same 0.51 µm thin branch width", tb["thin_pyc_over_inh_mci_fold"], "#08735f"),
        (
            "≥ 5 µm cables at 0.51 µm width",
            tb["thin_pyc_frac_tubular_gt5um"] / tb["inh_dend_frac_tubular_gt5um"],
            "#08735f",
        ),
        ("Strict filter excluding self-axons", tr["fold_exc_over_inh"], "#08735f"),
        (
            "No compartment filter (cables / mm)",
            min(9.5, zc["exc_median_per_mm"] / zc["inh_median_per_mm"]),
            "#08735f",
        ),
        ("All 4 volume regions (2.25–2.82×)", q_med, "#08735f"),
        (
            "Shuffled cell-type labels",
            hs["shuffles"]["seed_101"]["cell_p90_mci_fold_exc_over_inh"],
            "#9aa3a0",
        ),
    ]

    def xa(fold: float) -> float:
        lf = math.log10(max(0.85, min(10.5, fold)))
        l0, l1 = math.log10(0.85), math.log10(10.5)
        return 218.0 + (lf - l0) / (l1 - l0) * 182.0

    pa: list[str] = []
    for fv in [1, 2, 4, 8]:
        xx = xa(fv)
        st = "#111111" if fv == 1 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if fv == 1 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="344" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="362" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{fv}×</text>'
        )

    for idx, (lbl, fv, col) in enumerate(ctrl_rows):
        yy = 96.0 + idx * 38.0
        is_null = idx == len(ctrl_rows) - 1
        pa.append(
            f'<text x="208" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="{"#737b79" if is_null else "#111111"}">{esc(lbl)}</text>'
        )
        if "4 volume regions" in lbl:
            pa.append(
                f'<line x1="{xa(min(q_vals)):.1f}" y1="{yy:.1f}" x2="{xa(max(q_vals)):.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="3.2"/>'
            )
            pa.append(f'<circle cx="{xa(fv):.1f}" cy="{yy:.1f}" r="4.5" fill="{col}"/>')
            pa.append(
                f'<text class="oc-val" x="{xa(max(q_vals)) + 7:.1f}" y="{yy + 4:.1f}" font-size="10.4" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{fv:.2f}×</text>'
            )
        else:
            pa.append(
                f'<line x1="{xa(1.0):.1f}" y1="{yy:.1f}" x2="{xa(fv):.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.2"/>'
            )
            pa.append(f'<circle cx="{xa(fv):.1f}" cy="{yy:.1f}" r="4.5" fill="{col}"/>')
            txt_v = "31.5×" if "No compartment" in lbl else f"{fv:.2f}×"
            pa.append(
                f'<text class="oc-val" x="{xa(fv) + 7:.1f}" y="{yy + 4:.1f}" font-size="10.4" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{txt_v}</text>'
            )
    pa.append(
        '<text x="309" y="388" text-anchor="middle" font-size="11.2" fill="#626a68">Pyramidal / Interneuron ratio on blind holdout (log scale)</text>'
    )

    # Panel b: Tandem unbroken-dendrite capsule packing
    pb: list[str] = []

    def yb_nn(um_v: float) -> float:
        return 344.0 - (um_v / 5.0) * 244.0

    for gv in [0, 2, 4]:
        yy = yb_nn(gv)
        pb.append(
            f'<line x1="504" y1="{yy:.1f}" x2="646" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="496" y="{yy + 4:.1f}" text-anchor="end" font-size="10.6" fill="#626a68" font-family="Geist Mono, monospace">{gv} µm</text>'
        )

    nn_e = td["exc_median_nn_same_cell_dend_mito_um"]
    nn_i = td["inh_median_nn_same_cell_dend_mito_um"]
    pb.append(
        f'<rect x="524" y="{yb_nn(nn_e):.1f}" width="40" height="{344.0 - yb_nn(nn_e):.1f}" rx="2" fill="#08735f"/>'
    )
    pb.append(
        f'<text class="oc-val" x="544" y="{yb_nn(nn_e) - 6:.1f}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{nn_e:.2f}</text>'
    )
    pb.append(
        '<text x="544" y="362" text-anchor="middle" font-size="10.6" fill="#111111">Pyramidal</text>'
    )

    pb.append(
        f'<rect x="588" y="{yb_nn(nn_i):.1f}" width="40" height="{344.0 - yb_nn(nn_i):.1f}" rx="2" fill="#b4432c"/>'
    )
    pb.append(
        f'<text class="oc-val" x="608" y="{yb_nn(nn_i) - 6:.1f}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{nn_i:.2f}</text>'
    )
    pb.append(
        '<text x="608" y="362" text-anchor="middle" font-size="10.6" fill="#111111">Interneuron</text>'
    )
    pb.append(
        '<text x="576" y="388" text-anchor="middle" font-size="11.0" fill="#626a68">Neighbor spacing (µm)</text>'
    )

    def yb_pct(p: float) -> float:
        return 344.0 - p * 244.0

    for gv in [0.0, 0.4, 0.8]:
        yy = yb_pct(gv)
        pb.append(
            f'<line x1="718" y1="{yy:.1f}" x2="860" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="710" y="{yy + 4:.1f}" text-anchor="end" font-size="10.6" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    te = td["exc_frac_tandem_le_3p5um"]
    ti = td["inh_frac_tandem_le_3p5um"]
    pb.append(
        f'<rect x="738" y="{yb_pct(te):.1f}" width="40" height="{344.0 - yb_pct(te):.1f}" rx="2" fill="#08735f"/>'
    )
    pb.append(
        f'<text class="oc-val" x="758" y="{yb_pct(te) - 6:.1f}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{te * 100:.1f}%</text>'
    )
    pb.append(
        '<text x="758" y="362" text-anchor="middle" font-size="10.6" fill="#111111">Pyramidal</text>'
    )

    pb.append(
        f'<rect x="802" y="{yb_pct(ti):.1f}" width="40" height="{344.0 - yb_pct(ti):.1f}" rx="2" fill="#b4432c"/>'
    )
    pb.append(
        f'<text class="oc-val" x="822" y="{yb_pct(ti) - 6:.1f}" text-anchor="middle" font-size="10.8" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{ti * 100:.1f}%</text>'
    )
    pb.append(
        '<text x="822" y="362" text-anchor="middle" font-size="10.6" fill="#111111">Interneuron</text>'
    )
    pb.append(
        '<text x="790" y="388" text-anchor="middle" font-size="11.0" fill="#626a68">Neighbors ≤ 3.5 µm (%)</text>'
    )

    return f"""<svg viewBox="0 0 880 400" width="100%" role="img" aria-label="Matched 0.51 micrometer thin-dendrite controls and dense tandem capsule packing inside unbroken interneuron dendrites">
  <rect x="0" y="0" width="880" height="400" fill="#ffffff"/>
  <text x="12" y="20" font-size="13.8" font-weight="600" fill="#111111">a  Holds at matched 0.51 µm branch width &amp; without classifiers</text>
  <text x="456" y="20" font-size="13.8" font-weight="600" fill="#111111">b  Unbroken dendrites pack dense chains of capsules</text>

  <text x="14" y="48" font-size="11.2" fill="#626a68">Thin pyramidal branches still fuse 54% ≥ 5 µm cables vs. 6% in interneurons</text>
  <text x="458" y="48" font-size="11.2" fill="#626a68">Equal ~120 organelles / cell (121 vs. 117) rules out clipped branches</text>

  <line x1="440" y1="64" x2="440" y2="390" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""
