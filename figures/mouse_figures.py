"""Generate minimal, clean, unified 880px inline SVG figures for Mouse Cortical Findings 1 and 2.

Imported by build_open_neuroscience_conjectures.py.
"""

from __future__ import annotations

import html


def esc(text: str) -> str:
    """Return HTML-escaped text safe for SVG text nodes and attributes."""
    return html.escape(str(text), quote=True)


def diamond_pts(cx: float, cy: float, r: float = 4.3) -> str:
    """Return SVG polygon points for a centered diamond of radius r."""
    return f"{cx:.1f},{cy - r:.1f} {cx + r:.1f},{cy:.1f} {cx:.1f},{cy + r:.1f} {cx - r:.1f},{cy:.1f}"


# ==============================================================================
# FINDING 1 FIGURES (IT vs Layer-5 ET multi-contact synapse scaling)
# ==============================================================================


def fig1_hero_html(pdata: dict) -> str:
    """Return Finding 1 unified 880x618 minimal two-tier hero SVG."""
    datasets = [
        ("MICrONS discovery", "570 cells · 8,700 pairs", pdata["microns_it_disc"]),
        ("MICrONS blind holdout", "369 cells · 5,082 pairs", pdata["microns_it_hold"]),
        ("V1DD (second mouse)", "41,032 proofread pairs", pdata["v1dd_it"]),
    ]

    def xb(fold: float) -> float:
        f = min(1.64, max(0.88, fold))
        return 184.0 + (f - 0.88) / (1.64 - 0.88) * 204.0

    pb: list[str] = []
    for fv in [1.0, 1.2, 1.4, 1.6]:
        xx = xb(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="414" x2="{xx:.1f}" y2="564" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="582" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )

    for idx, (lbl, sub, d) in enumerate(datasets):
        yy = 440.0 + idx * 48.0
        pb.append(
            f'<text x="172" y="{yy - 2:.1f}" text-anchor="end" font-size="12.0" font-weight="500" fill="#111111">{esc(lbl)}</text>'
        )
        pb.append(
            f'<text x="172" y="{yy + 13:.1f}" text-anchor="end" font-size="10.4" fill="#737b79">{esc(sub)}</text>'
        )
        ee = d["ee"]
        ei = d["ei"]
        pb.append(
            f'<line x1="{xb(ee["ci_lo"]):.1f}" y1="{yy - 6:.1f}" x2="{xb(ee["ci_hi"]):.1f}" y2="{yy - 6:.1f}" stroke="#08735f" stroke-width="2.0"/>'
        )
        pb.append(
            f'<circle cx="{xb(ee["fold"]):.1f}" cy="{yy - 6:.1f}" r="4.6" fill="#08735f"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb(ee["ci_hi"]) + 7:.1f}" y="{yy - 2:.1f}" font-size="11.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{ee["fold"]:.2f}×</text>'
        )

        pb.append(
            f'<line x1="{xb(ei["ci_lo"]):.1f}" y1="{yy + 8.5:.1f}" x2="{xb(ei["ci_hi"]):.1f}" y2="{yy + 8.5:.1f}" stroke="#626a68" stroke-width="1.8"/>'
        )
        pb.append(
            f'<circle cx="{xb(ei["fold"]):.1f}" cy="{yy + 8.5:.1f}" r="4.4" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb(ei["ci_hi"]) + 7:.1f}" y="{yy + 12.5:.1f}" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{ei["fold"]:.2f}×</text>'
        )

    pb.append(
        '<text x="286" y="604" text-anchor="middle" font-size="11.2" fill="#626a68">Per-synapse cleft volume ratio (N ≥ 2 / N = 1)</text>'
    )

    m_it5 = pdata["microns_by_pre_pooled"]["5P-IT"]["ei"]
    m_et5 = pdata["microns_by_pre_pooled"]["5P-ET"]["ei"]
    vl5 = pdata["v1dd_l5_layer_ei"]
    et_rows = [
        (
            "MICrONS · L5-IT → I",
            m_it5["fold"],
            m_it5["ci_lo"],
            m_it5["ci_hi"],
            "#626a68",
            False,
        ),
        (
            "MICrONS · L5-ET → I",
            m_et5["fold"],
            m_et5["ci_lo"],
            m_et5["ci_hi"],
            "#b4432c",
            True,
        ),
        (
            "V1DD · L5-IT → I",
            vl5["L5_IT_all_I"]["fold"],
            vl5["L5_IT_all_I"]["ci_lo"],
            vl5["L5_IT_all_I"]["ci_hi"],
            "#626a68",
            False,
        ),
        (
            "V1DD · L5-ET → Pvalb",
            vl5["L5_ET_Pvalb"]["fold"],
            vl5["L5_ET_Pvalb"]["ci_lo"],
            vl5["L5_ET_Pvalb"]["ci_hi"],
            "#b4432c",
            True,
        ),
        (
            "V1DD · L5-ET → Sst",
            vl5["L5_ET_Sst"]["fold"],
            vl5["L5_ET_Sst"]["ci_lo"],
            vl5["L5_ET_Sst"]["ci_hi"],
            "#b4432c",
            True,
        ),
    ]

    def xc_f(fold: float) -> float:
        f = min(1.98, max(0.90, fold))
        return 626.0 + (f - 0.90) / (1.98 - 0.90) * 190.0

    pc: list[str] = []
    for fv in [1.0, 1.3, 1.6, 1.9]:
        xx = xc_f(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pc.append(
            f'<line x1="{xx:.1f}" y1="414" x2="{xx:.1f}" y2="564" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pc.append(
            f'<text x="{xx:.1f}" y="582" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )
    pc.append(
        '<line x1="464" y1="475" x2="866" y2="475" stroke="#f0f2f1" stroke-width="1"/>'
    )

    y_et = [430.0, 458.0, 492.0, 520.0, 548.0]
    for idx, (lbl, f, lo, hi, col, solid) in enumerate(et_rows):
        yy = y_et[idx]
        fw = "600" if solid else "400"
        pc.append(
            f'<text x="614" y="{yy + 4:.1f}" text-anchor="end" font-size="11.6" font-weight="{fw}" fill="{col if solid else "#111111"}">{esc(lbl)}</text>'
        )
        pc.append(
            f'<line x1="{xc_f(lo):.1f}" y1="{yy:.1f}" x2="{xc_f(hi):.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.0"/>'
        )
        fill = col if solid else "#ffffff"
        pc.append(
            f'<circle cx="{xc_f(f):.1f}" cy="{yy:.1f}" r="4.6" fill="{fill}" stroke="{col}" stroke-width="1.9"/>'
        )
        pc.append(
            f'<text class="oc-val" x="866" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="{fw}" fill="{col}" font-family="Geist Mono, monospace">{f:.2f}×</text>'
        )

    pc.append(
        '<text x="721" y="604" text-anchor="middle" font-size="11.2" fill="#626a68">Layer-5 E → I cleft volume ratio (N ≥ 2 / N = 1)</text>'
    )

    return f"""<svg viewBox="0 0 880 618" width="100%" role="img" aria-label="Minimal schematic and two-brain measurements contrasting cortex-projecting IT axons with Layer-5 subcortical-output ET axons">
  <rect x="0" y="0" width="880" height="618" fill="#ffffff"/>

  <!-- ================= PANEL A: MINIMAL ARCHITECTURAL SCHEMATIC ================= -->
  <text x="12" y="20" font-size="14.2" font-weight="600" fill="#111111">a  Multi-contact cleft enlargement depends on the sending neuron’s projection class</text>

  <!-- Quiet left-margin row keys -->
  <text x="14" y="96" font-size="11.2" fill="#737b79">Sending</text>
  <text x="14" y="110" font-size="11.2" fill="#737b79">pathway</text>

  <text x="14" y="196" font-size="11.2" fill="#737b79">Excitatory</text>
  <text x="14" y="210" font-size="11.2" fill="#737b79">spine target</text>

  <text x="14" y="286" font-size="11.2" fill="#737b79">Interneuron</text>
  <text x="14" y="300" font-size="11.2" fill="#737b79">shaft target</text>

  <!-- Subtle column headers + 1px divider -->
  <text x="290" y="50" text-anchor="middle" font-size="13.0" font-weight="600" fill="#111111">Cortex-projecting (IT) sender</text>
  <text x="290" y="66" text-anchor="middle" font-size="11.0" fill="#737b79">Matches classic paired-patch slice rules</text>
  <line x1="124" y1="75" x2="456" y2="75" stroke="#e5e8e7" stroke-width="1"/>

  <line x1="486" y1="42" x2="486" y2="328" stroke="#e5e8e7" stroke-width="1"/>

  <text x="682" y="50" text-anchor="middle" font-size="13.0" font-weight="600" fill="#111111">Layer-5 subcortical-output (ET) sender</text>
  <text x="682" y="66" text-anchor="middle" font-size="11.0" fill="#b4432c">Enlarges multi-contact clefts onto both targets</text>
  <line x1="516" y1="75" x2="848" y2="75" stroke="#e5e8e7" stroke-width="1"/>

  <!-- ROW 1: SENDING PATHWAY -->
  <!-- Left: IT organic pyramidal silhouette staying intracortical -->
  <path d="M 164 88 L 164 108 M 164 88 L 155 81 M 164 88 L 173 81" fill="none" stroke="#111111" stroke-width="1.5" stroke-linecap="round"/>
  <path d="M 164 105 C 160 112, 155 119, 156 122 C 157 124, 171 124, 172 122 C 173 119, 168 112, 164 105 Z" fill="#111111"/>
  <path d="M 172 118 C 206 118, 224 102, 268 102" fill="none" stroke="#111111" stroke-width="1.5" stroke-linecap="round"/>
  <polygon points="274,102 267,98.8 267,105.2" fill="#111111"/>
  <text x="284" y="106" font-size="11.2" fill="#3b3b3b">Projects within cortex</text>
  <line x1="138" y1="130" x2="438" y2="130" stroke="#d8dedc" stroke-width="1" stroke-dasharray="3,3"/>
  <text x="438" y="125" text-anchor="end" font-size="9.8" fill="#8b9391" font-family="Geist Mono, monospace">cortical border</text>

  <!-- Right: L5-ET organic thick-tufted silhouette sending trunk below cortex + local collateral -->
  <path d="M 556 84 L 556 106 M 556 84 L 544 78 M 556 84 L 568 78 M 550 81 L 546 76 M 562 81 L 566 76" fill="none" stroke="#b4432c" stroke-width="1.6" stroke-linecap="round"/>
  <path d="M 556 102 C 551 110, 545 118, 546 122 C 547 124, 565 124, 566 122 C 567 118, 561 110, 556 102 Z" fill="#b4432c"/>
  <path d="M 565 117 C 594 117, 614 102, 654 102" fill="none" stroke="#b4432c" stroke-width="1.5" stroke-linecap="round"/>
  <polygon points="660,102 653,98.8 653,105.2" fill="#b4432c"/>
  <text x="668" y="106" font-size="11.2" fill="#3b3b3b">Local cortical collaterals</text>
  <line x1="530" y1="130" x2="838" y2="130" stroke="#d8dedc" stroke-width="1" stroke-dasharray="3,3"/>
  <line x1="556" y1="123" x2="556" y2="144" stroke="#b4432c" stroke-width="1.8" stroke-linecap="round"/>
  <polygon points="556,149 552.5,142.5 559.5,142.5" fill="#b4432c"/>
  <text x="568" y="145" font-size="10.6" fill="#b4432c">Main axon → thalamus &amp; brainstem</text>

  <!-- ROW 2: EXCITATORY SPINE TARGETS (1 contact vs Multi-contact) -->
  <text x="192" y="172" text-anchor="middle" font-size="10.6" fill="#737b79" font-family="Geist Mono, monospace">1 contact</text>
  <text x="352" y="172" text-anchor="middle" font-size="10.6" fill="#08735f" font-weight="600" font-family="Geist Mono, monospace">Multi-contact (+34–41%)</text>

  <!-- IT -> Excitatory dendrite segment (1 contact) -->
  <line x1="142" y1="216" x2="242" y2="216" stroke="#b8c7c2" stroke-width="4.5" stroke-linecap="round"/>
  <path d="M 192 214 L 192 203" stroke="#89aba1" stroke-width="2.2"/>
  <ellipse cx="192" cy="198" rx="6.5" ry="4.2" fill="#e6f4f0" stroke="#08735f" stroke-width="1.4"/>
  <line x1="186" y1="192" x2="198" y2="192" stroke="#08735f" stroke-width="2.6" stroke-linecap="round"/>
  <path d="M 160 185 L 224 185" stroke="#3b3b3b" stroke-width="1.3"/>
  <ellipse cx="192" cy="187" rx="6.0" ry="3.2" fill="#f0f2f1" stroke="#3b3b3b" stroke-width="1.2"/>

  <!-- IT -> Excitatory dendrite segment (Multi-contact: LARGER spines & clefts) -->
  <line x1="274" y1="216" x2="430" y2="216" stroke="#b8c7c2" stroke-width="4.5" stroke-linecap="round"/>
  <path d="M 320 214 L 320 203 M 384 214 L 384 203" stroke="#89aba1" stroke-width="2.6"/>
  <ellipse cx="320" cy="197" rx="11.0" ry="5.5" fill="#d9efe9" stroke="#08735f" stroke-width="1.6"/>
  <ellipse cx="384" cy="197" rx="11.0" ry="5.5" fill="#d9efe9" stroke="#08735f" stroke-width="1.6"/>
  <line x1="309" y1="189.5" x2="331" y2="189.5" stroke="#08735f" stroke-width="3.4" stroke-linecap="round"/>
  <line x1="373" y1="189.5" x2="395" y2="189.5" stroke="#08735f" stroke-width="3.4" stroke-linecap="round"/>
  <path d="M 282 181 L 422 181" stroke="#3b3b3b" stroke-width="1.3"/>
  <ellipse cx="320" cy="183.5" rx="9.8" ry="3.8" fill="#f0f2f1" stroke="#3b3b3b" stroke-width="1.2"/>
  <ellipse cx="384" cy="183.5" rx="9.8" ry="3.8" fill="#f0f2f1" stroke="#3b3b3b" stroke-width="1.2"/>

  <!-- ET -> Excitatory dendrite segment -->
  <text x="584" y="172" text-anchor="middle" font-size="10.6" fill="#737b79" font-family="Geist Mono, monospace">1 contact</text>
  <text x="744" y="172" text-anchor="middle" font-size="10.6" fill="#08735f" font-weight="600" font-family="Geist Mono, monospace">Multi-contact (+62%)</text>

  <line x1="534" y1="216" x2="634" y2="216" stroke="#b8c7c2" stroke-width="4.5" stroke-linecap="round"/>
  <path d="M 584 214 L 584 203" stroke="#89aba1" stroke-width="2.2"/>
  <ellipse cx="584" cy="198" rx="6.5" ry="4.2" fill="#e6f4f0" stroke="#08735f" stroke-width="1.4"/>
  <line x1="578" y1="192" x2="590" y2="192" stroke="#08735f" stroke-width="2.6" stroke-linecap="round"/>
  <path d="M 552 185 L 616 185" stroke="#b4432c" stroke-width="1.3"/>
  <ellipse cx="584" cy="187" rx="6.0" ry="3.2" fill="#f9ebe7" stroke="#b4432c" stroke-width="1.2"/>

  <line x1="666" y1="216" x2="822" y2="216" stroke="#b8c7c2" stroke-width="4.5" stroke-linecap="round"/>
  <path d="M 712 214 L 712 203 M 776 214 L 776 203" stroke="#89aba1" stroke-width="2.6"/>
  <ellipse cx="712" cy="197" rx="11.8" ry="5.6" fill="#d9efe9" stroke="#08735f" stroke-width="1.6"/>
  <ellipse cx="776" cy="197" rx="11.8" ry="5.6" fill="#d9efe9" stroke="#08735f" stroke-width="1.6"/>
  <line x1="700" y1="189.5" x2="724" y2="189.5" stroke="#08735f" stroke-width="3.5" stroke-linecap="round"/>
  <line x1="764" y1="189.5" x2="788" y2="189.5" stroke="#08735f" stroke-width="3.5" stroke-linecap="round"/>
  <path d="M 674 181 L 814 181" stroke="#b4432c" stroke-width="1.3"/>
  <ellipse cx="712" cy="183.5" rx="10.4" ry="3.8" fill="#f9ebe7" stroke="#b4432c" stroke-width="1.2"/>
  <ellipse cx="776" cy="183.5" rx="10.4" ry="3.8" fill="#f9ebe7" stroke="#b4432c" stroke-width="1.2"/>

  <!-- ROW 3: SMOOTH INTERNEURON SHAFT TARGETS -->
  <!-- Left: IT -> Interneuron shaft stays FLAT -->
  <text x="352" y="262" text-anchor="middle" font-size="10.6" fill="#626a68" font-weight="500" font-family="Geist Mono, monospace">Multi-contact (+2–6% · flat)</text>
  <line x1="142" y1="296" x2="242" y2="296" stroke="#cfd4d3" stroke-width="5.5" stroke-linecap="round"/>
  <line x1="186" y1="290.5" x2="198" y2="290.5" stroke="#626a68" stroke-width="2.6" stroke-linecap="round"/>
  <path d="M 160 283 L 224 283" stroke="#3b3b3b" stroke-width="1.3"/>
  <ellipse cx="192" cy="285.5" rx="6.0" ry="3.2" fill="#f0f2f1" stroke="#3b3b3b" stroke-width="1.2"/>

  <line x1="274" y1="296" x2="430" y2="296" stroke="#cfd4d3" stroke-width="5.5" stroke-linecap="round"/>
  <line x1="314" y1="290.5" x2="326" y2="290.5" stroke="#626a68" stroke-width="2.6" stroke-linecap="round"/>
  <line x1="378" y1="290.5" x2="390" y2="290.5" stroke="#626a68" stroke-width="2.6" stroke-linecap="round"/>
  <path d="M 282 283 L 422 283" stroke="#3b3b3b" stroke-width="1.3"/>
  <ellipse cx="320" cy="285.5" rx="6.2" ry="3.2" fill="#f0f2f1" stroke="#3b3b3b" stroke-width="1.2"/>
  <ellipse cx="384" cy="285.5" rx="6.2" ry="3.2" fill="#f0f2f1" stroke="#3b3b3b" stroke-width="1.2"/>
  <text x="290" y="321" text-anchor="middle" font-size="11.0" fill="#737b79">No structural growth on spineless shafts</text>

  <!-- Right: ET -> Interneuron shaft ENLARGES! -->
  <text x="744" y="262" text-anchor="middle" font-size="10.6" fill="#b4432c" font-weight="600" font-family="Geist Mono, monospace">Multi-contact (+28–54%)</text>
  <line x1="534" y1="296" x2="634" y2="296" stroke="#cfd4d3" stroke-width="5.5" stroke-linecap="round"/>
  <line x1="578" y1="290.5" x2="590" y2="290.5" stroke="#b4432c" stroke-width="2.6" stroke-linecap="round" stroke-opacity="0.7"/>
  <path d="M 552 283 L 616 283" stroke="#b4432c" stroke-width="1.3"/>
  <ellipse cx="584" cy="285.5" rx="6.0" ry="3.2" fill="#f9ebe7" stroke="#b4432c" stroke-width="1.2"/>

  <line x1="666" y1="296" x2="822" y2="296" stroke="#cfd4d3" stroke-width="5.5" stroke-linecap="round"/>
  <line x1="699" y1="290" x2="725" y2="290" stroke="#b4432c" stroke-width="3.8" stroke-linecap="round"/>
  <line x1="763" y1="290" x2="789" y2="290" stroke="#b4432c" stroke-width="3.8" stroke-linecap="round"/>
  <path d="M 674 281.5 L 814 281.5" stroke="#b4432c" stroke-width="1.3"/>
  <ellipse cx="712" cy="284.2" rx="11.2" ry="3.9" fill="#f6dcd4" stroke="#b4432c" stroke-width="1.4"/>
  <ellipse cx="776" cy="284.2" rx="11.2" ry="3.9" fill="#f6dcd4" stroke="#b4432c" stroke-width="1.4"/>
  <text x="682" y="321" text-anchor="middle" font-size="11.0" font-weight="500" fill="#b4432c">Wide multi-contact clefts on spineless shafts</text>

  <!-- ================= PANEL B & C: BOTTOM 2-UP QUANTITATIVE PILLARS ================= -->
  <line x1="12" y1="342" x2="868" y2="342" stroke="#e5e8e7" stroke-width="1"/>

  <text x="12" y="368" font-size="14.2" font-weight="600" fill="#111111">b  IT axons scale on spines, not interneurons</text>
  <circle cx="18" cy="390" r="4.5" fill="#08735f"/>
  <text x="28" y="394" font-size="11.6" fill="#111111">IT → Excitatory spines</text>
  <circle cx="196" cy="390" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>
  <text x="206" y="394" font-size="11.6" fill="#626a68">IT → Interneurons</text>
  {"".join(pb)}

  <line x1="442" y1="354" x2="442" y2="606" stroke="#e5e8e7" stroke-width="1"/>

  <text x="458" y="368" font-size="14.2" font-weight="600" fill="#111111">c  Layer-5 ET scales onto interneurons in both brains</text>
  <circle cx="464" cy="390" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>
  <text x="474" y="394" font-size="11.6" fill="#626a68">Layer-5 IT control</text>
  <circle cx="614" cy="390" r="4.5" fill="#b4432c"/>
  <text x="624" y="394" font-size="11.6" font-weight="500" fill="#b4432c">Layer-5 ET output</text>
  {"".join(pc)}
</svg>"""


def fig2_presynaptic_html(pdata: dict) -> str:
    """Return Finding 1 Fig. 2 unified 880x404 SVG: Presynaptic projection classes in MICrONS and V1DD."""
    mic_classes = [
        ("Layer 2/3 IT (23P)", pdata["microns_by_pre_pooled"]["23P"], "it"),
        ("Layer 4 IT (4P)", pdata["microns_by_pre_pooled"]["4P"], "it"),
        ("Layer 5 IT (5P-IT)", pdata["microns_by_pre_pooled"]["5P-IT"], "it"),
        ("Layer 6 IT (6P-IT)", pdata["microns_by_pre_pooled"]["6P-IT"], "it"),
        ("Layer 6 CT (6P-CT)", pdata["microns_by_pre_pooled"]["6P-CT"], "it"),
        ("Layer 5 ET (output)", pdata["microns_by_pre_pooled"]["5P-ET"], "et"),
        ("Layer 5 NP (near-proj.)", pdata["microns_by_pre_pooled"]["5P-NP"], "np"),
    ]
    v1dd_classes = [
        ("Layer 2/3 IT", pdata["v1dd_by_pre"]["L2/3 IT"], "it"),
        ("Layer 4 IT", pdata["v1dd_by_pre"]["L4 IT"], "it"),
        ("Layer 5 IT", pdata["v1dd_by_pre"]["L5 IT"], "it"),
        ("Layer 6 CT / IT", pdata["v1dd_by_pre"]["L6 CT/IT"], "it"),
        ("Layer 5 ET (output)", pdata["v1dd_by_pre"]["L5 ET"], "et"),
        ("Layer 5 NP (near-proj.)", pdata["v1dd_by_pre"]["L5 NP"], "np"),
    ]

    def draw_side(items: list, x_off: float, omit_tiny_ee: bool) -> str:
        x_lbl = x_off + 146.0
        x0 = x_off + 158.0
        x1 = x_off + 362.0

        def xm(fold: float) -> float:
            f = min(2.02, max(0.80, fold))
            return x0 + (f - 0.80) / (2.02 - 0.80) * (x1 - x0)

        parts = []
        for fv in [1.0, 1.3, 1.6, 1.9]:
            xx = xm(fv)
            st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
            da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
            parts.append(
                f'<line x1="{xx:.1f}" y1="80" x2="{xx:.1f}" y2="352" stroke="{st}" stroke-width="1.1"{da}/>'
            )
            parts.append(
                f'<text x="{xx:.1f}" y="370" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
            )

        for idx, (label, d, grp) in enumerate(items):
            yy = 102.0 + idx * 38.0
            if grp == "et":
                parts.append(
                    f'<rect x="{x_off + 4:.1f}" y="{yy - 16:.1f}" width="414" height="32" fill="#fcf3f0" rx="2"/>'
                )
            fw = "600" if grp == "et" else "400"
            tcol = "#b4432c" if grp == "et" else "#111111"
            parts.append(
                f'<text x="{x_lbl:.1f}" y="{yy + 4:.1f}" text-anchor="end" font-size="11.8" font-weight="{fw}" fill="{tcol}">{esc(label)}</text>'
            )

            ee = d["ee"]
            if ee["fold"] is not None and not (
                omit_tiny_ee and grp in ("et", "np") and ee["n2"] <= 3
            ):
                parts.append(
                    f'<line x1="{xm(ee["ci_lo"]):.1f}" y1="{yy - 6:.1f}" x2="{xm(ee["ci_hi"]):.1f}" y2="{yy - 6:.1f}" stroke="#08735f" stroke-width="1.9"/>'
                )
                parts.append(
                    f'<circle cx="{xm(ee["fold"]):.1f}" cy="{yy - 6:.1f}" r="4.3" fill="#08735f"/>'
                )

            ei = d["ei"]
            if ei["fold"] is not None:
                ecol = "#b4432c" if grp == "et" else "#626a68"
                parts.append(
                    f'<line x1="{xm(ei["ci_lo"]):.1f}" y1="{yy + 6.5:.1f}" x2="{xm(ei["ci_hi"]):.1f}" y2="{yy + 6.5:.1f}" stroke="{ecol}" stroke-width="1.9"/>'
                )
                fill_ei = "#b4432c" if grp == "et" else "#ffffff"
                parts.append(
                    f'<circle cx="{xm(ei["fold"]):.1f}" cy="{yy + 6.5:.1f}" r="4.4" fill="{fill_ei}" stroke="{ecol}" stroke-width="1.9"/>'
                )
                parts.append(
                    f'<text class="oc-val" x="{x_off + 416:.1f}" y="{yy + 4.5:.1f}" text-anchor="end" font-size="11.2" font-weight="{fw}" fill="{ecol}" font-family="Geist Mono, monospace">{ei["fold"]:.2f}×</text>'
                )
        parts.append(
            f'<text x="{(x0 + x1) / 2:.1f}" y="392" text-anchor="middle" font-size="11.2" fill="#626a68">Multi-contact / single-contact cleft size (N ≥ 2 / N = 1)</text>'
        )
        return "".join(parts)

    return f"""<svg viewBox="0 0 880 404" width="100%" role="img" aria-label="Multi-contact synapse scaling broken down by sending excitatory projection class across MICrONS and V1DD">
  <rect x="0" y="0" width="880" height="404" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  MICrONS: Only Layer-5 ET scales onto interneurons</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  V1DD (2nd mouse): Layer-5 ET scales onto both</text>

  <circle cx="18" cy="44" r="4.3" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" fill="#111111">Onto excitatory spines (E → E)</text>
  <circle cx="222" cy="44" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>
  <text x="232" y="48" font-size="11.6" fill="#626a68">IT / CT / NP → Interneurons</text>
  <circle cx="462" cy="44" r="4.3" fill="#b4432c"/>
  <text x="472" y="48" font-size="11.6" font-weight="500" fill="#b4432c">Layer-5 ET → Interneurons</text>
  <text x="422" y="70" text-anchor="end" font-size="10.6" fill="#737b79" font-family="Geist Mono, monospace">E→I</text>
  <text x="866" y="70" text-anchor="end" font-size="10.6" fill="#737b79" font-family="Geist Mono, monospace">E→I</text>

  <line x1="440" y1="62" x2="440" y2="392" stroke="#e5e8e7" stroke-width="1"/>
  {draw_side(mic_classes, 8.0, True)}
  {draw_side(v1dd_classes, 452.0, False)}
</svg>"""


def fig3_receiving_classes_html(pdata: dict, rep: dict) -> str:
    """Return Finding 1 Fig. 3 unified 880x456 SVG with vertically separated Pooled & Holdout tracks."""
    m_clean = pdata["microns_by_post_clean"]
    v_post = rep["cross_brain_bridge_replication"]["mouse_v1dd_doubly_proofread"][
        "postsynaptic_subclass_jensen_free_table"
    ]

    mic_items = [
        ("Layer 2/3 pyramid", m_clean["23P"], True),
        ("Layer 4 pyramid", m_clean["4P"], True),
        ("Layer 5 IT pyramid", m_clean["5P-IT"], True),
        ("Layer 5 ET pyramid", m_clean["5P-ET"], True),
        ("Layer 6 IT pyramid", m_clean["6P-IT"], True),
        ("Pvalb basket (soma)", m_clean["BC"], False),
        ("Sst Martinotti (dendrite)", m_clean["MC"], False),
        ("Vip bipolar (disinhib.)", m_clean["BPC"], False),
        ("Lamp5 neurogliaform", m_clean["NGC"], False),
    ]
    v1dd_items = [
        ("Layer 2/3 IT pyramid", v_post["L2/3 IT"], True),
        ("Layer 4 IT pyramid", v_post["L4 IT"], True),
        ("Layer 5 IT pyramid", v_post["L5 IT"], True),
        ("Layer 5 ET pyramid", v_post["L5 ET"], True),
        ("Layer 6 CT/IT pyramid", v_post["L6 CT/IT"], True),
        ("Pvalb basket-like", v_post["Pvalb_BC_ChC"], False),
        ("Sst Martinotti-like", v_post["Sst_MC"], False),
        ("Vip bipolar-like", v_post["Vip_BPC"], False),
        ("Lamp5 neurogliaform", v_post["Lamp5_NGC"], False),
    ]

    def draw_recv(items: list, x_off: float, is_mic: bool) -> str:
        x_lbl = x_off + 150.0
        x0, x1 = x_off + 162.0, x_off + 362.0

        def xp(fold: float) -> float:
            f = min(1.74, max(0.80, fold))
            return x0 + (f - 0.80) / (1.74 - 0.80) * (x1 - x0)

        p = []
        p.append(
            f'<line x1="{x_off + 8:.1f}" y1="256" x2="{x_off + 416:.1f}" y2="256" stroke="#e5e8e7" stroke-width="1"/>'
        )
        for fv in [1.0, 1.2, 1.4, 1.6]:
            xx = xp(fv)
            st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
            da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
            p.append(
                f'<line x1="{xx:.1f}" y1="76" x2="{xx:.1f}" y2="402" stroke="{st}" stroke-width="1.1"{da}/>'
            )
            p.append(
                f'<text x="{xx:.1f}" y="420" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
            )

        for idx, (label, d, is_exc) in enumerate(items):
            yy = 96.0 + idx * 34.0 + (14.0 if not is_exc else 0.0)
            col = "#08735f" if is_exc else "#626a68"
            p.append(
                f'<text x="{x_lbl:.1f}" y="{yy + 4:.1f}" text-anchor="end" font-size="11.8" font-weight="{"500" if is_exc else "400"}" fill="#111111">{esc(label)}</text>'
            )
            if is_mic:
                pl_d = d["pooled"]
                hd = d["holdout"]
                f_val = pl_d["fold"]
                lo, hi = max(0.80, pl_d["ci_lo"]), min(1.73, pl_d["ci_hi"])
                has_hd = hd["fold"] is not None and hd["n2"] >= 15
            else:
                f_val = d["geom_fold"]
                se_l = (
                    abs(d["jump_log10"] / d["welch_t"])
                    if abs(d["welch_t"]) > 0.05
                    else 0.03
                )
                lo = max(0.80, 10 ** (d["jump_log10"] - 1.96 * se_l))
                hi = min(1.73, 10 ** (d["jump_log10"] + 1.96 * se_l))
                hd = None
                has_hd = False

            yc_pt = yy - 4.8 if has_hd else yy
            p.append(
                f'<line x1="{xp(lo):.1f}" y1="{yc_pt:.1f}" x2="{xp(hi):.1f}" y2="{yc_pt:.1f}" stroke="{col}" stroke-width="2.0"/>'
            )
            fill = col if is_exc else "#ffffff"
            p.append(
                f'<circle cx="{xp(f_val):.1f}" cy="{yc_pt:.1f}" r="4.3" fill="{fill}" stroke="{col}" stroke-width="1.9"/>'
            )
            if has_hd and hd is not None:
                hf = hd["fold"]
                yh_pt = yy + 6.0
                h_lo = max(0.80, hd["ci_lo"])
                h_hi = min(1.73, hd["ci_hi"])
                p.append(
                    f'<line x1="{xp(h_lo):.1f}" y1="{yh_pt:.1f}" x2="{xp(h_hi):.1f}" y2="{yh_pt:.1f}" stroke="#111111" stroke-width="1.2" stroke-opacity="0.4"/>'
                )
                p.append(
                    f'<polygon points="{diamond_pts(xp(hf), yh_pt, 4.1)}" fill="#ffffff" stroke="#111111" stroke-width="1.4"/>'
                )
            p.append(
                f'<text class="oc-val" x="{x_off + 416:.1f}" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="{"600" if is_exc else "400"}" fill="{col}" font-family="Geist Mono, monospace">{f_val:.2f}×</text>'
            )

        p.append(
            f'<text x="{(x0 + x1) / 2:.1f}" y="442" text-anchor="middle" font-size="11.2" fill="#626a68">IT per-synapse cleft ratio (N ≥ 2 / N = 1)</text>'
        )
        return "".join(p)

    return f"""<svg viewBox="0 0 880 456" width="100%" role="img" aria-label="IT synapse size ratios across five excitatory pyramidal classes and four inhibitory interneuron classes in MICrONS and V1DD">
  <rect x="0" y="0" width="880" height="456" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  MICrONS (13,782 IT pairs across 9 target classes)</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  V1DD second mouse (40,735 proofread IT pairs)</text>

  <circle cx="18" cy="44" r="4.3" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" font-weight="500" fill="#08735f">Excitatory pyramidal targets</text>
  <circle cx="222" cy="44" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>
  <text x="232" y="48" font-size="11.6" fill="#626a68">Inhibitory interneuron targets</text>
  <polygon points="{diamond_pts(462, 44, 4.3)}" fill="#ffffff" stroke="#111111" stroke-width="1.4"/>
  <text x="473" y="48" font-size="11.6" fill="#111111">Blind holdout subset (lower track)</text>

  <line x1="440" y1="64" x2="440" y2="442" stroke="#e5e8e7" stroke-width="1"/>
  {draw_recv(mic_items, 8.0, True)}
  {draw_recv(v1dd_items, 452.0, False)}
</svg>"""


def fig4_holdout_controls_html(pdata: dict, rep: dict) -> str:
    """Return Finding 1 Fig. 4 unified 880x404 SVG with zero text-on-marker collisions."""
    d_h = pdata["dist_holdout_it"]
    tfe = pdata["target_fe_holdout_it"]
    ctrl_rows = [
        ("Proofread dendrite (24.2k pairs)", 1.3637, 1.31, 1.42, 1.0315, 0.99, 1.07),
        ("Proofread axon + dendrite (5.3k)", 1.4108, 1.28, 1.56, 1.0230, 0.96, 1.09),
        ("83 single diverging axons (E & I)", 1.4959, 1.26, 1.77, 0.9746, 0.86, 1.10),
        ("Contacts on separate branches", 1.5295, 1.35, 1.73, 1.0379, 0.97, 1.11),
        (
            "Target-cell baseline subtracted",
            tfe["ee"]["fold"],
            tfe["ee"]["ci_lo"],
            tfe["ee"]["ci_hi"],
            tfe["ei"]["fold"],
            tfe["ei"]["ci_lo"],
            tfe["ei"]["ci_hi"],
        ),
        (
            "Near soma (25–75 µm zone)",
            d_h["25_75"]["ee"]["fold"],
            d_h["25_75"]["ee"]["ci_lo"],
            d_h["25_75"]["ee"]["ci_hi"],
            d_h["25_75"]["ei"]["fold"],
            d_h["25_75"]["ei"]["ci_lo"],
            d_h["25_75"]["ei"]["ci_hi"],
        ),
        (
            "Far from soma (≥ 130 µm zone)",
            d_h["130_plus"]["ee"]["fold"],
            d_h["130_plus"]["ee"]["ci_lo"],
            d_h["130_plus"]["ee"]["ci_hi"],
            d_h["130_plus"]["ei"]["fold"],
            d_h["130_plus"]["ei"]["ci_lo"],
            d_h["130_plus"]["ei"]["ci_hi"],
        ),
    ]

    def x_ca(fold: float) -> float:
        f = min(2.02, max(0.82, fold))
        return 212.0 + (f - 0.82) / (2.02 - 0.82) * 208.0

    pa = []
    for fv in [1.0, 1.3, 1.6, 1.9]:
        xx = x_ca(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="80" x2="{xx:.1f}" y2="350" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="368" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )

    for idx, (lbl, ee_f, ee_lo, ee_hi, ei_f, ei_lo, ei_hi) in enumerate(ctrl_rows):
        yy = 100.0 + idx * 38.0
        pa.append(
            f'<text x="202" y="{yy + 4:.1f}" text-anchor="end" font-size="11.6" fill="#111111">{esc(lbl)}</text>'
        )
        pa.append(
            f'<line x1="{x_ca(ee_lo):.1f}" y1="{yy - 5.5:.1f}" x2="{x_ca(ee_hi):.1f}" y2="{yy - 5.5:.1f}" stroke="#08735f" stroke-width="2.0"/>'
        )
        pa.append(
            f'<circle cx="{x_ca(ee_f):.1f}" cy="{yy - 5.5:.1f}" r="4.4" fill="#08735f"/>'
        )
        pa.append(
            f'<line x1="{x_ca(ei_lo):.1f}" y1="{yy + 5.5:.1f}" x2="{x_ca(ei_hi):.1f}" y2="{yy + 5.5:.1f}" stroke="#626a68" stroke-width="1.9"/>'
        )
        pa.append(
            f'<circle cx="{x_ca(ei_f):.1f}" cy="{yy + 5.5:.1f}" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>'
        )
    pa.append(
        '<text x="316" y="390" text-anchor="middle" font-size="11.2" fill="#626a68">Blind-holdout cleft ratio (N ≥ 2 / N = 1)</text>'
    )

    sc_h = rep["five_gate_self_audit"][
        "gate_3_spatial_subcolumn_replication_jensen_free"
    ]["doubly_proofread_it_6_subcolumns"]["unit_effects"]
    sc_v = rep["cross_brain_bridge_replication"]["mouse_v1dd_doubly_proofread"][
        "spatial_subcolumn_gate3_jensen_free_it"
    ]["unit_effects"]
    peters = rep["five_gate_self_audit"]["gate_1_geometry_and_peters_null"][
        "peters_rule_3d_35um_bouton_swap_null_jensen_free"
    ]

    p_mean = 10 ** peters["null_mean"]
    p_hi = 10 ** (peters["null_mean"] + 1.96 * peters["null_sd"])
    p_lo = 10 ** (peters["null_mean"] - 1.96 * peters["null_sd"])

    def y_sb(fold: float) -> float:
        f = min(1.64, max(0.94, fold))
        return 346.0 - (f - 0.94) / (1.64 - 0.94) * 262.0

    pb = []
    pb.append(
        f'<rect x="520" y="{y_sb(p_hi):.1f}" width="342" height="{y_sb(p_lo) - y_sb(p_hi):.1f}" fill="#edf0ef"/>'
    )
    pb.append(
        f'<line x1="520" y1="{y_sb(p_mean):.1f}" x2="862" y2="{y_sb(p_mean):.1f}" stroke="#737373" stroke-width="1.3" stroke-dasharray="4,3"/>'
    )
    for fv in [1.0, 1.2, 1.4, 1.6]:
        yy = y_sb(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pb.append(
            f'<line x1="520" y1="{yy:.1f}" x2="862" y2="{yy:.1f}" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="512" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )

    cols_order = ["X0_Z0", "X0_Z1", "X1_Z0", "X1_Z1", "X2_Z0", "X2_Z1"]
    for i, ck in enumerate(cols_order):
        xc = 550.0 + i * 56.0
        fh = 10 ** sc_h[ck]
        fv = 10 ** sc_v[ck]
        pb.append(
            f'<circle cx="{xc - 7.0:.1f}" cy="{y_sb(fh):.1f}" r="4.8" fill="#08735f"/>'
        )
        pb.append(
            f'<rect x="{xc + 2.8:.1f}" y="{y_sb(fv) - 4.3:.1f}" width="8.6" height="8.6" fill="#ffffff" stroke="#08735f" stroke-width="1.9"/>'
        )
        pb.append(
            f'<text x="{xc:.1f}" y="368" text-anchor="middle" font-size="10.8" fill="#111111" font-family="Geist Mono, monospace">Patch {i + 1}</text>'
        )
    pb.append(
        '<text x="462" y="213" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 462 213)">IT→E / IT→I scaling ratio</text>'
    )
    pb.append(
        '<text x="691" y="390" text-anchor="middle" font-size="11.2" fill="#626a68">6 disjoint cortical patches (3 × 2 horizontal grid)</text>'
    )

    return f"""<svg viewBox="0 0 880 404" width="100%" role="img" aria-label="Blind holdout anatomical controls and replication across all six cortical patches in MICrONS and V1DD">
  <rect x="0" y="0" width="880" height="404" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Holds in single axons, branches &amp; distance zones</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  All 6 cortical patches exceed 3D crowding mean</text>

  <circle cx="18" cy="44" r="4.4" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" font-weight="500" fill="#111111">IT → Excitatory spines</text>
  <circle cx="188" cy="44" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>
  <text x="198" y="48" font-size="11.6" fill="#626a68">IT → Interneurons</text>

  <circle cx="462" cy="44" r="4.6" fill="#08735f"/>
  <text x="473" y="48" font-size="11.4" fill="#111111">Holdout</text>
  <rect x="536" y="39.7" width="8.4" height="8.4" fill="#ffffff" stroke="#08735f" stroke-width="1.9"/>
  <text x="550" y="48" font-size="11.4" fill="#111111">V1DD</text>
  <rect x="602" y="38.5" width="18" height="11" fill="#edf0ef" stroke="#737373" stroke-width="1" stroke-dasharray="2,2"/>
  <text x="626" y="48" font-size="11.4" fill="#626a68">35 µm 3D crowding null (95%)</text>

  <line x1="440" y1="64" x2="440" y2="392" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


# ==============================================================================
# FINDING 2 FIGURES (Thin-dendrite excitatory tapering vs Sst preservation)
# ==============================================================================


def c2_fig1_hero_html(c2_data: dict, rep2: dict, ext2: dict) -> str:
    """Return Finding 2 unified 880x584 minimal two-tier hero SVG."""
    h_exc = rep2["primary_metrics"][
        "excitatory_spine_distal_vs_proximal_doubly_proofread"
    ]
    h_mc = rep2["primary_metrics"]["martinotti_MC_distal_vs_proximal_doubly_proofread"]
    v_cls = ext2["v1dd_independent_mouse_em"][
        "presynaptic_class_distal_over_proximal_cleft_scaling"
    ]

    def ci_from_log(mean_l: float, se_l: float) -> tuple[float, float, float]:
        return 10**mean_l, 10 ** (mean_l - 1.96 * se_l), 10 ** (mean_l + 1.96 * se_l)

    he_f, he_lo, he_hi = ci_from_log(
        h_exc["mean_delta_log10"], abs(h_exc["mean_delta_log10"] / h_exc["paired_t"])
    )
    hm_f, hm_lo, hm_hi = ci_from_log(
        h_mc["mean_delta_log10"], abs(h_mc["mean_delta_log10"] / h_mc["paired_t"])
    )
    ve = v_cls["Exc_onto_Exc"]
    vm = v_cls["Sst_MC_onto_Exc"]
    ve_f, ve_lo, ve_hi = ci_from_log(ve["mean"], ve["sem"])
    vm_f, vm_lo, vm_hi = ci_from_log(vm["mean"], vm["sem"])

    groups_b = [
        (
            "MICrONS discovery",
            "261 Exc · 224 Sst cells",
            (0.8452, 0.768, 0.930),
            (0.9988, 0.939, 1.062),
        ),
        (
            "MICrONS holdout",
            "137 Exc · 128 Sst cells",
            (he_f, he_lo, he_hi),
            (hm_f, hm_lo, hm_hi),
        ),
        (
            "V1DD (2nd mouse)",
            "2,129 Exc · 4,224 Sst",
            (ve_f, ve_lo, ve_hi),
            (vm_f, vm_lo, vm_hi),
        ),
    ]

    def xb(fold: float) -> float:
        f = min(1.26, max(0.68, fold))
        return 206.0 + (f - 0.68) / (1.26 - 0.68) * 192.0

    pb: list[str] = []
    for fv in [0.7, 0.85, 1.0, 1.15]:
        xx = xb(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="380" x2="{xx:.1f}" y2="530" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="548" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.2g}×</text>'
        )

    for idx, (lbl, sub, (ef, elo, ehi), (mf, mlo, mhi)) in enumerate(groups_b):
        yy = 406.0 + idx * 48.0
        pb.append(
            f'<text x="158" y="{yy - 2:.1f}" text-anchor="end" font-size="12.0" font-weight="500" fill="#111111">{esc(lbl)}</text>'
        )
        pb.append(
            f'<text x="158" y="{yy + 13:.1f}" text-anchor="end" font-size="10.4" fill="#737b79">{esc(sub)}</text>'
        )
        pb.append(
            f'<rect x="{xb(ef):.1f}" y="{yy - 9:.1f}" width="{max(2.0, xb(mf) - xb(ef)):.1f}" height="18" fill="#fcf3f0"/>'
        )
        pb.append(
            f'<line x1="{xb(elo):.1f}" y1="{yy - 5.5:.1f}" x2="{xb(ehi):.1f}" y2="{yy - 5.5:.1f}" stroke="#08735f" stroke-width="2.0"/>'
        )
        pb.append(
            f'<circle cx="{xb(ef):.1f}" cy="{yy - 5.5:.1f}" r="4.6" fill="#08735f"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb(elo) - 6:.1f}" y="{yy - 1.5:.1f}" text-anchor="end" font-size="11.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{ef:.2f}×</text>'
        )
        pb.append(
            f'<line x1="{xb(mlo):.1f}" y1="{yy + 6.5:.1f}" x2="{xb(mhi):.1f}" y2="{yy + 6.5:.1f}" stroke="#b4432c" stroke-width="2.0"/>'
        )
        pb.append(
            f'<circle cx="{xb(mf):.1f}" cy="{yy + 6.5:.1f}" r="4.6" fill="#b4432c"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb(mhi) + 6:.1f}" y="{yy + 10.5:.1f}" font-size="11.0" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{mf:.2f}×</text>'
        )
    pb.append(
        '<text x="294" y="570" text-anchor="middle" font-size="11.2" fill="#626a68">Within-neuron distal / proximal cleft volume ratio</text>'
    )

    tb_h = c2_data["tb_curve_holdout"]
    tb_d = c2_data["tb_curve_discovery"]

    def yc(fold: float) -> float:
        f = min(1.06, max(0.68, fold))
        return 526.0 - (f - 0.68) / (1.06 - 0.68) * 144.0

    def xc_u(u: float) -> float:
        return 530.0 + (u - 0.05) / 0.90 * 314.0

    pc: list[str] = []
    for yv in [0.7, 0.8, 0.9, 1.0]:
        yy = yc(yv)
        st = "#111111" if abs(yv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(yv - 1.0) < 1e-6 else ""
        pc.append(
            f'<line x1="518" y1="{yy:.1f}" x2="856" y2="{yy:.1f}" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pc.append(
            f'<text x="510" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{yv:.1f}×</text>'
        )
    pc.append(
        '<text x="462" y="454" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 462 454)">Spine cleft size (vs. fork)</text>'
    )

    for ul, utxt in [
        (0.1, "Last fork (0%)"),
        (0.5, "Mid-branch (50%)"),
        (0.9, "Sealed tip (100%)"),
    ]:
        pc.append(
            f'<text x="{xc_u(ul):.1f}" y="548" text-anchor="middle" font-size="11.2" fill="#111111">{utxt}</text>'
        )

    pts_d = " ".join(f"{xc_u(p['u_mid']):.1f},{yc(p['fold']):.1f}" for p in tb_d)
    pts_h = " ".join(f"{xc_u(p['u_mid']):.1f},{yc(p['fold']):.1f}" for p in tb_h)
    pc.append(
        f'<polyline points="{pts_d}" fill="none" stroke="#8a9290" stroke-width="1.8" stroke-dasharray="4,3"/>'
    )
    pc.append(
        f'<polyline points="{pts_h}" fill="none" stroke="#08735f" stroke-width="2.4"/>'
    )
    for p in tb_h:
        xp = xc_u(p["u_mid"])
        pc.append(
            f'<line x1="{xp:.1f}" y1="{yc(p["ci_lo"]):.1f}" x2="{xp:.1f}" y2="{yc(p["ci_hi"]):.1f}" stroke="#08735f" stroke-width="1.8"/>'
        )
        pc.append(
            f'<circle cx="{xp:.1f}" cy="{yc(p["fold"]):.1f}" r="4.4" fill="#08735f"/>'
        )

    tip_pt = tb_h[-1]
    x_tip = xc_u(tip_pt["u_mid"])
    y_tip = yc(tip_pt["fold"])
    pc.append(
        f'<line x1="{xc_u(0.64):.1f}" y1="{y_tip:.1f}" x2="{x_tip - 8:.1f}" y2="{y_tip:.1f}" stroke="#08735f" stroke-width="1.1" stroke-opacity="0.55"/>'
    )
    pc.append(
        f'<text class="oc-val" x="{xc_u(0.62):.1f}" y="{y_tip + 4:.1f}" text-anchor="end" font-size="11.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">Tip: 0.72× (z = −11.1)</text>'
    )
    pc.append(
        '<text x="680" y="570" text-anchor="middle" font-size="11.2" fill="#626a68">Position along single ≥ 40 µm unbranched terminal dendrites</text>'
    )

    return f"""<svg viewBox="0 0 880 584" width="100%" role="img" aria-label="Minimal pyramidal architecture and continuous tapering of excitatory spines versus preserved Sst Martinotti inhibition">
  <rect x="0" y="0" width="880" height="584" fill="#ffffff"/>

  <!-- ================= PANEL A: MINIMAL WHITE-PAPER PYRAMIDAL & TAPERING DENDRITE ================= -->
  <text x="12" y="20" font-size="14.2" font-weight="600" fill="#111111">a  Excitatory spines and basket contacts shrink toward thin branch tips while Sst inhibition holds its size</text>

  <!-- Left zone: Clean organic pyramidal neuron silhouette on white canvas -->
  <text x="176" y="48" text-anchor="middle" font-size="12.5" font-weight="600" fill="#111111">Pyramidal compartments</text>
  <line x1="24" y1="98" x2="328" y2="98" stroke="#dfe4e2" stroke-width="1" stroke-dasharray="3,3"/>
  <text x="26" y="92" font-size="10.0" fill="#8b9391" font-family="Geist Mono, monospace">Layer 1</text>

  <!-- Delicate organic apical tuft -->
  <path d="M 122 122 L 122 92 C 110 80, 92 70, 76 64 M 122 92 C 134 80, 152 70, 168 64 M 102 77 L 90 62 M 142 77 L 154 62" fill="none" stroke="#111111" stroke-width="1.8" stroke-linecap="round"/>
  <circle cx="84" cy="67" r="3.8" fill="#08735f"/>
  <circle cx="160" cy="67" r="3.8" fill="#08735f"/>
  <text x="184" y="73" font-size="11.0" font-weight="500" fill="#111111">L1 tuft · large (1.21–1.29×)</text>

  <!-- Apical trunk & obliques -->
  <path d="M 122 194 L 122 122" fill="none" stroke="#111111" stroke-width="3.2" stroke-linecap="round"/>
  <text x="136" y="136" font-size="11.0" fill="#737b79">Main trunk · flat (0.98×)</text>
  <path d="M 122 162 C 148 156, 174 150, 198 145" fill="none" stroke="#111111" stroke-width="1.5" stroke-linecap="round"/>
  <path d="M 122 174 C 98 168, 76 162, 56 156" fill="none" stroke="#111111" stroke-width="1.5" stroke-linecap="round"/>
  <text x="206" y="149" font-size="11.0" font-weight="500" fill="#08735f">Thin obliques · 0.70–0.78×</text>

  <!-- Smooth curved pyramidal soma -->
  <path d="M 122 186 C 115 198, 106 212, 108 217 C 110 221, 134 221, 136 217 C 138 212, 129 198, 122 186 Z" fill="#111111"/>

  <!-- Basal branches -->
  <path d="M 110 216 C 88 232, 64 248, 44 264 M 80 238 L 56 274" fill="none" stroke="#111111" stroke-width="1.6" stroke-linecap="round"/>
  <path d="M 134 216 C 176 230, 232 246, 286 258" fill="none" stroke="#111111" stroke-width="2.2" stroke-linecap="round"/>
  <text x="184" y="230" font-size="11.0" font-weight="500" fill="#08735f">Thin basals · 0.77–0.84×</text>
  <text x="176" y="280" text-anchor="middle" font-size="10.8" fill="#737b79">Sealed thin tips trap local current</text>

  <!-- Vertical hairline divider -->
  <line x1="356" y1="42" x2="356" y2="286" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Right zone: ONE CONTINUOUS SMOOTHLY TAPERING THIN DENDRITE (Proximal -> Sealed tip) -->
  <text x="614" y="48" text-anchor="middle" font-size="12.5" font-weight="600" fill="#111111">Along a single thin basal or oblique branch</text>
  <text x="444" y="76" text-anchor="middle" font-size="10.8" fill="#737b79" font-family="Geist Mono, monospace">Proximal (30–75 µm)</text>
  <text x="626" y="76" text-anchor="middle" font-size="10.8" fill="#737b79" font-family="Geist Mono, monospace">Mid-branch</text>
  <text x="802" y="76" text-anchor="middle" font-size="10.8" fill="#b4432c" font-weight="600" font-family="Geist Mono, monospace">Sealed tip (≥ 110 µm)</text>

  <!-- Smoothly tapering dendrite polygon: 12px thick at x=390 -> 3.6px thin sealed cap at x=846 -->
  <path d="M 390 166 L 844 170.2 C 848 170.4, 848 173.6, 844 173.8 L 390 178 Z" fill="#cfd6d4" stroke="#7c8583" stroke-width="1.1"/>

  <!-- Proximal large spine -->
  <line x1="432" y1="166.5" x2="432" y2="147" stroke="#6c9a8e" stroke-width="2.6"/>
  <ellipse cx="432" cy="140" rx="12.5" ry="6.2" fill="#d9efe9" stroke="#08735f" stroke-width="1.7"/>
  <line x1="420" y1="131.5" x2="444" y2="131.5" stroke="#08735f" stroke-width="3.4" stroke-linecap="round"/>
  <text x="432" y="121" text-anchor="middle" font-size="10.8" font-weight="600" fill="#08735f">Exc spine (1.0×)</text>

  <!-- Proximal Pvalb contact -->
  <line x1="488" y1="164" x2="508" y2="164" stroke="#626a68" stroke-width="3.2" stroke-linecap="round"/>
  <text x="504" y="154" text-anchor="middle" font-size="10.4" fill="#626a68">Pvalb (1.0×)</text>

  <!-- Mid-branch medium spine -->
  <line x1="620" y1="168.5" x2="620" y2="152" stroke="#6c9a8e" stroke-width="2.1"/>
  <ellipse cx="620" cy="146.5" rx="9.5" ry="4.8" fill="#e1f3ee" stroke="#08735f" stroke-width="1.5"/>
  <line x1="611" y1="139.5" x2="629" y2="139.5" stroke="#08735f" stroke-width="2.8" stroke-linecap="round"/>

  <!-- Distal small spine + small Pvalb contact -->
  <line x1="758" y1="170" x2="758" y2="156.5" stroke="#6c9a8e" stroke-width="1.7"/>
  <ellipse cx="758" cy="152.5" rx="7.0" ry="3.8" fill="#e6f4f0" stroke="#08735f" stroke-width="1.4"/>
  <line x1="751.5" y1="146.8" x2="764.5" y2="146.8" stroke="#08735f" stroke-width="2.3" stroke-linecap="round"/>
  <text x="752" y="134" text-anchor="middle" font-size="10.8" font-weight="600" fill="#08735f">Exc −15–23%</text>

  <line x1="818" y1="167.5" x2="829" y2="167.5" stroke="#626a68" stroke-width="2.2" stroke-linecap="round"/>
  <text x="826" y="157" text-anchor="middle" font-size="10.2" fill="#626a68">Pvalb −9–32%</text>

  <!-- Below shaft: Sst Martinotti contacts KEEP FULL WIDTH all the way to the sealed tip -->
  <line x1="446" y1="181.5" x2="470" y2="181.5" stroke="#b4432c" stroke-width="3.6" stroke-linecap="round"/>
  <ellipse cx="458" cy="187" rx="10.5" ry="3.6" fill="#f7dfd8" stroke="#b4432c" stroke-width="1.3"/>
  <text x="458" y="205" text-anchor="middle" font-size="10.8" font-weight="500" fill="#b4432c">Sst (1.0×)</text>

  <line x1="614" y1="179.5" x2="638" y2="179.5" stroke="#b4432c" stroke-width="3.6" stroke-linecap="round"/>
  <ellipse cx="626" cy="185" rx="10.5" ry="3.6" fill="#f7dfd8" stroke="#b4432c" stroke-width="1.3"/>

  <line x1="782" y1="177.5" x2="806" y2="177.5" stroke="#b4432c" stroke-width="3.6" stroke-linecap="round"/>
  <ellipse cx="794" cy="183" rx="10.5" ry="3.6" fill="#f7dfd8" stroke="#b4432c" stroke-width="1.3"/>
  <text x="794" y="203" text-anchor="middle" font-size="10.8" font-weight="600" fill="#b4432c">Sst holds size (~1.0×)</text>

  <line x1="390" y1="234" x2="846" y2="234" stroke="#ecefee" stroke-width="1"/>
  <text x="618" y="256" text-anchor="middle" font-size="11.8" font-weight="600" fill="#b4432c">Distal Sst-to-excitatory cleft-volume ratio rises +23–35% near thin branch tips</text>
  <text x="618" y="275" text-anchor="middle" font-size="11.0" fill="#737b79">Each distal Sst contact carries more anatomical weight relative to neighboring spines</text>

  <!-- ================= PANEL B & C: BOTTOM 2-UP QUANTITATIVE PILLARS ================= -->
  <line x1="12" y1="306" x2="868" y2="306" stroke="#e5e8e7" stroke-width="1"/>

  <text x="12" y="332" font-size="14.2" font-weight="600" fill="#111111">b  Sst keeps its size where excitation shrinks</text>
  <circle cx="18" cy="354" r="4.5" fill="#08735f"/>
  <text x="28" y="358" font-size="11.6" fill="#08735f" font-weight="500">Excitatory spines</text>
  <circle cx="164" cy="354" r="4.5" fill="#b4432c"/>
  <text x="174" y="358" font-size="11.6" font-weight="600" fill="#b4432c">Sst-like inhibition</text>
  {"".join(pb)}

  <line x1="442" y1="318" x2="442" y2="572" stroke="#e5e8e7" stroke-width="1"/>

  <text x="458" y="332" font-size="14.2" font-weight="600" fill="#111111">c  Continuous spine taper along terminal branches</text>
  <circle cx="464" cy="354" r="4.4" fill="#08735f"/>
  <text x="474" y="358" font-size="11.6" fill="#111111">Blind holdout (3,533 branches)</text>
  <line x1="686" y1="354" x2="706" y2="354" stroke="#8a9290" stroke-width="1.8" stroke-dasharray="4,3"/>
  <text x="712" y="358" font-size="11.6" fill="#626a68">Discovery (5,418)</text>
  {"".join(pc)}
</svg>"""


def c2_fig2_compartments_and_pyr_html(c2_data: dict, ext2: dict) -> str:
    """Return Finding 2 Fig. 2 unified 880x396 SVG with vertically separated Discovery & Holdout tracks."""
    cd = c2_data["compartments_discovery"]
    ch = c2_data["compartments_holdout"]
    comp_rows = [
        (
            "Thin basal branches",
            "lower sealed tips",
            cd["basal"],
            ch["basal"],
            "#08735f",
        ),
        (
            "Thin apical obliques",
            "side-branches below L1",
            cd["apical_oblique"],
            ch["apical_oblique"],
            "#08735f",
        ),
        (
            "Thick main apical trunk",
            "vertical trunk cable",
            cd["apical_trunk"],
            None,
            "#626a68",
        ),
        (
            "Layer-1 feedback tuft",
            "vs distal basal, same cell",
            cd["L1_tuft_vs_distal_basal_all_spines"],
            ch["L1_tuft_vs_distal_basal_all_spines"],
            "#111111",
        ),
    ]

    def x_ca(fold: float) -> float:
        f = min(1.55, max(0.50, fold))
        return 194.0 + (f - 0.50) / (1.55 - 0.50) * 180.0

    pa = []
    for fv in [0.6, 0.8, 1.0, 1.2, 1.4]:
        xx = x_ca(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="342" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="360" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )

    for idx, (lbl, sub, d_disc, d_hold, col) in enumerate(comp_rows):
        yy = 108.0 + idx * 64.0
        pa.append(
            f'<text x="182" y="{yy - 2:.1f}" text-anchor="end" font-size="12.0" font-weight="500" fill="#111111">{esc(lbl)}</text>'
        )
        pa.append(
            f'<text x="182" y="{yy + 13:.1f}" text-anchor="end" font-size="10.4" fill="#737b79">{esc(sub)}</text>'
        )
        yd = yy - 5.5 if d_hold is not None else yy
        pa.append(
            f'<line x1="{x_ca(d_disc["ci_lo"]):.1f}" y1="{yd:.1f}" x2="{x_ca(d_disc["ci_hi"]):.1f}" y2="{yd:.1f}" stroke="{col}" stroke-width="2.0"/>'
        )
        pa.append(
            f'<circle cx="{x_ca(d_disc["fold"]):.1f}" cy="{yd:.1f}" r="4.5" fill="{col}"/>'
        )
        if d_hold is not None:
            yh = yy + 6.5
            pa.append(
                f'<line x1="{x_ca(d_hold["ci_lo"]):.1f}" y1="{yh:.1f}" x2="{x_ca(d_hold["ci_hi"]):.1f}" y2="{yh:.1f}" stroke="#111111" stroke-width="1.3" stroke-opacity="0.45"/>'
            )
            pa.append(
                f'<polygon points="{diamond_pts(x_ca(d_hold["fold"]), yh, 4.3)}" fill="#ffffff" stroke="#111111" stroke-width="1.5"/>'
            )
        pa.append(
            f'<text class="oc-val" x="424" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{d_disc["fold"]:.2f}×</text>'
        )
    pa.append(
        '<text x="284" y="382" text-anchor="middle" font-size="11.2" fill="#626a68">Within-cell excitatory cleft ratio (distal / proximal)</text>'
    )

    vp = ext2["v1dd_independent_mouse_em"]["by_postsynaptic_pyramidal_subclass"]
    pyr_rows = [
        ("Layer 2/3 IT (n = 475)", vp["L2/3 IT"]),
        ("Layer 4 IT (n = 79)", vp["L4 IT"]),
        ("Layer 5 IT (n = 170)", vp["L5 IT"]),
        ("Layer 5 ET (n = 201)", vp["L5 ET"]),
        ("Layer 6 CT/IT (n = 542)", vp["L6 CT/IT"]),
    ]

    def x_pb(fold: float) -> float:
        f = min(1.72, max(0.62, fold))
        return 606.0 + (f - 0.62) / (1.72 - 0.62) * 206.0

    pb = []
    for fv in [0.7, 1.0, 1.3, 1.6]:
        xx = x_pb(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="342" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="360" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )

    for idx, (lbl, d) in enumerate(pyr_rows):
        yy = 102.0 + idx * 52.0
        pb.append(
            f'<text x="596" y="{yy + 4:.1f}" text-anchor="end" font-size="11.8" fill="#111111">{esc(lbl)}</text>'
        )
        et = d["exc_taper"]
        ef = et["geometric_fold_10pow"]
        elo, ehi = (
            10 ** (et["mean"] - 1.96 * et["sem"]),
            10 ** (et["mean"] + 1.96 * et["sem"]),
        )
        sg = d["mc_over_exc_shunt_gain"]
        gf = sg["geometric_fold_10pow"]
        glo, ghi = (
            10 ** (sg["mean"] - 1.96 * sg["sem"]),
            10 ** (sg["mean"] + 1.96 * sg["sem"]),
        )

        pb.append(
            f'<line x1="{x_pb(elo):.1f}" y1="{yy - 5.5:.1f}" x2="{x_pb(ehi):.1f}" y2="{yy - 5.5:.1f}" stroke="#08735f" stroke-width="2.0"/>'
        )
        pb.append(
            f'<circle cx="{x_pb(ef):.1f}" cy="{yy - 5.5:.1f}" r="4.4" fill="#08735f"/>'
        )
        pb.append(
            f'<line x1="{x_pb(glo):.1f}" y1="{yy + 6.0:.1f}" x2="{x_pb(ghi):.1f}" y2="{yy + 6.0:.1f}" stroke="#b4432c" stroke-width="2.0"/>'
        )
        pb.append(
            f'<circle cx="{x_pb(gf):.1f}" cy="{yy + 6.0:.1f}" r="4.5" fill="#b4432c"/>'
        )
        pb.append(
            f'<text class="oc-val" x="866" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{gf:.2f}×</text>'
        )
    pb.append(
        '<text x="709" y="382" text-anchor="middle" font-size="11.2" fill="#626a68">V1DD distal / proximal ratio &amp; paired Sst / Exc gain</text>'
    )

    return f"""<svg viewBox="0 0 880 396" width="100%" role="img" aria-label="Excitatory spine tapering confined to thin basal and oblique compartments and distal Sst gain across pyramidal layers">
  <rect x="0" y="0" width="880" height="396" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Tapering occurs only on thin basal &amp; oblique branches</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Distal Sst / Exc gain holds across V1DD layers</text>

  <circle cx="18" cy="44" r="4.5" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" fill="#111111">MICrONS discovery</text>
  <polygon points="{diamond_pts(178, 44, 4.3)}" fill="#ffffff" stroke="#111111" stroke-width="1.5"/>
  <text x="189" y="48" font-size="11.6" fill="#111111">Blind holdout (lower track)</text>

  <circle cx="462" cy="44" r="4.4" fill="#08735f"/>
  <text x="472" y="48" font-size="11.6" fill="#111111">Excitatory distal / prox</text>
  <circle cx="636" cy="44" r="4.5" fill="#b4432c"/>
  <text x="646" y="48" font-size="11.6" font-weight="500" fill="#b4432c">Paired Sst-like / Exc gain</text>

  <line x1="440" y1="64" x2="440" y2="384" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def c2_fig3_inh_two_brains_html(c2_data: dict, ext2: dict) -> str:
    """Return Finding 2 Fig. 3 unified 880x396 SVG with vertically separated Pooled & Holdout tracks."""
    mp = c2_data["microns_by_pre_pooled"]
    vc = ext2["v1dd_independent_mouse_em"][
        "presynaptic_class_distal_over_proximal_cleft_scaling"
    ]

    mic_rows = [
        ("Excitatory spines (n = 413)", mp["Exc"], 0.8289, "#08735f", True),
        ("Pvalb basket (BC, n = 104)", mp["BC"], 0.5694, "#626a68", False),
        ("Lamp5 (NGC, n = 47, L1)", mp["NGC"], None, "#626a68", False),
        ("Vip bipolar (BPC, n = 25)", mp["BPC"], None, "#626a68", False),
        ("Sst Martinotti (MC, n = 362)", mp["MC"], 1.0779, "#b4432c", True),
    ]
    v1dd_rows = [
        ("Excitatory spines (n = 2,129)", vc["Exc_onto_Exc"], "#08735f", True),
        (
            "Pvalb-like (ProxTC, n = 3,550)",
            vc["Pvalb_BC_ChC_onto_Exc"],
            "#626a68",
            False,
        ),
        (
            "Lamp5-like (SparTC, L1, n = 486)",
            vc["Lamp5_NGC_onto_Exc"],
            "#626a68",
            False,
        ),
        ("Vip-like (InhTC, n = 374)", vc["Vip_BPC_onto_Exc"], "#626a68", False),
        ("Sst-like (DistTC, n = 4,224)", vc["Sst_MC_onto_Exc"], "#b4432c", True),
    ]

    def draw_inh(rows: list, x_off: float, is_mic: bool) -> str:
        x_lbl = x_off + 178.0
        x0, x1 = x_off + 190.0, x_off + 362.0

        def xi(fold: float) -> float:
            f = min(1.28, max(0.50, fold))
            return x0 + (f - 0.50) / (1.28 - 0.50) * (x1 - x0)

        p = []
        for fv in [0.6, 0.8, 1.0, 1.2]:
            xx = xi(fv)
            st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
            da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
            p.append(
                f'<line x1="{xx:.1f}" y1="78" x2="{xx:.1f}" y2="342" stroke="{st}" stroke-width="1.1"{da}/>'
            )
            p.append(
                f'<text x="{xx:.1f}" y="360" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
            )

        for idx, row in enumerate(rows):
            yy = 102.0 + idx * 52.0
            if is_mic:
                lbl, md, h_fold, col, solid = row
                f_val, lo, hi = md["fold"], md["ci_lo"], md["ci_hi"]
            else:
                lbl, vd, col, solid = row
                h_fold = None
                f_val = vd["geometric_fold_10pow"]
                lo = 10 ** (vd["mean"] - 1.96 * vd["sem"])
                hi = 10 ** (vd["mean"] + 1.96 * vd["sem"])

            if col == "#b4432c":
                p.append(
                    f'<rect x="{x_off + 4:.1f}" y="{yy - 18:.1f}" width="414" height="36" rx="2" fill="#fcf3f0"/>'
                )
            fw = "600" if col == "#b4432c" else "400"
            p.append(
                f'<text x="{x_lbl:.1f}" y="{yy + 4:.1f}" text-anchor="end" font-size="11.6" font-weight="{fw}" fill="{col if col == "#b4432c" else "#111111"}">{esc(lbl)}</text>'
            )
            yp_pt = yy - 5.2 if h_fold is not None else yy
            p.append(
                f'<line x1="{xi(lo):.1f}" y1="{yp_pt:.1f}" x2="{xi(hi):.1f}" y2="{yp_pt:.1f}" stroke="{col}" stroke-width="2.0"/>'
            )
            fill = col if solid else "#ffffff"
            p.append(
                f'<circle cx="{xi(f_val):.1f}" cy="{yp_pt:.1f}" r="4.5" fill="{fill}" stroke="{col}" stroke-width="1.9"/>'
            )
            if h_fold is not None:
                p.append(
                    f'<polygon points="{diamond_pts(xi(h_fold), yy + 6.5, 4.2)}" fill="#ffffff" stroke="#111111" stroke-width="1.4"/>'
                )
            p.append(
                f'<text class="oc-val" x="{x_off + 416:.1f}" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="{fw}" fill="{col}" font-family="Geist Mono, monospace">{f_val:.2f}×</text>'
            )
        p.append(
            f'<text x="{(x0 + x1) / 2:.1f}" y="382" text-anchor="middle" font-size="11.2" fill="#626a68">Within-pyramid distal / proximal cleft volume ratio</text>'
        )
        return "".join(p)

    return f"""<svg viewBox="0 0 880 396" width="100%" role="img" aria-label="Distal over proximal cleft volume across excitatory spines and four inhibitory interneuron classes in MICrONS and V1DD">
  <rect x="0" y="0" width="880" height="396" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  MICrONS: Pvalb shrinks distally; Sst keeps its size</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  V1DD (2nd mouse): Same split across classes</text>

  <circle cx="18" cy="44" r="4.5" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" fill="#111111">Excitatory spines</text>
  <circle cx="156" cy="44" r="4.3" fill="#ffffff" stroke="#626a68" stroke-width="1.9"/>
  <text x="166" y="48" font-size="11.6" fill="#626a68">Pvalb / Lamp5 / Vip</text>
  <circle cx="318" cy="44" r="4.5" fill="#b4432c"/>
  <text x="328" y="48" font-size="11.6" font-weight="500" fill="#b4432c">Sst Martinotti</text>
  <polygon points="{diamond_pts(462, 44, 4.2)}" fill="#ffffff" stroke="#111111" stroke-width="1.4"/>
  <text x="473" y="48" font-size="11.6" fill="#111111">MICrONS holdout (lower track)</text>

  <line x1="440" y1="64" x2="440" y2="384" stroke="#e5e8e7" stroke-width="1"/>
  {draw_inh(mic_rows, 8.0, True)}
  {draw_inh(v1dd_rows, 452.0, False)}
</svg>"""


def c2_fig4_controls_and_subcols_html(rep2: dict) -> str:
    """Return Finding 2 Fig. 4 unified 880x398 SVG with airy sub-column ticks."""
    ctrl = [
        ("Proofread dendrite (n = 307)", 0.7886, 0.744, 0.836, "#08735f"),
        ("Proofread axon + dendrite (n = 137)", 0.8289, 0.727, 0.946, "#08735f"),
        ("Pure basal excitatory (n = 115)", 0.7927, 0.694, 0.905, "#08735f"),
        ("Branch diameter & depth controlled", 0.8274, 0.720, 0.950, "#08735f"),
        ("Fixed pre × post class (V1DD)", 0.7650, 0.697, 0.840, "#08735f"),
        ("Pure basal Sst / Exc ratio gain", 1.3545, 1.095, 1.675, "#b4432c"),
        ("Within-cell cleft-shuffle control", 0.9668, 0.920, 1.016, "#737373"),
    ]

    def x_ca(fold: float) -> float:
        f = min(1.72, max(0.62, fold))
        return 216.0 + (f - 0.62) / (1.72 - 0.62) * 164.0

    pa = []
    for fv in [0.7, 1.0, 1.3, 1.6]:
        xx = x_ca(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="76" x2="{xx:.1f}" y2="346" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="364" text-anchor="middle" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.1f}×</text>'
        )

    for idx, (lbl, f, lo, hi, col) in enumerate(ctrl):
        yy = 96.0 + idx * 38.0
        if col == "#b4432c":
            pa.append(
                f'<rect x="12" y="{yy - 15:.1f}" width="414" height="30" rx="2" fill="#fcf3f0"/>'
            )
        fw = "600" if col == "#b4432c" else "400"
        pa.append(
            f'<text x="206" y="{yy + 4:.1f}" text-anchor="end" font-size="11.6" font-weight="{fw}" fill="{col if col == "#b4432c" else "#111111"}">{esc(lbl)}</text>'
        )
        pa.append(
            f'<line x1="{x_ca(lo):.1f}" y1="{yy:.1f}" x2="{x_ca(hi):.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.0"/>'
        )
        fill = col if col != "#737373" else "#ffffff"
        pa.append(
            f'<circle cx="{x_ca(f):.1f}" cy="{yy:.1f}" r="4.5" fill="{fill}" stroke="{col}" stroke-width="1.9"/>'
        )
        pa.append(
            f'<text class="oc-val" x="424" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" font-weight="{fw}" fill="{col}" font-family="Geist Mono, monospace">{f:.2f}×</text>'
        )
    pa.append(
        '<text x="298" y="386" text-anchor="middle" font-size="11.2" fill="#626a68">Distal / proximal cleft ratio on blind holdout &amp; V1DD</text>'
    )

    sc_ie = rep2["gate_3_subcolumn_and_scan_replication"][
        "spatial_subcolumns_8_IE_distal_gain"
    ]["unit_effects"]
    sc_ex = rep2["gate_3_subcolumn_and_scan_replication"][
        "spatial_subcolumns_8_Exc_distal_taper"
    ]["unit_effects"]
    keys8 = sorted(sc_ie.keys())

    def y_sb(fold: float) -> float:
        f = min(1.52, max(0.64, fold))
        return 344.0 - (f - 0.64) / (1.52 - 0.64) * 266.0

    pb = []
    for fv in [0.7, 0.85, 1.0, 1.2, 1.4]:
        yy = y_sb(fv)
        st = "#111111" if abs(fv - 1.0) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(fv - 1.0) < 1e-6 else ""
        pb.append(
            f'<line x1="522" y1="{yy:.1f}" x2="862" y2="{yy:.1f}" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="514" y="{yy + 4:.1f}" text-anchor="end" font-size="11.2" fill="#626a68" font-family="Geist Mono, monospace">{fv:.2f}×</text>'
        )

    for i, k in enumerate(keys8):
        xc = 544.0 + i * 42.5
        f_ie = 10 ** sc_ie[k]
        f_ex = 10 ** sc_ex[k]
        pb.append(
            f'<line x1="{xc:.1f}" y1="{y_sb(f_ex):.1f}" x2="{xc:.1f}" y2="{y_sb(f_ie):.1f}" stroke="#e4d6d1" stroke-width="2.0"/>'
        )
        pb.append(
            f'<circle cx="{xc:.1f}" cy="{y_sb(f_ie):.1f}" r="4.8" fill="#b4432c"/>'
        )
        pb.append(
            f'<circle cx="{xc:.1f}" cy="{y_sb(f_ex):.1f}" r="4.8" fill="#08735f"/>'
        )
        pb.append(
            f'<text x="{xc:.1f}" y="364" text-anchor="middle" font-size="11.2" fill="#111111" font-family="Geist Mono, monospace">P{i + 1}</text>'
        )
    pb.append(
        '<text x="460" y="211" text-anchor="middle" font-size="11.2" fill="#626a68" transform="rotate(-90 460 211)">Distal / proximal cleft ratio</text>'
    )
    pb.append(
        '<text x="692" y="386" text-anchor="middle" font-size="11.2" fill="#626a68">8 disjoint cortical patches of held-out cortex (P1–P8)</text>'
    )

    return f"""<svg viewBox="0 0 880 398" width="100%" role="img" aria-label="Blind holdout diameter, depth, and cell-type controls alongside replication across all eight cortical patches">
  <rect x="0" y="0" width="880" height="398" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Survives pure-basal, diameter &amp; class controls</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  All 8 holdout patches show Sst gain</text>

  <circle cx="18" cy="44" r="4.5" fill="#08735f"/>
  <text x="28" y="48" font-size="11.6" fill="#111111">Excitatory shrinkage (&lt; 1×)</text>
  <circle cx="212" cy="44" r="4.5" fill="#b4432c"/>
  <text x="222" y="48" font-size="11.6" font-weight="500" fill="#b4432c">Basal Sst / Exc gain (&gt; 1×)</text>

  <circle cx="462" cy="44" r="4.6" fill="#b4432c"/>
  <text x="472" y="48" font-size="11.6" font-weight="500" fill="#b4432c">Sst / Exc gain (8/8 &gt; 1×)</text>
  <circle cx="654" cy="44" r="4.6" fill="#08735f"/>
  <text x="664" y="48" font-size="11.6" fill="#08735f">Exc distal / prox (8/8 &lt; 1×)</text>

  <line x1="440" y1="64" x2="440" y2="386" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""
