"""Generate minimal, unified 880px inline SVG figures for Drosophila Findings 09 and 10.

Reads precomputed verified summaries and real 3D electron-microscopy slice coordinates from
data/findings05_06_drosophila.json. Imported by build_open_neuroscience_conjectures.py.
"""

from __future__ import annotations

import html


def esc(text: str) -> str:
    """Return HTML-escaped text safe for SVG nodes."""
    return html.escape(str(text), quote=True)


# ==============================================================================
# FINDING 09 FIGURES (Presynaptic GABA Gain Control vs. Feedforward Glutamate)
# ==============================================================================


def f5_fig1_hero_html(d5: dict) -> str:
    """Return Finding 09 unified 880x624 minimal white-paper hero SVG."""
    _ = d5
    # Panel b: Modality-wide GABA share of presynaptic inhibition onto spiking sensory terminals (BANC v888)
    mod_rows = [
        ("Taste bristles", 0.9997),
        ("Olfactory ORNs", 0.9989),
        ("Tactile bristles", 0.9988),
        ("Campaniform load", 0.9985),
        ("Nociceptors (md)", 0.9971),
        ("Chordotonal (JO/FeCO)", 0.9966),
        ("Hygrosensors", 1.0000),
    ]
    pb: list[str] = []
    x_b0, x_b1 = 158.0, 382.0

    def xb_pct(p: float) -> float:
        return x_b0 + p * (x_b1 - x_b0)

    for gv in [0.0, 0.5, 0.7, 1.0]:
        xx = xb_pct(gv)
        pb.append(
            f'<line x1="{xx:.1f}" y1="398" x2="{xx:.1f}" y2="574" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="592" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    # Central neuropil ambient GABA/(GABA+Glu) band (64-76% in AL/GNG/SAD)
    c_lo, c_hi = xb_pct(0.64), xb_pct(0.76)
    pb.append(
        f'<rect x="{c_lo:.1f}" y="398" width="{c_hi - c_lo:.1f}" height="176" fill="#9da7b0" fill-opacity="0.18"/>'
    )
    pb.append(
        f'<text x="{0.5 * (c_lo + c_hi):.1f}" y="392" text-anchor="middle" font-size="9.8" fill="#626a68">Central targets (64–76%)</text>'
    )

    for idx, (mlbl, gsh) in enumerate(mod_rows):
        yy = 413.0 + idx * 24.2
        w_g = xb_pct(gsh) - x_b0
        pb.append(
            f'<text x="{x_b0 - 8:.1f}" y="{yy + 4.2:.1f}" text-anchor="end" font-size="11.1" fill="#111111">{esc(mlbl)}</text>'
        )
        pb.append(
            f'<rect x="{x_b0:.1f}" y="{yy - 6.5:.1f}" width="{w_g:.1f}" height="13.0" rx="1.8" fill="#08735f"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{x_b1 + 6:.1f}" y="{yy + 4.0:.1f}" text-anchor="start" font-size="10.4" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{gsh * 100:.1f}%</text>'
        )
    pb.append(
        '<text x="242" y="614" text-anchor="middle" font-size="11.0" fill="#626a68">GABA share of sensory presynaptic inhibition</text>'
    )

    # Panel c: First-order sensory-recipient return fraction to sensory terminals across 5 connectomes
    # Using verified pooled return fraction for FlyWire, BANC, MaleCNS, MANC, and FANC Lacin GT
    ds_order = [
        ("FlyWire", 0.1652, 0.0124, 0.0107),
        ("MaleCNS", 0.0880, 0.0063, 0.0042),
        ("BANC", 0.0772, 0.0021, 0.0060),
        ("MANC", 0.0601, 0.0055, 0.0030),
        ("FANC (GT)", 0.0560, 0.0045, 0.0018),
    ]
    pc: list[str] = []
    y_c0, y_c1 = 574.0, 404.0

    def yc_ret(val: float) -> float:
        return y_c0 - (val / 0.185) * (y_c0 - y_c1)

    for gv in [0.0, 0.05, 0.10, 0.15]:
        yy = yc_ret(gv)
        pc.append(
            f'<line x1="512" y1="{yy:.1f}" x2="862" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pc.append(
            f'<text x="504" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    xs_ds = [548.0, 617.0, 686.0, 755.0, 824.0]
    for i, (dlbl, rg, ru, ra) in enumerate(ds_order):
        xc = xs_ds[i]
        for off, val, col in [
            (-14.0, rg, "#08735f"),
            (0.0, ru, "#b4432c"),
            (14.0, ra, "#9da7b0"),
        ]:
            h = max(1.8, y_c0 - yc_ret(val))
            pc.append(
                f'<rect x="{xc + off - 5.8:.1f}" y="{y_c0 - h:.1f}" width="11.6" height="{h:.1f}" rx="1.5" fill="{col}"/>'
            )
        pc.append(
            f'<text class="oc-val" x="{xc - 14.0:.1f}" y="{yc_ret(rg) - 5.5:.1f}" text-anchor="middle" font-size="10.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{rg * 100:.1f}%</text>'
        )
        pc.append(
            f'<text x="{xc:.1f}" y="593" text-anchor="middle" font-size="10.8" font-weight="500" fill="#111111">{esc(dlbl)}</text>'
        )

    # Legend inside top-right open area of Panel c
    pc.append('<rect x="644" y="406" width="10" height="10" rx="1.5" fill="#08735f"/>')
    pc.append(
        '<text x="659" y="415" font-size="10.6" font-weight="600" fill="#08735f">GABA interneurons</text>'
    )
    pc.append('<rect x="774" y="406" width="10" height="10" rx="1.5" fill="#b4432c"/>')
    pc.append(
        '<text x="789" y="415" font-size="10.6" font-weight="600" fill="#b4432c">Glutamate</text>'
    )
    pc.append('<rect x="644" y="423" width="10" height="10" rx="1.5" fill="#9da7b0"/>')
    pc.append(
        '<text x="659" y="432" font-size="10.6" fill="#626a68">ACh excitatory relays</text>'
    )
    pc.append(
        '<text x="466" y="489" text-anchor="middle" font-size="11.0" fill="#626a68" transform="rotate(-90 466 489)">Output returned to sensory axons</text>'
    )
    pc.append(
        '<text x="676" y="614" text-anchor="middle" font-size="11.0" fill="#626a68">First-order sensory-driven interneurons (≥15 syn)</text>'
    )

    return f"""<svg viewBox="0 0 880 624" width="100%" role="img" aria-label="Presynaptic GABA sensory gain control versus feedforward glutamate inhibition across five Drosophila connectomes">
  <rect x="0" y="0" width="880" height="624" fill="#ffffff"/>

  <!-- ================= PANEL A: TWO-COLUMN CIRCUIT CONTRAST (CENTRAL CIRCUITS vs SENSORY ENTRY) ================= -->
  <text x="12" y="20" font-size="13.8" font-weight="600" fill="#111111">a  Both chloride transmitters inhibit central axons, yet only GABA presynaptically inhibits incoming sensory axons</text>

  <!-- Left column: Deeper central circuits -->
  <text x="224" y="48" text-anchor="middle" font-size="12.4" font-weight="600" fill="#111111">Deeper central circuits</text>
  <text x="224" y="64" text-anchor="middle" font-size="10.5" fill="#737b79">GABA &amp; glutamate inhibit dendrites and central axons side by side</text>
  <line x1="22" y1="74" x2="424" y2="74" stroke="#e5e8e7" stroke-width="1"/>

  <rect x="28" y="156" width="114" height="66" rx="5" fill="#f5f7f6" stroke="#626a68" stroke-width="1.5"/>
  <text x="85" y="183" text-anchor="middle" font-size="11.3" font-weight="600" fill="#111111">Central axon</text>
  <text x="85" y="199" text-anchor="middle" font-size="10.2" fill="#525b61">PN · brain · DN</text>

  <rect x="192" y="96" width="118" height="54" rx="5" fill="#e8f5f1" stroke="#08735f" stroke-width="1.6"/>
  <text x="251" y="119" text-anchor="middle" font-size="11.2" font-weight="600" fill="#08735f">Central GABA</text>
  <text x="251" y="135" text-anchor="middle" font-size="10.2" fill="#08735f">Rdl / GABA-B</text>

  <rect x="192" y="226" width="118" height="54" rx="5" fill="#fdf3ef" stroke="#b4432c" stroke-width="1.6"/>
  <text x="251" y="249" text-anchor="middle" font-size="11.2" font-weight="600" fill="#b4432c">Central Glutamate</text>
  <text x="251" y="265" text-anchor="middle" font-size="10.2" fill="#b4432c">GluClα chloride</text>

  <!-- Central axon -> GABA & Glutamate excitation -->
  <path d="M 142 170 C 162 158, 172 142, 188 132" fill="none" stroke="#111111" stroke-width="1.5"/>
  <polygon points="191,130 183,131 187,137" fill="#111111"/>
  <path d="M 142 204 C 162 216, 172 228, 188 240" fill="none" stroke="#111111" stroke-width="1.5"/>
  <polygon points="191,242 187,235 183,241" fill="#111111"/>

  <!-- BOTH GABA and Glutamate presynaptically inhibit central axons -->
  <path d="M 192 118 C 144 114, 102 126, 88 151" fill="none" stroke="#08735f" stroke-width="2.2"/>
  <line x1="82" y1="152" x2="94" y2="152" stroke="#08735f" stroke-width="2.5"/>
  <text x="118" y="99" text-anchor="middle" font-size="10.1" font-weight="600" fill="#08735f">GABA → central axon</text>

  <path d="M 192 258 C 144 262, 102 250, 88 227" fill="none" stroke="#b4432c" stroke-width="2.2"/>
  <line x1="82" y1="226" x2="94" y2="226" stroke="#b4432c" stroke-width="2.5"/>
  <text x="122" y="284" text-anchor="middle" font-size="10.1" font-weight="600" fill="#b4432c">Glutamate → central axon</text>
  <text x="122" y="297" text-anchor="middle" font-size="9.7" fill="#737b79">(axo-axonic + reciprocal)</text>

  <rect x="344" y="156" width="78" height="66" rx="5" fill="#f5f7f6" stroke="#626a68" stroke-width="1.4"/>
  <text x="383" y="184" text-anchor="middle" font-size="10.6" font-weight="600" fill="#111111">Downstream</text>
  <text x="383" y="199" text-anchor="middle" font-size="10.3" fill="#525b61">targets</text>
  <path d="M 310 124 C 334 130, 352 138, 360 151" fill="none" stroke="#08735f" stroke-width="1.7"/>
  <line x1="354" y1="152" x2="366" y2="152" stroke="#08735f" stroke-width="2.2"/>
  <path d="M 310 250 C 334 244, 352 236, 360 227" fill="none" stroke="#b4432c" stroke-width="1.9"/>
  <line x1="354" y1="226" x2="366" y2="226" stroke="#b4432c" stroke-width="2.3"/>

  <!-- Vertical divider -->
  <line x1="440" y1="42" x2="440" y2="322" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Right column: Sensory entry (all spiking modalities) -->
  <text x="658" y="48" text-anchor="middle" font-size="12.4" font-weight="600" fill="#111111">Sensory entry (all spiking modalities)</text>
  <text x="658" y="64" text-anchor="middle" font-size="10.5" fill="#737b79">GABA scales presynaptic sensory gain; glutamate only inhibits forward</text>
  <line x1="456" y1="74" x2="860" y2="74" stroke="#e5e8e7" stroke-width="1"/>

  <rect x="466" y="156" width="114" height="66" rx="5" fill="#f5f7f6" stroke="#111111" stroke-width="1.6"/>
  <text x="523" y="183" text-anchor="middle" font-size="11.3" font-weight="600" fill="#111111">Incoming sensory</text>
  <text x="523" y="199" text-anchor="middle" font-size="10.5" fill="#525b61">axon terminal</text>

  <rect x="630" y="96" width="118" height="54" rx="5" fill="#e8f5f1" stroke="#08735f" stroke-width="1.7"/>
  <text x="689" y="119" text-anchor="middle" font-size="11.2" font-weight="600" fill="#08735f">1st-order GABA</text>
  <text x="689" y="135" text-anchor="middle" font-size="10.2" fill="#08735f">Rdl / GABA-B</text>

  <rect x="630" y="226" width="118" height="54" rx="5" fill="#fdf3ef" stroke="#b4432c" stroke-width="1.7"/>
  <text x="689" y="249" text-anchor="middle" font-size="11.2" font-weight="600" fill="#b4432c">1st-order Glutamate</text>
  <text x="689" y="265" text-anchor="middle" font-size="10.2" fill="#b4432c">GluClα chloride</text>

  <!-- Sensory -> GABA & Glutamate direct 20 nm excitation -->
  <path d="M 580 170 C 600 158, 610 142, 626 132" fill="none" stroke="#111111" stroke-width="1.6"/>
  <polygon points="629,130 621,131 625,137" fill="#111111"/>
  <path d="M 580 204 C 600 216, 610 228, 626 240" fill="none" stroke="#111111" stroke-width="1.6"/>
  <polygon points="629,242 625,235 621,241" fill="#111111"/>
  <text x="689" y="191" text-anchor="middle" font-size="9.8" font-weight="600" fill="#525b61">Direct 20 nm sensory</text>
  <text x="689" y="204" text-anchor="middle" font-size="9.6" fill="#737b79">excitation to both</text>

  <!-- GABA -> Sensory strong presynaptic feedback; Glutamate -> Sensory absent -->
  <path d="M 630 118 C 582 114, 540 126, 526 151" fill="none" stroke="#08735f" stroke-width="2.5"/>
  <line x1="520" y1="152" x2="532" y2="152" stroke="#08735f" stroke-width="2.7"/>
  <text x="556" y="91" text-anchor="middle" font-size="10.1" font-weight="600" fill="#08735f">99–100% of sensory</text>
  <text x="556" y="103" text-anchor="middle" font-size="9.9" fill="#08735f">presynaptic inhibition</text>

  <path d="M 630 258 C 582 262, 540 250, 526 227" fill="none" stroke="#b4432c" stroke-width="1.3" stroke-dasharray="3,3" stroke-opacity="0.50"/>
  <text x="560" y="285" text-anchor="middle" font-size="10.1" font-weight="600" fill="#b4432c">✕ &lt;1% onto sensory axon</text>

  <rect x="782" y="156" width="78" height="66" rx="5" fill="#f5f7f6" stroke="#626a68" stroke-width="1.4"/>
  <text x="821" y="184" text-anchor="middle" font-size="10.6" font-weight="600" fill="#111111">Downstream</text>
  <text x="821" y="199" text-anchor="middle" font-size="10.3" fill="#525b61">targets</text>
  <path d="M 748 124 C 772 130, 790 138, 798 151" fill="none" stroke="#08735f" stroke-width="1.6"/>
  <line x1="792" y1="152" x2="804" y2="152" stroke="#08735f" stroke-width="2.1"/>
  <path d="M 748 250 C 772 244, 790 236, 798 227" fill="none" stroke="#b4432c" stroke-width="2.4"/>
  <line x1="792" y1="226" x2="804" y2="226" stroke="#b4432c" stroke-width="2.6"/>
  <text x="816" y="264" text-anchor="middle" font-size="10.0" font-weight="600" fill="#b4432c">~99% forward</text>
  <text x="816" y="277" text-anchor="middle" font-size="9.7" fill="#b4432c">postsynaptic only</text>

  <!-- ================= PANEL B & C ================= -->
  <line x1="12" y1="342" x2="868" y2="342" stroke="#e5e8e7" stroke-width="1"/>
  <text x="12" y="368" font-size="13.8" font-weight="600" fill="#111111">b  Presynaptic inhibition onto sensory axons is ~99% GABA</text>
  <text x="456" y="368" font-size="13.8" font-weight="600" fill="#111111">c  Only GABA loops back onto sensory axons (5 connectomes)</text>

  {"".join(pb)}
  {"".join(pc)}
</svg>"""


def f5_fig2_neuropil_and_gt_html(d5: dict) -> str:
    """Return Finding 05 880x356 SVG: (a) Within-neuropil paired control in FlyWire, (b) CNN-free ground-truth & receptor tests."""
    nps = d5["within_neuropil_flywire"]
    pa: list[str] = []
    y0, y1 = 298.0, 82.0

    def ya(p: float) -> float:
        return y0 - (p - 0.50) / 0.52 * (y0 - y1)

    for gv in [0.5, 0.75, 1.0]:
        yy = ya(gv)
        pa.append(
            f'<line x1="56" y1="{yy:.1f}" x2="416" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<text x="48" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    xs_np = [88.0, 146.0, 204.0, 262.0, 320.0, 378.0]
    for i, row in enumerate(nps[:6]):
        xc = xs_np[i]
        gs_s = float(row["gaba_share_sensory_terminal"])
        gs_c = float(row["gaba_share_central_target"])
        pa.append(
            f'<line x1="{xc:.1f}" y1="{ya(gs_c):.1f}" x2="{xc:.1f}" y2="{ya(gs_s):.1f}" stroke="#9da7b0" stroke-width="1.6" stroke-dasharray="3,2"/>'
        )
        pa.append(
            f'<circle cx="{xc:.1f}" cy="{ya(gs_c):.1f}" r="4.6" fill="#ffffff" stroke="#626a68" stroke-width="2.0"/>'
        )
        pa.append(f'<circle cx="{xc:.1f}" cy="{ya(gs_s):.1f}" r="5.0" fill="#08735f"/>')
        pa.append(
            f'<text class="oc-val" x="{xc:.1f}" y="{ya(gs_s) - 8:.1f}" text-anchor="middle" font-size="9.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{gs_s * 100:.1f}%</text>'
        )
        pa.append(
            f'<text class="oc-val" x="{xc:.1f}" y="{ya(gs_c) + 15:.1f}" text-anchor="middle" font-size="9.6" fill="#626a68" font-family="Geist Mono, monospace">{gs_c * 100:.0f}%</text>'
        )
        pa.append(
            f'<text x="{xc:.1f}" y="318" text-anchor="middle" font-size="10.8" font-weight="500" fill="#111111">{esc(row["neuropil"])}</text>'
        )

    pa.append('<circle cx="62" cy="54" r="4.6" fill="#08735f"/>')
    pa.append(
        '<text x="72" y="58" font-size="10.5" font-weight="600" fill="#08735f">Sensory terminals</text>'
    )
    pa.append(
        '<circle cx="210" cy="54" r="4.4" fill="#ffffff" stroke="#626a68" stroke-width="2.0"/>'
    )
    pa.append(
        '<text x="220" y="58" font-size="10.5" fill="#626a68">Central targets (same neuropil)</text>'
    )
    pa.append(
        '<text x="16" y="190" text-anchor="middle" font-size="11.0" fill="#626a68" transform="rotate(-90 16 190)">GABA / (GABA + Glutamate)</text>'
    )
    pa.append(
        '<text x="234" y="340" text-anchor="middle" font-size="11.0" fill="#626a68">FlyWire sensory neuropils (paired within-region test)</text>'
    )

    # Panel b: Ground-truth verified neurotransmitters (CNN-free!) & GluCla-mRNA-positive leg GRNs
    gt = d5["ground_truth"]
    gt_items = [
        ("FlyWire RNA-seq/FISH GT", 27246 / (27246 + 26), "27,246 vs 26"),
        ("Leg GRNs (GluClα mRNA+)", 20655 / (20655 + 7), "20,655 vs 7"),
        ("FANC Lacin lineage GT", 42464 / (42464 + 634), "42,464 vs 634"),
        (
            "MANC Lacin 1st-ord fwd",
            1.0 - gt["manc_lacin_gt"]["by_nt"]["glutamate"]["pooled_return_frac"],
            "99.90% fwd",
        ),
        (
            "BANC verified 1st-ord fwd",
            1.0 - gt["banc_verified_nt"]["by_nt"]["glutamate"]["pooled_return_frac"],
            "99.74% fwd",
        ),
    ]
    pb: list[str] = []
    xb0, xb1 = 612.0, 782.0

    def x_gt(v: float) -> float:
        return xb0 + (v - 0.80) / 0.20 * (xb1 - xb0)

    for gv in [0.80, 0.90, 1.00]:
        xx = x_gt(gv)
        pb.append(
            f'<line x1="{xx:.1f}" y1="80" x2="{xx:.1f}" y2="298" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="318" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    for idx, (lbl, val, note) in enumerate(gt_items):
        yy = 104.0 + idx * 42.0
        w = x_gt(val) - xb0
        pb.append(
            f'<text x="{xb0 - 10:.1f}" y="{yy + 4:.1f}" text-anchor="end" font-size="11.0" fill="#111111">{esc(lbl)}</text>'
        )
        pb.append(
            f'<rect x="{xb0:.1f}" y="{yy - 8:.1f}" width="{w:.1f}" height="16.0" rx="2.0" fill="#08735f"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb1 + 6:.1f}" y="{yy + 4:.1f}" text-anchor="start" font-size="10.0" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{esc(note)}</text>'
        )
    pb.append(
        '<text x="670" y="340" text-anchor="middle" font-size="11.0" fill="#626a68">CNN-free ground-truth GABA share / Glu forward purity</text>'
    )

    return f"""<svg viewBox="0 0 880 356" width="100%" role="img" aria-label="Within-neuropil paired control and experimentally verified neurotransmitter checks">
  <rect x="0" y="0" width="880" height="356" fill="#ffffff"/>
  <text x="12" y="22" font-size="13.8" font-weight="600" fill="#111111">a  Sensory terminals vs. neighboring central dendrites</text>
  <text x="456" y="22" font-size="13.8" font-weight="600" fill="#111111">b  Verified transmitter labels &amp; GluClα+ taste axons</text>
  <line x1="438" y1="36" x2="438" y2="338" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f5_fig3_thresholds_and_types_html(d5: dict) -> str:
    """Return Finding 05 880x350 SVG: (a) Sensory-input cutoff sweep (>=5..100), (b) Per-cell-type cluster return mean & 95% CI."""
    sw = d5["threshold_sweep"]
    pa: list[str] = []
    y0, y1 = 292.0, 74.0

    def ya(v: float) -> float:
        return y0 - (v / 0.255) * (y0 - y1)

    for gv in [0.0, 0.10, 0.20]:
        yy = ya(gv)
        pa.append(
            f'<line x1="56" y1="{yy:.1f}" x2="414" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<text x="48" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    cuts = ["5", "15", "50", "100"]
    xs_c = [92.0, 186.0, 280.0, 374.0]
    for ds, dash, op in [
        ("FlyWire", "", "0.95"),
        ("MaleCNS", "5,3", "0.85"),
        ("BANC", "2,2", "0.80"),
        ("MANC", "8,3", "0.70"),
    ]:
        for nt, col in [("gaba", "#08735f"), ("glutamate", "#b4432c")]:
            pts = " ".join(
                f"{xs_c[i]:.1f},{ya(sw[ds][c][nt]):.1f}" for i, c in enumerate(cuts)
            )
            da_attr = f' stroke-dasharray="{dash}"' if dash else ""
            pa.append(
                f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.1" stroke-opacity="{op}"{da_attr}/>'
            )
            for i, c in enumerate(cuts):
                pa.append(
                    f'<circle cx="{xs_c[i]:.1f}" cy="{ya(sw[ds][c][nt]):.1f}" r="3.4" fill="{col}" fill-opacity="{op}"/>'
                )

    for i, c in enumerate(cuts):
        pa.append(
            f'<text x="{xs_c[i]:.1f}" y="313" text-anchor="middle" font-size="10.8" font-weight="500" fill="#111111" font-family="Geist Mono, monospace">≥{c}</text>'
        )
    pa.append(
        '<text x="58" y="54" font-size="10.4" font-weight="600" fill="#08735f">— GABA (6–24% across 4 datasets)</text>'
    )
    pa.append(
        '<text x="266" y="54" font-size="10.4" font-weight="600" fill="#b4432c">— Glutamate (&lt;1.3%)</text>'
    )
    pa.append(
        '<text x="16" y="183" text-anchor="middle" font-size="11.0" fill="#626a68" transform="rotate(-90 16 183)">Output returned to sensory axons</text>'
    )
    pa.append(
        '<text x="234" y="336" text-anchor="middle" font-size="11.0" fill="#626a68">Minimum direct incoming sensory synapses onto interneuron</text>'
    )

    # Panel b: Equal-weight per-cell-type cluster mean & 95% CI (1 obs per unique cell type!)
    pt = d5["per_type_cluster"]
    ds_keys = [
        ("FlyWire_v783", "FlyWire (637 types)"),
        ("BANC_v888", "BANC (1,548 types)"),
        ("MANC_v1.0", "MANC (1,527 types)"),
        ("MaleCNS_v1.0", "MaleCNS (1,682 types)"),
    ]
    pb: list[str] = []
    xb0, xb1 = 602.0, 846.0

    def xb_t(v: float) -> float:
        return xb0 + (v / 0.13) * (xb1 - xb0)

    for gv in [0.0, 0.05, 0.10]:
        xx = xb_t(gv)
        pb.append(
            f'<line x1="{xx:.1f}" y1="74" x2="{xx:.1f}" y2="292" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="313" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    for idx, (dk, dlbl) in enumerate(ds_keys):
        yy = 102.0 + idx * 52.0
        g_ci = pt[dk]["by_nt"]["gaba"]["per_type_mean_ci95"]
        u_ci = pt[dk]["by_nt"]["glutamate"]["per_type_mean_ci95"]
        a_ci = pt[dk]["by_nt"]["acetylcholine"]["per_type_mean_ci95"]
        pb.append(
            f'<text x="{xb0 - 10:.1f}" y="{yy + 4:.1f}" text-anchor="end" font-size="10.9" fill="#111111">{esc(dlbl)}</text>'
        )
        for dy, ci, col in [
            (-9.0, g_ci, "#08735f"),
            (3.0, u_ci, "#b4432c"),
            (13.0, a_ci, "#9da7b0"),
        ]:
            pb.append(
                f'<line x1="{xb_t(ci[1]):.1f}" y1="{yy + dy:.1f}" x2="{xb_t(ci[2]):.1f}" y2="{yy + dy:.1f}" stroke="{col}" stroke-width="2.0"/>'
            )
            pb.append(
                f'<circle cx="{xb_t(ci[0]):.1f}" cy="{yy + dy:.1f}" r="4.0" fill="{col}"/>'
            )
        pb.append(
            f'<text class="oc-val" x="{xb_t(g_ci[2]) + 6:.1f}" y="{yy - 5:.1f}" font-size="9.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{g_ci[0] * 100:.1f}%</text>'
        )

    pb.append(
        '<circle cx="608" cy="52" r="4.0" fill="#08735f"/><text x="617" y="56" font-size="10.4" font-weight="600" fill="#08735f">GABA types</text>'
    )
    pb.append(
        '<circle cx="700" cy="52" r="4.0" fill="#b4432c"/><text x="709" y="56" font-size="10.4" font-weight="600" fill="#b4432c">Glu types</text>'
    )
    pb.append(
        '<circle cx="782" cy="52" r="4.0" fill="#9da7b0"/><text x="791" y="56" font-size="10.4" fill="#626a68">ACh types</text>'
    )
    pb.append(
        '<text x="676" y="336" text-anchor="middle" font-size="11.0" fill="#626a68">Per-cell-type return fraction (mean ± 95% CI)</text>'
    )

    return f"""<svg viewBox="0 0 880 350" width="100%" role="img" aria-label="Sensory input threshold invariance and equal-weight per-cell-type return fractions">
  <rect x="0" y="0" width="880" height="350" fill="#ffffff"/>
  <text x="12" y="22" font-size="13.8" font-weight="600" fill="#111111">a  Same split across sensory-input cutoffs</text>
  <text x="456" y="22" font-size="13.8" font-weight="600" fill="#111111">b  Equal-weight per-cell-type vote (1 vote per type)</text>
  <line x1="438" y1="36" x2="438" y2="334" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


# ==============================================================================
# FINDING 10 FIGURES (Gnathal GABA Leg-Motor Clamp)
# ==============================================================================


def f6_fig1_hero_html(d6: dict) -> str:
    """Return Finding 10 unified 880x624 minimal white-paper hero SVG."""
    # Panel b: Major (>=60 joint-synapse) cell-type Antagonist Co-Innervation Index across MANC, MaleCNS, BANC (+ FANC clamps)
    cl = d6["cluster_and_spatial_audit"]
    ds_list = [
        ("MANC (male)", cl["MANC_per_type"]["per_type_summary"]),
        ("MaleCNS (male)", cl["MaleCNS_per_type"]["per_type_summary"]),
        ("BANC (female)", cl["BANC_per_type"]["per_type_summary"]),
    ]
    pb: list[str] = []
    yb0, yb1 = 574.0, 404.0

    def yb_co(v: float) -> float:
        return yb0 - (v / 0.55) * (yb0 - yb1)

    for gv in [0.0, 0.2, 0.4]:
        yy = yb_co(gv)
        pb.append(
            f'<line x1="58" y1="{yy:.1f}" x2="416" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="50" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv:.1f}</text>'
        )

    xs_b = [118.0, 236.0, 354.0]
    for i, (dlbl, psum) in enumerate(ds_list):
        xc = xs_b[i]
        v_dg = psum["DN|gaba"]["ge60_type_mean_co_idx_ci95"][0]
        v_da = psum["DN|acetylcholine"]["ge60_type_mean_co_idx_ci95"][0]
        v_ig = psum["VNC_intrinsic|gaba"]["ge60_type_mean_co_idx_ci95"][0]
        v_iu = psum["VNC_intrinsic|glutamate"]["ge60_type_mean_co_idx_ci95"][0]
        for off, val, col in [
            (-21.0, v_dg, "#b4432c"),
            (-7.0, v_da, "#08735f"),
            (7.0, v_ig, "#626a68"),
            (21.0, v_iu, "#aeb6b4"),
        ]:
            h = max(2.0, yb0 - yb_co(val))
            pb.append(
                f'<rect x="{xc + off - 5.8:.1f}" y="{yb0 - h:.1f}" width="11.6" height="{h:.1f}" rx="1.5" fill="{col}"/>'
            )
        pb.append(
            f'<text class="oc-val" x="{xc - 21.0:.1f}" y="{yb_co(v_dg) - 5.5:.1f}" text-anchor="middle" font-size="10.0" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{v_dg:.2f}</text>'
        )
        pb.append(
            f'<text x="{xc:.1f}" y="593" text-anchor="middle" font-size="10.8" font-weight="500" fill="#111111">{esc(dlbl)}</text>'
        )

    pb.append(
        '<rect x="68" y="405" width="10" height="10" rx="1.5" fill="#b4432c"/><text x="82" y="414" font-size="10.3" font-weight="600" fill="#b4432c">GABA DN types</text>'
    )
    pb.append(
        '<rect x="184" y="405" width="10" height="10" rx="1.5" fill="#08735f"/><text x="198" y="414" font-size="10.3" font-weight="600" fill="#08735f">ACh DN types</text>'
    )
    pb.append(
        '<rect x="290" y="405" width="10" height="10" rx="1.5" fill="#626a68"/><text x="304" y="414" font-size="10.3" fill="#626a68">Local GABA / Glu</text>'
    )
    pb.append(
        '<text x="18" y="489" text-anchor="middle" font-size="11.0" fill="#626a68" transform="rotate(-90 18 489)">Per-cell-type Co-Innervation Index</text>'
    )
    pb.append(
        '<text x="236" y="614" text-anchor="middle" font-size="11.0" fill="#626a68">Major motor-projecting cell types (≥60 syn/joint, 1 obs/type)</text>'
    )

    # Panel c: Opposite scaling across per-joint synaptic weight bins (15-29, 30-59, 60-119, 120+)
    wb_manc = {
        r["group"]: r
        for r in d6["instance_and_weight_bins"]["MANC_v1.0"]["weight_bin_matched"]
    }
    wb_banc = {
        r["group"]: r
        for r in d6["instance_and_weight_bins"]["BANC_v888"]["weight_bin_matched"]
    }
    bins_w = ["15-29", "30-59", "60-119", "120+"]
    xs_w = [548.0, 636.0, 724.0, 812.0]
    pc: list[str] = []
    for gv in [0.0, 0.2, 0.4]:
        yy = yb_co(gv)
        pc.append(
            f'<line x1="510" y1="{yy:.1f}" x2="858" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pc.append(
            f'<text x="502" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv:.1f}</text>'
        )

    for grp, col, lw in [
        ("DN|gaba", "#b4432c", "2.5"),
        ("DN|acetylcholine", "#08735f", "2.0"),
        ("VNC_intrinsic|gaba", "#626a68", "2.0"),
    ]:
        pts_m = " ".join(
            f"{xs_w[i]:.1f},{yb_co(float(wb_manc[grp][b])):.1f}"
            for i, b in enumerate(bins_w)
        )
        pts_f = " ".join(
            f"{xs_w[i]:.1f},{yb_co(float(wb_banc[grp][b])):.1f}"
            for i, b in enumerate(bins_w)
        )
        pc.append(
            f'<polyline points="{pts_f}" fill="none" stroke="{col}" stroke-width="1.6" stroke-dasharray="4,3" stroke-opacity="0.65"/>'
        )
        pc.append(
            f'<polyline points="{pts_m}" fill="none" stroke="{col}" stroke-width="{lw}"/>'
        )
        for i, b in enumerate(bins_w):
            pc.append(
                f'<circle cx="{xs_w[i]:.1f}" cy="{yb_co(float(wb_manc[grp][b])):.1f}" r="4.0" fill="{col}"/>'
            )

    v_top = float(wb_manc["DN|gaba"]["120+"])
    v_bot = float(wb_manc["VNC_intrinsic|gaba"]["120+"])
    pc.append(
        f'<text class="oc-val" x="{xs_w[3] - 6:.1f}" y="{yb_co(v_top) - 9:.1f}" text-anchor="end" font-size="10.4" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{v_top:.2f} GABA DN</text>'
    )
    pc.append(
        f'<text class="oc-val" x="{xs_w[3] + 4:.1f}" y="{yb_co(v_bot) + 15.5:.1f}" text-anchor="end" font-size="10.2" font-weight="600" fill="#525b61" font-family="Geist Mono, monospace">{v_bot:.2f} local GABA</text>'
    )
    for i, b in enumerate(bins_w):
        pc.append(
            f'<text x="{xs_w[i]:.1f}" y="593" text-anchor="middle" font-size="10.8" font-weight="500" fill="#111111" font-family="Geist Mono, monospace">{b}</text>'
        )
    pc.append(
        '<text x="466" y="489" text-anchor="middle" font-size="11.0" fill="#626a68" transform="rotate(-90 466 489)">Antagonist Co-Innervation Index</text>'
    )
    pc.append(
        '<text x="674" y="614" text-anchor="middle" font-size="11.0" fill="#626a68">Joint motor-pool synapses (solid = male, dashed = female)</text>'
    )

    return f"""<svg viewBox="0 0 880 624" width="100%" role="img" aria-label="Six gnathal GABA descending types simultaneously inhibit opposing flexor and extensor leg motor pools while local premotor neurons and excitatory descending commands select a single pool">
  <rect x="0" y="0" width="880" height="624" fill="#ffffff"/>

  <!-- ================= PANEL A: TWO-COLUMN CIRCUIT CONTRAST (SINGLE-POOL MOVEMENT vs TWO-POOL CLAMP) ================= -->
  <text x="12" y="20" font-size="13.8" font-weight="600" fill="#111111">a  Local premotor &amp; excitatory DNs select one motor pool; 6 gnathal GABA DNs inhibit opposing pools together</text>

  <!-- Left column: Single-pool local premotor & excitatory commands -->
  <text x="223" y="48" text-anchor="middle" font-size="12.3" font-weight="600" fill="#111111">Local premotor &amp; excitatory brain commands</text>
  <text x="223" y="64" text-anchor="middle" font-size="10.5" fill="#737b79">Each neuron addresses one pool and avoids its opposing pool</text>
  <line x1="22" y1="74" x2="424" y2="74" stroke="#e5e8e7" stroke-width="1"/>

  <rect x="34" y="92" width="164" height="50" rx="5" fill="#e8f5f1" stroke="#08735f" stroke-width="1.6"/>
  <text x="116" y="113" text-anchor="middle" font-size="10.9" font-weight="600" fill="#08735f">Excitatory ACh DN</text>
  <text x="116" y="129" text-anchor="middle" font-size="10.0" fill="#525b61">Descending command</text>

  <rect x="246" y="92" width="166" height="50" rx="5" fill="#f5f7f6" stroke="#626a68" stroke-width="1.6"/>
  <text x="329" y="113" text-anchor="middle" font-size="10.9" font-weight="600" fill="#3b3b3b">Local VNC GABA / Glu</text>
  <text x="329" y="129" text-anchor="middle" font-size="10.0" fill="#626a68">Premotor interneuron</text>

  <rect x="38" y="218" width="156" height="56" rx="5" fill="#f3f6f8" stroke="#607d8b" stroke-width="1.6"/>
  <text x="116" y="242" text-anchor="middle" font-size="11.2" font-weight="600" fill="#111111">Flexor motor pool</text>
  <text x="116" y="258" text-anchor="middle" font-size="10.0" fill="#626a68">Single leg joint</text>

  <rect x="250" y="218" width="158" height="56" rx="5" fill="#fbf7f0" stroke="#a67c37" stroke-width="1.6"/>
  <text x="329" y="242" text-anchor="middle" font-size="11.2" font-weight="600" fill="#111111">Extensor motor pool</text>
  <text x="329" y="258" text-anchor="middle" font-size="10.0" fill="#626a68">Opposing muscle group</text>

  <!-- Excitatory 1-pool arrow -->
  <path d="M 116 142 L 116 212" fill="none" stroke="#08735f" stroke-width="2.3"/>
  <polygon points="116,216 111.5,208 120.5,208" fill="#08735f"/>
  <text x="108" y="182" text-anchor="end" font-size="9.8" font-weight="600" fill="#08735f">1 pool only</text>

  <!-- Local inhibitory 1-pool T-bar -->
  <path d="M 329 142 L 329 213" fill="none" stroke="#525b61" stroke-width="2.3"/>
  <line x1="322" y1="213" x2="336" y2="213" stroke="#525b61" stroke-width="2.5"/>
  <text x="338" y="182" text-anchor="start" font-size="9.8" font-weight="600" fill="#525b61">1 pool only</text>

  <text x="223" y="177" text-anchor="middle" font-size="9.7" font-weight="600" fill="#737b79">✕ Avoids opposing</text>
  <text x="223" y="190" text-anchor="middle" font-size="9.7" fill="#737b79">pool at joint</text>

  <text x="223" y="304" text-anchor="middle" font-size="10.3" fill="#626a68">Holds across local ACh, GABA &amp; glutamate premotor types</text>

  <!-- Vertical divider -->
  <line x1="440" y1="42" x2="440" y2="322" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Right column: Gnathal GABA whole-limb clamp -->
  <text x="658" y="48" text-anchor="middle" font-size="12.3" font-weight="600" fill="#111111">Gnathal GABA whole-limb clamp (6 GNG types)</text>
  <text x="658" y="64" text-anchor="middle" font-size="10.5" fill="#737b79">Single descending axon inhibits opposing pools across all 3 legs</text>
  <line x1="456" y1="74" x2="860" y2="74" stroke="#e5e8e7" stroke-width="1"/>

  <rect x="532" y="92" width="252" height="52" rx="5" fill="#fdf3ef" stroke="#b4432c" stroke-width="1.7"/>
  <text x="658" y="114" text-anchor="middle" font-size="11.0" font-weight="600" fill="#b4432c">Gnathal GABA clamp DN (12 cells)</text>
  <text x="658" y="130" text-anchor="middle" font-size="9.7" fill="#b4432c">DNg93 · DNg74a/b · DNg108 · DNg105 · DNge079</text>

  <rect x="476" y="218" width="156" height="56" rx="5" fill="#f3f6f8" stroke="#607d8b" stroke-width="1.6"/>
  <text x="554" y="242" text-anchor="middle" font-size="11.2" font-weight="600" fill="#111111">Flexor motor pools</text>
  <text x="554" y="258" text-anchor="middle" font-size="10.0" fill="#626a68">T1 · T2 · T3 joints</text>

  <rect x="684" y="218" width="156" height="56" rx="5" fill="#fbf7f0" stroke="#a67c37" stroke-width="1.6"/>
  <text x="762" y="242" text-anchor="middle" font-size="11.2" font-weight="600" fill="#111111">Extensor motor pools</text>
  <text x="762" y="258" text-anchor="middle" font-size="10.0" fill="#626a68">T1 · T2 · T3 joints</text>

  <!-- Symmetrical bifurcating trunk + dual clamp T-bars onto BOTH pools -->
  <line x1="658" y1="144" x2="658" y2="164" stroke="#b4432c" stroke-width="2.5"/>
  <path d="M 658 164 C 606 168, 566 184, 554 213" fill="none" stroke="#b4432c" stroke-width="2.5"/>
  <line x1="547" y1="213" x2="561" y2="213" stroke="#b4432c" stroke-width="2.7"/>
  <path d="M 658 164 C 710 168, 750 184, 762 213" fill="none" stroke="#b4432c" stroke-width="2.5"/>
  <line x1="755" y1="213" x2="769" y2="213" stroke="#b4432c" stroke-width="2.7"/>
  <text x="658" y="194" text-anchor="middle" font-size="10.0" font-weight="600" fill="#b4432c">Inhibits both</text>
  <text x="658" y="207" text-anchor="middle" font-size="10.0" font-weight="600" fill="#b4432c">opposing pools</text>

  <text x="658" y="304" text-anchor="middle" font-size="10.3" fill="#525b61">Includes rest-active DNg74 &amp; optogenetic halting DNg93, DNg74b, DNg108</text>

  <!-- ================= PANEL B & C ================= -->
  <line x1="12" y1="342" x2="868" y2="342" stroke="#e5e8e7" stroke-width="1"/>
  <text x="12" y="368" font-size="13.8" font-weight="600" fill="#111111">b  Two-pool targeting by cell type (1 vote per type)</text>
  <text x="456" y="368" font-size="13.8" font-weight="600" fill="#111111">c  Opposite scaling as joint synapse count grows</text>

  {"".join(pb)}
  {"".join(pc)}
</svg>"""


def f6_fig2_roster_and_joints_html(d6: dict) -> str:
    """Return Finding 06 880x364 SVG: (a) Full uncherrypicked GABA DN cell-type roster, (b) 6-type x 9-joint heatmap."""
    roster = d6["cluster_and_spatial_audit"]["MANC_per_type"]["all_dn_gaba_types"]
    name_map = {
        "DNxl055": "DNg105",
        "DNxl048": "DNg108 (halt)",
        "DNxl080": "DNge079",
        "DNxl041": "DNg74b / web (halt)",
        "DNxl040": "DNg74a / web (rest)",
        "DNxl046": "DNg93 / oval (Gad1+)",
    }
    top_types = sorted(roster, key=lambda r: (-r["type_co_idx"], -r["mean_motor_syn"]))[
        :10
    ]
    pa: list[str] = []
    xa0, xa1 = 166.0, 326.0

    def xa_co(v: float) -> float:
        return xa0 + (v / 0.62) * (xa1 - xa0)

    for gv in [0.0, 0.2, 0.4, 0.6]:
        xx = xa_co(gv)
        pa.append(
            f'<line x1="{xx:.1f}" y1="62" x2="{xx:.1f}" y2="310" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="328" text-anchor="middle" font-size="10.6" fill="#626a68" font-family="Geist Mono, monospace">{gv:.1f}</text>'
        )

    for idx, r in enumerate(top_types):
        yy = 76.0 + idx * 24.4
        lbl = name_map.get(r["ctype"], r["ctype"])
        v = float(r["type_co_idx"])
        is_clamp = r["ctype"] in name_map
        col = "#b4432c" if is_clamp else "#9da7b0"
        w = max(2.2, xa_co(v) - xa0)
        pa.append(
            f'<text x="{xa0 - 8:.1f}" y="{yy + 4:.1f}" text-anchor="end" font-size="10.6" font-weight="{"600" if is_clamp else "400"}" fill="{"#111111" if is_clamp else "#626a68"}">{esc(lbl)}</text>'
        )
        pa.append(
            f'<rect x="{xa0:.1f}" y="{yy - 6.0:.1f}" width="{w:.1f}" height="12.0" rx="1.6" fill="{col}"/>'
        )
        pa.append(
            f'<text class="oc-val" x="{xa0 + w + 5:.1f}" y="{yy + 3.8:.1f}" font-size="9.8" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{v:.2f} ({int(r["mean_motor_syn"])} syn)</text>'
        )
    pa.append(
        '<text x="230" y="350" text-anchor="middle" font-size="11.0" fill="#626a68">Per-cell-type Co-Innervation Index (MANC)</text>'
    )

    # Panel b: 6 clamping cell types x 9 ipsilateral leg joints (T1/T2/T3 x Coxa/Trochanter/Tibia)
    jm = d6["clamp_9joint_matrix_manc"]
    j_cols = [
        ("T1_Coxa", "T1 Cx"),
        ("T1_Trochanter", "T1 Tr"),
        ("T1_Tibia", "T1 Ti"),
        ("T2_Coxa", "T2 Cx"),
        ("T2_Trochanter", "T2 Tr"),
        ("T2_Tibia", "T2 Ti"),
        ("T3_Coxa", "T3 Cx"),
        ("T3_Trochanter", "T3 Tr"),
        ("T3_Tibia", "T3 Ti"),
    ]
    short_row_lbl = {
        "DNxl055": "DNg105",
        "DNxl080": "DNge079",
        "DNxl048": "DNg108",
        "DNxl046": "DNg93 (Gad1+)",
        "DNxl040": "DNg74a (web)",
        "DNxl041": "DNg74b (web)",
    }
    pb: list[str] = []
    gx0, gy0 = 548.0, 92.0
    cw, ch = 34.0, 32.0
    for c_i, (_, clbl) in enumerate(j_cols):
        xc = gx0 + c_i * cw + 0.5 * cw
        pb.append(
            f'<text x="{xc:.1f}" y="{gy0 - 10:.1f}" text-anchor="middle" font-size="9.8" font-weight="500" fill="#525b61" font-family="Geist Mono, monospace">{esc(clbl)}</text>'
        )

    for r_i, row in enumerate(jm):
        yy = gy0 + r_i * ch
        rlbl = short_row_lbl.get(row["manc_type"], row["manc_type"])
        pb.append(
            f'<text x="{gx0 - 8:.1f}" y="{yy + 20:.1f}" text-anchor="end" font-size="10.6" font-weight="600" fill="#111111">{esc(rlbl)}</text>'
        )
        for c_i, (jk, _) in enumerate(j_cols):
            val = float(row["joints"].get(jk, 0.0))
            if val >= 0.55:
                fcol = "#8c2715"
                op = min(0.97, 0.78 + 0.20 * ((val - 0.55) / 0.45))
                tcol = "#ffffff"
            elif val > 0.02:
                fcol = "#b4432c"
                op = 0.07 + 0.46 * (val / 0.55)
                tcol = "#111111"
            else:
                fcol = "#dfe3e2"
                op = 0.28
                tcol = "#525b61"
            xx = gx0 + c_i * cw
            pb.append(
                f'<rect x="{xx + 1.2:.1f}" y="{yy + 1.2:.1f}" width="{cw - 2.4:.1f}" height="{ch - 2.4:.1f}" rx="2.0" fill="{fcol}" fill-opacity="{op:.2f}"/>'
            )
            pb.append(
                f'<text x="{xx + 0.5 * cw:.1f}" y="{yy + 20:.1f}" text-anchor="middle" font-size="9.3" font-weight="600" fill="{tcol}" font-family="Geist Mono, monospace">{val:.2f}</text>'
            )

    pb.append(
        '<text x="674" y="350" text-anchor="middle" font-size="11.0" fill="#626a68">Co-Innervation Index across 9 ipsilateral leg joints</text>'
    )

    return f"""<svg viewBox="0 0 880 364" width="100%" role="img" aria-label="Complete GABA descending neuron cell-type roster and 9-joint co-innervation matrix">
  <rect x="0" y="0" width="880" height="364" fill="#ffffff"/>
  <text x="12" y="22" font-size="13.8" font-weight="600" fill="#111111">a  All 6 heavy motor GABA DN types clamp; weak types pick 1 pool</text>
  <text x="456" y="22" font-size="13.8" font-weight="600" fill="#111111">b  Two-pool clamping across all 9 ipsilateral leg joints</text>
  <line x1="440" y1="36" x2="440" y2="346" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f6_fig3_spatial_intermingling_html(d6: dict) -> str:
    """Return Finding 06 880x348 SVG: (a) 3D bouton proximity (<=3 um) to minor antagonist pool, (b) Matched 3D arbor-volume bins."""
    sp_rows = {
        r["group"]: r for r in d6["cluster_and_spatial_audit"]["spatial_null_ge60"]
    }
    groups_a = [
        ("DN|gaba", "GABA clamp DNs", "#b4432c"),
        ("DN|acetylcholine", "ACh excitatory DNs", "#08735f"),
        ("VNC_intrinsic|acetylcholine", "Local VNC ACh", "#7b8a88"),
        ("VNC_intrinsic|gaba", "Local VNC GABA", "#525b61"),
        ("VNC_intrinsic|glutamate", "Local VNC Glutamate", "#9da7b0"),
    ]
    pa: list[str] = []
    ya0, ya1 = 288.0, 76.0

    def ya_p(v: float) -> float:
        return ya0 - (v / 0.72) * (ya0 - ya1)

    for gv in [0.0, 0.25, 0.50]:
        yy = ya_p(gv)
        pa.append(
            f'<line x1="56" y1="{yy:.1f}" x2="418" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pa.append(
            f'<text x="48" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{int(gv * 100)}%</text>'
        )

    xs_a = [96.0, 166.0, 236.0, 306.0, 376.0]
    lbl_short = ["GABA DN", "ACh DN", "VNC ACh", "VNC GABA", "VNC Glu"]
    for i, (gk, _, col) in enumerate(groups_a):
        xc = xs_a[i]
        r = sp_rows[gk]
        prox = float(r["mean_frac_boutons_within_3um_of_minor_pool"])
        coidx = float(r["mean_co_index"])
        # Left bar = physical bouton proximity <=3 um to minor antagonist; Right bar = actual synaptic Co-Index
        h_prox = max(2.0, ya0 - ya_p(prox))
        h_co = max(2.0, ya0 - ya_p(coidx))
        pa.append(
            f'<rect x="{xc - 14.0:.1f}" y="{ya0 - h_prox:.1f}" width="12.5" height="{h_prox:.1f}" rx="1.5" fill="#cfd6d5"/>'
        )
        pa.append(
            f'<rect x="{xc + 1.5:.1f}" y="{ya0 - h_co:.1f}" width="12.5" height="{h_co:.1f}" rx="1.5" fill="{col}"/>'
        )
        pa.append(
            f'<text class="oc-val" x="{xc + 7.8:.1f}" y="{ya0 - h_co - 5.5:.1f}" text-anchor="middle" font-size="9.6" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{int(coidx * 100)}%</text>'
        )
        pa.append(
            f'<text x="{xc:.1f}" y="309" text-anchor="middle" font-size="10.4" font-weight="500" fill="#111111">{lbl_short[i]}</text>'
        )

    pa.append(
        '<rect x="68" y="50" width="10" height="10" rx="1.5" fill="#cfd6d5"/><text x="82" y="59" font-size="10.2" fill="#525b61">Boutons ≤3 µm from other pool</text>'
    )
    pa.append(
        '<rect x="260" y="50" width="10" height="10" rx="1.5" fill="#111111"/><text x="274" y="59" font-size="10.2" font-weight="600" fill="#111111">Actual Co-Innervation</text>'
    )
    pa.append(
        '<text x="16" y="182" text-anchor="middle" font-size="10.8" fill="#626a68" transform="rotate(-90 16 182)">3D proximity vs. synaptic targeting</text>'
    )
    pa.append(
        '<text x="236" y="334" text-anchor="middle" font-size="11.0" fill="#626a68">Physical 3D proximity to opposing pool vs. actual synapses</text>'
    )

    # Panel b: Matched 3D motor-arbor bounding-volume bins (<45k, 45k-85k, 85k+ um^3)
    vb_lookup = {
        (r["group"], r["vbin"]): float(r["mean_co"])
        for r in d6["volume_matched_bins_manc"]
    }
    vbins = ["<45k", "45k-85k", "85k+"]
    xs_v = [562.0, 684.0, 806.0]
    pb: list[str] = []
    for gv in [0.0, 0.2, 0.4, 0.6]:
        yy = ya_p(gv)
        pb.append(
            f'<line x1="510" y1="{yy:.1f}" x2="858" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="502" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv:.1f}</text>'
        )

    for grp, col, lbl_end in [
        ("DN|gaba", "#b4432c", "GABA DN"),
        ("DN|acetylcholine", "#08735f", "ACh DN"),
        ("VNC_intrinsic|gaba", "#525b61", "Local GABA"),
    ]:
        pts = " ".join(
            f"{xs_v[i]:.1f},{ya_p(vb_lookup[(grp, b)]):.1f}"
            for i, b in enumerate(vbins)
        )
        pb.append(
            f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.3"/>'
        )
        for i, b in enumerate(vbins):
            pb.append(
                f'<circle cx="{xs_v[i]:.1f}" cy="{ya_p(vb_lookup[(grp, b)]):.1f}" r="4.3" fill="{col}"/>'
            )
        v0 = vb_lookup[(grp, "<45k")]
        dy = -9.0 if grp != "VNC_intrinsic|gaba" else 15.0
        pb.append(
            f'<text class="oc-val" x="{xs_v[0] + 8:.1f}" y="{ya_p(v0) + dy:.1f}" font-size="10.0" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{lbl_end} ({v0:.2f})</text>'
        )

    for i, b in enumerate(vbins):
        pb.append(
            f'<text x="{xs_v[i]:.1f}" y="309" text-anchor="middle" font-size="10.8" font-weight="500" fill="#111111" font-family="Geist Mono, monospace">{b} µm³</text>'
        )
    pb.append(
        '<text x="466" y="182" text-anchor="middle" font-size="10.8" fill="#626a68" transform="rotate(-90 466 182)">Antagonist Co-Innervation Index</text>'
    )
    pb.append(
        '<text x="684" y="334" text-anchor="middle" font-size="11.0" fill="#626a68">Matched 3D axon spread in motor zone (MANC)</text>'
    )

    return f"""<svg viewBox="0 0 880 348" width="100%" role="img" aria-label="3D motor-dendrite proximity and matched 3D axon-spread controls">
  <rect x="0" y="0" width="880" height="348" fill="#ffffff"/>
  <text x="12" y="22" font-size="13.8" font-weight="600" fill="#111111">a  Single-pool axons pass ≤3 µm from both pools yet pick one</text>
  <text x="456" y="22" font-size="13.8" font-weight="600" fill="#111111">b  Two-pool split holds at matched 3D axon spread</text>
  <line x1="440" y1="36" x2="440" y2="332" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""
