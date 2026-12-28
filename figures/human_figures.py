"""Generate minimal, unified 880px inline SVG figures for Human Cortical Findings 01 and 02.

Reads precomputed verified summaries and single-cell Human/Mouse Patch-seq and 3D EM statistics
from `data/findings_mouse_organelles_and_human.json`. Imported by `build_open_neuroscience_conjectures.py`.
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
# FINDING 01 FIGURES (Human 3D perineuronal satellite oligodendrocyte cradles)
# ==============================================================================


def f6_scn_fig1_hero_html(f6: dict) -> str:
    """Return Human Finding 02 unified 880x576 minimal white-paper hero SVG."""
    pl = f6["pooled"]

    def xb_e(val: float) -> float:
        return 194.0 + (min(8.0, max(0.0, val)) / 8.0) * 194.0

    pb: list[str] = []
    for gv in [0, 2, 4, 6, 8]:
        xx = xb_e(gv)
        pb.append(
            f'<line x1="{xx:.1f}" y1="354" x2="{xx:.1f}" y2="506" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="524" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv}</text>'
        )

    for idx, row in enumerate(pl["shift"]):
        yy = 378.0 + idx * 50.0
        v1, v3 = float(row["scn1b"]), float(row["scn3b"])
        pb.append(
            f'<text x="184" y="{yy - 1:.1f}" text-anchor="end" font-size="11.4" font-weight="500" fill="#111111">{esc(row["label"])}</text>'
        )
        pb.append(
            f'<text x="184" y="{yy + 13:.1f}" text-anchor="end" font-size="9.8" fill="#737b79">{esc(row["sub"])}</text>'
        )
        pb.append(
            f'<rect x="194" y="{yy - 10.0:.1f}" width="{max(2.0, xb_e(v3) - 194.0):.1f}" height="9.0" rx="1.5" fill="#b4432c"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb_e(v3) + 6:.1f}" y="{yy - 2:.1f}" font-size="10.3" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{v3:.2f}</text>'
        )
        pb.append(
            f'<rect x="194" y="{yy + 2.0:.1f}" width="{max(2.0, xb_e(v1) - 194.0):.1f}" height="9.0" rx="1.5" fill="#08735f"/>'
        )
        pb.append(
            f'<text class="oc-val" x="{xb_e(v1) + 6:.1f}" y="{yy + 10.0:.1f}" font-size="10.3" fill="#08735f" font-family="Geist Mono, monospace">{v1:.2f}</text>'
        )

    pb.append(
        '<text x="291" y="548" text-anchor="middle" font-size="11.2" fill="#626a68">Mean transcript level log₂(CPM + 1)</text>'
    )

    # Panel c: Continuous X-vs-Y quartile curve of Spike half-width (ms) vs SCN3B - SCN1B log2 ratio
    def xc_q(xv: float) -> float:
        x = min(4.8, max(-9.2, xv))
        return 506.0 + (x - (-9.2)) / (4.8 - (-9.2)) * 334.0

    def yc_hw(ms: float) -> float:
        m = min(0.64, max(0.36, ms))
        return 506.0 - (m - 0.36) / (0.64 - 0.36) * 148.0

    pc: list[str] = []
    for gv in [0.40, 0.50, 0.60]:
        yy = yc_hw(gv)
        pc.append(
            f'<line x1="502" y1="{yy:.1f}" x2="854" y2="{yy:.1f}" stroke="#ecefee" stroke-width="1.1"/>'
        )
        pc.append(
            f'<text x="494" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv:.2f}</text>'
        )

    for xv in [-8, -4, 0, 4]:
        xx = xc_q(float(xv))
        pc.append(
            f'<line x1="{xx:.1f}" y1="354" x2="{xx:.1f}" y2="506" stroke="#f3f5f4" stroke-width="1.0"/>'
        )
        lbl_x = f"{xv:+d}" if xv != 0 else "0"
        pc.append(
            f'<text x="{xx:.1f}" y="524" text-anchor="middle" font-size="10.6" fill="#626a68" font-family="Geist Mono, monospace">{lbl_x}</text>'
        )

    hq = pl["quartiles_human"]
    mq = pl["quartiles_mouse_visp"]
    for arr, col in [(mq, "#08735f"), (hq, "#b4432c")]:
        pts = " ".join(f"{xc_q(q['x_mean']):.1f},{yc_hw(q['hw_med']):.1f}" for q in arr)
        pc.append(
            f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.3"/>'
        )
        for q in arr:
            qx = xc_q(q["x_mean"])
            qy = yc_hw(q["hw_med"])
            y_lo = yc_hw(max(0.36, q["hw_med"] - q["hw_sem"]))
            y_hi = yc_hw(min(0.64, q["hw_med"] + q["hw_sem"]))
            pc.append(
                f'<line x1="{qx:.1f}" y1="{y_hi:.1f}" x2="{qx:.1f}" y2="{y_lo:.1f}" stroke="{col}" stroke-width="1.4" stroke-opacity="0.7"/>'
            )
            pc.append(
                f'<circle cx="{qx:.1f}" cy="{qy:.1f}" r="4.5" fill="{col}" stroke="#ffffff" stroke-width="1.1"/>'
            )

    pc.append(
        f'<text class="oc-val" x="{xc_q(hq[-1]["x_mean"]) - 6:.1f}" y="{yc_hw(hq[-1]["hw_med"]) - 12:.1f}" text-anchor="end" font-size="10.2" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">{hq[-1]["hw_med"]:.2f} ms</text>'
    )
    pc.append(
        f'<text class="oc-val" x="{xc_q(hq[0]["x_mean"]):.1f}" y="{yc_hw(hq[0]["hw_med"]) - 11:.1f}" text-anchor="middle" font-size="10.0" fill="#b4432c" font-family="Geist Mono, monospace">{hq[0]["hw_med"]:.2f} ms</text>'
    )
    pc.append(
        f'<text class="oc-val" x="{xc_q(mq[-1]["x_mean"]) + 8:.1f}" y="{yc_hw(mq[-1]["hw_med"]) + 5:.1f}" text-anchor="start" font-size="10.1" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{mq[-1]["hw_med"]:.2f} ms</text>'
    )
    pc.append(
        '<text x="456" y="432" text-anchor="middle" font-size="10.8" fill="#626a68" transform="rotate(-90 456 432)">Spike half-width (ms)</text>'
    )
    pc.append(
        '<text x="678" y="548" text-anchor="middle" font-size="11.2" fill="#626a68">SCN3B − SCN1B log₂ ratio (quartiles ± SEM)</text>'
    )

    return f"""<svg viewBox="0 0 880 576" width="100%" role="img" aria-label="Human PVALB basket cells retain SCN3B over SCN1B, and spike width rises continuously with SCN3B over SCN1B ratio">
  <rect x="0" y="0" width="880" height="576" fill="#ffffff"/>

  <!-- ================= PANEL A: MINIMAL TWO-COLUMN BIOPHYSICAL SCHEMATIC ================= -->
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Human PVALB basket cells retain sodium-channel β3 (SCN3B) over β1 (SCN1B), tracking broader spikes</text>

  <text x="224" y="50" text-anchor="middle" font-size="13.0" font-weight="600" fill="#08735f">Adult mouse Pvalb basket cell</text>
  <text x="224" y="66" text-anchor="middle" font-size="10.8" fill="#737b79">Adult β1 (Scn1b) dominates · rapid channel shutoff</text>
  <line x1="36" y1="76" x2="412" y2="76" stroke="#e5e8e7" stroke-width="1"/>

  <line x1="440" y1="42" x2="440" y2="266" stroke="#e5e8e7" stroke-width="1"/>

  <text x="656" y="50" text-anchor="middle" font-size="13.0" font-weight="600" fill="#b4432c">Adult human PVALB basket cell</text>
  <text x="656" y="66" text-anchor="middle" font-size="10.8" fill="#737b79">Juvenile β3 (SCN3B) retained · persistent / resurgent Na⁺</text>
  <line x1="468" y1="76" x2="844" y2="76" stroke="#e5e8e7" stroke-width="1"/>

  <!-- Left column: Mouse Nav + beta1 + crisp narrow spike -->
  <rect x="48" y="144" width="146" height="12" rx="3" fill="#eff2f1"/>
  <rect x="74" y="118" width="56" height="64" rx="7" fill="#e8f5f1" stroke="#08735f" stroke-width="1.7"/>
  <text x="102" y="147" text-anchor="middle" font-size="10.0" font-weight="600" fill="#08735f">Nav</text>
  <text x="102" y="161" text-anchor="middle" font-size="9.6" fill="#08735f">pore</text>
  <rect x="136" y="126" width="44" height="48" rx="6" fill="#08735f"/>
  <text x="158" y="154" text-anchor="middle" font-size="11.6" font-weight="600" fill="#ffffff">β1</text>
  <text x="126" y="204" text-anchor="middle" font-size="10.3" font-weight="500" fill="#08735f">Scn1b auxiliary subunit</text>

  <path d="M 226 178 L 258 178 L 272 102 L 288 183 L 326 178" fill="none" stroke="#08735f" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round"/>
  <text x="304" y="144" font-size="10.8" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">~0.42 ms</text>
  <text x="294" y="204" text-anchor="middle" font-size="10.3" fill="#525957">Fast falling phase</text>

  <text x="224" y="252" text-anchor="middle" font-size="10.6" font-weight="500" fill="#08735f">No late Na⁺ current · unopposed Kv3 repolarization</text>

  <!-- Right column: Human Nav + beta3 + broadened spike -->
  <rect x="480" y="144" width="146" height="12" rx="3" fill="#eff2f1"/>
  <rect x="506" y="118" width="56" height="64" rx="7" fill="#fdf1ed" stroke="#b4432c" stroke-width="1.7"/>
  <text x="534" y="147" text-anchor="middle" font-size="10.0" font-weight="600" fill="#b4432c">Nav</text>
  <text x="534" y="161" text-anchor="middle" font-size="9.6" fill="#b4432c">pore</text>
  <rect x="568" y="126" width="44" height="48" rx="6" fill="#b4432c"/>
  <text x="590" y="154" text-anchor="middle" font-size="11.6" font-weight="600" fill="#ffffff">β3</text>
  <text x="558" y="204" text-anchor="middle" font-size="10.3" font-weight="500" fill="#b4432c">SCN3B auxiliary subunit</text>

  <path d="M 656 178 L 688 178 L 702 102 L 718 183 L 756 178" fill="none" stroke="#08735f" stroke-width="1.4" stroke-dasharray="3,2" stroke-opacity="0.50"/>
  <path d="M 656 178 L 688 178 L 703 102 L 736 182 L 778 178" fill="none" stroke="#b4432c" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round"/>
  <text x="734" y="144" font-size="10.6" font-weight="600" fill="#b4432c" font-family="Geist Mono, monospace">0.42 → 0.56 ms</text>
  <text x="732" y="204" text-anchor="middle" font-size="10.3" fill="#525957">Slower falling phase</text>

  <text x="656" y="252" text-anchor="middle" font-size="10.6" font-weight="500" fill="#b4432c">Opposes Kv3 repolarization · maximal firing rate unchanged</text>

  <!-- ================= PANEL B & C: SUBUNIT SHIFT & SPIKE-WIDTH QUARTILES ================= -->
  <line x1="12" y1="282" x2="868" y2="282" stroke="#e5e8e7" stroke-width="1"/>

  <text x="12" y="308" font-size="14.0" font-weight="600" fill="#111111">b  Human PVALB cells retain SCN3B over SCN1B</text>
  <rect x="14" y="325" width="11" height="8.5" rx="1.4" fill="#b4432c"/>
  <text x="30" y="333" font-size="11.4" font-weight="500" fill="#b4432c">SCN3B (β3)</text>
  <rect x="134" y="325" width="11" height="8.5" rx="1.4" fill="#08735f"/>
  <text x="150" y="333" font-size="11.4" font-weight="500" fill="#08735f">SCN1B (β1)</text>
  {"".join(pb)}

  <line x1="442" y1="294" x2="442" y2="554" stroke="#e5e8e7" stroke-width="1"/>

  <text x="458" y="308" font-size="14.0" font-weight="600" fill="#111111">c  Spike width rises with SCN3B / SCN1B ratio</text>
  <circle cx="464" cy="330" r="4.4" fill="#b4432c"/>
  <text x="475" y="334" font-size="11.2" font-weight="500" fill="#b4432c">Human PVALB (246 cells · r = +0.41)</text>
  <circle cx="708" cy="330" r="4.3" fill="#08735f"/>
  <text x="719" y="334" font-size="11.2" font-weight="500" fill="#08735f">Mouse VISp (714 cells)</text>
  {"".join(pc)}
</svg>"""


def f6_scn_fig2_controls_and_ttypes_html(f6: dict) -> str:
    """Return Human Finding 02 Fig. 2 unified 880x408 SVG: Pooled correlation bars across controls & single subtypes."""
    pl = f6["pooled"]

    def xa(rv: float) -> float:
        r = min(0.55, max(-0.06, rv))
        return 228.0 + (r - (-0.06)) / (0.55 - (-0.06)) * 156.0

    pa: list[str] = []
    for gv in [0.0, 0.2, 0.4]:
        xx = xa(gv)
        st = "#111111" if abs(gv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(gv) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="80" x2="{xx:.1f}" y2="352" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="372" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv:+.1f}</text>'
        )

    x0_a = xa(0.0)
    for idx, row in enumerate(pl["controls"]):
        yy = 98.0 + idx * 38.0
        rv = float(row["r"])
        is_pos = bool(row["pos"])
        col = "#08735f" if is_pos else "#8b9492"
        pa.append(
            f'<text x="218" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" fill="#111111">{esc(row["label"])}</text>'
        )
        xe = xa(rv)
        pa.append(
            f'<rect x="{min(x0_a, xe):.1f}" y="{yy - 6.0:.1f}" width="{max(2.0, abs(xe - x0_a)):.1f}" height="12.0" rx="1.8" fill="{col}" fill-opacity="{"0.90" if is_pos else "0.55"}"/>'
        )
        pa.append(
            f'<text class="oc-val" x="424" y="{yy + 4:.1f}" text-anchor="end" font-size="10.4" font-weight="{"600" if is_pos else "400"}" fill="{col if is_pos else "#626a68"}" font-family="Geist Mono, monospace">{rv:+.2f}</text>'
        )

    pa.append(
        '<text x="306" y="394" text-anchor="middle" font-size="11.1" fill="#626a68">Correlation with SCN3B / SCN1B ratio (r)</text>'
    )

    def xb_t(rv: float) -> float:
        r = min(0.58, max(-0.06, rv))
        return 648.0 + (r - (-0.06)) / (0.58 - (-0.06)) * 168.0

    pb: list[str] = []
    for gv in [0.0, 0.2, 0.4]:
        xx = xb_t(gv)
        st = "#111111" if abs(gv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(gv) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="80" x2="{xx:.1f}" y2="352" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="372" text-anchor="middle" font-size="10.8" fill="#626a68" font-family="Geist Mono, monospace">{gv:+.1f}</text>'
        )

    x0_b = xb_t(0.0)
    for idx, row in enumerate(pl["subtypes_lobes"]):
        yy = 108.0 + idx * 52.0
        rv = float(row["r"])
        col = "#08735f" if row["kind"] == "subtype" else "#b4432c"
        pb.append(
            f'<text x="638" y="{yy + 4:.1f}" text-anchor="end" font-size="11.1" fill="#111111">{esc(row["label"])}</text>'
        )
        xe = xb_t(rv)
        pb.append(
            f'<rect x="{min(x0_b, xe):.1f}" y="{yy - 6.5:.1f}" width="{max(2.0, abs(xe - x0_b)):.1f}" height="13.0" rx="1.8" fill="{col}" fill-opacity="0.90"/>'
        )
        pb.append(
            f'<text class="oc-val" x="868" y="{yy + 4:.1f}" text-anchor="end" font-size="10.5" font-weight="600" fill="{col}" font-family="Geist Mono, monospace">{rv:+.2f}</text>'
        )

    pb.append(
        '<text x="734" y="394" text-anchor="middle" font-size="11.1" fill="#626a68">Correlation with spike half-width (r)</text>'
    )

    return f"""<svg viewBox="0 0 880 408" width="100%" role="img" aria-label="Correlation of SCN3B minus SCN1B with human PVALB spike half-width across confounder controls, single molecular subtypes, and cortical lobes">
  <rect x="0" y="0" width="880" height="408" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Correlation with spike width across controls</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Correlation inside single subtypes &amp; cortical lobes</text>

  <text x="14" y="48" font-size="11.0" fill="#525957">246 human PVALB basket cells across 82 surgical patients</text>
  <text x="458" y="48" font-size="11.0" fill="#525957">Teal = individual PVALB subtypes · Terracotta = separate cortical lobes</text>

  <line x1="440" y1="64" x2="440" y2="394" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f6_scn_fig3_cohorts_and_specificity_html(f6: dict) -> str:
    """Return Human Finding 02 Fig. 3 unified 880x404 SVG: Pooled cohort correlations & non-PVALB specificity."""
    pl = f6["pooled"]

    def xa(rv: float) -> float:
        r = min(0.45, max(-0.22, rv))
        return 228.0 + (r - (-0.22)) / (0.45 - (-0.22)) * 156.0

    pa: list[str] = []
    for gv in [-0.2, 0.0, 0.2, 0.4]:
        xx = xa(gv)
        st = "#111111" if abs(gv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(gv) < 1e-6 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="82" x2="{xx:.1f}" y2="346" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="366" text-anchor="middle" font-size="10.6" fill="#626a68" font-family="Geist Mono, monospace">{gv:+.1f}</text>'
        )

    x0_a = xa(0.0)
    for idx, row in enumerate(pl["cohorts"]):
        yy = 114.0 + idx * 62.0
        rv = float(row["r"])
        xe = xa(rv)
        pa.append(
            f'<text x="218" y="{yy - 2:.1f}" text-anchor="end" font-size="10.9" font-weight="500" fill="#111111">{esc(row["label"])}</text>'
        )
        pa.append(
            f'<text x="218" y="{yy + 12:.1f}" text-anchor="end" font-size="9.7" fill="#737b79">{esc(row["sub"])}</text>'
        )
        pa.append(
            f'<rect x="{min(x0_a, xe):.1f}" y="{yy - 5.0:.1f}" width="{max(2.0, abs(xe - x0_a)):.1f}" height="13.0" rx="1.8" fill="#08735f" fill-opacity="0.90"/>'
        )
        pa.append(
            f'<text class="oc-val" x="424" y="{yy + 5:.1f}" text-anchor="end" font-size="10.5" font-weight="600" fill="#08735f" font-family="Geist Mono, monospace">{rv:+.2f}</text>'
        )

    pa.append(
        '<text x="306" y="390" text-anchor="middle" font-size="11.0" fill="#626a68">Correlation of SCN3B / SCN1B with spike width (r)</text>'
    )

    def xb_sp(rv: float) -> float:
        r = min(0.45, max(-0.22, rv))
        return 654.0 + (r - (-0.22)) / (0.45 - (-0.22)) * 162.0

    pb: list[str] = []
    for gv in [-0.2, 0.0, 0.2, 0.4]:
        xx = xb_sp(gv)
        st = "#111111" if abs(gv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(gv) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="82" x2="{xx:.1f}" y2="346" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="366" text-anchor="middle" font-size="10.6" fill="#626a68" font-family="Geist Mono, monospace">{gv:+.1f}</text>'
        )

    x0_b = xb_sp(0.0)
    for idx, row in enumerate(pl["specificity"]):
        yy = 114.0 + idx * 62.0
        rv = float(row["r"])
        is_pv = bool(row["is_pv"])
        col = "#08735f" if is_pv else "#8b9492"
        xe = xb_sp(rv)
        pb.append(
            f'<text x="644" y="{yy - 2:.1f}" text-anchor="end" font-size="11.0" font-weight="{"600" if is_pv else "400"}" fill="#111111">{esc(row["label"])}</text>'
        )
        pb.append(
            f'<text x="644" y="{yy + 12:.1f}" text-anchor="end" font-size="9.7" fill="#737b79">{esc(row["sub"])}</text>'
        )
        pb.append(
            f'<rect x="{min(x0_b, xe):.1f}" y="{yy - 5.0:.1f}" width="{max(2.0, abs(xe - x0_b)):.1f}" height="13.0" rx="1.8" fill="{col}" fill-opacity="{"0.92" if is_pv else "0.55"}"/>'
        )
        pb.append(
            f'<text class="oc-val" x="868" y="{yy + 5:.1f}" text-anchor="end" font-size="10.5" font-weight="{"600" if is_pv else "400"}" fill="{col if is_pv else "#626a68"}" font-family="Geist Mono, monospace">{rv:+.2f}</text>'
        )

    pb.append(
        '<text x="736" y="390" text-anchor="middle" font-size="11.0" fill="#626a68">Correlation of SCN3B with spike width (r)</text>'
    )

    return f"""<svg viewBox="0 0 880 404" width="100%" role="img" aria-label="Correlation of SCN3B over SCN1B with spike half-width across four PVALB cohorts and absence of correlation in slow-spiking human neurons">
  <rect x="0" y="0" width="880" height="404" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Correlation holds across human &amp; mouse PVALB cohorts</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  No correlation in slow-spiking human neurons</text>

  <text x="14" y="48" font-size="11.0" fill="#525957">Includes unspliced nuclear pre-mRNA inside mouse visual basket cells</text>
  <text x="458" y="48" font-size="11.0" fill="#525957">High SCN3B in slower neurons (~0.8–1.0 ms spikes) does not widen spikes</text>

  <line x1="440" y1="64" x2="440" y2="392" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""


def f6_scn_fig4_mosaic_and_prep_html(f6: dict) -> str:
    """Return Human Finding 02 Fig. 4 unified 880x404 SVG: Mosaic developmental switches & pooled slice-preparation checks."""
    pl = f6["pooled"]

    def xa(dl: float) -> float:
        d = min(6.5, max(-6.5, dl))
        return 224.0 + (d - (-6.5)) / 13.0 * 190.0

    pa: list[str] = []
    for gv in [-6, -3, 0, 3, 6]:
        xx = xa(gv)
        st = "#111111" if gv == 0 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if gv == 0 else ""
        pa.append(
            f'<line x1="{xx:.1f}" y1="80" x2="{xx:.1f}" y2="348" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pa.append(
            f'<text x="{xx:.1f}" y="368" text-anchor="middle" font-size="10.6" fill="#626a68" font-family="Geist Mono, monospace">{gv:+d}</text>'
        )

    for idx, item in enumerate(pl["dev_switches"]):
        yy = 98.0 + idx * 38.0
        dl = float(item["delta_hm_log2"])
        is_scn = "SCN3B" in item["label"]
        col = "#b4432c" if is_scn else ("#c88719" if dl > 0 else "#08735f")
        pa.append(
            f'<text x="214" y="{yy + 4:.1f}" text-anchor="end" font-size="10.8" font-weight="{"600" if is_scn else "400"}" fill="#111111">{esc(item["label"])}</text>'
        )
        x_zero = xa(0.0)
        x_end = xa(dl)
        pa.append(
            f'<rect x="{min(x_zero, x_end):.1f}" y="{yy - 6:.1f}" width="{abs(x_end - x_zero):.1f}" height="12" rx="1.6" fill="{col}" fill-opacity="{"0.92" if is_scn else "0.68"}"/>'
        )

    pa.append(
        '<text x="236" y="392" text-anchor="middle" font-size="11.0" fill="#626a68">Human − Mouse PVALB log₂(juvenile / adult subunit)</text>'
    )

    def xb_p(rv: float) -> float:
        r = min(0.45, max(-0.15, rv))
        return 654.0 + (r - (-0.15)) / 0.60 * 162.0

    pb: list[str] = []
    for gv in [0.0, 0.2, 0.4]:
        xx = xb_p(gv)
        st = "#111111" if abs(gv) < 1e-6 else "#ecefee"
        da = ' stroke-dasharray="3,3"' if abs(gv) < 1e-6 else ""
        pb.append(
            f'<line x1="{xx:.1f}" y1="82" x2="{xx:.1f}" y2="346" stroke="{st}" stroke-width="1.1"{da}/>'
        )
        pb.append(
            f'<text x="{xx:.1f}" y="368" text-anchor="middle" font-size="10.6" fill="#626a68" font-family="Geist Mono, monospace">{gv:+.1f}</text>'
        )

    x0_b = xb_p(0.0)
    for idx, row in enumerate(pl["prep"]):
        yy = 114.0 + idx * 62.0
        rv = float(row["r"])
        sig = bool(row["sig"])
        col = "#08735f" if sig else "#8b9492"
        xe = xb_p(rv)
        pb.append(
            f'<text x="644" y="{yy - 2:.1f}" text-anchor="end" font-size="10.9" font-weight="{"500" if sig else "400"}" fill="#111111">{esc(row["label"])}</text>'
        )
        pb.append(
            f'<text x="644" y="{yy + 12:.1f}" text-anchor="end" font-size="9.7" fill="#737b79">{esc(row["sub"])}</text>'
        )
        pb.append(
            f'<rect x="{min(x0_b, xe):.1f}" y="{yy - 5.0:.1f}" width="{max(2.0, abs(xe - x0_b)):.1f}" height="13.0" rx="1.8" fill="{col}" fill-opacity="{"0.90" if sig else "0.55"}"/>'
        )
        pb.append(
            f'<text class="oc-val" x="868" y="{yy + 5:.1f}" text-anchor="end" font-size="10.5" font-weight="{"600" if sig else "400"}" fill="{col if sig else "#626a68"}" font-family="Geist Mono, monospace">{rv:+.2f}</text>'
        )

    pb.append(
        '<text x="736" y="392" text-anchor="middle" font-size="11.0" fill="#626a68">Correlation of SCN3B / SCN1B with spike width (r)</text>'
    )

    return f"""<svg viewBox="0 0 880 404" width="100%" role="img" aria-label="Mosaic developmental isoform switches in Human PVALB basket cells and identical spike-width correlations across fresh Day-0 and cultured slices">
  <rect x="0" y="0" width="880" height="404" fill="#ffffff"/>
  <text x="12" y="20" font-size="14.0" font-weight="600" fill="#111111">a  Selective subunit tuning, not uniform immaturity</text>
  <text x="456" y="20" font-size="14.0" font-weight="600" fill="#111111">b  Correlation holds in fresh Day-0 &amp; cultured slices</text>

  <text x="14" y="48" font-size="11.0" fill="#525957">Right (+): retains juvenile subunit · Left (−): hyper-mature in human</text>
  <text x="458" y="48" font-size="11.0" fill="#525957">Identical correlation in Day-0 surgical slices and 2–6 day slice culture</text>

  <line x1="440" y1="64" x2="440" y2="392" stroke="#e5e8e7" stroke-width="1"/>
  {"".join(pa)}
  {"".join(pb)}
</svg>"""
