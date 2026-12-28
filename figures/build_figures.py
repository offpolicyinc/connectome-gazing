"""Render all 33 standalone publication SVG figures across Findings 01–09 from precomputed verified JSON summaries.

Requires only the Python standard library (zero external packages or multi-GB raw connectome downloads).

Run from the repository root:
    python3 figures/build_figures.py
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from fly_figures import (
    f3_fig1_hero_html,
    f3_fig2_transfer_and_local_html,
    f3_fig3_pam04_html,
    f3_fig4_controls_html,
    f3_fig5_compartments_html,
    f4_fig1_hero_html,
    f4_fig2_blind_matching_html,
    f4_fig3_surface_and_macro_html,
    f4_fig4_census_html,
)
from fly_figures_05_06 import (
    f5_fig1_hero_html,
    f5_fig2_neuropil_and_gt_html,
    f5_fig3_thresholds_and_types_html,
    f6_fig1_hero_html,
    f6_fig2_roster_and_joints_html,
    f6_fig3_spatial_intermingling_html,
)
from human_figures import (
    f6_scn_fig1_hero_html,
    f6_scn_fig2_controls_and_ttypes_html,
    f6_scn_fig3_cohorts_and_specificity_html,
    f6_scn_fig4_mosaic_and_prep_html,
)
from mouse_figures import (
    c2_fig1_hero_html,
    c2_fig2_compartments_and_pyr_html,
    c2_fig3_inh_two_brains_html,
    c2_fig4_controls_and_subcols_html,
    fig1_hero_html,
    fig2_presynaptic_html,
    fig3_receiving_classes_html,
    fig4_holdout_controls_html,
)
from organelle_figures import (
    f3_mito_fig1_hero_html,
    f3_mito_fig2_spine_mediation_html,
    f3_mito_fig3_controls_html,
    f4_pol_fig1_hero_html,
    f4_pol_fig2_subtypes_and_axons_html,
    f4_pol_fig3_caliber_and_tandem_html,
)

FIG_DIR = Path(__file__).resolve().parent
DATA_DIR = FIG_DIR / "data"
REPO_ROOT = FIG_DIR.parent

STANDALONE_SVG_STYLE = """<style>
  text { font-family: -apple-system, BlinkMacSystemFont, "Inter", "Helvetica Neue", Arial, sans-serif; }
  .oc-mono { font-family: "JetBrains Mono", "SFMono-Regular", Menlo, Consolas, monospace; }
</style>"""


def extract_standalone_svg(figure_html: str) -> str:
    """Extract the <svg>...</svg> element from an HTML <figure> block and attach standalone XML + font defaults."""
    m = re.search(r"(<svg\b[^>]*>)(.*?)(</svg>)", figure_html, flags=re.DOTALL)
    if not m:
        raise ValueError("No <svg> element found in figure HTML output.")
    open_tag, body, close_tag = m.group(1), m.group(2), m.group(3)
    if "xmlns=" not in open_tag:
        open_tag = open_tag[:-1] + ' xmlns="http://www.w3.org/2000/svg">'
    # Replace CSS variables used inside the web post with clean print-ready light-theme hex values
    replacements = {
        "var(--fg, #141413)": "#141413",
        "var(--fg)": "#141413",
        "var(--muted, #6a6863)": "#6a6863",
        "var(--muted)": "#6a6863",
        "var(--faint, #9e9b94)": "#9e9b94",
        "var(--faint)": "#9e9b94",
        "var(--rule, #e4e1d8)": "#e4e1d8",
        "var(--rule)": "#e4e1d8",
        "var(--card, #faf9f6)": "#faf9f6",
        "var(--card)": "#faf9f6",
        "var(--bg, #ffffff)": "#ffffff",
        "var(--bg)": "#ffffff",
    }
    svg = f"{open_tag}\n{STANDALONE_SVG_STYLE}\n{body}\n{close_tag}\n"
    for old, new in replacements.items():
        svg = svg.replace(old, new)
    return svg


def main() -> None:
    """Render all 33 publication SVG figures into figures/svg/ (or --out-dir)."""
    parser = argparse.ArgumentParser(description="Render all 33 standalone publication SVG figures.")
    parser.add_argument("--out-dir", type=Path, default=FIG_DIR / "svg", help="Output directory for standalone .svg files.")
    args = parser.parse_args()

    c1_pdata = json.loads((DATA_DIR / "finding01_mouse_it_et.json").read_text(encoding="utf-8"))
    c2_data = json.loads((DATA_DIR / "finding02_mouse_sst_taper.json").read_text(encoding="utf-8"))
    org_human = json.loads((DATA_DIR / "findings_mouse_organelles_and_human.json").read_text(encoding="utf-8"))
    fly34 = json.loads((DATA_DIR / "findings03_04_drosophila.json").read_text(encoding="utf-8"))
    fly56 = json.loads((DATA_DIR / "findings05_06_drosophila.json").read_text(encoding="utf-8"))

    rep_f02 = json.loads(
        (REPO_ROOT / "findings/02-mouse-l5-et-interneuron-scaling/holdout_report.json").read_text(encoding="utf-8")
    )
    rep_f05 = json.loads(
        (REPO_ROOT / "findings/05-mouse-sst-distal-dendrite-tapering/holdout_report.json").read_text(encoding="utf-8")
    )
    ext_f05 = json.loads(
        (REPO_ROOT / "findings/05-mouse-sst-distal-dendrite-tapering/external_report.json").read_text(encoding="utf-8")
    )

    f_scn = org_human["finding06_human_scn3b"]
    f_pol = org_human["finding04_mito_polarity"]
    f_mito = org_human["finding03_bouton_mito"]
    f_mb = fly34["finding3_mb"]
    f_odor = fly34["finding4_odor"]
    f_diode = fly56["finding5_diode"]
    f_clamp = fly56["finding6_clamp"]

    specs: list[tuple[str, str]] = [
        # Finding 01: Human PVALB SCN3B / SCN1B
        ("finding01_fig1_hero.svg", f6_scn_fig1_hero_html(f_scn)),
        ("finding01_fig2_controls_and_ttypes.svg", f6_scn_fig2_controls_and_ttypes_html(f_scn)),
        ("finding01_fig3_cohorts_and_specificity.svg", f6_scn_fig3_cohorts_and_specificity_html(f_scn)),
        ("finding01_fig4_mosaic_and_prep.svg", f6_scn_fig4_mosaic_and_prep_html(f_scn)),
        # Finding 02: Mouse L5-ET vs IT interneuron scaling
        ("finding02_fig1_hero.svg", fig1_hero_html(c1_pdata)),
        ("finding02_fig2_presynaptic.svg", fig2_presynaptic_html(c1_pdata)),
        ("finding02_fig3_receiving_classes.svg", fig3_receiving_classes_html(c1_pdata, rep_f02)),
        ("finding02_fig4_controls.svg", fig4_holdout_controls_html(c1_pdata, rep_f02)),
        # Finding 03: Mouse interneuron mitochondrial size polarity
        ("finding03_fig1_hero.svg", f4_pol_fig1_hero_html(f_pol)),
        ("finding03_fig2_subtypes_and_axons.svg", f4_pol_fig2_subtypes_and_axons_html(f_pol)),
        ("finding03_fig3_caliber_and_tandem.svg", f4_pol_fig3_caliber_and_tandem_html(f_pol)),
        # Finding 04: Mouse bouton mitochondria spine vs shaft scaling
        ("finding04_fig1_hero.svg", f3_mito_fig1_hero_html(f_mito)),
        ("finding04_fig2_spine_mediation.svg", f3_mito_fig2_spine_mediation_html(f_mito)),
        ("finding04_fig3_controls.svg", f3_mito_fig3_controls_html(f_mito)),
        # Finding 05: Mouse SST distal dendrite tapering
        ("finding05_fig1_hero.svg", c2_fig1_hero_html(c2_data, rep_f05, ext_f05)),
        ("finding05_fig2_compartments_and_pyr.svg", c2_fig2_compartments_and_pyr_html(c2_data, ext_f05)),
        ("finding05_fig3_inh_two_brains.svg", c2_fig3_inh_two_brains_html(c2_data, ext_f05)),
        ("finding05_fig4_controls_and_subcols.svg", c2_fig4_controls_and_subcols_html(rep_f05)),
        # Finding 06: Fly Mushroom Body concentric food-to-social rings
        ("finding06_fig1_hero.svg", f3_fig1_hero_html(f_mb)),
        ("finding06_fig2_transfer_and_local.svg", f3_fig2_transfer_and_local_html(f_mb)),
        ("finding06_fig3_pam04.svg", f3_fig3_pam04_html(f_mb)),
        ("finding06_fig4_controls.svg", f3_fig4_controls_html(f_mb)),
        ("finding06_fig5_compartments.svg", f3_fig5_compartments_html(f_mb)),
        # Finding 07: Fly twin olfactory interneuron T-bar tiling
        ("finding07_fig1_hero.svg", f4_fig1_hero_html(f_odor)),
        ("finding07_fig2_blind_matching.svg", f4_fig2_blind_matching_html(f_odor)),
        ("finding07_fig3_surface_and_macro.svg", f4_fig3_surface_and_macro_html(f_odor)),
        ("finding07_fig4_census.svg", f4_fig4_census_html(f_odor)),
        # Finding 08: Fly sensory GABA vs feedforward glutamate split
        ("finding08_fig1_hero.svg", f5_fig1_hero_html(f_diode)),
        ("finding08_fig2_neuropil_and_gt.svg", f5_fig2_neuropil_and_gt_html(f_diode)),
        ("finding08_fig3_thresholds_and_types.svg", f5_fig3_thresholds_and_types_html(f_diode)),
        # Finding 09: Fly gnathal GABA descending joint clamp
        ("finding09_fig1_hero.svg", f6_fig1_hero_html(f_clamp)),
        ("finding09_fig2_roster_and_joints.svg", f6_fig2_roster_and_joints_html(f_clamp)),
        ("finding09_fig3_spatial_intermingling.svg", f6_fig3_spatial_intermingling_html(f_clamp)),
    ]

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for filename, html_block in specs:
        svg_text = extract_standalone_svg(html_block)
        (args.out_dir / filename).write_text(svg_text, encoding="utf-8")

    print(f"Rendered {len(specs)} standalone SVG figures into {args.out_dir}")


if __name__ == "__main__":
    main()
