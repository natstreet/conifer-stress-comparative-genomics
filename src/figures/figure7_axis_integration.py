#!/usr/bin/env python3
"""
Figure 7 producer — conservation-divergence axis conceptual synthesis (van Zalen et al.).

NOT part of the public reproducibility chain: Figure 7 is a conceptual schematic, not a
data-driven plot. This script exists so the figure can be *tweaked* reproducibly (re-run,
get PNG + PDF + SVG). It is kept OUT of the public git repo by design.

The SVG was originally hand-authored (as raw SVG markup); this script
reconstructs it as a parameterised template. The four numeric annotations are READ from the
committed result TSVs at run time (no hard-coded results), so the figure stays consistent with
the analysis; a missing result file or row is an error (no fallback values).

Annotated values:
  - The four numbers (dN/dS gradient ends, XP-EHH/iHS sweep OR, shared-duplication OR) are read
    from results/integration/*.tsv at run time — see _read_annotated_values().
  - WHITING_* was previously "OR 2.18" but the repeated-adaptation OVERLAP STATISTIC WAS
    CUT from the paper during the 2026-07 rebuild. Whiting et al. 2024 now appears only as
    a QUALITATIVE background match (central, broadly-expressed positions), with no OR. It has
    no committed statistic, so it stays a qualitative literal, matching Discussion + caption.

Usage:  python figure7_axis_integration.py          # writes Figure7.{svg,png,pdf} beside script
        python figure7_axis_integration.py --outdir /path/to/dir
"""
import argparse, os, subprocess
import pandas as pd

# ---- Annotated values: READ from committed pipeline outputs at run time -----------------
# Per the no-hard-coded-values rule, the four numeric annotations are read from the pipeline outputs at
# run time; a missing file or row is an error (no fallback values).
_REPO  = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # repo root (script lives in src/figures/)
_INTEG = os.path.join(_REPO, "results", "integration")
_S6    = os.path.join(_REPO, "manuscript", "supplementary", "Supplementary_Table_S7_dNdS_YN00.xlsx")
# Whiting deep-time co-option: the paper reports NO overlap OR (statistic removed in rebuild).
# Keep qualitative to match the current text. Do NOT restore a number.
WHITING_ANNOT   = "Whiting climate-adaptation match, qualitative"
WHITING_CALLOUT = "Whiting et al. 2024"


def _read_annotated_values():
    """Read the numeric annotations (2 dp): median dN/dS of the conserved and not co-expressed categories (exact medians
    over the Table S7 pair set - testable 1:1 pairs, dS in (0,5), dN/dS < 10 - checked against the 3-dp Table S7 values),
    the XP-EHH+iHS both-signals ORs for the not co-expressed and cold-specific categories, and the shared-SD ORs of the SD x
    category Fisher tests (conserved, not co-expressed; both species).
    Raises if a source file or row is missing or the medians disagree with Table S7."""
    t = pd.read_excel(_S6, header=2)
    med = dict(zip(t["Co-expression category"], t["Median dN/dS"]))
    yn = pd.read_csv(os.path.join(_INTEG, "cross_species_dnds_yn00.tsv"), sep="\t")
    yn = yn[yn.dNdS.notna() & (yn.dS > 0) & (yn.dS < 5) & (yn.dNdS < 10)]
    bb = pd.read_csv(os.path.join(_INTEG, "integration_backbone_1to1.tsv"), sep="\t")[["pa_gene", "ps_gene", "coex_category"]]
    tp = pd.read_csv(os.path.join(_INTEG, "universes", "testable_pairs_1to1.tsv"), sep="\t")[["pa_gene", "ps_gene"]]
    d = bb.merge(tp, on=["pa_gene", "ps_gene"]).merge(yn, on=["pa_gene", "ps_gene"])
    exact = d.groupby("coex_category").dNdS.median()
    for cat, lab in (("conserved", "Conserved"), ("not_coex", "Not co-expressed")):
        if lab not in med or abs(round(exact[cat], 3) - float(med[lab])) > 1e-9:
            raise SystemExit(f"Figure 7: median dN/dS of {cat} ({exact.get(cat)}) disagrees with Table S7 ({med.get(lab)})")
    s = pd.read_csv(os.path.join(_INTEG, "selection_category_enrichment.tsv"), sep="\t")
    both = s[s["signal"].str.contains("both signals", na=False)]
    sw = both[both["category"] == "cold_specific"]; nc = both[both["category"] == "not_coex"]
    # shared duplication from the SD x category tests (not from Model A, whose SD terms fail proportional odds)
    fs = pd.read_csv(os.path.join(_INTEG, "sd_category_fisher.tsv"), sep="\t")
    fp = pd.read_csv(os.path.join(_INTEG, "pine_sd_category_fisher.tsv"), sep="\t")
    sdv = {}
    for key, tab, cat in (("SD_CONS_SP", fs, "conserved"), ("SD_NC_SP", fs, "not_coex"),
                          ("SD_CONS_PI", fp, "conserved"), ("SD_NC_PI", fp, "not_coex")):
        r = tab[(tab["sd_class"] == "shared_SD") & (tab["coex_category"] == cat)]
        if len(r) != 1:
            raise SystemExit(f"Figure 7: shared_SD x {cat} row missing")
        sdv[key] = f"{float(r['OR'].iloc[0]):.2f}"
    if len(sw) != 1 or len(nc) != 1:
        raise SystemExit("Figure 7: a source row is missing (selection both-signals cold_specific / not_coex)")
    return {"DNDS_LOW": f"{exact['conserved']:.2f}", "DNDS_HIGH": f"{exact['not_coex']:.2f}",
            "SWEEP_OR": f"{float(sw['OR'].iloc[0]):.2f}", "SWEEP_OR_NC": f"{float(nc['OR'].iloc[0]):.2f}", **sdv}
# -----------------------------------------------------------------------------------------

SVG_TEMPLATE = r"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 812" font-family="Arial, Helvetica, sans-serif">
  <defs>
    <linearGradient id="axisgrad" x1="0" y1="0" x2="1" y2="0">
      <stop offset="0" stop-color="#1f7a8c"/><stop offset="0.5" stop-color="#8f9e91"/><stop offset="1" stop-color="#c46b3d"/>
    </linearGradient>
    <marker id="arr" markerWidth="9" markerHeight="9" refX="7" refY="4.5" orient="auto"><path d="M0,0 L9,4.5 L0,9 z" fill="#5f6b6d"/></marker>
    <marker id="arrT" markerWidth="11" markerHeight="11" refX="9" refY="5.5" orient="auto"><path d="M0,0 L11,5.5 L0,11 z" fill="#3b4446"/></marker>
    <marker id="arrup" markerWidth="10" markerHeight="10" refX="5" refY="1.5" orient="auto"><path d="M0,9 L5,1 L10,9 z" fill="#6b7679"/></marker>
  </defs>

  <!-- ===== Two data types: one defines the axis, one maps onto it ===== -->
  <rect x="120" y="18" width="410" height="66" rx="8" fill="#eef4f4" stroke="#bcd0d0"/>
  <text x="325" y="42" text-anchor="middle" font-size="15.5" font-weight="bold" fill="#1f5d68">Comparative co-expression</text>
  <text x="325" y="61" text-anchor="middle" font-size="12" fill="#42525a">co-expressologs across four stress comparisons</text>
  <text x="325" y="77" text-anchor="middle" font-size="12" font-style="italic" fill="#42525a">defines the conserved → divergent axis</text>

  <rect x="670" y="18" width="410" height="66" rx="8" fill="#f6efe9" stroke="#d8c0ac"/>
  <text x="875" y="42" text-anchor="middle" font-size="15.5" font-weight="bold" fill="#9a4f29">Molecular evolution &amp; selection</text>
  <text x="875" y="61" text-anchor="middle" font-size="12" fill="#5a4a40">dN/dS · selection scans (XP-EHH, iHS) · duplication</text>
  <text x="875" y="77" text-anchor="middle" font-size="12" font-style="italic" fill="#5a4a40">maps adaptation onto that axis</text>

  <path d="M325,84 C325,110 600,112 600,140" fill="none" stroke="#9aa6a0" stroke-width="1.6" marker-end="url(#arr)"/>
  <path d="M875,84 C875,110 600,112 600,140" fill="none" stroke="#9aa6a0" stroke-width="1.6" marker-end="url(#arr)"/>
  <text x="600" y="104" text-anchor="middle" font-size="12" font-style="italic" fill="#6b7679">one organising axis</text>

  <!-- ===== Network morph: hub (core) -> peripheral (divergent) ===== -->
  <g stroke="#1f7a8c" stroke-width="1.4">
    <line x1="235" y1="188" x2="190" y2="158"/><line x1="235" y1="188" x2="285" y2="158"/><line x1="235" y1="188" x2="298" y2="188"/>
    <line x1="235" y1="188" x2="278" y2="222"/><line x1="235" y1="188" x2="192" y2="222"/><line x1="235" y1="188" x2="174" y2="188"/><line x1="235" y1="188" x2="235" y2="148"/>
  </g>
  <g fill="#1f7a8c"><circle cx="235" cy="188" r="12"/><circle cx="190" cy="158" r="5"/><circle cx="285" cy="158" r="5"/><circle cx="298" cy="188" r="5"/><circle cx="278" cy="222" r="5"/><circle cx="192" cy="222" r="5"/><circle cx="174" cy="188" r="5"/><circle cx="235" cy="148" r="5"/></g>
  <g stroke="#8f9e91" stroke-width="1.2"><line x1="600" y1="188" x2="565" y2="166"/><line x1="600" y1="188" x2="638" y2="172"/><line x1="600" y1="188" x2="612" y2="218"/></g>
  <g fill="#8f9e91"><circle cx="600" cy="188" r="8"/><circle cx="565" cy="166" r="5"/><circle cx="638" cy="172" r="5"/><circle cx="612" cy="218" r="5"/><circle cx="560" cy="202" r="5"/></g>
  <g fill="#c46b3d"><circle cx="930" cy="160" r="5"/><circle cx="980" cy="176" r="5"/><circle cx="945" cy="204" r="5"/><circle cx="996" cy="202" r="5"/><circle cx="912" cy="194" r="5"/><circle cx="965" cy="150" r="5"/></g>
  <line x1="930" y1="160" x2="965" y2="150" stroke="#c46b3d" stroke-width="1.1"/>
  <text x="235" y="256" text-anchor="middle" font-size="12" fill="#1f5d68">higher network degree</text>
  <text x="954" y="256" text-anchor="middle" font-size="12" fill="#9a4f29">lower network degree</text>

  <!-- ===== The axis ===== -->
  <text x="115" y="290" font-size="16.5" font-weight="bold" fill="#1f5d68">CONSERVED CORE</text>
  <text x="1085" y="290" text-anchor="end" font-size="16.5" font-weight="bold" fill="#9a4f29">DIVERGENT</text>
  <rect x="110" y="300" width="980" height="25" rx="12" fill="url(#axisgrad)"/>
  <text x="600" y="317" text-anchor="middle" font-size="12" font-weight="bold" fill="#ffffff">co-expression conservation axis</text>
  <g font-size="11.5" fill="#3b4446" text-anchor="middle">
    <line x1="175" y1="325" x2="175" y2="338" stroke="#7d8a8c"/><text x="175" y="353" font-weight="bold">breadth 4</text><text x="175" y="368" fill="#6b7679">all contexts</text>
    <line x1="385" y1="325" x2="385" y2="338" stroke="#7d8a8c"/><text x="385" y="353" font-weight="bold">3</text>
    <line x1="595" y1="325" x2="595" y2="338" stroke="#7d8a8c"/><text x="595" y="353" font-weight="bold">2</text>
    <line x1="805" y1="325" x2="805" y2="338" stroke="#7d8a8c"/><text x="805" y="353" font-weight="bold">1</text>
    <line x1="1015" y1="325" x2="1015" y2="338" stroke="#7d8a8c"/><text x="1015" y="353" font-weight="bold">breadth 0</text><text x="1015" y="368" fill="#6b7679">none conserved</text>
  </g>
  <text x="600" y="388" text-anchor="middle" font-size="10.5" font-style="italic" fill="#6b7679">breadth = number of stress–tissue contexts (0–4) retaining a conserved co-expressolog</text>

  <!-- ===== Coding constraint gradient ===== -->
  <text x="120" y="418" font-size="12.5" font-weight="bold" fill="#2b2b2b">Coding constraint</text>
  <line x1="300" y1="414" x2="1015" y2="414" stroke="#9aa6a0" stroke-width="1.4" marker-end="url(#arr)"/>
  <text x="305" y="406" font-size="11.5" fill="#1f5d68">median dN/dS {DNDS_LOW} (conserved category)</text>
  <text x="1015" y="406" font-size="11.5" text-anchor="end" fill="#9a4f29">{DNDS_HIGH} (not co-expressed category)</text>

  <!-- ===== Adaptation maps onto the axis (the key integration) ===== -->
  <text x="120" y="442" font-size="12.5" font-weight="bold" fill="#2b2b2b">Adaptation maps onto the axis</text>
  <circle cx="175" cy="462" r="4" fill="#1f7a8c"/>
  <text x="192" y="466" font-size="11.5" fill="#1f5d68">deep-time, repeatedly co-opted (expected here from {WHITING_CALLOUT})</text>
  <circle cx="595" cy="484" r="4" fill="#c46b3d"/>
  <text x="612" y="488" font-size="11.5" fill="#9a4f29">recent within-species sweeps: not co-expressed and cold-specific (XP-EHH + iHS, OR {SWEEP_OR_NC} and {SWEEP_OR})</text>

  <!-- ===== Timescale of the two adaptation modes ===== -->
  <line x1="150" y1="512" x2="1000" y2="512" stroke="#3b4446" stroke-width="2" marker-end="url(#arrT)"/>
  <text x="150" y="504" font-size="12" font-weight="bold" fill="#1f5d68">Deep evolutionary time</text>
  <text x="150" y="528" font-size="11" fill="#42525a">across plants · pre-speciation</text>
  <text x="1018" y="508" font-size="12" font-weight="bold" fill="#9a4f29">Recent</text>
  <text x="1018" y="526" font-size="11" fill="#5a4a40">within-species · local adaptation</text>
  <text x="575" y="504" text-anchor="middle" font-size="10.5" font-style="italic" fill="#8a9598">timescale of the selection signatures: conceptual ordering, not a dated chronology</text>

  <!-- ===== Structural variation feeds the axis ===== -->
  <rect x="110" y="548" width="540" height="90" rx="8" fill="#f7f3ee" stroke="#d8c0ac"/>
  <text x="130" y="569" font-size="13" font-weight="bold" fill="#8a5a34">Structural variation feeds the axis (a source, not a separate end)</text>
  <text x="130" y="590" font-size="12" fill="#42525a">Shared segmental duplicates are over-represented in the conserved</text>
  <text x="130" y="608" font-size="12" fill="#42525a">category (OR {SD_CONS_SP} / {SD_CONS_PI}); duplicate copies diverge in regulation</text>
  <text x="130" y="626" font-size="12" fill="#42525a">as they age.</text>

  <!-- ===== Banner ===== -->
  <text x="600" y="666" text-anchor="middle" font-size="13" font-weight="bold" fill="#2b2b2b">Where does adaptation reside? Deep co-option is expected at the conserved core; recent selection is enriched toward the divergent end, in not co-expressed and cold-specific genes.</text>

  <!-- ===== Callouts ===== -->
  <rect x="110" y="682" width="370" height="82" rx="8" fill="#eef4f4" stroke="#bcd0d0"/>
  <text x="130" y="703" font-size="13" font-weight="bold" fill="#1f5d68">Conserved core</text>
  <text x="130" y="723" font-size="11.5" fill="#42525a">Lower dN/dS and higher network degree; deep-time repeated</text>
  <text x="130" y="740" font-size="11.5" fill="#42525a">recruitment for climate adaptation expected here from</text>
  <text x="130" y="757" font-size="11.5" fill="#42525a">studies in other plants ({WHITING_CALLOUT}).</text>

  <rect x="688" y="682" width="402" height="82" rx="8" fill="#f6efe9" stroke="#d8c0ac"/>
  <text x="708" y="703" font-size="13" font-weight="bold" fill="#9a4f29">Periphery</text>
  <text x="708" y="723" font-size="11.5" fill="#5a4a40">Lower network degree and less conserved co-regulation;</text>
  <text x="708" y="740" font-size="11.5" fill="#5a4a40">in Norway spruce enriched for recent selection signals</text>
  <text x="708" y="757" font-size="11.5" fill="#5a4a40">(XP-EHH + iHS; not co-expressed OR {SWEEP_OR_NC}, cold-specific OR {SWEEP_OR}).</text>
</svg>
"""

def build_svg(vals):
    return SVG_TEMPLATE.format(
        DNDS_LOW=vals["DNDS_LOW"], DNDS_HIGH=vals["DNDS_HIGH"], SWEEP_OR=vals["SWEEP_OR"], SWEEP_OR_NC=vals["SWEEP_OR_NC"],
        SD_CONS_SP=vals["SD_CONS_SP"], SD_CONS_PI=vals["SD_CONS_PI"], SD_NC_SP=vals["SD_NC_SP"], SD_NC_PI=vals["SD_NC_PI"], WHITING_ANNOT=WHITING_ANNOT,
        WHITING_CALLOUT=WHITING_CALLOUT,
    )

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=os.path.join(_REPO, "results", "final_figures"))
    ap.add_argument("--stem", default="Figure7")
    ap.add_argument("--width", type=int, default=2205, help="PNG width in px (aspect preserved)")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    vals = _read_annotated_values()
    print("annotated values (read from results/integration):", vals)
    svg = build_svg(vals)
    svg_path = os.path.join(args.outdir, args.stem + ".svg")
    with open(svg_path, "w") as fh:
        fh.write(svg)
    print("wrote", svg_path)
    import cairosvg
    pdf_path = os.path.join(args.outdir, args.stem + ".pdf")
    png_stem = os.path.join(args.outdir, args.stem)
    # Render the PDF first: the U+2192 arrow ("conserved -> divergent") is a real glyph in the PDF.
    # Rasterising the SVG directly with cairosvg drops that glyph as tofu, so render the PNG FROM
    # THE PDF with poppler (pdftocairo), preserving the SVG's native aspect ratio.
    cairosvg.svg2pdf(bytestring=svg.encode(), write_to=pdf_path)
    print("wrote", pdf_path)
    subprocess.run(["pdftocairo", "-png", "-scale-to-x", str(args.width), "-scale-to-y", "-1",
                    "-singlefile", pdf_path, png_stem], check=True)
    print("wrote", png_stem + ".png")

if __name__ == "__main__":
    main()
