#!/usr/bin/env python3
"""place_pdf_pages.py - place vector PDF pages onto a base page without rasterising them.

Used by assemble_figures.R (save_fig_vec) to build multi-panel figures as vector PDFs. Python, not R, because no
R package installed here can place a PDF page into another PDF as vector (pdftools and qpdf only render, merge or split).

Usage: place_pdf_pages.py BASE.pdf OUT.pdf PLACEMENTS.tsv
  BASE.pdf        one-page PDF at the final page size (panel letters drawn by R; may be otherwise blank)
  PLACEMENTS.tsv  tab-separated, header: pdf  scale  tx  ty   (points; tx, ty = lower-left corner on the base page)
Each component's first page is moved to its own origin, scaled by `scale` and translated to (tx, ty).
"""
import csv
import sys

from pypdf import PdfReader, PdfWriter, Transformation


def main(base_pdf, out_pdf, placements_tsv):
    base = PdfReader(base_pdf).pages[0]
    with open(placements_tsv, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        sys.exit("no placements")
    for r in rows:
        page = PdfReader(r["pdf"]).pages[0]
        left, bottom = float(page.mediabox.left), float(page.mediabox.bottom)
        s = float(r["scale"])
        t = Transformation().translate(-left, -bottom).scale(s, s).translate(float(r["tx"]), float(r["ty"]))
        base.merge_transformed_page(page, t)
    w = PdfWriter()
    w.add_page(base)
    with open(out_pdf, "wb") as fh:
        w.write(fh)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
