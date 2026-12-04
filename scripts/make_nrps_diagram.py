#!/usr/bin/env python3
"""
Module: make_nrps_diagram
Purpose: Draw the module layout of a linear NRPS assembly line as a standalone SVG.
Author: Dr. Arli Aditya Parikesit
Date: 2026
Parameters:
    --modules N   number of consecutive modules (default 15, kolossin A synthetase)
    --out PATH    destination SVG
Caveat:
    Domain strings are the canonical NRPS grammar (initiation A-PCP, elongation
    C-A-PCP, terminal TE), not a per-module call from an annotation tool. Known
    tailoring domains of kolossin A synthetase are omitted because their module
    positions were not verified. Run antiSMASH on the protein sequence for the
    real domain order.
References:
    - Bode HB et al. Structure elucidation and activity of kolossin A, the
      D-/L-pentadecapeptide product of a giant nonribosomal peptide synthetase.
      Angew Chem Int Ed Engl 2015. PMID:26118790
    - MIBiG BGC0001641, kolossin biosynthetic gene cluster,
      Photorhabdus laumondii subsp. laumondii TTO1.
"""
import argparse

W, BW, BH, GAP, COLS = 680, 105, 56, 16, 5
TEAL = ("#E1F5EE", "#0F6E56", "#085041")
GRAY = ("#F1EFE8", "#5F5E5A", "#444441")


def box(x, y, title, sub, fill, stroke, text):
    cx = x + BW / 2
    return (
        '<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="8" fill="{f}" '
        'stroke="{s}" stroke-width="0.5"/>'
        '<text x="{cx}" y="{t1}" text-anchor="middle" dominant-baseline="central" '
        'font-size="14" font-weight="500" fill="{tc}">{title}</text>'
        '<text x="{cx}" y="{t2}" text-anchor="middle" dominant-baseline="central" '
        'font-size="12" fill="{sc}">{sub}</text>'
    ).format(x=x, y=y, w=BW, h=BH, f=fill, s=stroke, cx=cx,
             t1=y + 20, t2=y + 38, tc=text, sc=stroke, title=title, sub=sub)


def build(n):
    rows = (n + COLS - 1) // COLS
    height = 40 + rows * 100 + 44
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="100%" '
           'viewBox="0 0 {} {}" role="img" font-family="system-ui,sans-serif">'.format(W, height),
           '<title>Module layout of a {}-module nonribosomal peptide synthetase</title>'.format(n),
           '<desc>Consecutive NRPS modules in one polypeptide, wrapped left to right. '
           'Module 1 initiates, the last module carries the thioesterase.</desc>']
    for i in range(n):
        r, c = divmod(i, COLS)
        x, y = 45 + c * (BW + GAP), 40 + r * 100
        if i == 0:
            sub, pal = "A-PCP", TEAL
        elif i == n - 1:
            sub, pal = "C-A-PCP-TE", TEAL
        else:
            sub, pal = "C-A-PCP", GRAY
        out.append(box(x, y, "Module {}".format(i + 1), sub, *pal))
        if c < COLS - 1 and i < n - 1:
            out.append('<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#888780" '
                       'stroke-width="1"/>'.format(x + BW + 4, y + BH / 2,
                                                   x + BW + GAP - 4, y + BH / 2))
    base = 40 + rows * 100
    out.append('<text x="45" y="{}" font-size="12" fill="#5F5E5A">Teal: initiation and '
               'termination. Gray: elongation. C condensation, A adenylation, '
               'PCP carrier, TE thioesterase.</text>'.format(base + 8))
    out.append('<text x="45" y="{}" font-size="12" fill="#5F5E5A">Rows wrap left to right; '
               'all modules lie in one continuous polypeptide.</text>'.format(base + 28))
    out.append('</svg>')
    return "\n".join(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--modules", type=int, default=15)
    ap.add_argument("--out", default="results/figures/kolossin_nrps_architecture.svg")
    a = ap.parse_args()
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write(build(a.modules))
    print("wrote", a.out)
