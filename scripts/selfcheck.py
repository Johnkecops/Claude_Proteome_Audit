#!/usr/bin/env python3
"""
Module: selfcheck
Purpose: Assert every processed record is internally consistent before it is rendered.
Author: Dr. Arli Aditya Parikesit
Date: 2026
Usage:
    python3 scripts/selfcheck.py data/processed/*.json
Checks:
    - C-alpha count equals the sequence length and the summed residue segments
    - every coordinate triple parses as three floats
    - every HELIX and SHEET range lies inside the modelled residue numbering
"""
import glob
import json
import sys


def check(path):
    with open(path, encoding="utf-8") as fh:
        rec = json.load(fh)

    pts = [p.split(",") for p in rec["ca_xyz"].split(";")]
    assert all(len(p) == 3 for p in pts), "{}: malformed coordinate triple".format(path)
    for p in pts:
        [float(v) for v in p]

    span = sum(b - a + 1 for a, b in rec["resnum_segments"])
    assert len(pts) == rec["n_ca"] == len(rec["sequence"]) == span, (
        "{}: count mismatch, {} coords, n_ca {}, seq {}, segments {}".format(
            path, len(pts), rec["n_ca"], len(rec["sequence"]), span))

    modelled = set()
    for a, b in rec["resnum_segments"]:
        modelled.update(range(a, b + 1))
    lo, hi = min(modelled), max(modelled)
    for label in ("helices", "strands"):
        for a, b in rec[label]:
            assert a <= b, "{}: inverted {} range {}-{}".format(path, label, a, b)
            assert lo <= a and b <= hi, (
                "{}: {} range {}-{} outside modelled {}-{}".format(path, label, a, b, lo, hi))

    print("ok  {}  {} CA  {}".format(rec["pdb_id"], rec["n_ca"], path))


if __name__ == "__main__":
    paths = sys.argv[1:] or sorted(glob.glob("data/processed/*.json"))
    if not paths:
        sys.exit("no records to check")
    for p in paths:
        check(p)
    print("all {} record(s) consistent".format(len(paths)))
