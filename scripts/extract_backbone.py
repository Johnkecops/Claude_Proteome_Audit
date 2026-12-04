#!/usr/bin/env python3
"""
Module: extract_backbone
Purpose: Parse a PDB entry into a compact C-alpha backbone record used by the viewer.
Author: Dr. Arli Aditya Parikesit
Date: 2026
Parameters:
    --fetch ID [ID ...]  download entries from RCSB into data/raw before parsing
    --chain CHAIN        chain identifier to extract (default A)
    --outdir DIR         destination for JSON records (default data/processed)
References:
    - Berman HM et al. The Protein Data Bank. Nucleic Acids Res 2000;28:235-242.
      doi:10.1093/nar/28.1.235
    - wwPDB. PDB File Format Contents Guide v3.3.
"""
import argparse
import json
import os
import sys
import urllib.request

RCSB = "https://files.rcsb.org/view/{}.pdb"

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "MSE": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T",
    "TRP": "W", "TYR": "Y", "VAL": "V",
}


def fetch(pdb_id, rawdir):
    """Download one entry to rawdir. Returns the local path."""
    path = os.path.join(rawdir, pdb_id.upper() + ".pdb")
    if not os.path.exists(path):
        os.makedirs(rawdir, exist_ok=True)
        urllib.request.urlretrieve(RCSB.format(pdb_id.upper()), path)
    return path


def segments(resnums):
    """Collapse a sorted residue list into contiguous [start, end] spans."""
    out = []
    start = prev = resnums[0]
    for n in resnums[1:]:
        if n != prev + 1:
            out.append([start, prev])
            start = n
        prev = n
    out.append([start, prev])
    return out


def parse(path, chain="A"):
    """Extract C-alpha coordinates and secondary structure for one chain.

    Only the first model is read, so an NMR ensemble yields model 1.
    Alternate locations other than A are discarded.
    """
    ca, resnums, seq = [], [], []
    helices, strands = [], []
    meta = {"title": [], "method": None, "resolution": None, "dbref": []}

    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            tag = line[:6]
            if tag == "ENDMDL":
                break
            if tag == "TITLE ":
                meta["title"].append(line[10:].strip())
            elif tag == "EXPDTA":
                meta["method"] = line[10:].strip()
            elif line.startswith("REMARK   2 RESOLUTION"):
                meta["resolution"] = line[22:].strip()
            elif tag == "DBREF ":
                meta["dbref"].append(line[5:].strip())
            elif tag == "HELIX " and line[19] == chain:
                helices.append([int(line[21:25]), int(line[33:37])])
            elif tag == "SHEET " and line[21] == chain:
                strands.append([int(line[22:26]), int(line[33:37])])
            elif tag in ("ATOM  ", "HETATM"):
                if line[12:16].strip() != "CA" or line[21] != chain:
                    continue
                if line[16] not in (" ", "A"):
                    continue
                aa = THREE_TO_ONE.get(line[17:20])
                if aa is None:
                    continue
                ca.append([round(float(line[30 + 8 * i:38 + 8 * i]), 1) for i in range(3)])
                resnums.append(int(line[22:26]))
                seq.append(aa)

    if not ca:
        raise ValueError("no C-alpha atoms found for chain {} in {}".format(chain, path))

    return {
        "pdb_id": os.path.basename(path)[:4].upper(),
        "chain": chain,
        "title": " ".join(meta["title"]),
        "method": meta["method"],
        "resolution": meta["resolution"],
        "dbref": meta["dbref"],
        "n_ca": len(ca),
        "resnum_segments": segments(resnums),
        "sequence": "".join(seq),
        "helices": helices,
        "strands": strands,
        "ca_xyz": ";".join(",".join(str(v) for v in p) for p in ca),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("ids", nargs="*", help="PDB identifiers already present in data/raw")
    ap.add_argument("--fetch", nargs="+", default=[], help="download these entries first")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--rawdir", default="data/raw")
    ap.add_argument("--outdir", default="data/processed")
    args = ap.parse_args()

    ids = args.fetch + args.ids
    if not ids:
        ap.error("give at least one PDB identifier")
    os.makedirs(args.outdir, exist_ok=True)

    for pdb_id in ids:
        path = (fetch(pdb_id, args.rawdir) if pdb_id in args.fetch
                else os.path.join(args.rawdir, pdb_id.upper() + ".pdb"))
        rec = parse(path, args.chain)
        dest = os.path.join(args.outdir, rec["pdb_id"] + ".json")
        with open(dest, "w", encoding="utf-8") as fh:
            json.dump(rec, fh, indent=1)
        print("{}: {} CA, {} helices, {} strands -> {}".format(
            rec["pdb_id"], rec["n_ca"], len(rec["helices"]), len(rec["strands"]), dest),
            file=sys.stderr)


if __name__ == "__main__":
    main()
