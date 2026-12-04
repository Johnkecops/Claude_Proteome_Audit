# Structural Biology Bench

Backbone visualisation of proteins that still lack a full-length experimental
structure. Five targets were surveyed: titin, MUC16 (CA125), kolossin A
synthetase, Ebh giant adhesin and Piccolo. Four have solved fragments and are
rendered here. The fifth, kolossin A synthetase, has no structure in the PDB at
all, so it is represented by a gene-cluster schematic instead.

## Layout

    data/raw/          PDB files, not tracked, repopulated by extract_backbone.py
    data/processed/    one JSON backbone record per entry
    data/metadata.csv  entry level metadata
    scripts/           extraction, validation, rendering
    results/figures/   standalone HTML viewers and the NRPS schematic
    results/tables/    survey of the five targets
    docs/methods.md    what was done, and what it does not establish

## Reproduce

    python3 scripts/extract_backbone.py --fetch 1UJD 2DGJ 7SA9 6YGN
    python3 scripts/selfcheck.py
    python3 scripts/make_viewer.py data/processed/*.json
    python3 scripts/make_nrps_diagram.py

Requires Python 3.10 or later, standard library only. The first command needs
outbound HTTPS to files.rcsb.org. The remaining three run offline against the
committed records.

Open any file in `results/figures/` directly in a browser. Drag to rotate,
hover a residue to identify it in both entry and parent numbering.

## What is rendered

| Entry | Protein | Modelled | Parent range | Method |
|-------|---------|----------|--------------|--------|
| 1UJD | Piccolo PDZ domain | 117 | 766-869 | solution NMR |
| 2DGJ | Ebh adhesin fragment | 246 | 756-1003 | X-ray, 2.35 A |
| 7SA9 | MUC16 SEA5 domain | 122 | 12665-12857 | X-ray, 1.69 A |
| 6YGN | Titin kinase region | 549 | 30596-31144 | X-ray, 2.40 A |

Each is a small fraction of its parent chain. These are C-alpha traces, not
cartoons: no side chains, no ligands, no glycans, no surface. For anything
beyond orientation and fold, load the entry in Mol*, PyMOL or ChimeraX.

## Scope of the claim

The survey establishes that no full-length experimental structure exists for
these five proteins. It does not establish that no predicted model exists.
AlphaFold DB and other prediction archives were not systematically queried. See
`docs/methods.md` for the full list of limits, including the unverified items in
the kolossin schematic.

Computational results are hypotheses. Nothing here substitutes for experimental
structure determination.

## AI Assistance Disclaimer

This codebase was developed with the assistance of Claude Code. While the AI
provided code generation, debugging, and structural support, the human developer
maintains full responsibility for reviewing, testing, and maintaining all
content and functionality.
