# data/raw

PDB coordinate files, one per entry, fetched from RCSB.

Not tracked by git (see .gitignore). Repopulate with:

    python3 scripts/extract_backbone.py --fetch 1UJD 2DGJ 7SA9 6YGN

Requires outbound HTTPS to files.rcsb.org. Neither shell used in the
originating session had it, so data/processed was written from values
read through a browser session instead. See docs/methods.md.
