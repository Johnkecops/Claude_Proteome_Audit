# Methods

## Question

Which proteins still lack a trustworthy full-length three-dimensional structure,
and what does the experimental record actually contain for each one? Five
candidates were surveyed: titin, MUC16, kolossin A synthetase, Ebh giant
adhesin and Piccolo. Each is either far longer than current single-chain
prediction limits, largely disordered, or both.

## Survey

Entries were located in RCSB PDB through two routes. The first was an attribute
query on
`rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession`
against the parent UniProt accession, which returns every entry carrying that
cross-reference. The second was a full-text query, used when no accession
mapping was expected. A control query was run in the same call whenever a
search returned nothing, so that an empty result could be separated from a
broken query. Results are in `results/tables/target_survey.csv`.

For each target the entry with the largest modelled fragment was selected.

## Coordinate extraction

`scripts/extract_backbone.py` reads a PDB-format file and emits one JSON record
per entry. It keeps the first model only, so an NMR ensemble yields model 1. It
keeps one chain, discards alternate locations other than A, and keeps only
residues whose three-letter code maps to a standard amino acid, with MSE folded
to methionine. Secondary structure is read verbatim from the entry's HELIX and
SHEET records rather than recomputed with DSSP, so the assignment is the
depositor's. Residue numbering is stored as contiguous spans, which makes
unmodelled stretches explicit rather than silently closing the gap.

Neither shell available during the originating session could reach
files.rcsb.org, so the records in `data/processed` were written from values read
through a browser session against the same endpoints. The script path is
nevertheless the reproducible one: with network access,

    python3 scripts/extract_backbone.py --fetch 1UJD 2DGJ 7SA9 6YGN

regenerates the records from the deposited files. Any discrepancy against the
committed records should be treated as the committed records being wrong.

## Validation

`scripts/selfcheck.py` asserts, for every record, that the C-alpha count equals
the sequence length and equals the summed residue spans, that every coordinate
triple parses, and that no HELIX or SHEET range falls outside the modelled
residue numbering. Run it before rendering.

## Rendering

`scripts/make_viewer.py` turns a record into a standalone HTML page with a
rotatable C-alpha trace: beta strand in teal, alpha helix in coral, loop in
grey, chain breaks dashed, depth cueing by alpha. Hovering a residue reports its
position in both the entry's numbering and the parent protein's, using the
`uniprot_offset` field derived from the DBREF record.

This is a backbone trace. There are no side chains, no ligands, no glycans and
no molecular surface. For MUC16 in particular the absence of glycans understates
the molecule considerably, since the O-linked glycan shell is a large part of
what a mucin physically is.

`scripts/make_nrps_diagram.py` draws the module layout of a linear NRPS assembly
line. For kolossin A synthetase the domain strings are the canonical NRPS
grammar, not a per-module call from an annotation tool. See the caveats below.

## Known limits

1. Kolossin A synthetase has no structure in the PDB, so there is nothing to
   render. The diagram is a schematic of gene-cluster architecture, not a
   structural model.
2. The kolossin diagram omits the epimerase domains implied by the alternating
   D and L residues of the product, and the formylation domain reported in the
   literature, because their module positions were not verified. Running
   antiSMASH on the PLU_RS13235 protein sequence would settle the domain order,
   the tailoring domain positions and the adenylation domain specificities.
3. Parent chain lengths are recorded only where a source was checked. The
   Piccolo value of 5142 residues comes from GeneCards and was not re-verified
   against UniProt. Lengths for MUC16, titin and Ebh are left null rather than
   asserted from memory.
4. Domain boundaries quoted for 6YGN, splitting it into an N-terminal beta
   sandwich, a kinase and a C-terminal beta sandwich, are read from the fold and
   not taken from the deposited file.
5. Only chain A was extracted in every case. Where the asymmetric unit holds a
   second copy, it was not compared.
6. AlphaFold DB and other prediction archives were not systematically queried.
   The claim made here is the narrow one: no full-length experimental structure
   exists. It is not a claim that no predicted model exists.
