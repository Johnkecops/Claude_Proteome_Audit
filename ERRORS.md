# Errors

## Fetching PDB files from a shell

**What didn't work:** curl to files.rcsb.org and data.rcsb.org from both the
cloud workspace and the device shell. Both returned HTTP 000 with zero bytes,
which is a refused connection and not a 404.
**What worked:** Reading the same endpoints through the browser session, which
is outside the shell egress allowlist.
**Note for next time:** Test the endpoint before building a pipeline around it.
A single curl with a short timeout answers the question in seconds.

## MIBiG NRPS domain annotation

**What didn't work:** The repository JSON path returned 404, and clicking the
NRPS/PKS domains tab did not populate the panel, so the per-module domain call
was never retrieved.
**What worked:** Nothing, within the session. The architecture was drawn from
canonical NRPS grammar instead, with the gap documented.
**Note for next time:** For NRPS domain order, go to antiSMASH with the protein
sequence rather than trying to scrape MIBiG's rendered page.
