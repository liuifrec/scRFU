# ALFU design history

This early proposal led to the experimental [paired B-cell module](alfu.md). It uses externally called lineages and descriptive paired-chain profiles. Functional validation and lineage-tree inference remain open.

BCR repertoires contain lineage evolution information through somatic
hypermutation, class switching, heavy/light pairing, and transcriptional
B-cell states. A future ALFU framework could connect antibody sequence lineage
features with AnnData-based single-cell immune profiling.

## Why RFU Cannot Simply Be Reused

RFU is TCR-specific and trained or defined around TCR sequence embeddings and an
RFU atlas. BCR biology has different sequence constraints, lineage structures,
and metadata requirements. Reusing the RFU atlas directly for BCR analysis would
not be scientifically appropriate without a separate method and validation.

## Possible Future ALFU Components

- Heavy-chain CDR3.
- Light-chain pairing.
- V/J usage.
- SHM burden.
- Isotype.
- Clonotype or lineage tree.
- B-cell transcriptional state.
- Memory, plasma, or naive state.
