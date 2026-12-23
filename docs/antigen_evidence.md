# Exact Antigen Evidence

`scrfu.tl.annotate_vdjdb()` matches receptor or RFU-result rows to a loaded
`VDJdbReference`. It returns a long evidence table: one query input row by one
reference record. The function never modifies or expands the original RFU
result table. Expansion is isolated in the evidence table and validated against
the expected sequence-to-row reconstruction.

Supported exact modes are:

- `cdr3`: normalized amino-acid CDR3 equality, tier `cdr3_exact`;
- `cdr3_v`: CDR3 plus V-gene equality under the requested V mode, tier
  `cdr3_v_exact`;
- `paired_exact`: exact paired CDR3 information, and paired V when present in
  both inputs, tier `paired_exact`.

Chain-compatible records are required. `chain="TRB"` is the default. Match
tiers describe database matching evidence, not certainty of antigen
specificity. Distance or motif similarity is not labelled exact evidence.

The long output preserves `unique_sequence_id`, `input_row_id`, `cell_id`,
`source_row_id`, RFU assignment fields when present, the query and matched
receptor fields, `reference_row_id`, antigen/MHC/evidence fields, evidence tier,
reference release, and SHA256. Multiple epitopes, MHC alleles, publications, or
database records for one sequence remain separate rows.

`summarize_vdjdb_evidence()` provides derived per-sequence and per-input-row
tables. It reports evidence-record and distinct-epitope counts, maximum score,
observed tiers, and an ambiguity flag. A dominant epitope is populated only
when exactly one distinct epitope is present. The long evidence table remains
authoritative.

`summarize_antigen_context()` joins independent metadata through an explicit,
unique cell identifier. It reports sequence prevalence across samples,
RFU-antigen recurrence across samples/donors, phenotype abundance, evidence
tiers, ambiguity, and join QC. These are descriptive summaries; cells are not
treated as independent biological replicates and no clinical association is
inferred.

## Offline workflow

`examples/vdjdb_antigen_evidence.py` accepts RFU per-sequence results, optional
per-row results and metadata, a local reference, explicit release/checksum, and
all matching/coherence/null policies. It writes reference QC, authoritative
long matches, sequence/row summaries, RFU and global coherence, grouping
baselines, a permutation summary (and optionally values), context tables,
generic figures, and a checksummed run manifest. The workflow has no network
path and never modifies the reference.

```bash
python examples/vdjdb_antigen_evidence.py \
  --rfu-sequences results/rfu_results_per_sequence.tsv.gz \
  --vdjdb /path/to/pinned-vdjdb.tsv.gz \
  --vdjdb-release EXPLICIT_RELEASE_LABEL \
  --expected-sha256 EXPECTED_SHA256 \
  --outdir results/vdjdb_evidence
```

## Preserve the annotation's V-gene policy

Pass the same keyword-only `v_gene_mode` to `annotate_vdjdb`,
`summarize_vdjdb_evidence` and `summarize_antigen_context`. The unchanged default,
`"strip_allele"`, removes only a terminal allele suffix. For literal allele-aware
matching, use `"exact"` consistently:

```python
evidence = scrfu.tl.annotate_vdjdb(
    receptors, reference, match_mode="cdr3_v", v_gene_mode="exact"
)
summary = scrfu.tl.summarize_vdjdb_evidence(
    receptors, evidence, v_gene_mode="exact"
)
context = scrfu.tl.summarize_antigen_context(
    receptors, evidence, sample_key="sample", v_gene_mode="exact"
)
```

Annotation records the V policy in `evidence.attrs["vdjdb_v_gene_mode"]`.
Summaries reject a conflicting known policy instead of silently returning an
unmatched row. DataFrame attributes may be lost through CSV export, merges or
other transformations; preserve the policy in the analysis manifest and pass it
explicitly when reloading evidence. No policy is inferred from missing metadata.
The offline example transports its declared policy through all summaries.

This development correction repairs exact-allele evidence whose row/context
summary formerly rebuilt identifiers with allele stripping even though the
sequence-level evidence was present. It changes no default matching rule, input
record, antigen definition or qualification threshold. A database match is
annotation evidence; it does not verify patient HLA compatibility or binding.


For `paired_exact`, summaries reconstruct the declared paired CDR3 and optional
paired-V matching keys. Annotation also records `vdjdb_match_mode` and
`vdjdb_paired_v_gene_used` in DataFrame attributes. A paired V call participates
only when supplied on both input sides; its absence on one entire side does not
invent allele information. If it participates, missing paired-V calls do not
match each other. Missing paired CDR3s never establish paired evidence. All query
rows remain in the summary denominator with unmatched status as appropriate.

Keep the complete long evidence schema when serializing. For nonempty serialized
paired evidence, the summaries validate its preserved query/matched paired fields
and match identifiers; inconsistent or incomplete matching evidence raises an
error. Optional paired-V participation can be recovered from those complete
positive records without constructing an unsupported chain pair. Empty evidence
contains no supported match, irrespective of an unavailable serialized policy.
This also repairs a previous paired-summary key error and pandas missing-value
joins that could incorrectly match two missing paired fields. These corrections
do not call clones or infer a lineage.

For empty in-memory evidence, retained matching-mode metadata now also preserves
the corresponding `match_query_id` namespace (for example `cdr3_v`). Previously
an empty table fell back to `cdr3` identifiers because it contained no mode rows.
This is an intentional identifier correction; counts, denominators and dtypes
are unchanged. An empty serialized table without preserved policy metadata
cannot recover that namespace and establishes no positive annotation evidence.
