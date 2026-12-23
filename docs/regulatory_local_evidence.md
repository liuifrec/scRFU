# Selective local evidence and regulatory figures

Start with [Do both QTL layers match the same variant?](regulatory_figure_guide.md)
to explore one invented dataset through a network, a counting-unit comparison
and aligned locus tracks.

These are **experimental 0.5.0.dev0 development APIs**, not features of the
published v0.4.1 release. Install the reviewed checkout containing this code
non-editably before running its source examples:

```bash
python -m pip install '.[plotting]'
# Optional, only for Parquet input:
python -m pip install '.[parquet]'
python examples/regulatory_local_files.py --outdir /path/to/new-synthetic-review
```

The script is self-contained and also runs by absolute path from outside the
checkout, using the installed package. It generates entirely invented records,
not a mock call to an RFU backend. No QTL archive, biological data, assignment,
model fitting or private workstation path is needed. The existing
[three-unit overlap example](regulatory_triangulation.md)
remains the companion demonstration for distinguishing different-variant RFU
unions from same-variant support. The five-application gallery is unchanged.

## A selective reader is not a complete evidence resource

`tl.lookup_regulatory_evidence` validates and selects local records in bounded
batches. TSV/CSV and their gzip forms use pandas; Parquet requires optional
PyArrow. Memory scales with a parsed batch **plus retained output**. A dense
selection can still be large. This reader scans every row of each requested
file, rather than claiming indexed random access or Parquet predicate pushdown.
The source-specific Matos archive-verification and RfuWAS conversion routes
remain available for their particular formats.

```python
import scrfu

source = scrfu.tl.RegulatoryEvidenceSource(
    path="permitted-local-evidence.tsv.gz",
    layer="eqtl", format="tsv", genome_build="GRCh38",
    source="my-local-study", release="documented-release",
    allele_order="ref-alt",
    column_map={"phenotype_id": "gene", "slope": "beta"},
    # Optional, only when these fields have verified meanings:
    boolean_columns=("independent",),
    declared_coverage=None,  # unknown, not fabricated from selected rows
)
lookup = scrfu.tl.lookup_regulatory_evidence(
    [source], normalized_rfu_qtl, chunksize=100_000,
    allow_allele_reversal=False,
)
result = scrfu.tl.regulatory_triangulation(
    normalized_rfu_qtl, **lookup.as_triangulation_inputs()
)
overlap = scrfu.tl.regulatory_overlap_summary(result)
```

The example above assumes the caller already has a permitted local file and a
canonical RFU-QTL table. Alternatively provide a sequence such as
`["1:12345:A:G"]` with explicit `candidate_genome_build="GRCh38"`. Canonical
candidate DataFrames use their `variant_key` when available; retained coordinates
are checked for conflicts. Unresolved candidates are counted but cannot match.
One lookup operates on one explicitly declared build. No liftover is performed.

`column_map` maps source names to canonical names without guessing. Mapped `ref`
and `alt` already denote genomic REF/ALT. The required `allele_order` describes
only the alleles in a `CHROM:POS:first:second` coordinate identifier. `alt-ref`
reverses those ID fields; it **does not** infer the effect allele or flip beta.
Custom Matos IDs must first use the existing explicit adapter. Source/release/
context declarations supply defaults; row-level metadata remains present.

Empty strings are missing by default, while literal identifiers `NA` and `001`
are retained. Declare other missing tokens with `na_values`. Literal identifiers
and explicitly converted Boolean fields are retained in reserved
`lookup_input_*` columns before canonical normalization. Boolean conversion
requires explicitly named columns and accepts `true/false/1/0` or missing;
there is no automatic significance/conditional-status inference. These retained
metadata columns participate in downstream record identity, so records from
different raw representations need not share a content hash. Duplicates are
preserved by lookup and handled by triangulation's existing deduplication.

Every accessed row undergoes the common canonical validation, including
nonmatching rows. The delimited reader uses pandas’ Python parser to detect surplus fields across
chunk boundaries instead of silently truncating them. Parser warnings about
field loss become explicit errors. A malformed statistic or allele aborts with the file and batch
row range; it is not silently skipped to claim complete validation. Unresolved
identity and resolved nonmatches are counted in QC, without retaining all
unselected records in memory. Streaming SHA256 covers the complete source bytes;
optional `expected_sha256` verifies an expected checksum. The reader checks for
ordinary file changes during scanning. It does not authenticate a source's
scientific annotation or license.

`allow_allele_reversal=True` is explicit and retains original source orientation.
Candidate status distinguishes `found_exact` and `found_reversed`.
`as_triangulation_inputs()` carries this policy into triangulation rather than
silently restoring the latter's legacy reversal default. Passing a selected
table manually requires explicitly choosing triangulation's matching policy.

## Coverage, missingness and transport

`tl.RegulatoryLookupResult` contains:

| Field | Meaning |
|---|---|
| `tables` | Canonical selected tables by layer, in deterministic content order; duplicates retained |
| `coverage` | Requested paths, actual accessed files, checksum/bytes, format/build/schema, scanned/selected/unresolved/nonselected counts, declared coverage and validation scope |
| `qc` | Per-file selected, unresolved and resolved-nonselected counts; unavailable sources have unknown row counts |
| `candidates` | Unique resolved keys by requested layer; exact/reversed hits, not found in accessed files, or source unavailable; access completeness |
| `provenance` | Software/schema version, source audits, candidate/exclusion counts, matching policy and credible-set restrictions |

Files are processed in sorted absolute-path order; output rows are sorted by
canonical record content independently of chunk size. No row-number metadata is
added to change duplicate identities. The coverage record describes only paths
explicitly requested. `declared_coverage` is user-supplied JSON and is marked
`declared_not_verified`; `None` means `unknown`. No absent source partition is
invented or assumed to have been accessed. Missing files raise by default;
`missing_files="record"` records unavailable sources with unknown row counts.
An entirely unavailable layer is passed as `None` to triangulation. A partially
accessed layer retains `source_access_complete=False`.

**Not found is neither a negative QTL association nor proof that a variant was
tested.** The overlap summary retains the lookup audit in its triangulation
provenance; its counts describe selected evidence only. A supplied empty accessed
file, an unavailable file, an unresolved identity and an unsupplied layer are
different states.

Selective tables never establish full supplied credible-set membership.
Triangulation disables external-layer set-overlap calculations for them and
records `credible_set_scope="disabled_selective_lookup"` for that layer.
`credible_set_overlap` rejects attached selective tables. Obtain complete set
memberships separately; do not calculate denominators from selected high-PIP
members. Ordinary full-table analyses retain their prior behavior.

Export `lookup.provenance` as JSON alongside TSV tables. DataFrame attrs are a
convenience, not a durable provenance store. For reload, restore the corresponding
per-layer audit explicitly as
`input_metadata={"eqtl": {"regulatory_lookup": saved_audit["layers"]["eqtl"]}}`
and pass `allow_allele_reversal` explicitly. Keep source hashes and tables matched;
the API cannot recover metadata that a caller has stripped or independently
authenticate arbitrary edited exports. The example serializes nested table cells
as JSON, preserving compound structures without delimiter collisions.

## Locus preparation and separate track axes

```python
locus = scrfu.tl.prepare_regulatory_locus(
    rfu_qtl, eqtl=eqtl, caqtl=caqtl,
    genome_build="GRCh38", chromosome="1", start=1000, end=2000,
    rfu_label="RFU1", gene="GENE1", peak="PEAK1",
    measure="neg_log10_pvalue", zero_pvalue="raise",
)
import matplotlib.pyplot as plt
fig, axes = plt.subplots(len(locus.tracks), 1, sharex=True, layout="constrained")
for track, ax in zip(locus.tracks.track_id, axes, strict=True):
    scrfu.pl.regulatory_locus(locus, track=track, ax=ax)
fig.savefig("locus.svg")
```

Inputs can be complete permitted local tables or selected lookup tables with
their audits, but their coverage is not interchangeable. When using lookup
kwargs for locus preparation, pass its layer tables and `input_metadata`; omit
the triangulation-only `allow_allele_reversal` argument. Locus highlights always
require exact ordered keys. The synthetic example uses full **small** source
tables for background locus context and audits its candidate-only lookup
separately. It does not imply unselected variants were absent from a source.

Intervals are one-based inclusive. Explicit filters select build, chromosome,
interval, RFU/gene/peak/trait, source and context. Canonical validation covers all
supplied rows; coverage partitions unique rows into excluded build, unresolved,
outside locus, excluded filters and selected. Reference checks apply after the
declared filters, with exact type-preserving optional `reference_identity`
selection. Mixed/partial included RFU references fail; legacy absence remains
unverified. No publication-specific RFU reference correspondence is inferred.

`tl.RegulatoryLocusResult.points` retains raw statistics, `plot_value`,
`plot_status`, `zero_p_censored`, ordered keys and record IDs. Its `tracks`
separates layer, source, release, context and target; `coverage` preserves counts
and availability; `provenance` records filters, units, reference audit and source
metadata. Missing measures remain explicit without being drawn as zero.

`measure` accepts `neg_log10_pvalue` (calculated from supplied `pvalue`),
`supplied_neg_log10_pvalue` (a saved `neg_log10_pvalue` column), `beta`, `pip`,
or GWAS-only `odds_ratio`, or
a layer-to-measure mapping. Unspecified mapped layers use `neg_log10_pvalue`.
The explicit saved-log mode requires finite nonnegative values or missing and
does not reconstruct tiny p-values, infer thresholds or apply a zero-p floor.
Effects stay on the original outcome scales without allele reorientation;
do not share heterogeneous beta axes simply because positions align. PIPs are
supplied values, not a new fine-mapping analysis. GWAS OR remains an OR in a
locus plot; this is separate from triangulation's log-OR direction comparison.

Literal zero p-values raise by default. With `zero_pvalue="floor"`, supply a
finite `0 < pvalue_floor < 1`; only zeros use that display value and are marked
with triangles. Raw zero is retained, positive p-values are not clipped, and the
chosen floor is not a biological estimate. `zero_pvalue="exclude"` retains and
counts zero records without drawing them. State the policy in the figure legend.

`pl.regulatory_locus` draws one track and returns the supplied Axes; automatic
selection requires exactly one populated track. Every panel shares the prepared
x limits. Default ticks use whole bases and account for the width of genomic
coordinates at plot creation. Set the panel size first. With `sharex=True`,
only axes with visible x tick labels receive a default x caption. Custom ticks
and labels take precedence. Legend/highlight controls, colors and point rasterization are optional.
No automatic saving, showing, global Matplotlib settings, LD, recombination map,
credible-set inference or statistical test occurs.

For comparable measures, opt in to the same `ylim=(0, 8)` on each call. The
range must contain two finite increasing numbers. Default y limits remain
independent (PIP uses 0–1); heterogeneous effect scales are never shared
automatically. `variant_guides=["1:1234:A:G"]` adds neutral vertical lines at
caller-selected keys present anywhere in the prepared locus. Keys must be unique,
exact ordered strings. A guide is drawn on a track even when it lacks that key;
different allele keys at the same position share one line. It indicates position,
not evidence, LD or significance. Unknown keys are rejected.

Orange `highlight_shared` points mean the exact ordered key occurs in selected
RFU records and **at least one** selected external layer. They need not have both
eQTL and caQTL support. This is descriptive overlap, not a significance filter,
credible-set claim or colocalization result. Neither presentation option changes
the prepared points or denominators.

## Overlap with explicit counting units

```python
display = scrfu.tl.prepare_regulatory_overlap_plot(
    overlap, level="variant_rfu", view="exclusive",
)
fig, ax = plt.subplots(figsize=(7, 3.5), layout="constrained")
scrfu.pl.regulatory_overlap(display, ax=ax)
display.counts.to_csv("plotted-counts.tsv", sep="\t", index=False)
```

`pl.regulatory_overlap` also accepts a `RegulatoryOverlapSummary` directly.
Choose `level="variant"`, `"variant_rfu"`, `"rfu"` or `"all"`. The last option
aligns the three units on one Axes. Call
`scrfu.pl.regulatory_overlap(overlap, level="all", normalize=True)` for
fractions, or omit `normalize` for counts on a shared scale up to the largest
denominator. Labels retain both the numerator and the full denominator.
In the prepared comparison, `counts` stacks the original unit tables and
`provenance["denominator"]` maps each level to its denominator.
N/A identifies an inapplicable category with no corresponding table row.
Unsupplied layers, unknown conditional status and undefined fractions at
zero denominator have distinct labels and no bars.

The default `exclusive` view is a
partition: eQTL only, caQTL only, both at the same variant, and neither observed.
At RFU level an additional category identifies both layers **only at different
variants**. An RFU with some same-variant support belongs to the same-variant
category even if it also has associations elsewhere. The complete RFU denominator
includes RFUs with unresolved variants; variant denominators contain resolved keys.
Neither observed is not a negative association test.

`view="marginal"` displays overlapping eQTL, caQTL and GWAS counts;
`view="high_pip"` displays the supplied PIP threshold, while
`view="conditional"` uses the explicitly named Boolean source field from summary
preparation. These views are not additive partitions or independent validation.
Unknown/unsupplied values are labeled rather than drawn as zero. Normalized
fractions use the unchanged complete denominator; a zero denominator remains
undefined. `RegulatoryOverlapPlot.counts` is the exact drawing table and its
`provenance` preserves the original summary policy, coverage and exclusions.

Exact ordered matching is inherited from the summary by default. A summary
prepared with `include_reversed=True` is labeled accordingly and includes separate
exact/reversed pair totals in the caption; plotting never changes that policy.
The axes show the counting unit, denominator, unresolved RFU records and unsupplied
layers. No significance cutoff or biological claim is added by drawing.

## Supplied variant-to-target networks

```python
network = scrfu.tl.prepare_regulatory_network(
    result, rfu_labels=["my_RFU"], max_variants=8, max_nodes=60,
)
fig, ax = plt.subplots(figsize=(9, 4.5), layout="constrained")
scrfu.pl.regulatory_network(network, ax=ax)
```

Nodes use distinct namespaces: build-qualified ordered variants,
reference-qualified RFUs, and source/release/context-qualified genes, peaks and
traits. Every edge is an actual supplied variant-to-target association record.
An external record matching multiple RFUs appears once as an association edge;
its matched RFU record IDs are retained. There are no gene-to-peak, gene-to-RFU,
causal mediation, lineage or sequence-distance edges. Node size is constant and
color denotes entity type, not significance or abundance.

`tl.RegulatoryNetworkResult.nodes` and `.edges` are the **complete graph within
the declared result scope**: supplied RFU associations and exact-matched external
records. Unmatched external records are not reconstructed; reversed pairs are
explicitly excluded and counted. RFUs with unresolved variants remain isolated
nodes. `display_nodes` and `display_edges` are separate bounded views. Optional
RFU/key filters and the first eight lexicographic build/ordered keys affect only
display. `max_nodes` raises rather than dropping a selected variant's edges.
All selection settings, full/display counts and triangulation audit are retained.
The deterministic layout uses Matplotlib only, without a graph dependency.
Repeated links to the same target type share a Matplotlib line collection.
Use `len(network.display_edges)` to count displayed association records,
including records with coincident endpoints. Labels use offsets in points
to clear node markers. Allow more space for long labels or filter the display.

The terms reference-qualified and source-qualified refer to **identifier
namespaces**, not statistical significance, a qualification threshold or validated
function. `pl.regulatory_network(network, scope_labels=True, ax=ax)` labels the
genome build, RFU reference ID, and external source/release/context explicitly.
Wholly reference-unannotated RFUs are labeled unverified. Compact labels remain
the default; neither label mode changes nodes, edges or display selection.

## Executable notebook

The {download}`output-free notebook <../examples/regulatory_qtl.ipynb>` shows
preparation, lookup, triangulation, overlap, locus and network calls explicitly.
Copy it and {download}`its export helper <../examples/regulatory_local_files.py>`
to the same new directory outside the checkout. Use the same environment in which
the reviewed package is installed:

```bash
python -m pip install nbformat nbclient ipykernel
python -m ipykernel install --user --name scrfu-regulatory --display-name "scRFU regulatory"
cd /path/to/copied-notebook-directory
python - <<'PYNOTEBOOK'
from pathlib import Path
import nbformat
from nbclient import NotebookClient
notebook = nbformat.read("regulatory_qtl.ipynb", as_version=4)
NotebookClient(notebook, kernel_name="scrfu-regulatory", timeout=300,
               resources={"metadata": {"path": str(Path.cwd())}}).execute()
nbformat.write(notebook, "regulatory_qtl.executed.ipynb")
PYNOTEBOOK
```

The default output directory is `synthetic_regulatory_qtl` under that directory;
set `SCRFU_REGULATORY_OUTPUT` to an empty destination to change it. The script
rejects nonempty outputs and accidental source-package imports. Keep the committed
notebook output-free; executed review files stay in the chosen local destination.
No private paths, external backend, restricted data or upstream model assets are
needed. The optional notebook tools are not runtime dependencies.

## Reproducibility and limitations

The runnable example exports PDF/SVG and 300-dpi PNG for locus/overlap/network views,
input/selected/summary/point/node/edge tables, display subsets and audits, and a SHA256 manifest
with actual software versions and settings. Synthetic expectations are
independently enumerated: 25 RFU variants, 9 eQTL and 7 caQTL matches, 3 shared
variants, 16 deduplicated pairs, 6 eQTL-only, 4 caQTL-only and 12 neither-observed
variants. GWAS is unsupplied. These are fixture properties, not manuscript or
biological findings.

See `benchmarks/REGULATORY_LOOKUP.md` in the source checkout for reproducible
full-versus-batched measurements. Both modes checksum, parse and validate all
accessed rows. There is no promise of faster execution for every format; the
measured benefit is bounded peak memory for sparse selection. Complete-source
QC counts are aggregate; obtaining every rejected source row requires a separate
full export. No online service, indexed database, automatic significance filter,
archive download or generic reference-mapping engine is included.

## Additional counting-unit and display-control fixture

The separate {download}`regulatory_counting_units.py <../examples/regulatory_counting_units.py>`
example adds a deliberately different set of invented records. Keep
`regulatory_local_files.py` beside it when copying outside the checkout:

```bash
python /path/to/copied/examples/regulatory_counting_units.py --outdir /path/to/new-unit-review
```

One variant belongs to two RFUs. `split_R` has eQTL and caQTL support exclusively
at different variants, whereas `shared_R` and `shared_S` have both at the same
variant. The resolved `no_hit_R` and unresolved `unresolved_R` remain distinguishable
in the complete tables. A requested but unavailable GWAS file has unknown scanned
rows and no fabricated empty negative-association table.

| Unit | Complete denominator | eQTL only | caQTL only | Same-variant both | Different-variant union only | Neither observed |
|---|---:|---:|---:|---:|---:|---:|
| Resolved genomic variants | 4 | 1 | 1 | 1 | not applicable | 1 |
| Resolved variant–RFU associations | 5 | 1 | 1 | 2 | not applicable | 1 |
| RFUs, including unresolved | 5 | 0 | 0 | 2 | 1 | 2 |

Duplicate evidence records and multiple targets yield 10 deduplicated pairwise
matches but do not inflate unique units. The RFU neither-observed category
contains one resolved no-hit RFU and one unresolved RFU; it is not evidence of
absence. The example independently checks these counts, retains lookup coverage
through `as_triangulation_inputs()`, and exports the exact plotted tables plus
hashes and audits. Its additional locus view demonstrates explicit shared
negative-log-p limits and a caller-selected positional guide. Its network view
shows all 11 actual association edges with explicit identifier-scope labels.
PDF, SVG and PNG outputs supplement the original example without replacing its
figures or expectations.
