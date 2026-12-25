# Dataset-independent visualization

The five V(D)J views below are **unreleased 0.5 development APIs**. They consume
saved observations and RFU assignments. They never assign RFUs, infer primary
chains, compute embeddings, call clones or fit sequence distances. Existing
`scrfu.pl` functions retain their Axes contracts. The
[composition notes](publication_figures.md) document added controls and the
intentional missing-to-zero correction in two older heatmap paths.

The published v0.4.1 does not include these additions. Start with a new checkout
of publicly reachable development `main`, then record the commit you install:

```bash
git clone https://github.com/liuifrec/scRFU.git scRFU-dev
cd scRFU-dev
git checkout main
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[plotting]'
git rev-parse HEAD
python -c 'import scrfu; print(scrfu.__version__, scrfu.__file__)'
```

On Windows use `.venv\Scripts\Activate.ps1`. For a reviewed local modification,
install that checkout instead; its unpushed commit is not a public installation
ref. `main` can change, so record the exact source revision alongside the package version.
See [version-specific citation guidance](versioning.md). Matplotlib remains the
only plotting-extra dependency; importing `scrfu` and preparing tables works
without it. Scanpy, Scirpy, MuData, Dandelion, NetworkX and Logomaker are not
required for canonical-table plots.

Every `scrfu.pl` function accepts `ax=None`, creates or draws on a Matplotlib
Axes, and returns that Axes. It does not save or call `show()`. Save the composed
figure explicitly. Input tables and objects remain unchanged.

## From scratch: synthetic gallery

The runnable example is `examples/vdj_plotting.py` in this source checkout. It creates twelve invented cells, short
mock receptor strings, deliberately specified mock RFUs and invented coordinates.
It runs no biological embedding or RFU model. No participant data are used.

```bash
python examples/vdj_plotting.py --outdir /tmp/scrfu-synthetic-gallery
```

![Six plots of entirely synthetic observations: invented coordinates, complete V usage, V–J ribbons, CDR3 lengths, identity–RFU membership and paired identity presence.](images/synthetic_vdj_gallery.svg)

For a complete route from saved tutorial assignments to composable figures,
quantitative tables and a provenance manifest, use
[the saved-assignment example](saved_assignment_plots.md).

A small canonical example can also be constructed directly:

```python
import pandas as pd
import matplotlib.pyplot as plt
import scrfu

rows = pd.DataFrame({
    "cell_id": ["invented_a", "invented_b", "invented_c"],
    "chain": ["TRB"] * 3,
    "cdr3aa": ["CAAF", "CAAF", "CGGAF"],
    "v_call": ["TRBV1", "TRBV1", "TRBV2"],
    "j_call": ["TRBJ1-1"] * 3,
    "rfu_label": ["mock_A"] * 3,  # deliberately specified, not inferred
    "donor": ["invented_subject"] * 3,
    "visit": ["before", "after", "after"],
})
prepared = scrfu.tl.prepare_receptor_plot_data(rows, unit="cell")
fig, axes = plt.subplots(1, 3, figsize=(12, 3.5), layout="constrained")
scrfu.pl.rfu_vj_usage(prepared, groupby="rfu_label", ax=axes[0])
scrfu.pl.rfu_cdr3_spectratype(prepared, ax=axes[1])
scrfu.pl.rfu_membership_network(prepared, ax=axes[2])
fig.savefig("my_synthetic_composition.svg")  # explicit caller action
```

## Inputs, identifiers and units

`tl.prepare_receptor_plot_data()` is the common preparation entry point. The
plot-specific preparers return typed results containing counts, denominators
and audits. Preparation parameters on plotting functions apply to raw input;
when passing a prepared result, change its preparation explicitly instead.
The prepared result is authoritative; a contradictory `unit` raises. Inspect
its tables and audit before drawing. Each public plot also accepts raw
input under the default single-TRB policy. Use prepared input for other loci,
read weighting, primary-chain flags, or explicit metadata joins.

| Policy | Meaning |
| --- | --- |
| `unit="cell"` (default) | One selected receptor record per unique cell; ambiguous repeated cells raise. |
| `unit="receptor"` | One exact tuple of `identity_cols` per plotted group (and per donor/visit for longitudinal views). The same identity in two groups contributes once to each. |
| `unit="read"` | Sum a supplied `read_count_col`; finite nonnegative integer counts and unique `record_id_col` are required. Row multiplicity and UMI counts are never inferred to be reads. |
| `chain="TRB"` (default) | Select that locus explicitly. `chain=None` retains all rows of an already selected table, including tables without a chain field. |
| `productive_only=False` | No implicit productivity assumption. Enable explicitly when source productivity is available. |
| `multi_chain="error"` | Repeated cell IDs after locus/productivity selection raise, including duplicated copies of the same record. |
| `multi_chain="primary"` | `primary_col` must mark exactly one retained source receptor per represented cell. No primary chain is inferred. |
| `multi_chain="all"` | Retain all chains in receptor/read modes only. Include locus in `identity_cols` when pooling loci. |
| `qualified_only=False` | No automatic score threshold. To use saved qualification, specify `qualified_only=True` and the saved boolean `qualification_col`. |

IDs are joined exactly, without positional matching or string coercion. Barcode
reuse across samples must first be resolved with explicit composite cell IDs.
Missing/blank IDs, duplicate record IDs, empty selections and invalid weights
raise diagnostics. Cell metadata must cover every receptor cell. Receptor-level
columns take precedence; only additional metadata columns are joined.

```python
# Native AnnData or MuData with saved scRFU chain-aligned assignments:
prepared = scrfu.tl.prepare_receptor_plot_data(
    mdata, airr_mod="airr", airr_key="airr", assignment_key="scrfu",
    chain="TRB", multi_chain="primary", primary_col="saved_primary",
    qualified_only=True, qualification_col="threshold_pass",
)
# saved_primary must already exist on source AIRR records; it is not computed.
# Use multi_chain="all", unit="receptor", identity_cols=[...] to retain all chains.

# Explicitly selected receptor fields already in adata.obs:
prepared = scrfu.tl.prepare_receptor_plot_data(adata, airr_key=None)

# A generic AIRR DataFrame uses explicit aliases; retain literal calls yourself:
canonical = airr_table.rename(columns={"locus": "chain", "junction_aa": "cdr3aa"})
prepared = scrfu.tl.prepare_receptor_plot_data(canonical, chain="TRB")
```

Native AIRR preparation reuses scRFU's canonical adapter and saved-schema
validation, then restores literal V/J and sequence fields. It verifies chain
index and locus alignment. It never broadcasts an `.obs` RFU summary onto
multiple AIRR chains. Existing `AdapterResult` inputs are also accepted; any
normalization previously performed by that adapter remains the caller's
responsibility. MuData requires its optional package; Awkward is required only
for native jagged AIRR storage. Neither is a new core requirement.

## Existing embedding: `pl.rfu_umap`

```python
ax = scrfu.pl.rfu_umap(adata, basis="X_umap", color="cell_type")
ax = scrfu.pl.rfu_umap(adata, color="rfu_label", highlight=["chosen_rfu"])
# For MuData choose the RNA modality explicitly, e.g. modality="rna".
# For arrays pass coordinates=xy, cell_ids=ids, metadata=metadata.
# For an indexed coordinate DataFrame its index supplies the IDs.
```

The preparer `tl.prepare_rfu_embedding()` preserves existing finite 2-D
coordinates and coordinate order. Metadata are reindexed by exact identifiers;
extra cells raise, and missing metadata raises unless
`allow_missing_metadata=True` explicitly preserves missing categories. No
expression matrix is accessed. Qualification colors require a saved boolean
`qualification_col`; optional `eligible_col` distinguishes ineligible cells.
`display_cells` and `highlight` affect drawing only. An enriched display is not
an abundance denominator. Use complete source tables for all quantitative plots.
For comparable panels, set identical limits explicitly on the returned axes.

### Comparable categorical colors

Categorical coloring is the default, including numeric RFU IDs. Default colors
are now resolved from the **full prepared metadata domain before** `display_cells`
or `highlight` selection. This intentionally corrects the former behavior in
which subset/highlight categories could receive different colors. The shared
palette helper and defaults of other V(D)J plots are unchanged.

`category_order` declares an ordered schema. It must contain every full-input
category exactly once, including the explicit `"Missing"` category if required.
Unused nonmissing, nonblank entries are allowed: they reserve their positions in
the palette but do not appear in a legend until displayed. Omitted observed
categories, duplicate/missing entries and ambiguous typed identifiers raise.
Identifiers are matched without stringification; `1` and `"1"` remain distinct.
A literal `"Missing"` category alongside null categories still raises a collision.

Legends follow schema order and include only displayed/highlighted categories.
Highlights must have cells in the selected display. Existing explicit `palette`
and `labels` mappings retain their meanings; a highlight-only palette need cover
only its highlights. Across **independently prepared datasets**, defaults alone
cannot guarantee global colors: share a complete `category_order` schema or,
preferably, an explicit palette. Unused schema entries count toward palette size.

### Saved continuous metadata

Opt in explicitly; saved scores are not calibrated probabilities or independently
validated biological confidence:

```python
from matplotlib.colors import Normalize
import matplotlib.pyplot as plt

# shared_limits must be declared from the intended complete comparison population.
shared_norm = Normalize(vmin=-2, vmax=4)
fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
for ax, prepared in zip(axes, [prepared_a, prepared_b]):
    cax = ax.inset_axes([1.03, 0, 0.04, 1])
    scrfu.pl.rfu_umap(
        prepared, color="saved_score", color_mode="continuous", cmap="cividis",
        norm=shared_norm, cax=cax, colorbar_label="Saved score (source units)", ax=ax,
    )
```

With no supplied scale, finite limits come from the full input before display
selection. A constant value `c` gets a nonsingular range with padding
`max(abs(c)*0.01, 0.5)` on each side (bounded by finite float limits). All-missing
inputs require explicit finite increasing limits or a fully bounded `Normalize`;
no empirical range is invented. Alternatively supply `vmin`/`vmax` (not together
with `norm`). Any unspecified bound is filled from the full finite input.
Explicit limits must be finite and strictly increasing.

A Matplotlib colormap name/object and compatible `Normalize` subclass are
accepted. Normalization objects and colormaps are copied to protect caller state.
Unspecified normalization bounds are completed from the full input. The norm
must map every finite source value to a finite unmasked color value; for example,
`LogNorm` cannot hide nonpositive source values. `colorbar=False` omits the bar.
`cax` must be a distinct Axes in the same figure and requires `colorbar=True`.
The plot function always returns the plot Axes.

Nullable real numeric columns are supported. Null/NaN scores retain their
coordinates and use `missing_color` (neutral gray by default), with a missing-score
legend when such cells are displayed. No score sorting occurs. Strings (including
numeric strings), booleans, complex values and either infinity raise, even outside
the displayed subset. Highlights, categorical palette/label/order mappings and
qualification/eligibility mode are incompatible with continuous mode. Saved
qualification remains categorical and is never inferred from a score.

### Figure composition and rasterized points

`legend_loc`, `legend_bbox_to_anchor`, `legend_ncols` and `legend_fontsize` expose
Matplotlib legend placement. Columns must be a positive integer, numeric font
sizes positive/finite, and anchors two or four finite coordinates. Named locations
and font sizes follow Matplotlib validation. A useful outside-legend recipe is
`legend_loc="upper left", legend_bbox_to_anchor=(1.02, 1), legend_fontsize=8` in a
figure using `layout="constrained"`. Unused categories are not added to its legend.

`rasterized=True` applies to every scatter layer, including highlight backgrounds
and missing-score cells. Text, axes, legends and colorbar labels remain vector in
PDF/SVG. It does not downsample, estimate density, change quantitative tables or
change global Matplotlib settings. The caller explicitly chooses export DPI.

The source example `examples/umap_composition.py` exports a four-panel PDF/SVG/PNG,
the complete synthetic coordinates/metadata, settings and a hashed manifest. It
requires the reviewed source checkout and a non-editable installed plotting extra;
it rejects accidental source imports and can run from outside the checkout:

```bash
# After the development checkout/environment instructions above:
SCRFU_SOURCE="$PWD"
python -m pip install '.[plotting]'
cd /tmp
python "$SCRFU_SOURCE/examples/umap_composition.py" --outdir /tmp/umap-review
# Optional moderate-size example; every invented point is retained:
python "$SCRFU_SOURCE/examples/umap_composition.py" \
  --outdir /tmp/umap-raster-review --point-cloud-cells 20000
```

![Four panels of entirely synthetic coordinates: full mock RFU colors, mock_B highlighted with its unchanged color, a display subset with the same colors, and invented numeric scores with neutral missing values.](images/synthetic_umap_comparison.png)

The 72 invented cells include 24 per mock RFU and seven missing scores. Panel C
displays 18 mock_B and 18 mock_C cells, omitting mock_A without changing their
colors or source quantities; all panels use identical
coordinate limits. These are invented coordinates, not a fitted biological UMAP.
The existing six-panel gallery and its 12-cell, five-identity, 7/5 group-count
expectations remain unchanged.

A shared explicit RFU palette can also compose the existing plotting families.
From the source checkout's `examples` directory (or use your own `xy` and `rows`):

```python
from umap_composition import synthetic_input
import matplotlib.pyplot as plt
import scrfu

xy, rows = synthetic_input()
palette = {"mock_A": "#0072B2", "mock_B": "#D55E00", "mock_C": "#009E73"}
receptors = scrfu.tl.prepare_receptor_plot_data(rows, unit="cell")
fig, axes = plt.subplots(1, 3, figsize=(14, 4), layout="constrained")
scrfu.pl.rfu_umap(coordinates=xy, metadata=rows, cell_col="cell_id", palette=palette, ax=axes[0])
scrfu.pl.rfu_cdr3_spectratype(receptors, groupby="rfu_label", palette=palette, ax=axes[1])
scrfu.pl.rfu_membership_network(receptors, palette=palette, ax=axes[2])
fig.savefig("synthetic_shared_palette.svg")
```

Colors consistently label mock RFUs; membership edges still mean confirmed
assignment only, not sequence distance, lineage or functional equivalence.

## V/J usage: `pl.rfu_vj_usage`

```python
usage = scrfu.tl.prepare_rfu_vj_usage(prepared, groupby="rfu_label")
assert usage.v_counts.sum(axis=1).equals(usage.denominators)
scrfu.pl.rfu_vj_usage(usage, segment="v")
scrfu.pl.rfu_vj_usage(usage, segment="j")
scrfu.pl.rfu_vj_usage(usage, style="ribbon", group="chosen_rfu")
```

`groupby` can name any complete metadata field, including donor, sample or cell
type. `group_order` must contain every group. All literal source calls appear
by default: allele suffixes, ambiguous multi-call strings and source resolution
are not split, rounded or inferred. No D calls are generated. Missing V/J
columns, NA or empty calls have explicit `Missing V`/`Missing J` categories.
At least one call column is required. Reserved category-name collisions raise.

`top_n=N` selects V and J categories separately by their total weight across
all included groups, with natural then lexical tie-breaking. Remaining mass
appears in `Other V`/`Other J`; missing categories are always retained. Inspect
`literal_pairs`, `pairs`, `v_counts`, `j_counts`, `denominators` and the audit's
category mappings. Frequencies divide by **all selected weight in each group**,
including missing and Other calls. A common category set allows fair comparison;
use no limit when genes important in a small group would otherwise be hidden.
Unique-receptor weighting rejects identities with multiple V/J pairs within a
group; use a finer identity definition or cell/read weighting instead.

## CDR3 lengths: `pl.rfu_cdr3_spectratype`

```python
spectrum = scrfu.tl.prepare_rfu_cdr3_spectratype(
    prepared, groupby="rfu_label", sequence_col="cdr3aa", invalid="error",
)
scrfu.pl.rfu_cdr3_spectratype(spectrum)
```

Lengths come from actual uppercase unambiguous 20-letter amino-acid sequences.
No translation, trimming, padding or inferred length is used. NA/empty sequences
are excluded and counted. Invalid sequences (including gaps, stops, ambiguous
letters and lowercase) raise unless `invalid="exclude"` records their excluded
weight. The default bins center on integer lengths; a bin count or explicit
edges is allowed. Edges must cover every valid length; the final right edge is
inclusive. Normalization uses valid-sequence weight, with `input_denominators`
and separate missing/invalid `excluded` weights available for reconciliation.
Duplicate sequences contribute per cell/read unless unique-receptor mode was
explicitly prepared; identity definitions remain explicit.

## Confirmed membership: `pl.rfu_membership_network`

```python
membership = scrfu.tl.prepare_rfu_membership(
    prepared, identity_cols=["cdr3aa", "v_call"], donor_col="donor",
)
scrfu.pl.rfu_membership_network(membership, layout="bipartite", max_per_rfu=12)
# Nucleotide-resolved alternative, if these fields exist:
nt_membership = scrfu.tl.prepare_rfu_membership(
    prepared, identity_cols=["v_call", "j_call", "junction"],
)
```

Default receptor identity is the exact literal AA CDR3 + V tuple. Nucleotide
identity requires explicit nucleotide and gene columns. A conventional clonotype
requires an independently established clonotype column and documented chain,
identity and distance rules. **None of these definitions is interchangeable.**
The default AA+V identity is not a paired alpha/beta clonotype.

Each edge denotes a confirmed saved assignment only. It represents neither
sequence distance, lineage, physical interaction, functional equivalence nor
shared antigen recognition. Missing RFUs are excluded and their weight audited;
missing identity components raise. Conflicting RFUs for an identity raise unless
`allow_multiple_rfus=True` explicitly permits them. Mixed saved reference
identities are rejected. If no reference identifier is supplied, correspondence
is the caller's responsibility; RFU numbers alone do not establish it.

Circles are observed identities, with area proportional to the chosen abundance
unit. Squares are RFUs with fixed area. The legend reports the exact scale in
points squared. `max_per_rfu` chooses highest abundance then deterministic node-ID
ties; `receptor_nodes` allows explicit selection. Both are display limits, leaving
complete nodes/edges/counts untouched. Node IDs are aliases, not sequences.
Bipartite and radial layouts are deterministic; radial requires one RFU per
identity. Custom positions do not change edge meaning.

Scirpy clonotype analysis is complementary: preserve its independently computed
clone definition and pass its identifier explicitly if that is the intended
unit. Dandelion-style sequence-distance networks require separately defined
sequence/clone distances and suitable source contigs. RFU membership edges cannot
substitute for those distances. This API includes no Dandelion backend or clone
inference and adds no such dependency.

## Ordered presence: `pl.rfu_longitudinal_presence`

```python
presence = scrfu.tl.prepare_rfu_longitudinal_presence(
    prepared, sample_col="visit", sample_order=["before", "after"],
    donor_col="donor", identity_cols=["cdr3aa", "v_call"], min_count=1,
)
scrfu.pl.rfu_longitudinal_presence(presence, donor="chosen_subject", style="alluvial")
scrfu.pl.rfu_longitudinal_presence(
    presence, donor="chosen_subject", measure="abundance", normalize=True,
)
```

Sample order is mandatory and exhaustive. Donors remain separate when
`donor_col` is supplied; omitting it explicitly pools observations. Multiple
donors require an explicit plot selection. Missing visits remain NaN/blank,
never observed zero. Supply `sample_metadata` with unique donor/sample
combinations to declare collected visits that have zero included observations.
Missing identity fields are excluded with an audit or rejected via
`missing_identity="error"`.

When `identity_cols` contains canonical `rfu_label`, the preparer checks the
saved `reference_identity` column. Equal RFU numbers across different references
cannot be treated as a shared identity. The default policy is:

| Included reference metadata | Outcome in `audit["reference_policy"]["status"]` |
| --- | --- |
| One known identifier, complete on every included row | `shared_reference`; compare RFU labels within that identifier domain |
| Conflicting known identifiers | Raise; no cross-reference RFU-label overlap is reported |
| Complete explicit identity containing both `reference_identity` and `rfu_label` | `reference_qualified`; distinct reference/label tuples stay separate |
| Column absent, or every value null/empty/whitespace-only | `unverified`; legacy comparison remains available without claiming reference correspondence |
| Some known and some missing reference identifiers | Raise, including with `missing_identity="exclude"` |
| Identity contains no canonical `rfu_label` | `not_applicable`; no RFU reference requirement is imposed |

For explicit namespace separation, use
`identity_cols=["reference_identity", "rfu_label"]`. All reference components
must be complete, even if all references would otherwise be missing. Different
compound identifiers establish **identifier separation, not biological overlap
or non-overlap**. Known identifiers retain their values and types; they are not
stringified or remapped. Different typed values that compare equal (for example
`1` and `True`) are rejected before they can collapse in compound tuples.

Reference checks use rows retained by the caller's declared chain, productivity,
primary-chain and qualification filters. If `missing_identity="exclude"`, rows
missing other identity components (for example an unassigned RFU) are excluded
and audited first. An unresolved reference on an otherwise identity-bearing row
cannot be discarded to manufacture compatibility. Selection of a display donor
or a display limit is not a preparation filter.

`audit["identity_cols"]` matches the actual result's `identity_cols`.
`audit["preparation_audit"]` preserves the original preparation metadata and its
identity definition. The top-level counting unit, filters, qualification policy,
`excluded_identity_weight` and denominator definition remain available.
`reference_policy` also records `reference_column`,
`observed_reference_identities` (values as supplied, in first-observed order),
`missing_reference_rows`, `checked_rows` and the checking `scope`. A shared
identifier is an identifier check, not independent verification of model assets.

Comparisons using only observed sequence tuples or independently established
clone IDs are unaffected by RFU-reference differences. The API does not guess
whether arbitrary custom column names denote RFUs; callers must establish their
reference correspondence explicitly. Newly prepared results should be used after
updating the software; the plotter draws supplied result objects without
reconstructing or silently revalidating their original source rows.

Heatmap abundance denominators are all included identity-bearing weight per
donor/sample, before `min_count` detection or display limiting. Presence is
binary at the chosen threshold in the selected unit. Two-visit alluvials require
both visits to be observed and count distinct detected identities in their
union: first only, both, last only. Their ribbon denominator is **identities in
the union**, never cells or reads. Hatching denotes identities not detected at
that endpoint, not uncollected visits. This is descriptive observed presence;
shared RFU presence is not clonal persistence or evidence of treatment causality.

## Existing plots

The existing abundance, score, metric, overlap, convergence, phenotype,
repertoire-comparison, antigen-evidence and regulatory plotting functions remain
available. The [composition update](publication_figures.md) adds keyword-only
controls to six existing functions, preserves existing defaults and fixes
missing-value rendering in two heatmap paths. In particular, the
existing longitudinal analysis results retain their original semantics; the new
presence views do not replace inference, resampling or transfer methods.
`tl.rfu_sequence_matrix()` remains the optional logo foundation. Motifs and RFU
membership do not establish biological function without independent validation.
