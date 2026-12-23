# Examples

Use the [complete development clone/checkout/install instructions](../docs/visualization.md)
before commands below that assume a checkout. Run source scripts from the reviewed
checkout with its environment active; the released v0.4.1 lacks the new V(D)J APIs.
Unpublished local changes must be installed from their reviewed local source,
not from an unpushed remote ref.

## Within-person state comparisons

Run `python examples/matched_rfu_states.py` with the installed development
package. This [synthetic example](matched_rfu_states.py) needs only the core
dependencies and writes no files. Compare the pooled leading share with
the [joint donor and tissue calculation](../docs/state_comparison.md).

## Five-application gallery

`application_gallery.ipynb` and `application_gallery.py` reuse the existing native,
VDJ and UMAP synthetic examples. All inputs and figures are invented. With
`.[scirpy,mudata,plotting]` installed non-editably:

```bash
python examples/application_gallery.py --outdir /tmp/scrfu-applications
```

Keep the three sibling helper scripts named in [the gallery walkthrough](../docs/applications.md)
beside a copied script/notebook when running outside the checkout. The output
contains five PDF/SVG/PNG figures, prepared TSVs and a hashed manifest. The native
section explicitly invokes the offline tutorial's mock backend; other sections
only prepare and draw supplied synthetic records. No real data or RFU download
is needed. The public-cell notebook below is a separate genuine-data route.

## Public-cell reader notebook

`public_scverse.ipynb` and sibling `public_scverse.py` demonstrate 128 genuine
public cells, native AIRR/MuData structure, assignment coverage, saved RNA
coordinates, RFU summaries and save/reload checks. Follow the
[complete acquisition and execution walkthrough](../docs/public_scverse_notebook.md).
Saved mode verifies matching source/result manifests and executes no backend.
Fresh mode explicitly requires the external RFU R checkout; it never falls back
to mocks. The committed notebook has no outputs or embedded biological data.

## Saved-summary publication panels

`publication_panels.py` composes one donor-paired metric view and one conditional
regulatory-evidence view using existing public Axes APIs. Inputs in the script
are entirely synthetic; no metrics or QTL searches are computed. It exports
PDF/SVG/PNG, source values/denominators and a hashed manifest:

```bash
python examples/publication_panels.py --outdir /tmp/scrfu-publication-panels
```

See [units, source requirements and composition controls](../docs/publication_figures.md)
before adapting the recipe to a local approved table.

## Synthetic V(D)J gallery

`vdj_plotting.py` creates invented cells, coordinates and mock assignments, then
composes all five plotting APIs on supplied Axes:

```bash
python examples/vdj_plotting.py --outdir /tmp/scrfu-synthetic-gallery
```

It explicitly saves PDF/SVG/PNG. The gallery is shown in the repository README;
it contains no biological data or inferred RFU assignments.

## Comparable UMAP panels (synthetic)

`umap_composition.py` uses one invented coordinate set to compare full mock RFU
colors, a highlight, a display subset and explicit numeric saved-score colors.
It exports PDF/SVG/PNG, source coordinates/metadata and hashed settings/provenance.
No biological embedding, assignment or analysis runs. Use the installed plotting
extra and the [complete outside-checkout route](../docs/visualization.md).

```bash
python examples/umap_composition.py --outdir /tmp/umap-review
# Optional: all 20,000 invented points retained; only point layers rasterized.
python examples/umap_composition.py --outdir /tmp/umap-raster --point-cloud-cells 20000
```

The visualization guide also gives a short explicit-palette recipe shared by
UMAP, spectratype and membership views. The existing six-panel gallery is unchanged.

## Saved assignments to figures

`plot_saved_assignments.py` reads saved tutorial assignments, selects the explicit
chain and saved qualification flags, then exports three composable views with
complete counts, denominators, exclusions, reference audits and a hashed manifest.
It never invokes RFU assignment. Follow the complete
[outside-checkout execution route](../docs/saved_assignment_plots.md), including
the distinction between mock assignments and external-backend provenance.

The existing `scirpy_public_smoke.py` is the next optional real-data walkthrough.
Its [requirements, public source/access links, command and expected outputs](../docs/saved_assignment_plots.md#next-optional-real-data-walkthrough)
are documented separately; it requires external RFU assets and performs real
assignment, unlike the saved-assignment consumer.

## End-to-end public tutorial

`tutorial_end_to_end.py` uses the small synthetic fixtures shipped with scRFU
and requires neither R nor external data in its default mock-backend mode:

```bash
python examples/tutorial_end_to_end.py --outdir /tmp/scrfu-tutorial
```

Use `--backend rfu_repo --rfu-dir /path/to/external/RFU` to replace the clearly
labelled mock assignments with a real official RFU execution. See
[`docs/tutorial.md`](../docs/tutorial.md) for the output contract and caveats.

## Dataset-independent receptor workflow

`receptor_table_workflow.py` accepts a canonical receptor cache, canonical TSV,
or H5AD plus an explicit `wells_tcr_ir`/`scirpy_airr` adapter. It writes
canonical receptors, sequence mapping, per-sequence and per-row RFU results,
optional metrics, and a run manifest. `--skip-rfu` supports offline preparation
and output-contract checks without an external RFU checkout.

The Wells workflow remains a case-study wrapper and compatibility output
surface; it now uses the same canonical adapter and table-level RFU engine.

## Offline antigen-evidence workflow

`vdjdb_antigen_evidence.py` uses a user-supplied local VDJdb table with an
explicit release label and optional SHA256. It writes exact long evidence,
ambiguity-preserving summaries, RFU/global coherence, simple grouping
baselines, a size-preserving permutation benchmark, generic figures, and a run
manifest. It does not download a reference or treat a match as proof of antigen
specificity. See [the evidence contract](../docs/antigen_evidence.md).

## Synthetic demo

`synthetic_scirpy_demo.py` builds a tiny synthetic AnnData object with a
scirpy/AIRR-like table, extracts TRB features, attaches synthetic RFU
labels and scores, then runs summary, aggregation, export, and plotting
utilities.

It does not run upstream RFU. The goal is to exercise the AnnData /
scirpy-like data flow, attachment, summary, aggregation, export, and
plotting layers without requiring R, `RFU_DIR`, internet access, or real
10x files.

Run it from the repository root:

```bash
python examples/synthetic_scirpy_demo.py
```

By default it writes these outputs under `.scrfu/demo/`:

- `rfu_matrix.tsv`
- `rfu_bar.png`
- `rfu_heatmap.png`
- `rfu_score_hist.png`

For tests or custom runs, set `SCRFU_DEMO_OUTDIR` to override the output
directory.

## Benchmark h5ad workflow

`benchmark_scirpy_dataset.py` runs repertoire summaries, matrices,
plots, and a run manifest from a user-provided AnnData/scirpy h5ad file.

```bash
python examples/benchmark_scirpy_dataset.py \
  --input input.h5ad \
  --rfu-dir /path/to/RFU \
  --groupby sample \
  --cell-type-key cell_type \
  --outdir results/scRFU_benchmark
```

Use `--skip-rfu` only when `adata.obs` already contains `rfu_label` and
`rfu_score`. Use `--dry-run` for input/QC checks without RFU execution.

## GSE190905 preparation scaffold

`gse190905_prepare.py` prepares user-downloaded TCR and metadata CSV/CSV.GZ
files into an h5ad file for later scRFU benchmarking.

```bash
python examples/gse190905_prepare.py \
  --tcr GSE190905_TCR_data.csv.gz \
  --metadata GSE190905_meta_data.csv.gz \
  --out gse190905_scrfu_input.h5ad \
  --report gse190905_prepare_report.json
```

The script infers common column names and supports explicit overrides for TCR
and metadata barcode, chain, CDR3, V-gene, and productive columns.

## Wells public-atlas workflow

`wells_atlas_workflow.py` accepts either a user-supplied H5AD containing the
Wells `TCR_IR` table or an expression-free prepared receptor cache. Its targeted
HDF5 path reads only selected observation metadata and `TCR_IR`; it does not
materialize `X`, `raw`, layers, or unrelated `uns` fields.

```bash
python examples/wells_atlas_workflow.py \
  --input /path/to/wells_atlas.h5ad \
  --rfu-dir /path/to/RFU \
  --outdir results/wells_scrfu \
  --chunk-size 20000 \
  --primary-chain
```

Prepare a reusable cache first when the same receptor data will be analyzed
repeatedly:

```bash
scrfu prepare-wells /path/to/wells_atlas.h5ad \
  --output-dir /path/to/wells_receptor_cache \
  --obs-column donor_id \
  --obs-column library_id \
  --obs-column cell_type

python examples/wells_atlas_workflow.py \
  --input /path/to/wells_receptor_cache \
  --source-h5ad /path/to/wells_atlas.h5ad \
  --rfu-dir /path/to/RFU \
  --outdir results/wells_scrfu \
  --chunk-size 20000
```

The optional `--source-h5ad` verifies that the cache fingerprint still matches
the source. See [the cache design](../docs/wells_receptor_cache.md).

`--rfu-dir` may be omitted when `RFU_DIR` is set. Use `--max-cells 1000` for a
small integration smoke test, `--no-resume` to ignore completed chunks, or
`--force-recompute` to force all chunks to be replaced. `--all-productive-chains`
retains productive TRB rows from both VDJ slots; its per-cell output can contain
more than one row for a cell. `--write-annotated` is currently limited to the
primary-chain workflow.

The workflow writes `extracted_trb.tsv.gz`, `adapter_qc.json`,
`unique_sequence_map.tsv.gz` (one mapping row per extracted input row),
sequence- and cell-level RFU result tables, and a top-level `run_manifest.json`.
Backend chunk artifacts are retained below `<outdir>/backend/runs/<run_id>/`.
`--write-annotated` requires original H5AD input and explicitly opts into
expression loading; a receptor cache cannot produce an annotated H5AD.

A 1,000-cell smoke test and a complete restartable run differ only by the
optional cell limit:

```bash
RFU_DIR=/path/to/RFU python examples/wells_atlas_workflow.py \
  --input /path/to/wells_atlas.h5ad \
  --outdir results/wells_scrfu_smoke \
  --chunk-size 20000 \
  --max-cells 1000 \
  --primary-chain

RFU_DIR=/path/to/RFU python examples/wells_atlas_workflow.py \
  --input /path/to/wells_atlas.h5ad \
  --outdir results/wells_scrfu \
  --chunk-size 20000 \
  --primary-chain
```

## Local regulatory evidence

`rfuwas_regulatory_prepare.py --input DATA1 --format xlsx|tsv|csv --release RELEASE
--outdir RESULTS` prepares published RfuWAS Supplementary Data 1 as GRCh38 RFU-QTL
evidence, leaving effect alleles unresolved. XLSX requires optional `openpyxl`;
TSV/CSV exports use pandas only. See the
[preparation instructions](../docs/regulatory_triangulation.md#preparing-the-published-rfuwas-rfu-qtl-input).

`matos_regulatory_triangulation.py --manifest MANIFEST.json --outdir RESULTS`
integrates user-supplied RFU-QTL and molecular-QTL/GWAS files. It performs no
downloads. The [worked example](../docs/regulatory_triangulation.md#adapting-matos-molecular-qtl-files)
defines canonical/tensorQTL/SuSiE columns, explicit allele-order choices, releases,
builds, checksums, and output tables. Association and credible-set overlaps are
descriptive, not formal colocalization or causal inference.

### Exact-variant regulatory evidence (synthetic)

After installing the development checkout with `python -m pip install '.[plotting]'`,
run `python examples/regulatory_overlap.py --outdir /path/to/new-regulatory-demo`.
The script can also be called by absolute path from outside the checkout; it
imports the installed package without adding a source path. All variants, RFUs,
genes, peaks and effects are invented. It exports PDF/SVG/PNG, full source and
summary tables, unmatched/duplicate QC, JSON provenance and file SHA256 hashes.
See [the regulatory guide](../docs/regulatory_triangulation.md) for exact-match,
reference, denominator and unsupplied-layer semantics. No downloads, assignment,
RFU models or significance testing occur. Existing application-gallery outputs
and expectations remain unchanged.

## Local regulatory evidence, locus, overlap and network views

From a reviewed checkout containing these unreleased experimental APIs, install
`.[plotting]` (optionally `.[parquet]` for your own Parquet inputs), then run:

```bash
python examples/regulatory_local_files.py --outdir /path/to/new-synthetic-regulatory-review
```

This self-contained source script also runs by absolute path outside the checkout
with the installed package. It creates only invented local TSV inputs, validates
complete scanned rows, compares explicit synthetic counts, and exports editable
PDF/SVG, PNG, full selected source tables, locus/overlap tables, complete graph
tables plus separate display subsets, audits and hashes. The output-free
[`regulatory_qtl.ipynb`](regulatory_qtl.ipynb) shows each public API call. Keep
`regulatory_local_files.py` beside a copied notebook and execute with the installed
package environment (`nbformat`, `nbclient`, `ipykernel` are execution tools, not
scRFU runtime dependencies).
No backend, real data or online service is invoked. See the
[walkthrough and coverage limitations](../docs/regulatory_local_evidence.md).
The existing `regulatory_overlap.py` three-unit demonstration remains unchanged.

### Additional regulatory counting units and display controls

With the same installed package, run:

```bash
python examples/regulatory_counting_units.py --outdir /path/to/new-unit-review
```

Keep `regulatory_local_files.py` beside this script if copying it outside the
checkout. Three entirely synthetic PDF/SVG/PNG figures demonstrate different
variant/variant–RFU/RFU denominators (4/5/5), explicit shared locus y limits and
positional guides, and reference/source-scoped network labels. Full tables and
hashes distinguish unresolved identities and an unavailable GWAS source. See the
[enumerated counts and interpretation](../docs/regulatory_local_evidence.md#additional-counting-unit-and-display-control-fixture).
The original regulatory notebook, fixture and five applications are unchanged.

## More synthetic workflows

Install the local source with `python -m pip install '.[plotting]'`. Run the
following from its root with fresh output directories.

```bash
python examples/single_cell_state_dynamics.py --outdir ../synthetic-state-dynamics
python examples/alfu_isotype_changes.py --outdir ../synthetic-isotypes
python examples/regulatory_figure_guide.py --outdir ../synthetic-qtl-views
```

- [Longitudinal states](../docs/state_dynamics.md) separate a change in the
  score of shared identities from changes in observed membership. Keep the
  visit registry even when no selected cells remain.
- [B-cell isotype composition](../docs/alfu_isotype.md) retains unknown calls
  and exported coverage. This example needs only the core installation and
  uses invented B-cell lineages independently of the T-cell reference.
- [Regulatory views](../docs/regulatory_figure_guide.md) compare exact
  variant support with variant–RFU and RFU totals. Keep
  `regulatory_counting_units.py` and `regulatory_local_files.py` alongside the
  guide script when copying it elsewhere.

## Paired RFU cell-state concentration (synthetic)

From a reviewed local checkout containing the experimental comparison, install
`.[plotting]` non-editably, then run:

```bash
python examples/paired_rfu_states.py --outdir /path/to/new-paired-state-review
```

The self-contained script also runs by absolute path or after copying it outside
the checkout. It uses invented observations, writes and reloads an H5AD, and exports
paired counts plus PDF/SVG/PNG. No real RFU assignment or expression analysis runs.
See [counting units and comparison rules](../docs/state_comparison.md): contributing
donors, donor-specific TCRβ identities, cells and RFUs have different denominators.
Equal donor counts do not mean identical people or a within-donor comparison.
