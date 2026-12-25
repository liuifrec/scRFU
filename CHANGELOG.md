# Changelog

## 0.5.0rc1 — release candidate, unpublished

- Limit paired state comparisons to the two requested states after checking
  all observations. Keep the full reference, donor and identity denominators
  and the existing limit on the full state grid.
- Add a standalone PyPI description, SPDX license metadata and stricter
  distribution checks. Runtime dependencies and public signatures are unchanged.
- Align the 0.5 registry generator with documented experimental APIs and
  preserve the historical 0.4 snapshot.

- Demonstrate pooled and within-person CD8 state comparisons on synthetic
  data. Check the example in both core-only distribution installs.
- Align the development registry with five existing backend signatures.
  The backend defaults and the historical 0.4 registry are unchanged.

- Add experimental `tl.rfu_state_support` for single-cell state composition,
  with equal weighting of receptor identities or donors and a sensitivity
  analysis removing the most common receptor in each state.

- Compare two RFU states with `tl.rfu_state_comparison` and
  `pl.rfu_state_comparison`. Check shared donors, forced ties and changes to
  observation metadata when reading a saved comparison.
- Add experimental fixed-map receptor recurrence, longitudinal state and score
  accounting, and whole-RFU output batches with globally validated inputs.
  Support, comparison and dynamics now reject contradictory assignment or
  reference metadata and ambiguous Boolean identifiers. Repeated categorical
  V/J calls work in both dynamics modes.
- Preserve the V-gene policy and query denominator when summarizing VDJdb
  annotations. Reject inconsistent records and incomplete paired matches.
- Add experimental B-cell isotype accounting with an independent visit registry
  and externally supplied lineages.
- Show three overlap units together in the synthetic regulatory plotting guide.

- Batch RFU dynamics within donors and compartments. Group threshold scans by
  row position to prevent duplicated index labels from mixing samples. Compare
  saved nearest RFUs separately from threshold decisions with
  `tl.compare_rfu_assignments`. The upstream encoder and defaults are unchanged.
- Use a scalar key for single-column permutation strata and set missing UMAP
  colors on a copied colormap with the supported Matplotlib interface.
- Add experimental paired trajectories, verified reference crosswalks,
  descriptive matched-dosage contrasts, tissue comparisons and conditional
  phenotype occupancy. Preserve rare conditional misses in highly skewed strata.
- Add the experimental ALFU profile, recurrence and transfer audits for externally
  called B-cell lineages. Reuse donor and visit counts for repeated comparisons.
  These tools measure observed paired-chain features. Antibody function remains
  unvalidated.

- Add opt-in regulatory locus y limits and caller-selected variant guides, plus
  explicit network identifier-scope labels; existing defaults and prepared data
  remain unchanged. Add a separate synthetic counting-unit fixture with
  independently checked denominators and unavailable-source provenance.

- Add experimental bounded-batch local TSV/CSV/gzip and optional Parquet evidence
  lookup with explicit build/schema/allele policy, complete accessed-row validation,
  streaming checksums and separate selected/unresolved/unavailable coverage audits.
  Propagate lookup policy into triangulation and disable incomplete credible-set
  denominators; ordinary full-table behavior remains unchanged.
- Add typed regulatory locus, three-unit overlap and variant-to-target network
  preparation with composable Matplotlib views. Preserve original outcome scales and exact variant
  distinctions; require an explicit zero-p plotting policy. Include synthetic
  PDF/SVG/PNG exports, an executable output-free notebook, complete source tables,
  independent count checks and a process-memory benchmark.

- Reduce regulatory normalization and sparse matching overhead while preserving
  content-based record IDs, full validation/QC and credible-set membership.
  Publish a reproducible synthetic benchmark (no timing assertions in CI).
- Reject mixed/partial RFU reference namespaces in regulatory summaries and
  conflicting/one-sided known references in RFU annotation. Wholly unannotated
  legacy inputs remain explicitly unverified; joins offer verified-only mode
  and an exportable audit. Genomic harmonization policies are unchanged.
- Add experimental `tl.regulatory_overlap_summary` and its typed result with
  exact-variant, variant–RFU and RFU counting units, explicit denominators and
  input coverage. Keep different-variant unions, supplied high-PIP evidence,
  explicit conditional metadata and GWAS separate. Add an entirely synthetic
  editable three-panel example using existing plotting APIs.

- Organize five applications into a reusable synthetic gallery/notebook with
  editable figures, exported counts/audits and independent expected quantities.
  Improve installation/tutorial/API/citation navigation; document upstream
  warnings, external license requirements and a proposed author release checklist.
  Test modality-local MuData metadata without changing package defaults.
- Handle both MuData 0.3's explicit metadata-propagation option and MuData 0.4's
  native default in the application gallery, without calling the removed option
  or changing assignment/plotting quantities.

- Add shared colormap/normalization, optional colorbars and caller-owned colorbar
  axes to the existing abundance, metric, overlap, phenotype and regulatory
  heatmaps. Add explicit palette/order and optional legend to abundance bars.
  Existing parameter defaults, units and Axes returns remain unchanged.
- Correct two missing-value displays: absent/unknown phenotype combinations and
  unknown metric entries after row standardization stay masked instead of being
  silently shown as zero. Explicit observed zeros remain zero.
- Add an output-free public scverse reader notebook with separately acquired
  genuine data, verified saved-assignment mode and explicit optional external
  RFU execution. Include synthetic saved-summary figure recipes and a factual
  contribution/attribution guide. No biological inputs, results or models are
  redistributed; published v0.4.1 and historical analyses remain unchanged.

- Stabilize `pl.rfu_umap` categorical colors against the complete prepared input
  before display/highlight selection; explicit palettes retain their colors.
  Add an ordered category schema, opt-in continuous saved-score colors with
  shared normalization/missing-value handling, composable colorbars, legend
  controls and opt-in rasterized points. All additions are keyword-only;
  historical 0.4 API expectations and other plotting defaults are unchanged.
- Add a wholly synthetic four-panel UMAP comparison and opt-in point-cloud
  export, retaining the original six-panel gallery and its count expectations.

- Preserve input-observed visits in the saved-assignment plotting example even
  when every row in a visit fails saved qualification. Export the original
  observed design; zero qualifying support remains distinct from unavailable
  visits and does not establish biological disappearance.

- Reject conflicting known or partially missing RFU reference identities in
  longitudinal RFU-label comparisons. Complete reference-qualified tuples can
  separate identifier domains; sequence-only comparisons and wholly unknown
  legacy references remain supported. Audits now report the actual identity
  definition, reference outcome and original preparation metadata.
- Complete release/development installation and version-specific citation routes,
  document all six visualization result types, and expose the synthetic gallery.
  Clarify the pinned upstream academic-use license boundary.
- Add a saved-assignment plotting example with complete quantitative exports,
  explicit qualification filters and hashed provenance; verify it with installed
  wheel/sdist plotting extras outside the checkout. No RFU backend runs in this example.

- Add existing-embedding, literal V/J usage, CDR3 spectratype, observed
  identity–RFU membership and donor-stratified longitudinal presence plots in
  `scrfu.pl`. All return composable Matplotlib axes without saving or showing.
- Add typed, inspectable `scrfu.tl.prepare_*` results with explicit units,
  identity definitions, complete denominators and missing-data audits.
- Support canonical tables and saved chain-aligned AnnData/MuData AIRR results;
  require explicit primary selection for ambiguous cell-weighted records.
- Add an entirely synthetic plotting gallery and installation/compatibility tests.
  Matplotlib remains optional; no additional core dependencies are introduced.

This is development work for a proposed additive 0.5.0 release. Published 0.4.1
and historical scientific execution versions are unchanged.

## 0.4.1 — 2026-11-18

- Finalize the reviewed 0.4.1rc1 software integration for release; the only runtime change is the version identifier. Public APIs, scientific defaults and packaged resources are unchanged.
- Synchronize software citation, installation route, release notes and support documentation. Keep original RFU/Scirpy attribution and all historical execution-version records.
- Release wheel/sdist gates use separate clean installations outside the checkout. Python/package checks cover Linux, macOS and Windows; actual upstream R execution is validated on Linux only.
- Exclude unpublished manuscripts, study notebooks, biological inputs/results, local review bundles and externally supplied upstream RFU code/models. No biological analyses were rerun.

## 0.4.1rc1 — software integration candidate, unreleased

- Restore an installable package using the complete local 0.4.0 development lineage; retain public APIs and optional dependencies.
- Bundle the scRFU R wrapper, resolve it independently of the working directory, and keep extracted resources alive through subprocess and worker execution. External upstream code/models remain external.
- Normalize missing regulatory identifiers consistently across pandas 2 and 3; preserve required-field, allele, coordinate and evidence validation.
- Package the synthetic walkthrough; add installed wheel/sdist checks, wrapper diagnostics, real-backend instructions and verified upstream citation.
- No scientific analysis or manuscript result is changed. This software integration candidate is unreleased; historical release tags are unchanged.

## 0.4.0

This entry describes the prepared 0.4.0 source. No release or tag is created by
the version change itself.

### Added

- Canonical receptor rows; Wells, AIRR/scirpy, generic DataFrame, and Cell
  Ranger VDJ adapters; selective H5AD extraction; and portable checksummed
  receptor caches.
- A portable backend for user-supplied external RFU implementations and
  reference assets, with artifact hashing and explicit run provenance.
- Dataset-independent table RFU engine, exact-CDR3 deduplication, stable row
  reconstruction, restartable chunks, and optional deterministic process/thread
  chunk workers with serial default.
- Conventional repertoire and RFU convergence metrics, sample pseudobulk,
  overlap, phenotype coupling, generic plotting, sequence-frequency matrices,
  downstream workflow, and benchmark manifest summary.
- Local version-labelled VDJdb references with SHA256 validation, exact
  long-format evidence matching, ambiguity-preserving summaries, RFU antigen
  coherence, grouping baselines, stratified permutation nulls, and offline
  workflow/plots.
- Explicit reference-coverage diagnostics; repeated-measures design validation;
  longitudinal matrices, similarity, donor retrieval, trajectory classes,
  compartment comparisons, and donor-block bootstrap/permutation foundations.
- Immutable frozen-reference and held-out-validation manifests, target-cohort
  transfer summaries, explicit metadata harmonization, deterministic robustness
  utilities, and a common comparator representation interface.
- Optional MuData-like modality routing without a mandatory MuData dependency.
- Experimental BCR canonicalization, heavy/light pairing, QC, conservative
  receptor-state features, and synthetic AnnData/MuData-like integration tests;
  no BCR functional-unit reference is defined.
- A redistributable synthetic end-to-end tutorial fixture, generated scaling
  benchmark, and advisory performance-regression comparison utility.
- The `scrfu doctor` installation/configuration diagnostic, navigable Sphinx
  API documentation, and Python-only CI smoke coverage on Linux, macOS, and
  Windows.

### Changed

- Official `AssignRFUs()` standard mode remains canonical; AnnData APIs delegate
  to the table engine.
- Metadata remain separate from receptor rows, and nearest assignments are
  distinguished from threshold-qualified assignments.
- Chunk provenance now records worker count and executor. Completed chunks are
  reusable across scientifically equivalent serial and parallel orchestration.
- Plotting imports remain lazy/optional for non-plotting core use.
- Selective Wells H5AD readers and receptor-only downstream paths avoid loading
  expression matrices and support bounded-memory processing at atlas scale.
- Project metadata now identifies the public repository and maintainer instead
  of placeholders.

### Fixed

- Headerless upstream RFU input no longer treats a CDR3 header as a synthetic
  sequence.
- Ineligible and upstream-unassigned rows are retained explicitly.
- Unsafe many-to-many CDR3 merges and unstable sequence-to-cell reconstruction
  were replaced by identifier-validated mappings.
- VDJdb CDR3+V evidence queries now remain distinct from CDR3-based RFU
  sequence identity, including heterogeneous or missing V calls without an
  arbitrary V-gene collapse.
- Missing R executables and malformed RFU wrapper outputs now produce explicit,
  actionable failures rather than ambiguous subprocess/parser errors.
- Map-aware identifier shifting, location-dependent subprocess tests, Python
  3.10 datetime handling, and large-H5AD expression materialization were
  corrected.

### Deprecated

- No public symbol is removed in this phase. Legacy `rfu_id`, `rfu_label`, and
  `pass_thr` remain compatibility fields alongside explicit nearest/threshold
  aliases. Any future removal will use `FutureWarning`, name the replacement,
  and document a target version.

### Migration notes

- Regenerate outputs produced by the older header-writing RFU wrapper.
- Treat nearest assignment and threshold-pass status as distinct; threshold
  failure is a low-reference-similarity flag, not calibrated confidence or OOD.
- Expect ineligible and unassigned receptor rows to remain in per-row outputs.
- Legacy Wells caches can be migrated to the generic receptor-cache schema.
- Serial execution remains the default. Parallelism requires explicit chunking
  and `max_workers > 1`.
- Historical `v0.2.0` and `v0.3.0` tags remain unchanged. Do not infer that a
  tag, package upload, or hosted release exists solely from this entry.

### BCR scope

- Experimental BCR canonicalization, QC, heavy/light pairing, and conservative
  feature extraction are included.
- A BCR functional-unit reference or assignment API is **not** part of 0.4.0;
  the public-data feasibility gate remained NO-GO.
