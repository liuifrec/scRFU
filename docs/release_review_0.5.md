# Proposed v0.5.0 publication release review

This is a checklist for author review, not a release announcement. The installed
development version remains **0.5.0.dev0**; **v0.4.1** is the published release.
An additive 0.5.0 is appropriate for the new plotting/preparation interfaces and
documented missing-value corrections, subject to the checks and approvals below.
No final release date, package-registry endpoint, software DOI or hosted
documentation service is asserted.

## Factual manuscript availability notes

scRFU provides external frozen-reference TRB assignment through a Python/CLI
wrapper, canonical receptor adapters, native chain-aligned AnnData/Scirpy/MuData
storage, explicit cell summaries, reference-aware comparisons, typed descriptive
preparation, and composable Matplotlib figures. The upstream RFU algorithm and
reference are separately attributed and supplied; scRFU does not replace them.
The [contribution summary](software_contribution.md) distinguishes existing
method capability, interoperability and software additions.

The [public reader notebook](public_scverse_notebook.md) provides verified saved
assignment and explicit external-backend modes on a small genuine public
example. The [application notebook/gallery](applications.md) provides five
fully synthetic, redistributable demonstrations with editable figures, tables
and provenance. Biological inputs, derived biological outputs and model files
are not packaged. Saved assignments require a matching H5MU/manifest; no hosted
scRFU assignment download is promised.

The current plotting software version must be recorded separately from the
historical versions that executed frozen scientific analyses. A presentation
update does not revalidate or rerun historical cohort assignments, QTL searches,
classifier benchmarks or expression analyses. No manuscript findings or
publication-specific RFU reference identities are changed by this software PR.

Regulatory integration is an experimental interface for **supplied** RFU-QTL,
eQTL, caQTL and GWAS evidence. It normalizes keys and records matches, mismatches
and evidence unions. Different variants supporting different layers do not form
a same-variant chain; even exact overlap does not establish colocalization,
causality or direction. Unresolved RFU reference correspondence prevents direct
linking of genetic RFU numbers to single-cell assignments.

## Warnings and external access

The completed demonstration checkpoint's 93 installed-suite warnings consisted
of 23 AnnData `ExperimentalFeatureWarning`s for Awkward storage and 70 MuData
`FutureWarning`s (35 each for future `update_obs`/`update_var` propagation).
None originated in scRFU or the plotting changes. Counts are specific to that
environment/run, not a warning-free guarantee. They remain visible. The gallery
and a focused reader test explicitly exercise modality-local MuData metadata;
no global option, dependency warning filter or scientific default is changed.
MuData 0.4 removed `set_options`; the gallery handles that native default as
well as the explicit 0.3 transition option, with identical numerical assertions.
Upstream upgrades should continue to be tested against storage/reload contracts.

On 2026-12-04, both Figshare article and v2 API metadata returned null license
value/name/URL for the source whose retained publisher record said CC BY 4.0.
The source file's checksum and size match; the license discrepancy remains
unresolved. Do not infer a new permission or redistribute a biological slice
from the historical metadata alone. Confirm applicable publisher terms before
redistributing any biological input or output. Public previews here are synthetic.

The [pinned upstream RFU license](https://github.com/s175573/RFU/blob/ff7a1ea6aca28444a7ff8ec7ef09745e7341f99d/LICENSE)
permits academic research use and excludes commercial use and use by for-profit
entities. R, upstream implementation and model files are acquired externally;
scRFU's own code and synthetic fixtures retain MIT terms. These restrictions
must remain explicit in release/install documentation.

## Single-cell and longitudinal release checks

- Run the [matched-state example](state_comparison.md) with core-only wheel
  and source installations. Check joint coverage, unavailable comparisons,
  forced ties and the effect of equal weighting per person.
- Test the paired plot and AnnData round trip with the optional dependencies.
  Recompute results saved before the typed-v2 cache schema. Confirm stale
  identifiers, assignment flags and reference metadata are rejected.
- Confirm dense and batched state results agree on the synthetic design.
  Verify fixed-map recurrence, exact-V and paired evidence denominators
  and the supplied-lineage ALFU example.
- Check the development API registry against installed signatures and
  preserve the 0.4 history. Report dependency, OS and external R coverage
  separately. Inspect the built distributions and rendered examples before
  publishing them.

## Author release checklist

- Review the software-only PR, its exact head, current CI matrix and artifact
  scope; approve merging separately. Keep private manuscript ancestry/assets out.
- Confirm the additive API and missing-value behavior notes. Keep the 0.4
  snapshots intact. Verify the corrected 0.5 entries for `doctor_report` and
  the four RFU wrapper-path defaults against the installed signatures.
- Confirm publication-specific availability/citations against the actual release
  at manuscript submission; cite both scRFU and the original RFU method. Record
  exact commits for development and original historical scientific versions.
- Confirm external-data terms before any biological redistribution. A code-only
  release with synthetic previews does not depend on resolving data redistribution
  rights, but external acquisition instructions must remain explicit.
- When a release is explicitly authorized, choose the final version, update
  version/citation/changelog metadata together, rerun applicable release gates,
  and inspect the final wheel/sdist/docs contents. Keep v0.4.1 tags/assets immutable.
- Approve each publication action separately. No package publication, DOI/archive
  deposit or documentation deployment is part of this review.
