# Current software status

The published release is **v0.4.1**, with release source
`955c9a2ef5f6b834d197546f94b44f09cba5472f`. Current development reports
**0.5.0.dev0 (unreleased)** and includes the additive V(D)J plotting APIs from
PR #5 and the merged reference/UMAP corrections from PRs #6–7. Development also includes
bounded legacy-plot composition controls, a public-data reader notebook and
saved-summary figure recipes; these are still unreleased development work.
The [five applications](applications.md) organize these capabilities into one
synthetic gallery/notebook alongside the genuine public-data reader. The
[proposed release checklist](release_review_0.5.md) records author decisions,
upstream warnings and external-data license requirements; it is not a release.
The {download}`source README <../README.md>` provides separate release
and development installation routes. The development version is not a final
0.5.0 release; no package-registry endpoint, software DOI or hosted documentation
service is implied.

The experimental state workflows in this source tree measure [state support](state_support.md),
[paired concentration](state_comparison.md), [receptor recurrence](receptor_recurrence.md)
and [changes across visits](state_dynamics.md). Separate guides cover
[VDJdb evidence](antigen_evidence.md), [B-cell isotype accounting](alfu_isotype.md)
and [regulatory counting units](regulatory_figure_guide.md).
Use the same source revision for the scripts and installed package.

For a stable-release citation, use
[v0.4.1/CITATION.cff](https://github.com/liuifrec/scRFU/blob/v0.4.1/CITATION.cff).
For development, record the actual installed version and source commit, not just
the shared `0.5.0.dev0` string. See [versioning](versioning.md).

Start with the [synthetic quickstart](tutorial.md), [first real RFU run](first_real_rfu.md),
[configuration](configuration.md), [single-cell guide](scverse_tutorial.md),
[saved-assignment figures](saved_assignment_plots.md), and
[regulatory guide](regulatory_triangulation.md). See [integration scope](software_integration_scope.md)
and [release notes](release_notes_0.4.1.md).

The [public scverse notebook](public_scverse_notebook.md) is code/prose only in
the distribution. Data acquisition, saved-result provenance and external RFU
assets are explicit requirements. The [contribution summary](software_contribution.md)
separates upstream capability, interoperability and additions made by scRFU.

Core metadata supports Python 3.10+ and pandas >=2.3,<4. The software matrix tests
Python 3.10/3.11 with pandas 2.3.3 and Python 3.12 with pandas 3.1.1. Package jobs
build wheel and sdist and install each into separate core-only environments on
Linux, macOS and Windows, running outside the checkout. Optional scverse/plotting
integration tests are separate from the clean core-only checks. Python 3.13+ and
pandas 4 are not verified support combinations.

Actual Linux upstream R execution was verified on the integration checkpoint;
those historical results are recorded in [software verification](software_verification.md).
Python package smoke success on a platform does not establish actual R-backend
execution there. Upstream R code and reference files remain externally supplied.

Historical baseline: merged main `70b3fd9ccfb53769f89bed341aa53ece3c61e96d`
passed all 11 jobs in [CI run 44691793460](https://github.com/liuifrec/scRFU/actions/runs/44691793460),
with 614 Python tests per matrix target. That run does not validate later
stabilization changes. New changes require their own verification record;
unexecuted remote CI, OS or external-R checks must be reported as NOT RUN.

Historical public plans in the archive retain their original context; their
readiness language does not establish release, manuscript approval or submission.
The scientific workstream, frozen study outputs and author declarations are not
part of this software integration. Reference-number equality does not establish
cross-dataset biological identity.
