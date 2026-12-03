# Versioning and release policy

The published software release is `v0.4.1`; current development is
`0.5.0.dev0`, not a final `0.5.0` release. See
[current status](current_status.md) and the
[manual release procedure](release_notes_0.4.1.md). Runtime, CITATION.cff,
wheel and sdist metadata must agree. Historical tags remain unchanged. A source
version change does not create a tag, package upload, hosted documentation,
GitHub Release, archive or DOI.

Use the [release's CITATION.cff](https://github.com/liuifrec/scRFU/blob/v0.4.1/CITATION.cff)
when citing v0.4.1. Development users should record the installed runtime version,
the exact commit of the source they installed, distribution/environment hashes
where available, and the separately supplied RFU reference provenance. For a
source installation, record `git rev-parse HEAD` before installation and
`python -c 'import scrfu; print(scrfu.__version__, scrfu.__file__)'` afterwards.
Do not infer the installed commit from a different checkout or identify every
`0.5.0.dev0` build as the same source. If the installed distribution does not
retain its commit, report it as unknown rather than inventing one.

## Historical 0.4.0 preparation policy

The following text records the earlier release-preparation checkpoint; it is
not a statement of current publication status.

The release-preparation source reports version `0.4.0`. Historical Git tags
`v0.2.0` and `v0.3.0` remain unchanged. Changing the source version does not by
itself create a tag, package upload, GitHub Release, archive, or DOI.

Before an approved 0.4.0 release, confirm that runtime, wheel, sdist, changelog,
release notes, and the future tag all report 0.4.0. The prepared source must not
be published or tagged until clean-install, integration, artifact, and
maintainer-review gates pass.

For every future release:

1. the runtime version and wheel/sdist metadata must match;
2. a Git tag `vX.Y.Z` must point to exactly that source version;
3. the changelog must name the same version and compatibility changes;
4. the GitHub Release and DOI archive, when created, must reference the same tag
   and immutable artifacts.

Before 1.0, public stable APIs follow semantic-version intent: incompatible
changes require a documented migration and appropriate minor-version increase;
compatibility aliases receive `FutureWarning` with a replacement and removal
version before removal. Experimental APIs can gain fields while their scientific
defaults are being validated, but existing fields are not silently
reinterpreted.
