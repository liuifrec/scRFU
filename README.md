# scRFU

**T-cell repertoire analysis and regulatory evidence in Python.** A repertoire
functional unit (RFU) groups T-cell receptor β chains using a fixed reference.
With scRFU you can compare receptors and RFUs across visits, annotate cells
in AnnData or MuData, or trace supplied RFU-QTL associations to molecular targets.

[Install](#installation) · [Try synthetic data](docs/tutorial.md) ·
[Public-cell notebook](docs/public_scverse_notebook.md) ·
[Five examples](docs/applications.md) · [API](docs/api/index.rst) ·
[Citation](docs/versioning.md)

### Try the single-cell workflow

From this source checkout, in a fresh Python environment, run

```bash
python -m pip install .
python examples/matched_rfu_states.py
```

The [synthetic example](examples/matched_rfu_states.py) compares naive and memory
CD8 cells. It reports a state's share of all RFU cells, the fraction of that
state carried by its largest donor-specific TCRβ identity, and which people
contributed both states in the same tissue. The [guide](docs/state_comparison.md)
explains the denominators. The example uses invented data and needs no RFU model.

<p align="center">
  <a href="docs/longitudinal.md"><img src="docs/images/overview/repertoires.svg" width="402" alt="Schematic of a fixed reference grouping TCR beta chains into RFUs tracked across visits."></a>
  <a href="docs/regulatory_local_evidence.md"><img src="docs/images/overview/variants.svg" width="402" alt="Schematic of one exact variant linked to an RFU, a gene and an accessible peak by supplied QTL records."></a>
</p>

- **Can an RFU persist while its receptors change?** [Compare visits](docs/longitudinal.md)
  within donors or [inspect cell annotations](docs/scverse_tutorial.md) with
  chain records, threshold status and assignment provenance intact.
- **Do expression and accessibility signals share a variant?**
  [Check the genome build and ordered alleles](docs/regulatory_triangulation.md)
  and [plot loci, overlaps and networks](docs/regulatory_local_evidence.md).
  Shared variants alone cannot establish colocalization or causality.

Check RFU reference compatibility before linking study results to cells.
The same RFU number can mean different things in different references.

### Experimental analyses in this checkout

- [Measure single-cell support for an RFU state](docs/state_support.md) by counting cells, distinct receptor identities and contributing donors. Check whether a single repeated receptor drives the state fraction.
- [Compare two cell states](docs/state_comparison.md) inside each RFU. Compare the
  leading donor-specific TCRβ share across states and check how many RFUs have
  the same contributing donors.
- [Track receptor reobservation](docs/receptor_recurrence.md) under a fixed map
  and [follow cell states across visits](docs/state_dynamics.md) with an explicit
  observation design.
- [Inspect VDJdb evidence](docs/antigen_evidence.md) under a declared V-call
  policy or [compare three QTL counting units](docs/regulatory_figure_guide.md).
- [Compare two saved assignments](docs/reference_coverage.md) by nearest RFU and threshold decision.
- [Estimate paired changes](docs/trajectory.md) at matched visits and [compare tissues and phenotypes](docs/tissue.md) within donors.
- [Audit B-cell profiles](docs/alfu.md) for recurrence, lineage replacement and coverage in held-out donors. These routines require externally supplied lineages. Shared profiles do not establish shared function.
  [Compare observed isotype fractions](docs/alfu_isotype.md) with cell and
  equal-lineage weights.

## Installation

This checkout contains **0.5.0rc1**, an unpublished release candidate.
Use Python 3.10+ and install the candidate from its source root with
`python -m pip install .` or from the reviewed wheel. See the
[release checklist](docs/release_review_0.5.md) for installation checks.

The latest published GitHub release, **v0.4.1**, predates the V(D)J plotting
and paired state APIs. To try that release in a separate environment, run

```bash
python -m venv /tmp/scrfu-env
source /tmp/scrfu-env/bin/activate
python -m pip install "git+https://github.com/liuifrec/scRFU.git@v0.4.1"
scrfu --version
scrfu doctor
python -m scrfu.tutorial --outdir /tmp/scrfu-synthetic
```

On Windows use `py -m venv .venv` and `.venv\Scripts\Activate.ps1`, with Windows output paths. The tutorial works outside the checkout and requires no R or
real data. Its 12 receptor rows and RFU labels are **synthetic mock assignments**;
`run_manifest.json` records this explicitly. See the [executable quickstart](docs/tutorial.md)
for expected outputs and [first real RFU run](docs/first_real_rfu.md) for R setup.

The core package requires Python 3.10+ and pandas 2 or 3; see the
[tested dependency matrix and software status](docs/current_status.md).
Matplotlib, Scirpy/Scanpy and MuData remain optional. Install them from the same
source with `python -m pip install "scrfu[all] @ git+https://github.com/liuifrec/scRFU.git@v0.4.1"`
when needed. For a local checkout, `python -m pip install /path/to/scRFU` also works.

RFU assignment uses a separately supplied [upstream RFU checkout](https://github.com/s175573/RFU).
The scRFU wrapper is packaged; upstream `RFU.R` and its model files remain
external. Set `RFU_DIR` or pass `rfu_dir` / `--rfu-dir`. `scrfu doctor --verbose`
reports the selected wrapper, hashes, R executable and external assets.

- [Single-cell workflow](docs/scverse_tutorial.md)
- [Reader notebook using public cells: verified saved or explicit external-backend mode](docs/public_scverse_notebook.md)
- [Composing saved scientific summaries](docs/publication_figures.md)
- [Software contribution and upstream attribution](docs/software_contribution.md)
- [Publication release review and access requirements](docs/release_review_0.5.md)
- [Configuration and wrapper overrides](docs/configuration.md)
- [Regulatory evidence and missing-value contract](docs/regulatory_triangulation.md)
- [Current status and historical records](docs/current_status.md)
- [Release notes and publication procedure](docs/release_notes_0.4.1.md)

Standard RFUs here are TRB-specific. BCR preprocessing is experimental and does
not assign TCR RFUs to BCRs. Reference coverage, negative results and unresolved
reference identities must remain visible in interpretation.

For v0.4.1, use its version-specific
[CITATION.cff](https://github.com/liuifrec/scRFU/blob/v0.4.1/CITATION.cff).
Development users should use this checkout's [CITATION.cff](CITATION.cff) and
record both `scrfu.__version__` and the exact source commit (`git rev-parse HEAD`)
they installed, plus their environment and RFU reference provenance. A development
version string alone does not identify a particular commit. Also cite the upstream method:
Hu J, Pan M, Reid B, Tworoger S, Li B. *Quantifiable blood TCR repertoire
components associate with immune aging*. Nature Communications 15, 8171 (2024).
[doi:10.1038/s41467-024-52522-z](https://doi.org/10.1038/s41467-024-52522-z).
Package-registry publication, a software archive DOI and hosted documentation
are separate publication steps; no unverified endpoint is claimed here. The MIT license
covers scRFU-owned code and synthetic fixtures; see the
[external-resource boundary](docs/release_licensing_boundary.md).


### V(D)J visualization (unreleased development)

Start from a new development checkout and environment (public `main` is mutable):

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

For a reviewed local change, install that checkout instead; an unpushed commit
is not remotely installable. On Windows activate `.venv\Scripts\Activate.ps1`.
Plot saved embeddings, literal V/J usage, CDR3 lengths, observed receptor–RFU
membership and ordered identity presence without running RFU assignment.

```python
import matplotlib.pyplot as plt
import scrfu

# receptor_table contains your saved, explicitly selected receptor rows.
data = scrfu.tl.prepare_receptor_plot_data(receptor_table, unit="cell")
fig, axes = plt.subplots(1, 2, layout="constrained")
scrfu.pl.rfu_vj_usage(data, groupby="rfu_label", ax=axes[0])
scrfu.pl.rfu_membership_network(data, max_per_rfu=10, ax=axes[1])
```

All plots return Axes without automatic save/show. Exact AA+V identities,
nucleotide-resolved identities, independently called clonotypes and RFU
membership remain distinct. Missing values, multiple chains, count units and
complete denominators have explicit policies in the
[visualization guide](docs/visualization.md). Run the fully synthetic gallery:

```bash
python examples/vdj_plotting.py --outdir /tmp/scrfu-synthetic-gallery
```

![Entirely synthetic V(D)J gallery: invented coordinates, V/J usage, CDR3 lengths, identity–RFU membership and ordered presence.](docs/images/synthetic_vdj_gallery.svg)

For comparable UMAP panels, see the [synthetic composition example](docs/visualization.md#figure-composition-and-rasterized-points):
full/subset/highlight views retain RFU colors, with opt-in continuous saved-score
coloring, shared scales, outside legends and rasterized points. These coordinates
and mock labels are invented; no biological embedding or assignment is computed.

The [saved-assignment-to-figure walkthrough](docs/saved_assignment_plots.md)
connects the installed synthetic tutorial's output to three composable views,
complete quantitative exports and a hashed manifest. It runs no RFU assignment.
RFU-label presence requires compatible reference identifiers, or explicitly
reference-qualified identities; missing legacy reference metadata is reported
as unverified. See the [reference policy](docs/visualization.md#ordered-presence-plrfu_longitudinal_presence).

## Application gallery

[Five reproducible applications](docs/applications.md) connect native scverse
annotation, sequence/repertoire characterization, longitudinal measurement,
supplied transcriptional context and regulatory-QTL evidence. Each page section
explains inputs, public API code, count units and interpretation; a runnable
notebook and script export editable PDF/SVG, PNG, source tables and audits.

| Native scverse | Receptor/RFU characterization |
| --- | --- |
| ![Four synthetic cells with native chain-aligned mock assignments.](docs/images/applications/native.png) | ![Synthetic V calls, spectratypes and observed-identity membership.](docs/images/applications/sequence.png) |
| Longitudinal measurement | Regulatory evidence |
| ![Observed-AA-plus-V versus RFU presence in one invented donor.](docs/images/applications/longitudinal.png) | ![Different invented variants support different molecular layers of one RFU.](docs/images/applications/regulatory.png) |

All gallery previews are **synthetic**. The [transcriptional-context application](docs/applications.md#4-single-cell-transcriptional-context) also uses invented
coordinates and labels. For real cells and original RNA coordinates, use the
[public reader notebook](docs/public_scverse_notebook.md): acquire the documented
source and either a matching verified saved assignment/manifest or an authorized
external RFU backend. There is no silent mock fallback. Biological data, executed
biological notebooks and upstream model assets are excluded from the distribution.

Experimental regulatory development extends local evidence access with explicit
source coverage, optional Parquet, aligned locus tracks, three-unit overlap and
variant-to-target association networks. An executable synthetic notebook accompanies
the public plotting recipe. See the [synthetic workflow and limits](docs/regulatory_local_evidence.md).
These interfaces are unreleased; install the reviewed source containing them.
