# Reader notebook: public AIRR and RNA context

The {download}`reader notebook <../examples/public_scverse.ipynb>` and its
{download}`sibling helper <../examples/public_scverse.py>` use the first 128 GEX
observations, in stored order, from Scirpy's genuine `wu2020_3k` example. This is
a software demonstration, not a representative cohort analysis. The source
contains 3,000 TCR-containing cells, not all RNA cells. Both UMAP views consume
the saved `X_umap_orig` coordinates. No embedding or clonotypes are computed.
See the [Scirpy dataset documentation](https://scirpy.scverse.org/en/stable/generated/scirpy.datasets.wu2020_3k.html)
and [original Scirpy walkthrough](https://scirpy.scverse.org/en/stable/tutorials/tutorial_3k_tcr.html).

## Install and acquire the inputs

These files belong to unreleased development, not published v0.4.1. Follow the
[development clone and installation route](visualization.md), using a reviewed
checkout containing this notebook. An unpushed review commit is not remotely
installable. In that checkout, with its environment active:

```bash
python -m pip install '.[scirpy,mudata,plotting]' nbformat nbclient ipykernel jupyterlab
git rev-parse HEAD
python -c 'import scrfu; print(scrfu.__version__, scrfu.__file__)'
```

Install non-editably; the helper rejects imports from checkout `src`. Keep the
notebook and helper together. They can be copied to any working directory, with
inputs and outputs elsewhere. Open it with `python -m jupyterlab` from the
installed environment and use its Python kernel. No private workstation paths
are embedded. Optional notebook tools are not core dependencies.

Acquire `wu2020_3k.h5mu` from
[Figshare v2](https://doi.org/10.6084/m9.figshare.22249894.v2),
[file 39541225](https://ndownloader.figshare.com/files/39541225), under the source's
applicable terms. Expected SHA256:
`a28195a12c9758ac738d3583626694020059d8c33691354ccfa6403110ced566`.
The notebook checks it before any operation. A previously retained publisher
metadata record identified CC BY 4.0; both the live article and v2 APIs queried
on 2026-12-04 returned null license value/name/URL fields for the same file
(identical size and checksum). This is an unresolved metadata
discrepancy, not a new permission grant. Confirm the publisher's terms before
redistributing a slice or derived biological output. Neither data nor executed
biological notebook outputs are distributed with scRFU.

Choose exactly one mode in the configuration cell (or set its environment
variables before starting Jupyter):

| Mode | Required inputs | Execution |
| --- | --- | --- |
| `saved` (default) | `SCRFU_PUBLIC_SOURCE`, `SCRFU_PUBLIC_SAVED` H5MU, and matching `SCRFU_PUBLIC_MANIFEST` JSON | Verify input/output hashes, aligned source chains, reference, standard mode, threshold 0.6 and ambiguity-aware policy. No RFU execution. |
| `fresh` | `SCRFU_PUBLIC_SOURCE` and explicit `RFU_DIR` | Run productive TRB assignment for only these 128 cells through the external backend. No mock fallback. |

Use a new `SCRFU_PUBLIC_OUTPUT` directory; existing outputs are not overwritten.
There is no hosted scRFU saved-assignment download. Obtain an authorized matching
H5MU/manifest from your prior run, or use fresh mode once and then reuse its
`annotated.h5mu` and `run_manifest.json` in saved mode. The matching full-source
outputs from `examples/scirpy_public_smoke.py` also satisfy this contract.

Fresh mode requires the separately installed R backend and model assets described
in [first real RFU run](first_real_rfu.md). The verified upstream revision is
`ff7a1ea6aca28444a7ff8ec7ef09745e7341f99d`. Its
[license](https://github.com/s175573/RFU/blob/ff7a1ea6aca28444a7ff8ec7ef09745e7341f99d/LICENSE)
permits academic research use and excludes commercial use and use by for-profit
entities. scRFU's MIT license covers its own code and synthetic fixtures only.
The notebook expects RFU reference identity
`sha256:5ea34fbc59ee64f9703911c153006e7b9a35c8b0e12339975cc6e1209cf74395`;
a different/unverified reference fails rather than being relabeled.

## What the reader sees

1. Inspect the MuData modalities, cell order, native schema and reference identity.
   Source chains stay in AIRR `obsm['airr']`; aligned results stay in
   `obsm['scrfu']`. Cell summaries are explicitly ambiguity-aware.
2. Read all-cell coverage before selecting RFUs. Qualified, below-threshold,
   ineligible and ambiguous states remain distinct; the denominator is all 128
   selected cells. Missing status is labeled unverified, never qualified.
3. Display the saved RNA embedding by status and highlight three RFUs selected
   by qualified unambiguous cell count. Exact chosen labels are recorded. The
   same palette is reused for the cell-count bar and spectratype.
4. Compare units: the bar counts qualified unambiguous cells; the spectratype
   includes all qualified productive TRB chains and weights unique AA+V
   identities within each selected RFU. Multiple chains are retained explicitly.
   AA+V is not a paired-chain clonotype. Most RFUs in this small slice are sparse;
   these displays do not establish functional equivalence or antigen recognition.
5. Save PDF/SVG/PNG, coverage/count/denominator/exclusion TSVs, a manifest and an
   annotated H5MU. Reload it and verify cell order, chain records, schema and
   original coordinates. Historical saved execution versions remain historical.

The prepared quantities used for drawing are also exported. RFU scores are
saved similarity scores, not calibrated biological confidence. No expression,
QTL, cohort assignment or prediction analysis is part of the notebook.

The earlier [3k-cell smoke route](saved_assignment_plots.md)
remains available for a larger optional interoperability check. The entirely
[synthetic native tutorial](scverse_tutorial.md) remains the offline first step.
The [five-application gallery](applications.md) provides redistributable synthetic
previews; it is separate from this genuine-data route. See the
[warning review and release checklist](release_review_0.5.md) for the upstream
Awkward/MuData warnings and unresolved redistribution requirements.
