# Saved assignments to figures and auditable tables

`examples/plot_saved_assignments.py` connects the installed synthetic tutorial's
saved `assigned_receptors.tsv` to V usage, CDR3 spectratypes and ordered identity
presence. The plotting step never calls an RFU backend, infers qualification,
calls clones, fits an embedding or runs expression/biological analyses.

## Installation and execution

The published v0.4.1 lacks these plotting APIs. Follow the complete
[development clone/checkout/environment route](visualization.md) first.
This new example is supplied with this stabilization source change: while it is
unpublished, use the reviewed local checkout containing the script, not an
unpushed GitHub ref. The script is a source-checkout example, not a module in the
wheel. It imports a non-editable installed scRFU and rejects source-package
imports; no `PYTHONPATH` or `sys.path` injection is needed.

From the reviewed source checkout, with its virtual environment active:

```bash
SCRFU_SOURCE="$PWD"
python -m pip install '.[plotting]'
git rev-parse HEAD
cd /tmp
python -c 'import scrfu; print(scrfu.__version__, scrfu.__file__)'

# This separate producer uses only the packaged synthetic/mock fixture.
# Skip it when consuming an existing saved assignment file.
python -m scrfu.tutorial --outdir /tmp/scrfu-saved-input

# This consumer only reads saved observations and draws/exports them.
python "$SCRFU_SOURCE/examples/plot_saved_assignments.py" \
  --input /tmp/scrfu-saved-input/assigned_receptors.tsv \
  --assignment-manifest /tmp/scrfu-saved-input/run_manifest.json \
  --chain TRB --qualification-col pass_thr \
  --sample-col time --sample-order 0 1 --donor-col donor --donor d1 \
  --max-identities 1 --outdir /tmp/scrfu-saved-views
```

Choose fresh output directories. On Windows use absolute Windows paths and
PowerShell variables/activation in place of the Bash commands above.
Keep the source commit and installed version together with the output manifest.
A wheel/local-directory installation may not retain a Git commit in distribution
metadata; the example reports `unknown` instead of guessing from the script's
checkout. It also records hashes of the installed preparation/drawing modules.

## Selection, identities and provenance

The TSV is read with literal string identifiers, preserving leading zeros and
strings such as `NA`; empty fields remain empty. Required fields include
`input_row_id`, `cell_id`, `chain`, `cdr3aa`, `v_call`, `rfu_label`, the specified
donor/sample/qualification fields, and every requested identity column.
Record IDs must be unique and non-blank. Public preparation validates cell IDs,
selects the explicit chain, and requires one retained receptor per cell. It
uses the saved qualification boolean (`qualified_only=True`) without inferring
a threshold from scores. No extra productivity or primary-chain assumption is
made. Multi-chain ambiguity raises for the caller to resolve explicitly.

Observed donor/sample pairs are validated and retained from the original saved
input **before chain/qualification filtering**, then supplied as `sample_metadata`.
They are not generated from `sample_order` or a Cartesian product. An observed
visit with no qualifying rows has count/denominator zero; a visit absent from
the input stays unavailable/NaN. A zero denominator has an undefined normalized
fraction, never zero. Zero qualifying support does not establish biological
disappearance. The input must still contain at least one retained observation.

All panels use the same prepared input and **cell** counting unit. V usage and
spectratypes group by donor. The longitudinal panel defaults to RFU-label
identity; use `--identity-cols cdr3aa v_call` for literal AA+V identities or
`--identity-cols reference_identity rfu_label` for complete reference-qualified
identifiers. The [longitudinal reference policy](visualization.md) applies before
drawing. Namespace separation does not establish biological non-overlap, and
AA+V identities are not paired-chain clonotypes.

The supplied tutorial manifest must name and hash-match the assignment input.
Its `backend: mock` identifies synthetic mock assignments; `backend: rfu_repo`
identifies saved external-backend execution, even when its receptor inputs were
synthetic. Neither value is inferred from RFU labels. Without a matching supplied
manifest, backend/input provenance is `unknown`. A missing reference identifier
also remains unverified; an input manifest or an RFU number does not supply a
reference identity by inference. Keep real/private outputs under their own
sharing and access restrictions.

## Exports and independently known synthetic expectations

The figure has three panels and is saved as PDF, SVG and PNG. Quantitative
exports come directly from the prepared objects passed to the plotting APIs:

| Output | Meaning |
| --- | --- |
| `selection_exclusions.tsv` | Excluded record/cell IDs with source chain and saved qualification flag |
| `observed_design.tsv` | Distinct validated donor/sample pairs from the original input, before filtering; source policy is recorded in both audits and manifest |
| `vj_literal_pairs.tsv`, `v_counts.tsv`, `j_counts.tsv`, `vj_denominators.tsv` | Complete literal V/J calls, including missing calls, and all selected cells per donor |
| `spectratype_counts.tsv`, `spectratype_bins.tsv` | Length-bin counts with explicit bin edges; the last right edge is inclusive |
| `spectratype_denominators.tsv`, `spectratype_exclusions.tsv` | Input/valid-sequence denominators and missing/invalid sequence exclusions |
| `presence_counts.tsv`, `presence_denominators.tsv`, `presence_observed_samples.tsv` | Complete identity counts and donor/sample denominators; unavailable visits stay missing rather than zero |
| `presence_flows.tsv` | Two-visit first-only/both/last-only identity counts with detected-union denominators |
| `audits.json`, `figure_manifest.json` | Preparation/result audits, reference outcome, actual software versions, input/output hashes, identity definition, filters and display settings |

Compound identities use JSON arrays in `identity_json`, in the recorded column
order. Decode with `json.loads`; do not split a concatenated delimiter string.
This retains values such as `("a|b", "c")` and `("a", "b|c")` separately.

For the unchanged tutorial fixture, the saved flags exclude `r04` and `r08`,
leaving 10 cells: donor totals 3, 3 and 4. J calls are absent, so `Missing J`
accounts for all 10 cells rather than disappearing from the denominator.
All selected CDR3s have length 7. Sample denominators are `[2, 1]`, `[2, 1]`
and `[2, 2]` for donors d1, d2 and d3. Each donor has two observed RFU identities
in the paired union, of which one occurs at both visits. Reference metadata is
absent in this historical synthetic fixture, so its status is `unverified`.
These are fixture expectations, not biological findings or generic API promises.

`--max-identities 1` limits the displayed rows for d1 only. All donors, identities
and denominators remain in the exports. Missing CDR3s have explicit exclusions;
invalid amino-acid sequences raise under this example's default error policy.

## Next optional real-data walkthrough

The existing `examples/scirpy_public_smoke.py` accepts a saved Scirpy
[`wu2020_3k` MuData dataset](https://scirpy.scverse.org/en/stable/generated/scirpy.datasets.wu2020_3k.html),
with an `airr` modality and its jagged `obsm["airr"]` records. Its documented
[source file](https://scverse-exampledata.s3.eu-west-1.amazonaws.com/scirpy/wu2020_3k.h5mu)
is externally downloaded; follow the dataset's access/usage terms and citation.
The script requires the Scirpy, MuData and Awkward stack, R/`Rscript`, the wrapper
dependencies and the separately obtained pinned RFU implementation/model files.
Read [the real-RFU setup and upstream license boundary](first_real_rfu.md).

This is an opt-in **real-backend execution** route, separate from saved-assignment
plotting. No dataset download or real-data analysis is required to test the new example.
From the reviewed checkout with the environment active:

```bash
SCRFU_SOURCE="$PWD"
python -m pip install '.[scirpy,mudata]'
cd /tmp
curl --fail --location \
  https://scverse-exampledata.s3.eu-west-1.amazonaws.com/scirpy/wu2020_3k.h5mu \
  --output /tmp/wu2020_3k.h5mu
python "$SCRFU_SOURCE/examples/scirpy_public_smoke.py" \
  --input /tmp/wu2020_3k.h5mu --rfu-dir /path/to/external/RFU \
  --output-dir /tmp/scrfu-public-smoke
```

Expected outputs are `wu2020_3k_scrfu.h5mu`, `summary.tsv`, `run_manifest.json`
and the `rfu_cache/` directory. The script checks canonical/chain-aligned assignment
agreement and validates the saved/reloaded schema. The manifest records source
and output hashes, actual versions, chain counts, reference identity, assignment
parameters and the parity mismatch count. These documented outputs are not a
claim that this optional real-data route was executed during stabilization.
