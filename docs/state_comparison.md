# Compare TCRβ sequence concentration between two states

What fraction of memory CD8 cells in an RFU share its most frequent
donor-specific TCRβ sequence identity?
How does that concentration compare with naive CD8 cells in the same RFU?
Use this experimental comparison with any two exact cell-state labels.

## What is counted?

A repertoire functional unit (RFU) groups sequences assigned the same label
under a fixed RFU reference. Each RFU can include multiple TCRβ sequences
from multiple people.

- **Cell** means one qualifying input observation with a globally unique cell ID.
  Reused barcodes must be scoped to their source libraries. Uniqueness of recorded
  IDs alone cannot establish that technical libraries contain independent physical cells.
- **TCRβ sequence identity** combines the exact recorded nucleotide sequence,
  TRBV and TRBJ calls, without donor. This is distinct from the donor-specific
  identity counted below and from a paired αβ clonotype.
- **Contributing donor** means a person represented by a distinct donor ID
  with at least one qualifying cell in that RFU and state. Use one stable ID
  per person across tissues, samples and libraries. The same person can count
  once in each state. Equal donor counts can refer to different people.
- **Donor-specific TCRβ sequence identity** combines the donor ID with the
  recorded TCRβ CDR3 nucleotide sequence and the TRBV and TRBJ gene calls.
  These four fields must match exactly. Multiple cells with the same identity
  count as multiple cells but one identity, including across pooled tissues.
  The same sequence and gene calls in two people count as two identities.
  Neither tissue nor cell state is part of the default identity.
- **Leading identity share** is the largest number of cells carrying one
  identity divided by all qualifying cells in the same RFU and state, pooled
  across contributing donors. Choose the maximum separately for each state.
  The two maxima can come from different people and different sequences.
  If several identities tie for first, the numerator is the count of one of
  them. For a missing state the share is undefined.

For example, suppose a state has six cells in an RFU. Donor A contributes
four cells with one sequence and gene-call combination. Donors B and C
each contribute one cell. There are three donors, three donor-specific
identities and six cells. The leading identity share is 4/6 (66.7%), even
if donor B has the same sequence and gene calls as donor A.

The default identity uses a single selected β chain per cell. It does not
establish the paired αβ receptor, common clonal ancestry or antigen specificity.
When overriding `identity_cols`, report the actual fields. The donor ID is
always included separately. The `total_identities` and `state_identities` fields
therefore count donor-specific identities, not pooled sequence-only identities. State the inclusion criteria and whether tissues
were pooled.

See [input validation](state_support.md)
for assignment flags, reference consistency and identifier types. The
[synthetic example](#synthetic-round-trip) includes both overlapping and
disjoint sets of contributing donors.

## Compare states within a donor and tissue

A shared donor can contribute the first state in one tissue and the second
elsewhere. The pooled API keeps all cells of an eligible RFU, including
cells from people contributing just one state. To compare states in the
same person and tissue, run the separate example calculation below.

```bash
python examples/matched_rfu_states.py
```

The {download}`example script <../examples/matched_rfu_states.py>` uses an
AnnData object with invented assignments. It supplies the selected chain's
recorded junction in `identity_cols=("junction_nt", "TRBV", "TRBJ")`.
An AIRR junction can include flanking residues beyond canonical CDR3
boundaries. Preserve the source field and state its definition explicitly.
The example checks paired states on the complete input before grouping.

- **Composition.** In RFU1, 9 of 19 observations are memory CD8 cells. The
  denominator includes a third state.
- **Concentration.** The largest memory identity accounts for 4 of the 9
  memory cells. In one tissue of D1, the two states have six cells and
  three identities each. Their identity counts are 4, 1, 1 and 2, 2, 2.
  Equal totals can therefore yield different leading shares.
- **Joint coverage.** Four of the nine donor–RFU–tissue combinations
  containing at least one target state contain both. RFU3 has equal donor
  counts, one shared donor and two shared tissues, yet no joint comparisons.
  A one-cell state paired with another one-cell state forces a tie.
  Missing comparisons stay missing.

For each comparable combination, subtract the naive leading share from
the memory leading share. Average across tissues within each donor and
RFU, then across RFUs within each donor, then across donors with estimates.
The donor differences are −1/6 for D1 and +1/2 for D2. D3 has no estimate.
The equal-donor mean is +1/6, or +16.67 percentage points. Giving each
combination equal weight would give +1/12. These synthetic numbers illustrate
the calculation and carry no biological inference.

## Synthetic round trip

From a local checkout containing these APIs, install the plotting extra into
an active virtual environment. Use an output directory that does not exist.

```bash
python -m pip install '.[plotting]'
python examples/paired_rfu_states.py --outdir ../synthetic-state-pairs
```

The script saves and reloads AnnData before exporting the paired table,
counts and figure. All five invented RFUs have equal donor counts between
states. Only three have identical sets of donors. One RFU has a single
cell per donor in each state, forcing a tie in leading identity share.
Pooling cells from the same set of donors still weights larger contributions
more heavily. A within-person estimate requires a separate comparison.

## Run the analysis

Start with an in-memory AnnData object containing one qualified primary
TRB record per unique observation. Supply donor, state, RFU, reference ID,
CDR3 nucleotide, TRBV and TRBJ fields in `obs`. Include **all states** in
each RFU so that receptor, donor and cell fractions keep their denominators.
The comparison validates every row and expands only the two requested labels.
The `max_rows` safeguard still counts the full state grid, including every
observed state for each RFU and each contributing donor–RFU pair.
To measure this computation with invented observations, run
`python benchmarks/state_comparison.py --states 100` in the source checkout
with the package installed. Repeat with `--states 2` to test a two-label input.

```python
import scrfu

scrfu.tl.rfu_state_comparison(
    adata,
    states=("Naive CD8", "Memory CD8"),
    state_col="state",
    donor_col="donor",
    rfu_col="rfu",
    reference_col="reference_id",
    identity_cols=("cdr3_nt", "TRBV", "TRBJ"),
    min_donors=3,
    key_added="cd8_states",
)
print(adata.uns["cd8_states"]["counts"])
ax = scrfu.pl.rfu_state_comparison(adata, key="cd8_states")
```

Use the exact labels in your data. An absent label raises an error.
The default cell key is the observation index. Supply `cell_col` for
another globally unique identifier. Set `inplace=False` to return a
result with `pairs`, `counts` and `params` without writing to AnnData.
This is also the route for a DataFrame or an AnnData view.

When starting with [Scirpy chain assignments](scverse_storage_schema.md),
resolve chain selection upstream. Transfer V, J, nucleotide junction and
RFU from the **same selected TRB**, and check qualification. For the native
summary use `rfu_col="scrfu_rfu_label"` and supply the actual reference in
`obs`. In MuData pass the prepared AnnData modality. This function reads no
expression matrix, chooses no chain, and leaves `uns["scrfu"]` and `obsm`
untouched. Recompute after changing observations, selection or annotation.
To replace an earlier comparison use `overwrite=True` or a fresh key.
The input digest distinguishes numeric identifiers from equal-looking text and
ignores only storage encoding changes such as categorical strings. Plotting rejects
edited relevant fields, added/removed recognized assignment flags, and a conflicting
native reference. Older staged H5AD comparisons without `obs_digest_schema="typed-v2"`
must be recomputed from the selected observations; their exported counts remain
readable. Unrelated observation columns do not invalidate the result.

Recognized chain, primary-chain, qualification and reference-coverage flags are
checked when supplied. Their absence is not evidence that these conditions were
verified: selecting qualified primary TRB rows remains the caller's responsibility.
The explicit `reference_id` argument checks the supplied reference column; it does
not replace a missing column. No reference correspondence is inferred.

## Read the paired results

Each row of `pairs` represents one RFU. First and second follow the order
of `states`. A positive `delta_top_share` means more concentration in the
second state. Missing entries
after leader removal indicate that no cells remained in the RFU.

| Plot metric | Denominator |
|---|---|
| `top_share` | Cells of that state in the RFU. The numerator is the cell count of the most frequent donor-specific identity. |
| `cell_fraction` | All cells in the RFU |
| `identity_fraction` | All donor-specific TCRβ identities, one vote each split across their states |
| `donor_fraction` | All donors with the RFU, averaging their within-donor fractions |
| `cell_fraction_without_top` | All cells remaining after the state leader is removed across all states |

Ties follow [state support](state_support.md). A missing state in one
RFU gives zero state cells and undefined leading share. Excluded RFUs
remain visible in `pairs`. A single identity accounts for a majority only when
its share is **strictly greater than one half**. This differs from
the state itself occupying most cells in the RFU.

The `counts` table reports the eligible number, dominance in each state,
both, first only, second only, and neither. It also counts RFUs where the
leading share is higher in the first state, higher in the second, or tied,
regardless of the 50% cutoff. The `forced_tie_one_cell_per_donor` column
counts a subset of ties. With equal numbers of cells and just one cell per
donor in both states, the two leading shares must be equal. The same flag
appears in `pairs`. These counts always refer to leading shares even if
the plot displays a different metric. The plot uses the same rule names.

- `eligible` requires the minimum donor count separately in both states.
  Set `min_shared_donors` to require overlapping donors as well.
- `equal_donor_counts` requires identical numbers of contributing donors.
- `equal_donor_identity_counts` requires equal counts of donors and of donor-specific identities.
- `equal_donor_cell_counts` requires equal counts of donors and of cells.
- `same_donor_set` requires the very same donors in both states.

The last four rules filter the original eligible set independently.
Support filters select RFUs without removing cells from selected RFUs.
Equal counts alone do not imply matching people. A pooled difference may
reflect expansion, sampling, tissue composition or annotation. Interpret
these summaries descriptively. They provide no test of antigen specificity.

```python
scrfu.pl.rfu_state_comparison(
    adata, key="cd8_states", match="equal_donor_cell_counts",
    metric="top_share", labels=("Naive CD8", "Memory CD8"),
)
```

Points above the line have a larger value in the second state. The area
increases with the logarithm of the number of coincident RFUs. Use a
supplied Matplotlib `ax` for multipanel plots. Plotting requires the
optional plotting dependencies.

The [synthetic script](#synthetic-round-trip) also works outside the checkout
with a non-editable installation. It exports two tables, editable PDF/SVG
and a PNG without real assignments or an expression model. The API is absent
from v0.4.1.
