# How many receptors support an RFU state?

A large share of cells in one T-cell state can arise when many cells carry the
same receptor. Compare three ways of counting cells in each RFU and ask how
much the result changes when you remove the most frequent receptor in that
state. This experimental analysis is available in the development checkout.

## A synthetic example

Three cells in donor A carry the same receptor and have a memory annotation.
Two other receptors occur once each in cells annotated as naive.

```python
import anndata as ad
import pandas as pd
from scrfu import tl

cells = pd.DataFrame(
    {
        "donor": ["A", "A", "A", "A", "B"],
        "state": ["memory", "memory", "memory", "naive", "naive"],
        "cdr3_nt": ["AAA", "AAA", "AAA", "CCC", "GGG"],
        "TRBV": "V1",
        "TRBJ": "J1",
        "rfu": "RFU1",
        "reference_id": "synthetic",
    },
    index=["a1", "a2", "a3", "a4", "b1"],
)
adata = ad.AnnData(obs=cells)
result = tl.rfu_state_support(adata, cell_col=None, reference_id="synthetic")
row = result.summary.set_index("state").loc["memory"]
assert row.cell_fraction == 3 / 5
assert row.identity_fraction == 1 / 3
assert row.donor_fraction == (3 / 4 + 0) / 2
assert row.cell_fraction_without_top == 0
print(result.by_donor)
```

Memory cells account for 60% of this RFU. Only one of three receptor identities
supports that annotation, and all three memory cells come from donor A.
Removing the leading receptor leaves two naive cells.

## Prepare the input

Pass a DataFrame or an AnnData object with these fields in `obs`. The function
leaves the object unchanged and reads no expression matrix. Join annotations
by globally unique cell IDs, including library prefixes for reused barcodes.
Use the `cell_id` column or set `cell_col=None` to use the index.

Select one qualified primary TRB chain per cell upstream. Include **all**
states for the RFUs under study. Every row needs a donor, state, canonical
RFU label and explicit reference identifier. The function rejects mixed
references, conflicting RFU assignments and failed qualification flags.
Use `identity_cols=("junction", "v_call", "j_call")` for corresponding AIRR
fields. Keep the nucleotide junction and both gene calls whenever available.
One identity in two donors counts twice. A shared beta-chain identity alone
cannot establish a shared lineage or antigen.

Apply the same cell selection and state definitions across groups. Run the
analysis separately per visit or compartment if these define separate
questions. Without that split the function pools all input cells per donor.

## Validate observations before counting

Support and [paired comparisons](state_comparison.md) check `chain` and
`is_primary` when supplied. Use qualified primary TRB rows. A missing status
column leaves selection to the caller. The routines check `threshold_pass`,
`pass_thr`, `rfu_pass_threshold`, `assignment_status` and
`reference_coverage_status` when present. Selecting `scrfu_rfu_label` also
checks `scrfu_threshold_pass` and `scrfu_assignment_status`. A different
`*_rfu_label` prefix selects its corresponding flags. Do not use Boolean
values as IDs. Python can combine `True` with `1` in the same group.

With AnnData, the observation reference must agree with any
`uns["scrfu"]["reference_identity"]`. Keep the object intact for this check.
Passing only a DataFrame drops access to `uns`. These checks verify consistency
of the supplied identifiers and cannot authenticate a reference model.

## Read the two tables

`summary` contains one row per observed RFU and state. `by_donor` includes
each state for each donor carrying that RFU. A donor carrying the RFU in
other states contributes zero to a state with no observed cells. Donors
without that RFU are outside the denominator. Only states observed somewhere
in the input appear. The default limit of 5 million combined output rows
guards against using a high-cardinality field as the state label.

| Measure | Meaning within this RFU |
| --- | --- |
| `cell_fraction` | `state_cells` divided by `total_cells` |
| `identity_fraction` | Average fraction of cells in this state across donor-specific receptor identities. An identity with three memory and one naive cell contributes 0.75 memory and 0.25 naive votes. |
| `state_identities`, `total_identities` | Identities represented in this state and anywhere in the RFU. An identity can occur in multiple states. |
| `donor_fraction` | Mean of the donor cell fractions, with one vote per donor carrying the RFU |
| `state_donors`, `total_donors` | Donors represented in this state and anywhere in the RFU |
| `top_identity_cells`, `top_identity_ties` | Largest number of cells from one donor-specific identity in this state and number of identities tied at that count |
| `top_identity_total_cells` | All cells of the leading identity across states. Ties use the largest such total. |
| `cell_fraction_without_top` | Fraction after removing that identity from both the state and the whole RFU. An empty denominator gives NaN. An absent state has no leader and keeps fraction zero. |

The leading identity can differ by state. The fractions after removal
therefore need not sum to one. Donor counts and the equal-donor fraction
appear only in the pooled table. These descriptions are conditional on
observing the RFU. For comparisons with a matched background, see the
[tissue and phenotype guide](tissue.md).
