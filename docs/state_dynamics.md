# Receptor recurrence and transcriptional state

`scrfu.tl.rfu_state_dynamics()` is an experimental descriptive preparation API.
It separates recurrence of an RFU from reobservation of an exact receptor and
from a change in a supplied state annotation or numerical score. It does not
assign RFUs, call clones, fit an embedding or derive scores from an expression
matrix. Use the same scientifically defined state and score across samples.

## Prepare selected cells and observed samples

Pass a DataFrame or AnnData with the fields in `obs`. The default identity is
**donor + literal TRBV + literal TRBJ + CDR3 nucleotide**. An identical receptor
in another donor is a different observation. The receptor key does not contain
the visit, so it can be reobserved, but observations are compared separately
within tissues. A primary beta-chain identity is not a paired alpha/beta clone,
a surviving cell or evidence of shared antigen recognition.

Select one qualified primary TRB row per cell upstream. The default `chain_col`
requires the literal value `TRB`; `chain_col=None` records a caller declaration
when the column is unavailable. Supplied `assignment_status`, `pass_thr`,
`rfu_pass_threshold`, `reference_coverage_status` and `is_primary` fields must
agree with selection. Use `qualification_col` for another saved boolean flag.
Both dynamics functions also check `threshold_pass` and the status and threshold
flags for the selected `*_rfu_label` prefix when supplied. A declared native
`uns["scrfu"]["reference_identity"]` must match the observation reference.
See [observation checks](state_support.md).
Use categorical V/J calls as stored. Boolean identifiers are ambiguous and fail
validation before grouping.
The function never chooses a threshold or silently removes failed records.
If no status column is supplied, qualification is caller-declared and recorded
as such; it is not independently verified.

Missing identity components or state labels are rejected. An explicit state
label such as `unknown` remains a category; it is not silently excluded.
Multiple selected rows for one cell fail, including multiple beta chains.
Reused barcodes need an explicit `library_col` or globally unique cell IDs.
`cell_col=None` uses the observation index. Metadata values and structured
identity tuples retain their types; identifiers are not matched by stringifying
or concatenating them.

Declare the observed donor/tissue/visit design **before qualification filtering**
through `sample_metadata`. Rows in that table mean observed profiles, unless an
optional complete boolean `observed` field says otherwise. Without this table,
only profiles with selected cells are known observed. `visit_order` declares
order, not observations. The function compares only adjacent declared visits.
History in *any earlier* visit is a different estimand and is not inferred here.

A declared observed profile with no selected cells has zero counts and undefined
fractions. An unavailable profile has missing counts, not zero. The count grid
uses all RFUs observed in the supplied selected input across the declared
donor/tissue/visit design. No new group is learned. Consider the `max_rows` guard
before using a high-cardinality state field or a large reference-wide display.

## A small invented example

```python
import pandas as pd
from scrfu import tl

cells = pd.DataFrame({
    "cell_id": ["a0", "a1", "b0", "b1"],
    "donor": "invented donor",
    "tissue": "invented tissue",
    "visit": ["before", "before", "after", "after"],
    "TRBV": "V1", "TRBJ": "J1",
    "cdr3_nt": ["identity A", "identity B", "identity A", "identity C"],
    "rfu": "RFU1", "reference_id": "synthetic fixed map",
    "chain": "TRB", "pass_thr": True,
    "state": ["low", "low", "high", "high"],
    "invented_score": [0.0, 2.0, 4.0, 6.0],
})
design = cells[["donor", "tissue", "visit"]].drop_duplicates()
result = tl.rfu_state_dynamics(
    cells, visit_order=["before", "after"], sample_metadata=design,
    score_cols=["invented_score"],
)
assert result.intervals.shared_identities.item() == 1
assert result.intervals.earlier_only_identities.item() == 1
assert result.intervals.later_only_identities.item() == 1
assert result.scores.total_change.eq(4).all()
```

The identity labels, RFU, scores and annotations above are invented. They do not
represent sequence-derived RFU assignments or a fitted biological example.

## Output tables and denominators

`RFUStateDynamicsResult` contains:

| Field | Unit and interpretation |
|---|---|
| `profiles` | One donor/tissue/declared-visit row: observation status, selected cells and exact donor-specific identities. |
| `intervals` | One donor/tissue/adjacent-interval/RFU row: endpoint counts, shared and endpoint-only identities, RFU recurrence, mixed shared/new membership, and reobserved fractions of later cells or identities. |
| `members` | One observed identity in the endpoint union: structured identity, cell counts and `shared`, `earlier_only`, `later_only`, or `unavailable` status. This contains receptor-level information; it is not an anonymous review table. |
| `states` | One endpoint/RFU/observed state category: cell and identity support, fractions and dominant-identity sensitivity. Zero states are retained; zero denominators stay undefined. |
| `scores` | One interval/RFU/score/weighting row: endpoint means, measured denominators, a three-part decomposition and dominant-identity sensitivity. |
| `support` | Donors in the declared design, with both observations, with a recurrent RFU, and with shared identities. Zero-RFU donors with observed samples count in the design denominator. |
| `audit` | Identity columns, reference, declared selection, observed design, score missingness, weights, output bound and interpretation. |

Cell weighting assigns one vote per selected cell. Equal-identity weighting first
averages within each exact donor-specific receptor at that endpoint, then gives
each identity one vote. An identity spanning two states splits its vote by its
cell proportions. These are different measurements, not interchangeable
abundance estimates. The `support` denominator is the declared observation
design; the separate [`rfu_state_support()`](state_support.md) conditions its donor
denominator on observing that RFU.

The dominant identity here is the receptor with the largest **total** endpoint
cell count within that donor/tissue/RFU. Ties use deterministic literal typed
identity ordering. Removing it removes all its cells and state annotations.
Empty remaining denominators are undefined. This differs intentionally from
`rfu_state_support()`, whose sensitivity removes the leading identity for each
target state and therefore can remove different identities across state rows.

## State-change decomposition

Let `A` and `B` be the earlier and later means under the chosen weighting.
Let `SA` and `SB` be their means restricted to the shared observed identities.
The result reports:

- `earlier_only_component = SA - A`;
- `within_shared_component = SB - SA`;
- `later_only_component = B - SB`.

Their sum is `total_change = B - A`. This is a telescoping descriptive identity,
not a causal partition. The within-shared term can include changing abundance
among shared receptors under cell weighting. Equal-identity weighting removes
that abundance weighting, but does not track individual cells.

No shared identity means no shared anchor: all three components are undefined,
even when both endpoint means and their difference exist. Nullable numerical
scores exclude only those measurements. The result reports measured cell and
identity counts, and `audit.score_missingness` records the missing inputs.
If the shared anchor lacks measurements, decomposition is also undefined.
Nonnumeric values, booleans and positive/negative infinity fail.

Reference metadata must be complete and consistent. These checks establish one
declared RFU namespace; they do not verify upstream asset hashes or equivalence
to a publication-specific RFU numbering. No relationship to genetic labels is
inferred. Missing visits, sampled absence and biological disappearance remain
different interpretations.

For reusable synthetic exports and a simple figure composition, run
{download}`examples/single_cell_state_dynamics.py <../examples/single_cell_state_dynamics.py>`
from the source checkout containing this development example. It saves figures
only when explicitly executed; the preparation API does not save or show plots.

## Bounded output for a complete cohort

The dense API keeps its default `max_rows=5_000_000` guard. Use the experimental
`scrfu.tl.rfu_state_dynamics_batches()` when the complete grid is too large:

```python
stream = tl.rfu_state_dynamics_batches(
    cells, visit_order=["before", "after"], sample_metadata=design,
    score_cols=["invented_score"], batch_size=32,
)
profiles = stream.profiles  # Complete input and observation design, computed once.
for batch in stream.batches:
    # Consume these five tables, then release the batch before requesting another.
    interval_counts = batch.intervals
    receptor_members = batch.members
    state_fractions = batch.states
    score_changes = batch.scores
    donor_support = batch.support
```

`RFUStateDynamicsStream` provides `profiles`, the global `audit`, and the
single-pass `batches` iterator. Each `RFUStateDynamicsBatch` identifies its
`rfus` and contains `intervals`, `members`, `states`, `scores` and `support`.
The function writes no files. Members contain receptor-level information;
their export requires the permissions of the input. For memory-bounded use,
consume each batch and release it. Collecting batches or concatenating the
complete output requires memory for those retained tables.

The complete selected input, cell keys, identity-to-RFU consistency across
donors, reference, qualification flags, scores and observation design are
validated **before the stream is returned**. All per-batch bounds are also
checked before returning; an invalid later RFU cannot produce an earlier
partial result. A normalized copy isolates the stream from later input edits.
This is output streaming: the input and normalized working table still reside
in memory. `batch_size` counts whole RFUs. `max_rows` limits the conservative
row bound for each batch including the shared profiles table; a single RFU
that exceeds it still fails.

Every batch retains the same global state categories, including categories
absent from its cells, and the full declared design. Observed empty profiles
remain zeros with undefined fractions; unavailable profiles remain missing.
Profiles are never computed from shards. Donor support includes the complete
design denominator. No dummy cells or independent per-shard normalization is
used.

For a dense equivalent, keep `stream.profiles` once and concatenate each of
the five RFU-specific tables separately. Their keys are respectively
`reference_id, donor, tissue, visit_before, visit_after, rfu` for intervals;
those keys plus `identity` for members; `reference_id, donor, tissue, visit,
rfu, state` for states; interval keys plus `score, weighting` for scores; and
`reference_id, tissue, visit_before, visit_after, rfu` for support. Batches have
disjoint RFUs, so these keys must remain unique. Compare or sort by these keys;
batch order need not equal the dense row order. **Do not average batch
fractions or support counts.** The audit preserves all dense scientific
semantics and the full conservative output bound, adding batch size/count,
the largest batch bound, global state levels and the profiles-once policy.

### Iterator type

```{py:class} collections.abc.Iterator
The Python standard-library iterator interface, with `__iter__()` and
`__next__()` methods. This is a standard Python type, not an scRFU class.
See the [Python iterator documentation](https://docs.python.org/3/library/collections.abc.html#collections.abc.Iterator).

For `RFUStateDynamicsStream.batches`, each next item is an
`RFUStateDynamicsBatch`. Iteration is single-pass and stops after every RFU has
been emitted. Keeping the iterator does not itself collect its output tables.
```
