# Observed isotype changes within ALFUs

`scrfu.alfu_isotype.summarize_alfu_isotype_changes` is an experimental accounting
interface for the existing [paired-profile ALFU prototype](alfu.md). It measures
isotype distributions among cells with an assigned paired profile. It does not
infer a B-cell lineage tree, class-switch direction or antibody function.

## Run the synthetic example

Install this development checkout with `python -m pip install .` and run
`python examples/alfu_isotype_changes.py --outdir ../synthetic-isotypes`
from its root. Use an unused directory. The script builds an invented
chain table and roster, retains one rejected cell and a missing isotype,
and saves coverage, composition, changes and a hashed manifest.

For the two observed endpoints with assignments, IgM accounts for 3 of
4 cells at baseline and 1 of 5 later. Giving each external lineage equal
weight changes those fractions to 1/2 and 1/4. An intermediate observed
visit has a heavy chain alone. The next visit is unavailable. This single
invented donor illustrates the accounting and cannot evaluate transfer.

## Inputs and composition

Pass the complete `apply_alfu_reference` output, including rejected cells, the
same `ALFUReference`, and an independent visit registry with `donor`, `visit`,
finite `order` and boolean `observed`. The existing reference, assignment and
visit validators are reused. A stored isotype may be missing; nonmissing calls
must be normalized by `prepare_alfu_cells`. Input objects are unchanged.

```python
from scrfu.alfu_isotype import summarize_alfu_isotype_changes

# assigned = scrfu.alfu.apply_alfu_reference(prepared_cells, reference)
# visits: independently observed donor/visit/order/observed records
result = summarize_alfu_isotype_changes(assigned, visits, reference)
coverage = result.coverage
composition = result.composition
changes = result.changes
audit = result.audit
```

Lineage labels must have the same external definition across a donor's visits.
Never join library-specific `clonotype1` labels across libraries on spelling
alone. A library-qualified clonotype or an exact paired receptor identity may
be used for a clearly labelled sensitivity analysis; neither is automatically
a biological lineage. Donor identities always remain separate. The cell roster
must distinguish libraries with reused barcodes before preparation. Ambiguous
partners are preserved as excluded cells, not resolved by this function.

| Result | What it records |
|---|---|
| `coverage` | All declared visits; source, eligible and assigned cells, assigned lineages, known and missing isotypes |
| `composition` | Each observed donor/visit/profile, both weights, all observed normalized isotypes plus an explicit missing category |
| `changes` | Adjacent and first-to-last intervals, the whole assigned repertoire and each profile seen at either endpoint |
| `audit` | Reference digest, namespace, complete count units/denominators, exclusions and interpretation limits; JSON serializable |

Cells count once for `counting_unit="cell"`. For `"lineage"`, each donor-specific
external lineage contributes one vote split among its observed isotypes in
proportion to its cells. A lineage with three IgM and one IgG1 cell contributes
0.75 and 0.25. Missing calls also receive their share of that vote. The missing
category uses `isotype=None` and `isotype_missing=True`, so it cannot collide
with an actual call. The displayed fractions include missing calls and sum to
one within each observed profile/weighting stratum.

An observed sample with no assignments has zero assigned counts and an undefined
fraction. An unobserved visit has missing counts and fractions. Zero isotype
counts within a nonempty assigned stratum are measured zeros. Fractions are
conditional on assignment; coverage retains the full original source denominator.

## Conserved interval accounting

For either weight, let `earlier_all` and `later_all` be the full endpoint
fractions. Restrict each endpoint to the intersection of external lineage labels
to obtain `earlier_shared` and `later_shared`. For each isotype:

```text
remove_earlier_only = earlier_shared - earlier_all
within_shared      = later_shared   - earlier_shared
add_later_only     = later_all      - later_shared
total_change       = later_all      - earlier_all
```

The three components sum to `total_change` under the same weights. Their signs
describe changes in composition; they are not causal contributions or directions
of cell differentiation. Even the shared component may reflect changes in which
cells were sampled from a lineage. A pair with no shared lineage has a measured
total change but undefined components (`status="no_shared_lineage"`). Missing
visits and empty assigned strata use `unavailable_visit` and `no_assigned_cells`.

Outputs contain donor identifiers, though no cell, sequence or lineage IDs.
Keep donor-level tables private when required; build aggregate publication tables
separately. `max_rows` bounds the combined output before category expansion.
No embedding, model, SHM estimate, antibody affinity or statistical test is fit.
