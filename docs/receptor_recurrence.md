# Observed receptor recurrence under a fixed grouping

`scrfu.tl.receptor_group_recurrence()` is an experimental descriptive interface.
It supplements total-variation measurement with detected group union (U),
recurrence (P), and recurrent groups lacking a shared observed receptor (H).
The result does not establish lineage replacement, antigen recognition or
biological equivalence. It performs no assignment, randomization or depth adjustment.

Supply two **observed** endpoint count Series indexed by the same exact identity
definition, plus one fixed map. Missing visits are not empty observed samples.
Declare the count unit and the map's reference namespace; the API cannot establish
cross-reference correspondence from equal labels. Never combine publication and
local RFU labels without verified correspondence. A single declared namespace is
provenance, not a new independent reference-validation result.

```python
import pandas as pd
import scrfu

before = pd.Series({"invented_a": 6, "invented_b": 4})
after = pd.Series({"invented_a": 3, "invented_c": 7})
fixed = pd.Series({"invented_a": "group1", "invented_b": "group2",
                   "invented_c": "group2"})
result = scrfu.tl.receptor_group_recurrence(
    before, after, fixed, counting_unit="reads",
    identity_definition="invented exact receptor keys",
    reference_identity="synthetic fixed map v1", detection_threshold=2,
)
assert (result.summary["U"], result.summary["P"], result.summary["H"]) == (2, 2, 1)
print(result.groups)
print(result.audit)
```

For compound identities use object tuples (`pd.Index(keys, tupleize_cols=False)`),
not delimiter concatenation. Identity definitions such as AA+V, AA+V+J and
nucleotide+V+J are different measurements. Paired-chain clonotypes require an
independently established identity; the function never calls clones.

The positive integer detection threshold applies only to group detection.
Receptor sharing uses positive counts; normalized mass uses complete endpoint
totals. H/U and H/P retain their distinct denominators and are undefined when
their denominators are zero. All normalized masses are undefined if an observed
endpoint has zero retained mass. With explicit `unmapped="condition"`, excluded
mass and original totals remain in the audit/summary; unmapped receptors are
never pooled into a fabricated stable group.

`groups` partitions signed normalized change into lost-receptor mass,
shared-receptor change, and newly observed receptor mass. `summary` also partitions
aggregation cancellation into recurrent groups with shared receptors, recurrent
groups without shared receptors, and groups outside detected recurrence.
These are accounting identities, not an inferred mechanism. Integer counts and
totals must fit exactly in the supported double-precision range (at most 2**53−1).

This API does not reproduce matched null controls, leave-one-donor-out analyses,
age associations or study-specific eligibility rules. Keep those protocols and
their saved outputs separate. Experimental paired CD4/CD8 trajectories remain
in `scrfu.trajectory`; tissue and phenotype functions remain in their named
modules rather than acquiring duplicate `tl` aliases.
