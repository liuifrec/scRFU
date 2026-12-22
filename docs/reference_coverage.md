# Reference-coverage diagnostics

Per-row outputs retain nearest assignment and threshold qualification
separately. Explicit aliases are `rfu_id_nearest`, `rfu_label_nearest`,
`rfu_score`, and `rfu_pass_threshold`. `reference_coverage_status` is one of:

- `covered`: eligible, assigned, and threshold qualified;
- `below_threshold`: eligible with a nearest assignment below threshold;
- `ineligible_sequence`: present sequence that fails the frozen eligibility
  rule;
- `upstream_unassigned`: eligible query with no returned assignment;
- `missing_sequence`: no usable amino-acid CDR3.

`assignment_status` further names threshold-qualified and below-threshold
nearest assignments. Legacy `rfu_id`, `rfu_label`, and `pass_thr` remain
compatibility fields.

`scrfu.tl.reference_coverage()` reports input, eligibility, assignment and status
counts; assignment-score quantiles; threshold-pass fraction among eligible
rows; unique-sequence coverage; and unique-cell-weighted coverage, optionally by
sample/cohort/chain.

Threshold failure means low similarity relative to the frozen reference under
the selected threshold. It is not a calibrated confidence interval, a
probability of correct biological function, or a validated out-of-distribution
classifier.

## Comparing two saved runs

Use `tl.compare_rfu_assignments` when a change in preprocessing or encoding
could alter the nearest center. Both inputs must use the same ordered center
catalog. Verify that correspondence from the source manifests first. Use
`reference_id` here for that shared catalog and retain a separate record of
each run's encoding settings, scoring rule and cutoff. Do not pool these runs
in an analysis that requires identical settings.

```python
import pandas as pd
from scrfu import tl

a = pd.DataFrame({
    "cdr3aa": ["CAAF", "CGGF", "CLLF"],
    "rfu_id_nearest": [1, 2, 3],
    "pass_thr": [True, False, True],
    "reference_id": "example-v1",
})
b = a.assign(rfu_id_nearest=[1, 2, 4], pass_thr=[True, True, True])
audit = tl.compare_rfu_assignments(a, b, reference_id="example-v1")
assert audit.sequences.sum() == 3
assert audit.loc[audit.nearest == "different", "sequences"].sum() == 1
```

The second query retained its nearest RFU and crossed the cutoff. The third
changed RFU while clearing both cutoffs. A change to the cutoff alone cannot
change a fixed nearest center. This comparison cannot identify the reason for
a changed center. Check the reference order and input processing separately.

Provide one chain type and the complete pre-filter tables. Repeated identical
calls for a string count once. Supply numeric nearest IDs even below the cutoff,
if recorded. Leave an unavailable decision missing or omit `pass_thr` for a
label-only annotation. A row seen in just one input is reported separately.
Only distinct strings of known length are eligible, so account for absent CDR3
strings with `tl.reference_coverage` first. Use `tl.threshold_sensitivity` to
scan alternative cutoffs on a fixed set of numeric scores.
