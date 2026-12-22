# Paired CD8 and CD4 trajectories

These experimental functions use aggregate measurements. Provide one row per donor, compartment, visit and RFU in a single namespace and counting unit. Use mutually exclusive labels and full sample denominators, including units outside the panel. Each compartment must have the same observed time points within each donor. Include observed zeros explicitly. The module refuses incomplete grids. If donors lack required visits, document their exclusion before calling the function.

```python
from scrfu.trajectory import paired_trajectories
import pandas as pd

x = pd.DataFrame([
    dict(donor=d, visit=v, elapsed_years=t, compartment=c, rfu="RFU1",
         count=8-v if c=="CD8" else 5, total=10000,
         unit="identities", reference_id="demo-v1")
    for d in ("A", "B", "C") for c in ("CD4", "CD8")
    for v, t in [(1, 0), (2, 5), (3, 10)]
])
result = paired_trajectories(x, visit_order=[1, 2, 3])
assert result.summary.paired_slope_median.item() == -2
```

Pass `panels={"group":["RFU1","RFU2"]}` to sum member counts before estimating a trajectory. The denominator is unchanged. Unit labels and reference names are user-supplied provenance. Verify their meaning and sample coverage separately.

- `visits` reports counts and measurements per 10,000.
- `donors` reports within-person first-to-last differences and ordinary least squares slopes per decade using all visits. The paired contrast subtracts CD4 from CD8, so a negative value can arise through a CD8 decrease, a CD4 increase, or both.
- `summary` reports donor medians, direction counts, ranges of leave-one-donor-out medians, and two-sided sign tests of the paired slope against zero. Values within 1e-9 of zero count as ties. Holm adjustment includes every requested label and panel in that call. Exploratory selection and earlier analyses require separate consideration. No adjustment can convert post hoc ranking into independent replication.

## Genetic follow-up

`link_reference(rows, crosswalk, target=...)` expects source reference_id and rfu columns plus a mapping table with reference_id, rfu, target_reference, target_rfu, status and evidence. Supply audited one-to-one mappings with status verified. Use evidence to locate the ordered reference record. Matching digits alone provide insufficient evidence. The function checks structure only.

`dosage_slope_contrasts(linked, associations, dosage)` takes the linked donor estimates, unique target_reference, target_rfu, build and variant combinations and a table keyed by donor, build, variant with alt_dosage between 0 and 2. Keys must use the same chromosome, position, reference and alternate allele strings. Harmonize outside this function. Missing dosage records reduce the effective sample size. With three or more observed donors and variable dosage, the descriptive coefficient is the paired slope change per ALT allele. Leave-one-out ranges include only defined fits. Uniform dosage or insufficient donors gives a missing estimate. Do not interpret these slopes as powered genetic tests. No ancestry, linkage or confounder adjustment is performed.
