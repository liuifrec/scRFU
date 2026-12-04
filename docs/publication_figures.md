# Compose figures from saved quantities

This development update addresses three composition obstacles in the older
plotting family. It reuses the existing V(D)J APIs and changes no preparation,
assignment, reference policy or numerical denominator.

| Interface | New keyword-only options | Default behavior |
| --- | --- | --- |
| `rfu_heatmap`, `rfu_metric_heatmap`, `rfu_overlap_heatmap`, `rfu_phenotype_heatmap`, `regulatory_evidence_heatmap` | `cmap`, `norm`, `vmin`, `vmax`, `colorbar`, `cax` | Existing colormap/automatic displayed-value scale and colorbar remain. |
| `rfu_bar` | `palette`, `rfu_order`, `group_order`, `legend` | Existing ranking, pandas colors and legend remain. |
| Metric row standardization and phenotype heatmap | Missingness correction | Unknown/absent values now stay masked; previously they could appear as zero. Explicit observed zeros remain zero. Observed constant metric rows retain the historical zero z-score convention. |

All return the plot Axes, including when a separate colorbar Axes is supplied.
They do not save/show or change global Matplotlib settings. Matplotlib remains
optional. `norm` must be a Matplotlib `Normalize` instance and is copied before
autoscaling; do not supply it together with `vmin`/`vmax`. Its fixed limits can
be reused across panels. `cax` must be separate, in the same figure, with
`colorbar=True`. Use `colorbar=False` to omit the colorbar entirely.

```python
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import pandas as pd
import scrfu

# Invented saved metric values; no scientific analysis in this recipe.
matrix = pd.DataFrame({'mock_A': [0.2, 0.4], 'mock_B': [0.6, 0.8]},
                      index=pd.Index(['sample_1', 'sample_2'], name='sample'))
fig, (left, right, cax) = plt.subplots(
    1, 3, width_ratios=[1, 1, 0.05], layout='constrained')
scale = Normalize(0, 1)
scrfu.pl.rfu_metric_heatmap(matrix, top_n=None, norm=scale, cmap='cividis',
                          colorbar=False, ax=left)
scrfu.pl.rfu_metric_heatmap(matrix.iloc[:1], top_n=None, norm=scale,
                          cmap='cividis', ax=right, cax=cax)
fig.savefig('synthetic_shared_scale.svg')
```

For abundance bars, `rfu_order`/`group_order` must be exact permutations of the
displayed identifiers **after** `top_n` selection. They do not select data or
invent unobserved groups. A palette must cover displayed RFUs; extra keys are
allowed for reuse across panels. Keys retain their actual types. The normalized
denominator is all assigned input rows within each group, before `top_n`; a
truncated display is not renormalized. Select qualification explicitly upstream.
Use the same RFU palette with UMAP, spectratype and membership as described in
[the existing recipe](visualization.md).

## Two saved-summary recipes

After the [development installation](visualization.md), run the source example
from any directory against a non-editable installed package:

```bash
python /path/to/reviewed/scRFU/examples/publication_panels.py --outdir /tmp/panels
```

Every committed input in this example is invented and redistributable. It saves
two figures in editable PDF/SVG and PNG, source TSVs and a hashed manifest. Text
stays vector. Fonts are set locally by the caller, not by scRFU.

`longitudinal_panel(pairs, title=...)` consumes one already computed pair per
donor: receptor TV, RFU TV, within-pair difference and qualified cell mass at
both endpoints. It validates the difference but does not recompute distances.
Donors are not pooled; undefined values are shown as NA. A zero metric or zero
qualifying count is not evidence of biological disappearance. Observation
availability, qualification and reference compatibility must be established in
the source preparation. The existing longitudinal-presence API handles explicit
observed designs and unavailable visits when starting from saved assignments.

`regulatory_panel(counts, matrix, title=...)` consumes frozen unique-variant
counts and an exact-variant matrix of conditional target/rank records and
associated RFUs. It preserves the source denominator and checks the both-layer
count against the matrix. The caller must verify those rows against source
records at the **same variant**. Layers found at different variants within one
RFU are not same-variant support. RFUs can recur across rows; their sum is not
the union size. No effect directions are combined. Same-variant overlap does
not establish colocalization, mediation or causality.

These recipes use the `rfu_metric_heatmap` DataFrame interface with explicit
index/column names and value units for supplied numeric summaries. They set
`top_n=None` and `row_standardize=False`; matrices are displayed transposed
without estimating new quantities. This does not reclassify variants or donors
as RFUs. For ordinary RFU-level evidence displays, use
`regulatory_evidence_heatmap` with its documented aggregation level and preserve
the distinction between layer union and same-variant evidence.

Restricted scientific tables and their rendered demonstrations stay in local
author review storage. Their existence is not a public data-availability claim.
No reference-number mapping between genetic evidence and a cellular atlas is
established by these plotting functions.
