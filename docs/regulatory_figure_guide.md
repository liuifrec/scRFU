# Do both QTL layers match the same variant?

Three of five invented RFUs have both a gene expression association (eQTL)
and a chromatin accessibility association (caQTL) somewhere among their
variants. **Only two of the five have both at the same variant.** Which RFU
accounts for the difference?

## Follow the variant through the network

![For split_R, the gene matches position 100 and the peak matches position 200. For shared_R and shared_S, two genes and two peaks match the same variant at position 300.](images/regulatory/network.svg)

Read each panel from the **middle**. A line connects a variant to one
target in a supplied association record. Its direction on the page carries
no biological meaning.

- **A.** Start at `1:100:A:G`. You can reach `split_R` and `gene_X`.
  To reach `peak_X` you have to switch to `1:200:C:T`. Pooling records by
  RFU alone would hide that switch.
- **B.** Stay at `1:300:G:A`. The same variant connects to two RFUs, two
  genes and two peaks. Each RFU qualifies for same-variant support.

Here a match requires the same genome build, chromosome, one-based position,
REF and ALT in that order. Every RFU uses the invented reference ID
`demo_ref`. The diagram shows selected RFUs. The next view counts **all five**.

## Change the question by changing the unit

![The original data contain 1 of 4 variants, 2 of 5 variant–RFU pairs and 2 of 5 RFUs with both layers at one variant. One more RFU has the layers only at different variants.](images/regulatory/overlap.svg)

Read across **Both at same variant**. The key at position 300 counts once
among four resolved variants. It contributes two of the five distinct
variant–RFU pairs because it belongs to both `shared_R` and `shared_S`.
Those two RFUs also count in the last column. Only in that column can
`split_R` contribute to **Both, different variants only**. Add the two
RFU categories to recover the original 3/5.

Why are there ten matches? At position 300, two RFU records each match four
external records. Positions 100 and 200 contribute one match apiece.
These ten record pairs answer a different question from the five distinct
variant–RFU pairs. Repeated copies of a record are removed before matching.

Two RFUs fall under **Neither observed** for different reasons. The resolved
key at position 400 for `no_hit_R` has no match in the supplied tables.
The identifier `rs999` for `unresolved_R` lacks an ordered key. That RFU
stays in the RFU denominator and contributes no resolved variant or pair.
Neither case establishes a negative association test. GWAS was omitted.

## Move one peak record and predict the result

Keep every RFU, gene and p-value fixed. Change only the variant recorded for
`peak_X` from `1:200:C:T` to `1:100:A:G`. Which of the three RFUs with
both layers would you reclassify?

![In the original locus the gene and peak sit at different keys. After changing only the peak key, both line up with the RFU at position 100. Marker heights remain unchanged.](images/regulatory/locus.svg)

Only `split_R` changes category. It now has a single key at which both layers
match. Its other key at 200 remains in the RFU table. The dotted lines mark
positions even where a track has no record. Heights show supplied p-values on
a common negative log scale. The example uses no significance cutoff.

| Quantity | Original | Changed peak |
| --- | ---: | ---: |
| RFUs with both layers anywhere | 3/5 | 3/5 |
| RFUs with both at the same variant | 2/5 | 3/5 |
| RFUs with both only at different variants | 1/5 | 0/5 |
| Resolved variants with both | 1/4 | 2/4 |
| Variant–RFU pairs with both | 2/5 | 3/5 |

This is an edit to a synthetic table. Exact overlap alone cannot establish
colocalization, mediation or a causal link between a peak, gene and RFU.

## Reproduce the figures

Use a checkout containing these experimental development APIs. From the
repository root, install the plotting extra and choose a new output directory.

```bash
python -m pip install '.[plotting]'
python examples/regulatory_figure_guide.py --outdir ../scrfu-figure-guide
```

The script writes editable SVG and PDF figures, 300 dpi PNGs, the original
and changed records, plotted tables, and a manifest with hashes and provenance.
It uses the complete small invented tables. No downloads or RFU assignments
are required. To regenerate this page's figures, copy the three SVGs from the
output into `docs/images/regulatory/`.

### Try the comparison in Python

Run these blocks in order from the repository root. The first draws the
three units on one Axes. Use `normalize=False` to compare raw counts.

```python
import matplotlib.pyplot as plt
import scrfu
from examples.regulatory_counting_units import synthetic_inputs

inputs = synthetic_inputs()
result = scrfu.tl.regulatory_triangulation(**inputs, allow_allele_reversal=False)
summary = scrfu.tl.regulatory_overlap_summary(result)
display = scrfu.tl.prepare_regulatory_overlap_plot(summary, level="all")
ax = scrfu.pl.regulatory_overlap(display, normalize=True)
print(display.counts[["level", "metric", "n", "denominator"]])
plt.show()
```

Next, inspect just the two variants for `split_R`. The RFU filter changes
the displayed network. The full graph is still available in `graph.edges`.

```python
graph = scrfu.tl.prepare_regulatory_network(result, rfu_labels=["split_R"])
scrfu.pl.regulatory_network(graph)
print(graph.display_edges[["layer", "variant_key"]])
plt.show()
```

Finally, align three tracks. Use the same y limits here because all three
tracks show the same measure. For effects on different scales, omit `ylim`.

```python
region = scrfu.tl.prepare_regulatory_locus(
    **inputs, genome_build="GRCh38", chromosome="1", start=50, end=250,
    rfu_label="split_R", gene="gene_X", peak="peak_X",
)
fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7, 6), layout="constrained")
for layer, ax in zip(("rfu_qtl", "eqtl", "caqtl"), axes, strict=True):
    track = region.tracks.loc[region.tracks.layer.eq(layer), "track_id"].item()
    scrfu.pl.regulatory_locus(
        region, track=track, ax=ax, ylim=(0, 4), legend=False,
        variant_guides=["1:100:A:G", "1:200:C:T"], highlight_shared=False,
    )
plt.show()
```

For the exact figure styling and the one-record experiment, see
{download}`regulatory_figure_guide.py <../examples/regulatory_figure_guide.py>`.
It uses {download}`regulatory_counting_units.py <../examples/regulatory_counting_units.py>`
and {download}`regulatory_local_files.py <../examples/regulatory_local_files.py>`.
Keep the three files together. For local evidence files, start with the
[coverage and plotting guide](regulatory_local_evidence.md) and the
[matching rules](regulatory_triangulation.md).
