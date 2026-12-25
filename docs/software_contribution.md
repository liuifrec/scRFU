# Software contribution and attribution

scRFU packages a reproducible Python/scverse route around an existing RFU
method. It does not introduce the RFU model, its reference centroids, the
single-cell containers, or conventional clonotype analysis. The comparison
below is based on the pinned upstream implementation and the present scRFU
source, not a survey claiming that other software lacks these capabilities.

| Capability | Existing method or infrastructure | scRFU contribution |
| --- | --- | --- |
| Frozen RFU assignment | Upstream RFU `EncodeRepertoire`/`AssignRFUs` encode CDR3 amino acids and compare to supplied centroids. | An installed wrapper/CLI, explicit external configuration, eligibility/status records, reversible row mapping, deterministic chunking and validated cache provenance. The algorithm and reference remain upstream. |
| Single-cell objects | AnnData supplies annotated arrays; Scirpy supplies AIRR conventions/QC/clonotype tools; MuData organizes modalities. | Native assignments aligned to every AIRR chain, explicit non-target/ineligible records, opt-in ambiguity-aware cell summaries, schema/reload checks and reference-aware concatenation. |
| Summaries and figures | Group abundance, V/J use, spectratypes, embeddings and clonotype networks already exist in repertoire/scverse software. | RFU-specific typed preparation and composable Axes views with explicit cell/receptor/read units, full denominators, observed-identity membership and reference-safe longitudinal presence. |
| Repeated observations | Distances and longitudinal designs are established analytical concepts. | Explicit saved-design/missingness contracts, donor-aware summaries and traceable tables. Experimental analysis interfaces retain their documented status. |
| Regulatory context | RFU-QTL and molecular associations are supplied external evidence. | Normalized variant-key joins, auditable evidence records, cautious summaries and plotting of supplied evidence; no QTL discovery or colocalization model. |

The inspected [upstream RFU implementation](https://github.com/s175573/RFU/blob/ff7a1ea6aca28444a7ff8ec7ef09745e7341f99d/RFU.R)
already includes repertoire assignment, normalization, comparisons and plotting
helpers. scRFU adds software interfaces and traceability, rather than claiming
these general operations are new. In the pinned standard assignment path the
active sequence encoding does not use V-gene differences; scRFU's optional
AA+V observed-identity definition is a distinct descriptive choice. Cite the
[original RFU paper](https://doi.org/10.1038/s41467-024-52522-z) alongside scRFU.

[Scirpy's documented workflow](https://scirpy.scverse.org/en/stable/tutorials/tutorial_3k_tcr.html)
already provides clonotypes, sequence distances, V/J usage and spectratypes.
scRFU interoperates with its chain representation; it does not replace chain QC
or call equivalent clonotypes. A scRFU membership edge records a confirmed
identity-to-RFU assignment. Scirpy/Dandelion sequence or clone networks require
their own distance and chain definitions. Geometry in a membership plot is not
sequence distance, lineage, antigen recognition or functional equivalence.
[AnnData](https://anndata.readthedocs.io/en/stable/) supplies storage, not RFU
inference. See [scRFU's native schema](scverse_storage_schema.md) for the tested
AnnData/MuData integration and its limitations.

## From a pooled RFU to a comparison within a person

[State support](state_support.md) shows the contribution of cells,
donor-specific identities and people. The [two-state comparison](state_comparison.md)
reports whether the most frequent identity occupies a larger share in one
state and checks which people contributed to each state. The accompanying
synthetic example groups cells by the joint donor, RFU and tissue key.
It calculates the within-person contrast separately from the pooled API.

[Receptor recurrence](receptor_recurrence.md) distinguishes reobserving a
group from detecting its constituent identities at both visits. The
[state dynamics](state_dynamics.md) workflow tracks membership and scores
on an explicit visit design, with optional whole-RFU batches. Separately,
[ALFU isotype summaries](alfu_isotype.md) use supplied B-cell lineage
labels to describe observed isotypes. These summaries cannot infer
class-switch direction, lineage ancestry or antibody function.

## Evidence and limits

Existing tests cover reversible duplicate reconstruction, chunk/cache semantics,
native chain alignment, canonical/scverse parity, explicit missing visits,
reference mismatch failures, and variant-level versus RFU-level evidence.
New focused checks cover shared heatmap scales/colorbar axes, bar palette/order,
unknown-versus-zero rendering, and synthetic reader recipes. They do not
validate biological function or improved prediction.

The retained [synthetic benchmark record](../benchmarks/synthetic_python_baseline.json)
is a historical `0.4.0rc1` baseline at 10,000/100,000/500,000 rows, with advisory
runtime/RSS ratios and no CI performance enforcement. It is not a current
head benchmark or an upstream speed comparison. The bounded public notebook
execution can provide a small end-to-end resource observation; record hardware,
input size, mode, versions and measurement scope. No performance advantage is
claimed, and no cohort-sized benchmark is required for this presentation pass.

The published GitHub release is v0.4.1. This source is the unpublished 0.5.0rc1 candidate.
Record the exact installed commit and historical analysis versions separately.
Use the [version-specific citation route](versioning.md). Public code, synthetic
fixtures and an output-free reader notebook do not imply that restricted tables,
upstream model assets or executed biological outputs are distributed. The
[resource/license boundary](release_licensing_boundary.md) applies independently
to each input. No package-registry endpoint, software DOI, hosted documentation
site or final release date is asserted.
