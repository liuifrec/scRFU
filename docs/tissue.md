# Donor-paired tissue and phenotype comparisons

This code measures where locally assigned TCRβ groups occur in a cross-sectional single-cell atlas. A donor is the unit of replication. The public functions have no archive dependencies.

## Input contract

Supply one row per qualified primary TRB cell across the full comparison population. Keep RFUs outside the target list so that frequencies have valid denominators. Cell fields are `cell_id` (globally unique), `donor`, `tissue`, `rfu` (for example `RFU123`), `reference_id`, and either `compartment` or `phenotype`. Identity analyses additionally require `v_call`, `j_call`, and `junction` (nucleotide). Values in these fields are used literally. Include only qualified assignments. The optional `assignment_status` must be either `qualified` or the native scRFU value `nearest_threshold_qualified`. If `pass_thr` or `rfu_pass_threshold` is present, each flag must be boolean and true.

Targets are a table of distinct `rfu` values and the same `reference_id`. A namespace identifies the actual assignment model, order, chain and settings in a study. An identical text value alone provides no evidence of external publication correspondence. Retain model manifests and any verified mapping independently. The API rejects mixed namespaces and placeholder identifiers such as `unknown` and `unverified`, even when repeated on both input tables. Label transcription from another publication is an exploratory choice of numbers, never a validated match.

Both comparisons summarize all requested targets together. By default they skip constructing the full donor-by-target report. Set `return_donors=True` to inspect the underlying donor rows. This option leaves the summary and the multiple-testing family unchanged.

## Tissue contrasts

```python
from scrfu.tissue import tissue_associations, tissue_counts, tissue_associations_from_counts

summary, donors = tissue_associations(
    cells, targets, reference_id=local_reference, unit="identity",
    min_units=50, min_donors=6, return_donors=True,
)
counts = tissue_counts(cells, reference_id=local_reference, unit="cell")
sensitivity = tissue_associations_from_counts(counts, targets, reference_id=local_reference)
```

Use `compartment` equal to `CD4` or `CD8`. In identity mode, each nucleotide junction and V/J combination counts once within a donor, tissue and compartment. The same identity may occur in multiple tissues. Cell mode retains the observed cellular multiplicity. For pre-aggregated input, provide all positive integer counts at the donor, tissue, compartment, RFU, reference and unit level. Pre-aggregated tables need an independent completeness check. The same qualification checks apply to pre-aggregated rows.

Each included donor–tissue pair meets the minimum number of qualified units **in both compartments**. Within these pairs the rate is the number of units assigned to each target per 10,000 qualified units. A measured stratum with an absent target has rate zero. Missing strata and inadequately supported pairs contribute no contrast. Excluded donors are counted relative to the input population. Donors without any qualified records cannot be enumerated from this table.

| Contrast | Mean within each eligible donor |
|---|---|
| CD8_minus_CD4, all paired tissues | Mean CD8 minus CD4 rate across that donor’s paired tissues |
| CD8_minus_CD4, focal tissue | CD8 minus CD4 rate in that tissue |
| CD4_tissue_minus_rest or CD8_tissue_minus_rest | Focal tissue rate minus the mean of the same donor’s other paired tissues in that compartment |
| tissue_by_compartment | CD8 minus CD4 difference in the focal tissue minus its mean across that donor’s other paired tissues |

The last two rows require at least two paired tissues per donor. Tissues receive equal weight within donors. Donors receive equal weight in means and medians. Omit-one bounds are the minimum and maximum means after leaving out each donor in turn. They measure sensitivity to individual donors.

The two-sided exact sign test evaluates whether positive and negative **observed rate differences** are equally frequent across independent discordant donors. It drops ties within 1e−9 per 10,000 and requires six discordant donors by default. Different opportunities to observe rare targets can skew signs even if latent rates agree. In particular, a zero in one tissue can be compared to a positive rate anywhere in a larger set of other tissues. Inspect support, effect sizes and zeros before interpreting a direction. Holm correction uses all requested RFUs and contrasts within one call, with untestable rows occupying slots. Both raw and adjusted p values remain missing on untestable rows.

## Phenotype comparisons

```python
from scrfu.phenotype import phenotype_associations

screen = phenotype_associations(
    cells_by_phenotype, targets, reference_id=local_reference,
    focal="MAIT", comparator="conventional", min_units=1, min_donors=6,
)
```

Use exactly the two named `phenotype` categories, ranked as left (focal) and right (comparator). The optional `pools={"group_name": ["RFU1", "RFU2"]}` argument returns only those pooled groups as a separate family. A donor–tissue qualifies if both phenotypes reach the specified number of distinct nucleotide/V/J identities. At least one qualifying pair is required. Within each donor and phenotype, repeated observations of the same identity across retained tissues collapse to one. `left_target` and `right_target` are totals of these donor-specific identities. Sign comparisons use differences in the two within-donor rates per 10,000 with equal donor weight. A shared identity contributes to each observed phenotype here.

### Conditional donor occupancy

This second analysis asks how many independent donors have at least one focal identity assigned to a target, given the available observations. It has a different null hypothesis from the rate sign test. Remove every donor-specific identity assigned to **both** phenotypes in the retained tissues. Each remaining donor-specific identity belongs to one stratum defined by donor and the exact set of retained tissues in which it occurs. Condition on the total number N, focal count F, and target count K of identities in each stratum. Under uniform exchangeability of phenotype labels within a stratum, the probability that none of the K target identities is focal is

```text
Pr(no focal target in stratum) = choose(N − F, K) / choose(N, K).
```

Take the product across a donor’s strata and subtract it from one to obtain that donor’s conditional probability of at least one focal target. Convolve the independent Bernoulli distributions across donors to obtain the exact conditional distribution of the number of donors with a focal target. The two-sided p value doubles the smaller inclusive tail, capped at one. Require at least six donors whose conditional hit probability lies strictly between zero and one, whether or not a hit was observed. The implementation checks variability from the integer margins. At least one stratum must permit a hit and no stratum may force one. It retains the hit and miss probabilities separately so that a hit probability rounding to one does not erase a small, representable tail. This rule differs from requiring six positive donors. Holm correction covers all requested single labels per threshold. Pools form a separate exploratory family. Tests at different thresholds and outcomes have separate corrections.

Exact computation depends on the stated conditional null. Phenotype assignments can be correlated across related or public identities, gene usage can influence both RFU assignment and phenotype, and the observed tissue repertoire is incomplete. These factors may invalidate exchangeability or generalization. The screen does not control for a prior search over cell annotations, establish an antigen, test a genetic association, or measure a longitudinal trajectory. Use independent donors and fixed targets to assess replication.
