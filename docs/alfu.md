# ALFU for retrospective B-cell repertoire comparisons

**Experimental implementation in scrfu.alfu.** ALFU is the proposed Antibody-Lineage Functional Unit concept. This first implementation measures observed paired-chain profiles and externally defined donor lineages. A profile shared by two donors does not establish a shared clone, ancestor, substrate, antigen specificity, affinity or function. The catalog contains observed metadata. It has no trained weights or TCR atlas dependency.

The motivating question is whether the same paired B-cell profile is seen at successive visits with the same donor-specific lineage, different observed lineages, or no evaluable sample. A second question is whether the observed isotypes, cell states and somatic hypermutation (SHM) burdens of recurring lineages change between visits.

## Definition and assumptions

An external method supplies one lineage identifier per eligible B cell. The lineage key is the pair of donor and lineage ID. Call lineages consistently across the visits of one person. A series of independently renumbered per-visit clonotypes cannot establish lineage continuity. Distinct donors may reuse local lineage IDs. Different cohorts or species require separate provenance. The implementation does not infer lineage trees.

An ALFU profile is the exact tuple of heavy V call, heavy J call, heavy junction amino acid length, light locus, light V call, light J call and light junction amino acid length. These are coarse equivalence classes. The module retains literal allele resolution. The same V/J usage and lengths may occur in many unrelated lineages. A lineage whose eligible members have inconsistent tuples within the analysis panel is flagged across those members. Supply the whole panel together. This retrospective rule would require redesign for prospective forecasting.

Each cell contributes at most one observation. One productive heavy and one productive light chain are required. Extra productive candidates trigger an ambiguity status. Neither abundance nor input order breaks ties. A supplied light-chain lineage call must agree with the heavy chain. Missing, ambiguous, unclassifiable and unrepresented cells remain in the visit table's source denominator. SHM, isotype and cell state describe observations and do not control profile selection.

## Inputs

| Object | Fields and meaning |
|---|---|
| Cell roster or AnnData .obs | String donor, visit and cell_id form a unique key. Include all sampled B cells, even those with no chains. Optional cell_state holds a measured or previously annotated state. |
| Chain table | donor, visit, cell_id, sequence_id, locus, productive, lineage_id, v_call, j_call, junction_aa_length. Loci are IGH, IGK and IGL. Productive flags accept booleans and T/F or true/false strings. A sequence_id must be unique within each cell. Use nonempty string keys. |
| Optional chain columns | The IGH row may carry c_call and shm. Provide SHM as a fraction in [0,1]. Unknown values stay missing. Recognized heavy constant calls are summarized as IgM, IgD, IgG, IgA or IgE, with supported subclasses retained. |
| Visit registry | One donor, visit, order, observed row per planned sample. Order must be finite and unique within a donor. Include failed or absent samples with observed false. Every observed row must have corresponding cells. |
| Namespace | A nonempty description identifying species, reference build, gene-call resolution, length convention, lineage caller, version and parameters. Use one independently harmonized definition in both datasets. |

Use a project-specific sample namespace if barcode strings are reused. The canonical scRFU BCR adapter requires globally unique cell IDs because its source identifies cells without donor and visit keys. An explicit namespace cannot prove that the upstream data were harmonized. Keep upstream manifests and per-study sample metadata.

## Usage with paired metadata

```python
from pathlib import Path
import pandas as pd
from scrfu import alfu

namespace = "human / annotation release A / junction AA / lineage caller and settings V1"
roster = pd.read_csv("B_cells.tsv", sep="\t", dtype=str)
chains = pd.read_csv("B_chains.tsv", sep="\t", dtype=str)
visits = pd.read_csv("B_visits.tsv", sep="\t", dtype={"donor": str, "visit": str})

cells = alfu.prepare_alfu_cells(chains, roster, namespace=namespace)
qc = cells["pair_status"].value_counts(dropna=False)
evaluation = alfu.evaluate_alfu_reference(cells, min_donors=2)
reference = alfu.fit_alfu_reference(cells, min_donors=2)
Path("paired_profiles.json").write_text(reference.to_json(), encoding="utf-8")
reloaded = alfu.ALFUReference.from_json(
    Path("paired_profiles.json").read_text(encoding="utf-8")
)
assigned = alfu.apply_alfu_reference(cells, reloaded)
results = alfu.summarize_alfu(assigned, visits, reloaded)
print(results.visits)
print(results.turnover)
```

The complete-data catalog describes the study. Coverage measured on its training cells would be optimistic. The evaluation function aggregates each donor's support once, then subtracts the held-out person's entire contribution before applying the donor threshold. Each catalog has the same support counts and digest as a direct fit on the remaining donors and visits. An eligible lineage receives one vote for lineage coverage. A library with many cells cannot by itself pass the donor support threshold. If no profiles meet the threshold, eligible cells are unrepresented. A donor without eligible observations has undefined coverage. At least two total donors are required for evaluation and at least three to permit nonempty held-out catalogs at the default support of two training donors. Cross-validation evaluates coverage only.

For a separate query cohort, prepare its roster and chains with the same verified namespace, then call apply_alfu_reference and summarize_alfu with the frozen training catalog. Check nonoverlap of participant identities across cohorts independently. The aggregate reference stores no training donor IDs or raw receptor strings. Per-profile IDs derive from the namespace, schema and profile tuple. The catalog digest also includes the donor support threshold, donor count and aggregated support. A matching digest checks content integrity, not provenance. Keep small or rare profile summaries private under the original data permissions.

## Comparing lineage recurrence across visits

Use the complete assigned table, including cells excluded from the reference. Keep the external lineage identifiers consistent within each donor across visits.

```python
from scrfu.alfu_recurrence import audit_alfu_recurrence

audit = audit_alfu_recurrence(assigned, visits, reloaded)
print(audit.coverage)
print(audit.paths)
print(audit.intervals)
print(audit.profiles)
```

The audit tracks three nested sets of cells independently. The `heavy` layer requires one productive heavy chain with a valid external lineage label. The `eligible` layer adds the paired profile requirements. The `assigned` layer also requires membership in the supplied reference.

| Output | How to read it |
|---|---|
| `coverage` | Counts cells and distinct lineages by donor, visit and layer. An absent sample has missing counts. An observed sample can have zero cells in a layer. |
| `paths` | Counts lineages observed at the first scheduled visit by their detection pattern. In visit order, `1` denotes detection, `0` denotes no match in an evaluable layer and `?` denotes an absent sample or empty layer. For example, `1?1` leaves the middle visit unresolved. A layer with no baseline lineages contributes no paths. |
| `intervals` | Compares adjacent visits and, for three or more visits, the first and last. Lineage recovery divides the number of shared lineages by the baseline count. Returning cell share divides follow-up cells in those lineages by all follow-up cells in the layer. Missing visits and empty layers have separate statuses. |
| `profiles` | Breaks down evaluable assigned intervals by ALFU. A recurring profile can contain wholly different lineages, only returning lineages or a mixture. Profiles present at just one endpoint remain visible. |

For each profile, the audit also removes one most abundant follow-up lineage. The residual share is the fraction of remaining follow-up cells from lineages observed at baseline. If a returning lineage ties with a newly observed one for the largest count, the reported minimum and maximum cover both possible removals. The share is undefined when no cells remain. The audit omits cell and lineage IDs but retains donor and visit IDs. Keep these outputs in the approved study environment.

## Comparing held-out coverage and descriptor collisions

```python
from scrfu.alfu_transfer import audit_alfu_transfer

transfer = audit_alfu_transfer(cells, min_donors=2)
print(transfer[["descriptor", "covered_cells", "newly_covered", "collision_rate"]])
```

The transfer audit holds out each donor with all their visits. For each paired eligible cell, its descriptor must occur in at least `min_donors` other donors. The first row uses the exact ALFU profile. The following rows successively replace both V calls by their numeric families, group both lengths into bands of three amino acids (1–3, 4–6 and so on), drop lengths, then drop light J. All rows retain light locus and heavy J. Numeric V families are required. Coarser descriptors are diagnostics only and leave ALFU assignments unchanged.

`newly_covered` counts cells first matched at each step. `mean_donor_coverage` gives each donor with eligible cells equal weight. For collisions, count every unordered pair of distinct eligible lineages within the same donor and visit once. The collision rate is the fraction of those pairs that share a descriptor, pooled across visits. A visit with three distinct lineages contributes three pairs, regardless of their cell counts. If the study has no such pairs the rate is undefined. Review both coverage and collisions before interpreting a gain in matches.

## Existing scRFU BCR and AnnData workflows

```python
from scrfu import alfu, bcr

# cell_id must be unique across all samples in this input.
canonical = bcr.prepare_bcr_table(source_chains)
cells = alfu.alfu_from_bcr(
    canonical, b_cell_adata, namespace=namespace, lineage_key="clonal_family_id"
)
assigned = alfu.apply_alfu_reference(cells, reference)
annotated = alfu.annotate_alfu(b_cell_adata, assigned, reference)
```

The adapter accepts a BCRPreparationResult or its canonical receptor table. It uses every productive candidate, including rows excluded by the source's deterministic pair ranking. A multiple-chain record can therefore have a different status here. It derives lengths from the canonical cdr3aa field. Check the original convention for CDR3 boundaries versus AIRR junction boundaries before comparing catalogs. Use lineage_key="clonotype_id" only when that upstream grouping is appropriate and scoped correctly. Record the surrogate definition in the namespace. The adapter does not automatically reinterpret a clone as a longitudinal lineage.

The annotation function returns a copy. It validates the complete B-cell roster, realigns by donor, visit and cell_id, preserves observation order, and writes categorical alfu_id and alfu_status plus a provenance dictionary in .uns["alfu"]. Existing ALFU fields cannot be silently overwritten. For MuData supply the B-cell modality with this roster. No cell state is inferred.

## Reading the outputs

| Table | Interpretation |
|---|---|
| visits | Source, paired eligible and assigned counts. Missing samples remain unknown. The coverage denominator is every registered cell at the visit. |
| lineages and families | Sparse per-visit counts and fractions among all source cells and assigned cells. SHM mean uses measured cells only. Distinct lineages are counted within each donor. |
| composition | Sparse assigned-cell counts by donor, visit, profile, lineage, observed isotype and supplied cell state. Missing isotype or state remains an explicit category. |
| prevalence | Profile detections in distinct donors divided by donors with at least one eligible cell across registered visits. Source-donor count is provided separately. |
| turnover | Adjacent and first-to-last intervals. Counts shared lineages, shared profiles and recurring profiles without shared lineages. Relative abundances and total variation use assigned cells. Each cell has unit weight. Empty assigned samples have undefined distances. |
| lineage_changes | For lineages observed at both endpoints, the change in mean SHM, isotype sets and availability counts. The isotype comparison is undefined if either endpoint has no known isotype. An observed difference cannot establish a class-switch event in a tracked cell. |

Sparse composition cells absent in an observed, supported visit can be interpreted as zero counts. Consult the visit table before filling any missing combinations. No observation at a missing visit is a zero. Multiple intervals from one donor do not create independent donors. A profile that reappears with different lineage calls may reflect sampling or grouping alone.

## Verification

The focused test suite covers one-cell counting, donor reuse of labels, missing visits, unsupported profiles, leakage across visits, SHM and isotype missingness, conflicting metadata, reference serialization and tamper detection, paired turnover and AnnData alignment. A real H5AD write/read round trip is exercised when anndata is installed.

```bash
PYTHONPATH=src python3 -B -m pytest tests/test_alfu.py tests/test_alfu_recurrence.py
```

An additional offline smoke test used the annotation_10x fixture in [Dandelion](https://github.com/zktuong/dandelion/blob/master/tests/fixtures/fixtures.py) with Git blob 9c8fe0c04713ba7111da4be4db33f4a6207f29de. Running the original scRFU BCR preparation followed by the adapter yielded nine chain rows, eight productive, five source cells and three eligible pairs. One cell lacked a productive heavy chain and one lacked a productive light chain. The single test roster yielded zero profiles at the default minimum of two donors. The fixture is a software example with raw clonotype tags. It supplies no biological validation of longitudinal lineages or functional grouping. The fixture is not redistributed.

To repeat that check using an independently obtained copy of the exact file, run the following from a complete source checkout with dependencies installed. The checker verifies the blob and extracts the literal annotation table without executing the fixture module.

```bash
PYTHONPATH=src:tests python3 -B - /path/to/dandelion/tests/fixtures/fixtures.py <<'PY'
import sys
from pathlib import Path
from test_alfu import check_dandelion
print(check_dandelion(Path(sys.argv[1]).read_bytes()))
PY
```

Independent human B-cell cohorts with verified donor identities, paired-chain annotations, consistent lineage calls and follow-up are still needed to evaluate reproducibility. Any inference about biological function requires a distinct external validation endpoint.
