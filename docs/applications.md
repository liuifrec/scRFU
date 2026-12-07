# Five reproducible applications

Start with the [genuine public-data notebook](public_scverse_notebook.md) for
native scverse annotation on 128 source cells. It uses either verified saved
assignments or an explicitly requested external RFU execution, with no mock
fallback. Its biological inputs and executed outputs are acquired separately.

The five previews below are **entirely synthetic**: invented cells, sequences,
assignments, coordinates and regulatory evidence. They demonstrate interfaces,
not biological findings. Their executable [gallery script](../examples/application_gallery.py)
reuses the existing native, VDJ and UMAP examples; preparation and drawing use
public `scrfu.tl` and `scrfu.pl` APIs. The
{download}`gallery notebook <../examples/application_gallery.ipynb>` runs the same
script and displays the same figures. Both notebooks ship without outputs.

## Run the gallery

After selecting a reviewed development checkout as described in
[installation](visualization.md), install it non-editably:

```bash
python -m pip install '.[scirpy,mudata,plotting]' nbformat nbclient ipykernel jupyterlab
git rev-parse HEAD
python -c 'import scrfu; print(scrfu.__version__, scrfu.__file__)'
python examples/application_gallery.py --outdir /tmp/scrfu-applications
```

Use a new output directory. The script also works outside the checkout: keep
`application_gallery.py`, `vdj_plotting.py`, `umap_composition.py` and
`tutorial_scverse_native.py` together, then invoke the copied script with the
installed environment's Python. For the notebook, keep these four scripts beside
it and use that environment's Jupyter kernel. `SCRFU_GALLERY_OUTPUT` optionally
sets the notebook output directory. The reader notebook instead needs its own
`public_scverse.py` helper and the [documented external inputs](public_scverse_notebook.md).

Every gallery figure is exported as editable PDF/SVG (vector text), plus PNG.
Width is 7.1 inches with local 8-point typography, a colorblind-accessible RFU
palette and `cividis` numerical scales. Category orders and numerical limits are
explicit where panels share them. `manifest.json` records installed versions,
script and input/output hashes, figure sizes, policies and prepared-result audits.
An unavailable installed Git commit is recorded as `unknown`; record `git rev-parse
HEAD` alongside it. TSV exports come from the same result objects used to draw;
tuple identities are JSON arrays, never delimiter-concatenated keys. Native
tutorial scratch files are explicitly mock fixtures, not upstream RFU assets.

## 1. Native scverse RFU annotation and visualization

**Question:** How are chain-level assignments retained while displaying cell-level
summaries in a multimodal object?

**Inputs:** The existing offline native tutorial's four invented cells, eight
AIRR chains and explicitly mocked assignments. The `airr` modality retains
`obsm['airr']` source chains, aligned `obsm['scrfu']` records and ambiguity-aware
`.obs` summaries; the `gex` modality retains its original coordinates. No real
assignment runs in this gallery. The genuine reader notebook demonstrates the
same storage contract on external biological inputs.

```python
import scrfu

scrfu.tl.validate_scrfu_schema(mdata)
scrfu.pl.rfu_umap(mdata.mod['airr'], color='scrfu_rfu_label', ax=ax)
# native_panel(mdata) also adapts explicit .obs labels to rfu_bar.
```

![Synthetic native AIRR summaries and cell counts, with four of four cells qualified.](images/applications/native.svg)

**Interpretation:** Two cells share mock RFU1; the other two have distinct RFUs.
The bars count qualified unambiguous cells, not chains or RNA reads. All eight
source chains survive save/reload. Real data can include ambiguous, unqualified
and ineligible cells; use the reader notebook's complete coverage denominator.
On MuData 0.3 the gallery scopes `mudata.set_options(pull_on_update=False)` to
exercise modality-local metadata. MuData 0.4 removed that transition option;
the gallery uses its native default and records this in the manifest. scRFU
does not change a global option. Both paths retain the same quantitative checks.

## 2. RFU sequence and repertoire characterization

**Question:** Which observed receptor identities and sequence features comprise
each RFU?

**Inputs:** Twelve invented single-TRB cells from the original VDJ gallery. A
saved mock pass flag and mock reference are declared. V/J counts use cells;
spectratypes use unique `(cdr3aa, v_call)` identities within RFU.

```python
cells = scrfu.tl.prepare_receptor_plot_data(
    rows, chain='TRB', unit='cell', multi_chain='error',
    productive_only=True, qualified_only=True, qualification_col='pass_thr')
usage = scrfu.tl.prepare_rfu_vj_usage(cells, groupby='rfu_label', top_n=2)
members = scrfu.tl.prepare_rfu_membership(cells, identity_cols=['cdr3aa', 'v_call'])
scrfu.pl.rfu_vj_usage(usage, segment='v', normalize=False, ax=axes[0])
scrfu.pl.rfu_membership_network(members, palette=palette, ax=axes[1])
```

![Synthetic V-call counts, unique-AA-plus-V spectratypes, and a five-identity/two-RFU membership network.](images/applications/sequence.svg)

**Interpretation:** The complete denominators are 7/5 cells and 2/3 AA+V identities
in mock A/B. `Other V` contains four mock-B cells; their literal calls remain in
`vj_literal_pairs.tsv`. Node area measures cells; open circles mark singleton
identities. Edges record assignments, not sequence distance, lineage or shared
antigen recognition. An AA+V identity is not a paired-chain clonotype. See the
[Scirpy interoperability boundary](scirpy_interoperability_scope.md).

## 3. Longitudinal repertoire measurement

**Question:** How does descriptive presence change when observations are grouped
by exact receptor identity versus RFU membership?

**Inputs:** The same twelve cells, two invented donors and explicitly observed
before/after pairs; the figure selects the first declared donor. Each of its
visits has three qualified cells. The observed design comes from original input
pairs, never a Cartesian product or requested ordering.

```python
design = rows[['donor', 'visit']].drop_duplicates()
presence = scrfu.tl.prepare_rfu_longitudinal_presence(
    cells, sample_col='visit', sample_order=['before', 'after'], donor_col='donor',
    identity_cols=['rfu_label'], sample_metadata=design)
scrfu.pl.rfu_longitudinal_presence(
    presence, donor='invented_donor_a', style='alluvial', ax=ax)
print(presence.denominators, presence.audit['reference_policy'])
```

![The same synthetic donor has one shared AA-plus-V identity in a union of four, and one shared RFU in a union of two.](images/applications/longitudinal.svg)

**Interpretation:** Receptor counts are first-only=1, both=1, last-only=2 (union 4);
RFU counts are 0, 1, 1 (union 2). These are different representations of the same
selected observations. They do not establish clonal persistence. Same-reference
checks compare identifiers, not biological equivalence. Missing reference
metadata is unverified; mixed/partially missing RFU reference identities fail.
Observed zero qualification remains distinct from an unavailable visit, and its
normalized fraction is undefined. The [saved-assignment example](saved_assignment_plots.md)
tests and exports these states. For already frozen distances and paired donors,
reuse [the saved-summary recipe](publication_figures.md), without recomputation.

## 4. Single-cell transcriptional context

**Question:** Where do RFU-labeled cells lie in an existing RNA embedding and
among supplied cell states?

**Inputs:** The existing 72-cell synthetic UMAP fixture and two invented state
labels, with explicitly mock qualification. These coordinates are not a fitted
biological UMAP and no expression measurements are simulated or tested. For
genuine transcriptional context, the reader notebook uses saved RNA coordinates
and source annotations from the public dataset.

```python
scrfu.pl.rfu_umap(coordinates=xy, metadata=rows, cell_col='cell_id',
                  color='source_state', ax=axes[0])
coupling = scrfu.tl.rfu_phenotype_coupling(
    rows, phenotype_key='source_state', assignment_policy='threshold_pass')
scrfu.pl.rfu_phenotype_heatmap(
    coupling, phenotype_col='source_state', value_col='phenotype_specific_proportion',
    vmin=0, vmax=1, cmap='cividis', ax=axes[1])
```

![Seventy-two synthetic cells displayed by supplied state and mock RFU, with equal within-RFU state fractions.](images/applications/context.svg)

**Interpretation:** Each RFU contains 24 cells, 12 in each state (fraction 0.5).
The denominator is within RFU, not donors. This describes composition; it is not
cell-state prediction, differential expression or functional annotation. Missing
supplied coupling values remain masked; only observed zeros are zero.

## 5. Regulatory-QTL evidence integration

**Question:** Do supplied molecular associations occur at the same variant as
each supplied RFU-QTL association?

**Inputs:** Two invented GRCh38 variant–RFU associations, one eQTL at the first
variant and one caQTL at the second. No effects, credible sets or biological
reference correspondence are invented. The experimental integration API joins
normalized variant keys and retains per-record evidence.

```python
result = scrfu.tl.regulatory_triangulation(
    rfu_qtl, eqtl=eqtl, caqtl=caqtl, allow_allele_reversal=False)
scrfu.pl.regulatory_evidence_heatmap(result, vmin=0, vmax=1, cmap='cividis', ax=ax)
# Inspect exact records before interpreting the RFU-level evidence union:
print(result.harmonized_rfu_qtl[['variant_key', 'has_eqtl', 'has_caqtl']])
```

![Synthetic RFU-level support for both molecular layers comes from two separate variants; no variant supports both.](images/applications/regulatory.svg)

**Interpretation:** RFU-level support spans variants; **zero variants have both
layers**. A zero means no support in the supplied tables, not a negative test.
Even exact same-variant overlap would not establish colocalization, mediation,
direction, antigen specificity or radiation/CH effects. No QTL search runs here.
Do not transfer RFU numbers to cell datasets without proven reference identity.
See the [evidence definitions and limitations](regulatory_triangulation.md).
For a complete local-file workflow, use the [synthetic regulatory notebook and
script](regulatory_local_evidence.md): selective lookup, reference-aware integration,
aligned locus tracks, three-unit overlap and bounded association networks. This
additional demonstration retains the five applications and their original counts.

## Reuse and review

`native_panel`, `sequence_panel`, `longitudinal_panel`, `context_panel` and
`regulatory_panel` in the example return figures plus the exact prepared tables
and audits. They are example composition helpers, not new package API families.
The original six-panel gallery, genuine reader notebook and saved-summary
recipes remain separate and unchanged. All public previews have
[editable PDF/SVG counterparts](images/applications/manifest.json); regenerated
files can differ in encoder metadata across versions while retaining identical
values. No restricted scientific table is a documentation fixture.
