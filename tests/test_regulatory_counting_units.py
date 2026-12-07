from __future__ import annotations

import hashlib
import json

import pandas as pd
import pytest

import scrfu
from examples.regulatory_counting_units import synthetic_inputs


def test_different_units_are_independently_enumerated_and_not_record_counts():
    inputs = synthetic_inputs()
    before = {k: v.copy(deep=True) for k, v in inputs.items()}
    result = scrfu.tl.regulatory_triangulation(**inputs, allow_allele_reversal=False)
    summary = scrfu.tl.regulatory_overlap_summary(result)
    # Four resolved keys; key 300 belongs to both shared_R and shared_S.
    # split_R spans keys 100 (eQTL) and 200 (caQTL), never same-variant overlap.
    # A resolved no-hit key 400 and unresolved rs999 remain distinct states.
    expected = {"variant": [1, 1, 1, 1], "variant_rfu": [1, 1, 2, 1], "rfu": [0, 0, 2, 1, 2]}
    for level, values in expected.items():
        prepared = scrfu.tl.prepare_regulatory_overlap_plot(summary, level=level)
        assert prepared.counts.n.tolist() == values
        assert prepared.counts.denominator.eq(sum(values)).all()
        assert prepared.counts.fraction.tolist() == [v / sum(values) for v in values]
    rfus = summary.rfus.set_index("rfu_label")
    assert rfus.loc["split_R", "different_variants_only"]
    assert not rfus.loc["split_R", "same_variant_eqtl_caqtl"]
    assert rfus.loc[["shared_R", "shared_S"], "same_variant_eqtl_caqtl"].all()
    assert rfus.has_gwas.isna().all()
    assert summary.provenance["unresolved_rfu_records"] == 1
    assert len(result.matched_evidence) == 10
    for name in inputs:
        pd.testing.assert_frame_equal(inputs[name], before[name])


def test_counting_fixture_export_unavailable_source_and_exact_plot_tables(tmp_path):
    pytest.importorskip("matplotlib")
    from examples.regulatory_counting_units import run

    lookup, summary, displays, locus, network = run(tmp_path)
    coverage = lookup.coverage.set_index("layer")
    assert coverage.loc[["eqtl", "caqtl"], "rows_scanned"].tolist() == [4, 4]
    assert coverage.loc["gwas", "access_status"] == "unavailable"
    assert pd.isna(coverage.loc["gwas", "rows_scanned"])
    assert lookup.provenance["unresolved_candidate_rows"] == 1
    assert lookup.as_triangulation_inputs()["gwas"] is None
    for level, prepared in displays.items():
        exported = pd.read_csv(tmp_path / f"plotted_{level}.tsv", sep="\t")
        pd.testing.assert_frame_equal(exported, prepared.counts, check_dtype=False)
    audit = json.loads((tmp_path / "audit.json").read_text())
    assert (
        audit["triangulation"]["inputs"]["gwas"]["metadata"]["regulatory_lookup"]["accessed_files"]
        == 0
    )
    assert audit["triangulation"]["credible_set_scope"]["eqtl"] == "disabled_selective_lookup"
    assert len(locus.points) == 3 and locus.points.shared_exact.all()
    assert len(network.edges) == 11 and len(network.display_nodes) == 15
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["synthetic"] and manifest["settings"]["significance_filter"] is None
    for name, digest in manifest["files"].items():
        assert hashlib.sha256((tmp_path / name).read_bytes()).hexdigest() == digest
    for stem in ("counting_units", "locus_controls", "network_scopes"):
        for suffix in ("pdf", "svg", "png"):
            assert (tmp_path / f"{stem}.{suffix}").is_file()
    with pytest.raises(FileExistsError):
        run(tmp_path)


def test_empty_and_compound_export_preserves_headers_and_inputs(tmp_path):
    from examples.regulatory_local_files import export_table

    empty = pd.DataFrame({"identifier": pd.Series([], dtype="string")})
    export_table(empty, tmp_path / "empty.tsv")
    assert (tmp_path / "empty.tsv").read_text() == "identifier\n"
    compound = pd.DataFrame({"identity": [("a|b", "c"), ("a", "b|c")]})
    before = compound.copy(deep=True)
    export_table(compound, tmp_path / "compound.tsv")
    reloaded = pd.read_csv(tmp_path / "compound.tsv", sep="\t")
    assert reloaded.identity.map(json.loads).tolist() == [["a|b", "c"], ["a", "b|c"]]
    pd.testing.assert_frame_equal(compound, before)
