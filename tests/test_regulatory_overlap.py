from __future__ import annotations

import inspect
import json
from dataclasses import fields
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import scrfu
from examples.regulatory_overlap import run, synthetic_inputs


def prepare(**kwargs):
    return scrfu.tl.regulatory_triangulation(**synthetic_inputs(), **kwargs)


def test_independently_enumerated_units_pairs_and_source_coverage():
    result = prepare()
    copies = {
        f.name: getattr(result, f.name).copy(deep=True)
        for f in fields(result)
        if f.name != "provenance"
    }
    summary = scrfu.tl.regulatory_overlap_summary(result, conditional_col="independent")
    assert isinstance(summary, scrfu.tl.RegulatoryOverlapSummary)
    assert summary.provenance["denominators"] == {"variant": 3, "variant_rfu": 4, "rfu": 4}
    assert summary.provenance["included_matched_pairs"] == 10
    assert summary.provenance["unresolved_rfu_records"] == 1
    counts = summary.counts.set_index(["level", "metric"])
    expected = {
        "variant": [1, 1, 1, 0, 1, 1, 1, 2],
        "variant_rfu": [1, 1, 2, 0, 1, 2, 2, 3],
        "rfu": [0, 0, 2, 1, 1, 2, 2, 3],
    }
    metrics = [
        "eqtl_only",
        "caqtl_only",
        "same_variant_eqtl_caqtl",
        "neither_eqtl_caqtl",
        "eqtl_high_pip",
        "caqtl_high_pip",
        "eqtl_conditional",
        "caqtl_conditional",
    ]
    for level, numbers in expected.items():
        for metric, n in zip(metrics, numbers, strict=True):
            row = counts.loc[(level, metric)]
            assert row.n == n
            assert row.denominator == summary.provenance["denominators"][level]
            assert row.fraction == n / row.denominator
    rfus = summary.rfus.set_index("rfu_label")
    assert rfus.eqtl_caqtl_union.to_dict() == {
        "mock_A": True,
        "mock_B": True,
        "mock_C": True,
        "mock_D": False,
    }
    assert rfus.different_variants_only.to_dict() == {
        "mock_A": True,
        "mock_B": False,
        "mock_C": False,
        "mock_D": False,
    }
    coverage = summary.coverage.set_index("layer")
    assert coverage.loc["rfu_qtl", "unresolved_unique_records"] == 1
    assert coverage.loc["rfu_qtl", "included_matched_records"] == 4
    for layer in ("eqtl", "caqtl"):
        assert coverage.loc[
            layer, ["input_rows", "unique_records", "duplicate_rows", "included_matched_records"]
        ].tolist() == [4, 3, 1, 3]
    assert not coverage.loc["gwas", "supplied"]
    assert summary.variants.has_gwas.isna().all()
    assert pd.isna(counts.loc[("variant", "has_gwas"), "n"])
    # Two genes plus two peaks at one key create 4 distinct evidence records,
    # each paired to B and C: 8 matched pairs, still one variant/two associations.
    row = summary.variants.set_index("variant_key").loc["1:30:A:G"]
    assert row.n_evidence_records == 4 and row.n_matched_pairs == 8
    for name, before in copies.items():
        pd.testing.assert_frame_equal(getattr(result, name), before)
    json.dumps(summary.provenance, allow_nan=False)


def test_reversals_are_explicit_and_do_not_merge_ordered_keys():
    inputs = synthetic_inputs()
    reversed_row = inputs["caqtl"].iloc[[0]].assign(variant_id="1:10:G:A")
    inputs["caqtl"] = pd.concat([inputs["caqtl"], reversed_row], ignore_index=True)
    result = scrfu.tl.regulatory_triangulation(**inputs)
    exact = scrfu.tl.regulatory_overlap_summary(result)
    inclusive = scrfu.tl.regulatory_overlap_summary(result, include_reversed=True)
    assert exact.provenance["excluded_reversed_pairs"] == 1
    assert inclusive.provenance["included_reversed_pairs"] == 1
    assert inclusive.provenance["included_exact_pairs"] == 10
    assert inclusive.rfus.set_index("rfu_label").loc["mock_A", "same_variant_eqtl_caqtl"]
    assert not exact.rfus.set_index("rfu_label").loc["mock_A", "same_variant_eqtl_caqtl"]
    assert len(exact.variants) == len(inclusive.variants) == 3


def test_absent_layers_empty_inputs_and_unknown_conditional_metadata():
    result = scrfu.tl.regulatory_triangulation(synthetic_inputs()["rfu_qtl"])
    summary = scrfu.tl.regulatory_overlap_summary(result)
    assert summary.variants.has_eqtl.isna().all()
    assert summary.counts.n.isna().all()
    for kwargs in ({}, {"eqtl": pd.DataFrame(), "caqtl": pd.DataFrame()}):
        empty = scrfu.tl.regulatory_overlap_summary(
            scrfu.tl.regulatory_triangulation(pd.DataFrame(), **kwargs)
        )
        assert empty.counts.denominator.eq(0).all() and empty.counts.fraction.isna().all()
    inputs = synthetic_inputs()
    inputs["eqtl"]["independent"] = inputs["eqtl"].independent.astype("boolean")
    inputs["eqtl"].loc[inputs["eqtl"].gene.eq("gene_X"), "independent"] = pd.NA
    unknown = scrfu.tl.regulatory_overlap_summary(
        scrfu.tl.regulatory_triangulation(**inputs), conditional_col="independent"
    )
    assert pd.isna(unknown.variants.set_index("variant_key").loc["1:10:A:G", "eqtl_conditional"])
    assert pd.isna(
        unknown.counts.set_index(["level", "metric"]).loc[("variant", "eqtl_conditional"), "n"]
    )
    with pytest.raises(ValueError, match="metadata column"):
        scrfu.tl.regulatory_overlap_summary(result, conditional_col="nonexistent")
    inputs["eqtl"]["independent"] = "yes"
    with pytest.raises(ValueError, match="Boolean"):
        scrfu.tl.regulatory_overlap_summary(
            scrfu.tl.regulatory_triangulation(**inputs), conditional_col="independent"
        )
    with pytest.raises(TypeError, match="RegulatoryTriangulationResult"):
        scrfu.tl.regulatory_overlap_summary(pd.DataFrame())


def test_deterministic_summary_and_separate_gwas_layer():
    inputs = synthetic_inputs()
    inputs["gwas"] = pd.DataFrame(
        {
            "variant_id": ["1:10:A:G"],
            "trait": ["invented_trait"],
            "source": ["synthetic"],
            "genome_build": ["GRCh38"],
            "odds_ratio": [0.5],
            "effect_allele": ["G"],
        }
    )
    a = scrfu.tl.regulatory_overlap_summary(scrfu.tl.regulatory_triangulation(**inputs))
    b = scrfu.tl.regulatory_overlap_summary(
        scrfu.tl.regulatory_triangulation(
            **{k: v.sample(frac=1, random_state=8) for k, v in inputs.items()}
        )
    )
    for f in fields(a):
        if f.name == "provenance":
            assert a.provenance == b.provenance
        else:
            pd.testing.assert_frame_equal(getattr(a, f.name), getattr(b, f.name))
    assert a.variants.has_gwas.sum() == 1
    assert a.variants.same_variant_eqtl_caqtl.sum() == 1
    assert np.isclose(
        a.counts.set_index(["level", "metric"]).loc[("variant", "has_gwas"), "fraction"], 1 / 3
    )


def test_synthetic_export_parity_and_public_signatures(tmp_path):
    pytest.importorskip("matplotlib")
    result = run(tmp_path)
    exported = pd.read_csv(tmp_path / "counts.tsv", sep="\t")
    pd.testing.assert_frame_equal(exported, result.counts, check_dtype=False)
    assert all(
        (tmp_path / f"regulatory_overlap.{suffix}").stat().st_size > 0
        for suffix in ("pdf", "svg", "png")
    )
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["synthetic"] and "input_rfu_qtl.tsv" in manifest["files"]
    with pytest.raises(FileExistsError):
        run(tmp_path)
    snapshot = json.loads((Path(__file__).parents[1] / "docs/public_api_0.5.json").read_text())
    for name in (
        "RegulatoryOverlapSummary",
        "regulatory_overlap_summary",
        "join_regulatory_summary",
    ):
        entry = next(
            e for e in snapshot["entries"] if e["namespace"] == "scrfu.tl" and e["name"] == name
        )
        assert entry["signature"] == str(inspect.signature(getattr(scrfu.tl, name)))
