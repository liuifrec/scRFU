from __future__ import annotations

import builtins
import hashlib
import json
from copy import deepcopy
from dataclasses import replace

import pandas as pd
import pytest

import scrfu


def source_rows():
    # Five selected records: one duplicate, another gene at the same key,
    # a reversed allele pair (opt-in), a noncandidate and one unresolved rsID.
    return pd.DataFrame(
        {
            "variant": [
                "1:10:A:G",
                "1:10:A:G",
                "1:10:A:G",
                "1:20:C:T",
                "1:30:G:A",
                "1:99:A:C",
                "rs99",
            ],
            "target": ["001", "001", "NA", " gene_B ", "gene_C", "gene_D", "gene_E"],
            "beta": [0.2, 0.2, -0.1, 0.0, 0.5, None, None],
            "effect_allele": ["G", "G", "A", "T", "A", "C", None],
            "pip": [0.9, 0.9, None, 0.2, 0.8, 0.4, None],
            "conditional": ["true", "true", "false", "", "false", "true", ""],
            "credible_set_id": ["cs_1"] * 7,
        }
    )


def write_source(tmp_path, kind="tsv", rows=None):
    rows = source_rows() if rows is None else rows
    path = tmp_path / ("source." + kind)
    if kind == "parquet":
        pytest.importorskip("pyarrow")
        rows.to_parquet(path, index=False)
    else:
        rows.to_csv(path, sep="," if kind.startswith("csv") else "\t", index=False)
    return scrfu.tl.RegulatoryEvidenceSource(
        path,
        "eqtl",
        kind.split(".")[0],
        "GRCh38",
        "invented",
        "ref-alt",
        release="synthetic_v1",
        context="invented_context",
        column_map={"variant": "variant_id", "target": "gene"},
        boolean_columns=("conditional",),
    )


def lookup(spec, **kwargs):
    return scrfu.tl.lookup_regulatory_evidence(
        [spec],
        ["1:10:A:G", "1:20:C:T", "1:30:A:G", "1:40:A:C"],
        candidate_genome_build="hg38",
        **kwargs,
    )


@pytest.mark.parametrize("kind", ["tsv", "csv", "tsv.gz", "csv.gz", "parquet"])
@pytest.mark.parametrize("chunksize", [1, 3, None])
def test_independent_counts_literals_missing_and_full_read_equivalence(tmp_path, kind, chunksize):
    spec = write_source(tmp_path, kind)
    result = lookup(spec, chunksize=chunksize)
    full = lookup(spec, chunksize=None)
    assert isinstance(result, scrfu.tl.RegulatoryLookupResult)
    pd.testing.assert_frame_equal(result.tables["eqtl"], full.tables["eqtl"])
    for name in ("coverage", "qc", "candidates"):
        pd.testing.assert_frame_equal(getattr(result, name), getattr(full, name))
    table = result.tables["eqtl"]
    assert len(table) == 4 and table.variant_key.nunique() == 2
    assert set(table.gene) == {"001", "NA", "gene_B"}
    assert " gene_B " in set(table.lookup_input_gene)
    assert table.conditional.dtype == "boolean" and table.conditional.isna().sum() == 1
    row = result.coverage.iloc[0]
    assert [
        row.rows_scanned,
        row.selected_rows,
        row.unresolved_rows,
        row.resolved_not_selected_rows,
    ] == [7, 4, 1, 2]
    assert row.sha256 == hashlib.sha256(spec.path.read_bytes()).hexdigest()
    assert row.coverage_status == "unknown"
    assert result.candidates.found_exact.tolist() == [True, True, False, False]
    assert not result.candidates.found_reversed.any()
    assert result.provenance["credible_set_membership_complete"] is False
    json.dumps(result.provenance, allow_nan=False)


def test_reverse_selection_is_not_orientation_or_sign_inference(tmp_path):
    spec = write_source(tmp_path)
    result = lookup(spec, allow_allele_reversal=True, chunksize=2)
    assert len(result.tables["eqtl"]) == 5
    reverse = result.tables["eqtl"].set_index("variant_key").loc["1:30:G:A"]
    assert reverse.beta == 0.5 and reverse.effect_allele == "A"
    assert result.candidates.found_reversed.tolist() == [False, False, True, False]
    # Source allele-order declarations describe coordinate IDs, not beta or EA.
    alt_ref = replace(spec, allele_order="alt-ref")
    inverse = (
        scrfu.tl.lookup_regulatory_evidence(
            [alt_ref], ["1:30:A:G"], candidate_genome_build="GRCh38"
        )
        .tables["eqtl"]
        .iloc[0]
    )
    assert inverse.lookup_input_variant_id == "1:30:G:A"
    assert inverse.variant_key == "1:30:A:G" and inverse.beta == 0.5
    assert inverse.effect_allele == "A"


def test_candidates_build_filters_determinism_and_immutability(tmp_path):
    spec = write_source(tmp_path)
    candidates = pd.DataFrame(
        {
            "variant_id": ["1:20:C:T", "rs2", "1:10:A:G", "1:10:A:G"],
            "rfu_label": ["x"] * 4,
            "genome_build": ["GRCh38"] * 4,
            "source": ["synthetic"] * 4,
        }
    )
    original = candidates.copy(deep=True)
    normalized = scrfu.tl.normalize_regulatory_variants(candidates, layer="rfu_qtl")
    a = scrfu.tl.lookup_regulatory_evidence([spec], candidates)
    b = scrfu.tl.lookup_regulatory_evidence([spec], normalized.sample(frac=1, random_state=1))
    pd.testing.assert_frame_equal(a.tables["eqtl"], b.tables["eqtl"])
    pd.testing.assert_frame_equal(candidates, original)
    assert a.provenance["unresolved_candidate_rows"] == 1
    assert a.provenance["unique_resolved_candidates"] == 2
    with pytest.raises(ValueError, match="builds differ"):
        lookup(replace(spec, genome_build="GRCh37"))
    with pytest.raises(ValueError, match="exactly one explicit"):
        scrfu.tl.lookup_regulatory_evidence(
            [spec], candidates.assign(genome_build=["GRCh37", "GRCh38", "GRCh38", "GRCh38"])
        )
    with pytest.raises(ValueError, match="conflicts"):
        scrfu.tl.lookup_regulatory_evidence([spec], normalized.assign(position=100))


def test_validate_unselected_rows_not_just_retained_records(tmp_path):
    rows = source_rows()
    rows.loc[5, "pip"] = 2
    spec = write_source(tmp_path, rows=rows)
    with pytest.raises(ValueError, match=r"source rows 5..6: pip"):
        lookup(spec, chunksize=2)
    with pytest.raises(ValueError, match="SHA256 mismatch"):
        lookup(replace(spec, expected_sha256="0" * 64))


def test_empty_unavailable_and_unknown_are_not_negative_tests(tmp_path):
    spec = write_source(tmp_path, rows=source_rows().iloc[:0])
    empty = lookup(spec)
    assert empty.tables["eqtl"].empty and empty.coverage.rows_scanned.iloc[0] == 0
    assert empty.candidates.status.eq("not_found_in_accessed_sources").all()
    missing = replace(spec, path=tmp_path / "absent.tsv")
    with pytest.raises(FileNotFoundError):
        lookup(missing)
    unknown = lookup(missing, missing_files="record")
    assert unknown.coverage.rows_scanned.isna().all()
    assert unknown.candidates.status.eq("source_unavailable").all()
    assert not unknown.candidates.source_access_complete.any()
    assert unknown.as_triangulation_inputs()["eqtl"] is None
    combined = scrfu.tl.lookup_regulatory_evidence(
        [spec, missing], ["1:10:A:G"], candidate_genome_build="GRCh38", missing_files="record"
    )
    assert combined.candidates.status.iloc[0] == "not_found_in_accessed_sources"
    assert not combined.candidates.source_access_complete.iloc[0]
    no_candidates = scrfu.tl.lookup_regulatory_evidence([spec], [], candidate_genome_build="GRCh38")
    assert no_candidates.candidates.empty


def test_integration_preserves_lookup_audit_and_disables_partial_set_statistics(tmp_path):
    spec = write_source(tmp_path)
    result = lookup(spec)
    original = deepcopy(result.provenance)
    rfu = pd.DataFrame(
        {
            "variant_id": ["1:10:A:G", "1:20:C:T"],
            "rfu_label": ["invented_R"] * 2,
            "genome_build": ["GRCh38"] * 2,
            "source": ["synthetic"] * 2,
            "credible_set_id": ["cs_r"] * 2,
        }
    )
    integrated = scrfu.tl.regulatory_triangulation(rfu, **result.as_triangulation_inputs())
    assert len(integrated.matched_evidence) == 3  # duplicate collapses, two genes remain
    assert integrated.credible_set_overlaps.empty
    assert not result.as_triangulation_inputs()["allow_allele_reversal"]
    assert integrated.provenance["credible_set_scope"]["eqtl"] == "disabled_selective_lookup"
    assert (
        integrated.provenance["inputs"]["eqtl"]["metadata"]["regulatory_lookup"]
        == result.provenance["layers"]["eqtl"]
    )
    assert result.provenance == original
    direct = scrfu.tl.regulatory_triangulation(rfu, eqtl=result.tables["eqtl"])
    assert direct.credible_set_overlaps.empty
    with pytest.raises(ValueError, match="complete credible-set membership"):
        scrfu.tl.credible_set_overlap(
            rfu, result.tables["eqtl"], left_layer="rfu_qtl", right_layer="eqtl"
        )
    # Supplying complete source tables keeps the pre-existing set calculation.
    full = (
        source_rows()
        .rename(columns=spec.column_map)
        .assign(genome_build="GRCh38", source="synthetic", gene="full_set_gene")
    )
    control = scrfu.tl.regulatory_triangulation(rfu, eqtl=full)
    assert len(control.credible_set_overlaps) == 1
    assert control.credible_set_overlaps.iloc[0].right_size == 4
    missing = lookup(replace(spec, path=tmp_path / "absent.tsv"), missing_files="record")
    unavailable = scrfu.tl.regulatory_triangulation(rfu, **missing.as_triangulation_inputs())
    summary = scrfu.tl.regulatory_overlap_summary(unavailable)
    assert summary.variants.has_eqtl.isna().all()
    restored = result.tables["eqtl"].copy()
    restored.attrs.clear()
    transported = scrfu.tl.regulatory_triangulation(
        rfu, eqtl=restored, input_metadata=result.as_triangulation_inputs()["input_metadata"]
    )
    assert transported.credible_set_overlaps.empty


@pytest.mark.parametrize(
    "changes,error",
    [
        ({"allele_order": "guess"}, "allele_order"),
        ({"format": "auto"}, "explicitly"),
        ({"source": ""}, "nonempty"),
        ({"column_map": {"absent": "gene"}}, "absent"),
        ({"column_map": {"variant": "beta"}}, "duplicate"),
        ({"boolean_columns": ("beta",)}, "Boolean"),
    ],
)
def test_explicit_schema_diagnostics(tmp_path, changes, error):
    with pytest.raises(ValueError, match=error):
        lookup(replace(write_source(tmp_path), **changes))


def test_invalid_options_duplicate_sources_headers_and_optional_dependency(tmp_path, monkeypatch):
    spec = write_source(tmp_path)
    for size in (0, -1, True, 1.5):
        with pytest.raises(ValueError, match="chunksize"):
            lookup(spec, chunksize=size)
    with pytest.raises(ValueError, match="same file twice"):
        scrfu.tl.lookup_regulatory_evidence([spec, spec], [], candidate_genome_build="GRCh38")
    with pytest.raises(ValueError, match="explicit candidate_genome_build"):
        scrfu.tl.lookup_regulatory_evidence([spec], ["1:10:A:G"])
    spec.path.write_text("variant\tvariant\ttarget\n1:10:A:G\tx\tg\n")
    with pytest.raises(ValueError, match="unique column"):
        lookup(spec)
    original = builtins.__import__

    def blocked(name, *args, **kwargs):
        if name.startswith("pyarrow"):
            raise ImportError("intentionally unavailable")
        return original(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", blocked)
    with pytest.raises(ImportError, match=r"scrfu\[parquet\]"):
        lookup(replace(spec, format="parquet"))


def test_integration_does_not_silently_reenable_reverse_matches(tmp_path):
    spec = write_source(tmp_path)
    rfu = pd.DataFrame(
        {
            "variant_id": ["1:10:A:G", "1:10:G:A"],
            "genome_build": ["GRCh38"] * 2,
            "rfu_label": ["mock_R"] * 2,
            "source": ["synthetic"] * 2,
        }
    )
    exact = scrfu.tl.lookup_regulatory_evidence([spec], rfu)
    exact_result = scrfu.tl.regulatory_triangulation(rfu, **exact.as_triangulation_inputs())
    assert not exact_result.matched_evidence.alleles_reversed.any()
    reverse = scrfu.tl.lookup_regulatory_evidence([spec], rfu, allow_allele_reversal=True)
    reverse_result = scrfu.tl.regulatory_triangulation(rfu, **reverse.as_triangulation_inputs())
    assert reverse_result.matched_evidence.alleles_reversed.sum() == 2


@pytest.mark.parametrize("chunksize", [None, 1])
@pytest.mark.parametrize("valid_prefix", ["", "1:20:A:G\tgene\ttrue\n"])
def test_delimited_extra_fields_never_silently_become_an_index(tmp_path, chunksize, valid_prefix):
    spec = write_source(tmp_path)
    spec.path.write_text(
        "variant\ttarget\tconditional\n" + valid_prefix + "1:10:A:G\tgene\ttrue\tsurplus\n"
    )
    with pytest.raises(ValueError, match="field mismatch"):
        lookup(spec, chunksize=chunksize)
