"""Supplied paired evidence stays paired and never matches missing components."""

import io

import pandas as pd
import pytest

from scrfu.tl import (
    annotate_vdjdb,
    load_vdjdb_reference,
    summarize_antigen_context,
    summarize_vdjdb_evidence,
)


def fixture(paired_v="both"):
    query = pd.DataFrame(
        {
            "input_row_id": ["row1", "row2"],
            "unique_sequence_id": ["seq1", "seq1"],
            "cell_id": ["cell1", "cell2"],
            "cdr3aa": ["CASSF"] * 2,
            "v_call": ["TRBV1*01"] * 2,
            "chain": ["TRB"] * 2,
            "paired_cdr3aa": ["CAVF"] * 2,
            "rfu_label": ["RFU1"] * 2,
            "sample": ["sample1", "sample2"],
            "phenotype": ["T1"] * 2,
        }
    )
    reference = pd.DataFrame(
        {
            "cdr3aa": ["CASSF"],
            "v_call": ["TRBV1*01"],
            "chain": ["TRB"],
            "paired_cdr3aa": ["CAVF"],
            "epitope": ["invented"],
        }
    )
    if paired_v in {"both", "query"}:
        query["paired_v_call"] = "TRAV1*01"
    if paired_v in {"both", "reference"}:
        reference["paired_v_call"] = "TRAV1*01"
    return query, reference


@pytest.mark.parametrize("paired_v", ["both", "query", "reference", "neither"])
@pytest.mark.parametrize("expand", [True, False])
@pytest.mark.parametrize("serialized", [True, False])
def test_paired_summaries_reconstruct_only_participating_keys(paired_v, expand, serialized):
    query, raw = fixture(paired_v)
    before = query.copy(deep=True)
    reference = load_vdjdb_reference(raw, release_label="synthetic")
    evidence = annotate_vdjdb(
        query, reference, match_mode="paired_exact", v_gene_mode="exact", expand_rows=expand
    )
    assert evidence.attrs["vdjdb_paired_v_gene_used"] == (paired_v == "both")
    if serialized:
        evidence = pd.read_csv(io.StringIO(evidence.to_csv(index=False)))
    original = evidence.copy(deep=True)
    summary = summarize_vdjdb_evidence(query, evidence, v_gene_mode="exact")
    assert summary.sequence_summary.evidence_record_count.tolist() == [1]
    assert summary.row_summary.evidence_record_count.tolist() == [1, 1]
    context = summarize_antigen_context(
        query, evidence, sample_key="sample", phenotype_key="phenotype", v_gene_mode="exact"
    )
    assert context.sequence_prevalence.sample_prevalence_count.tolist() == [2]
    assert context.phenotype_abundance.matched_cell_count.tolist() == [2]
    assert context.phenotype_ambiguity["count"].tolist() == [2]
    pd.testing.assert_frame_equal(query, before)
    pd.testing.assert_frame_equal(evidence, original)


@pytest.mark.parametrize("field", ["paired_cdr3aa", "paired_v_call"])
def test_missing_paired_components_never_match_but_query_rows_remain(field):
    query, raw = fixture()
    query.loc[1, ["unique_sequence_id", field]] = ["seq2", None]
    raw = pd.concat([raw, raw.assign(epitope="unsupported")], ignore_index=True)
    raw.loc[1, field] = None
    evidence = annotate_vdjdb(
        query, load_vdjdb_reference(raw, release_label="synthetic"), match_mode="paired_exact"
    )
    assert len(evidence) == 1 and evidence.input_row_id.tolist() == ["row1"]
    summary = summarize_vdjdb_evidence(query, evidence)
    assert summary.row_summary.has_vdjdb_evidence.tolist() == [True, False]
    assert summary.row_summary.evidence_record_count.tolist() == [1, 0]
    assert summary.sequence_summary.has_vdjdb_evidence.tolist() == [True, False]


@pytest.mark.parametrize(
    "field",
    [
        "query_paired_cdr3aa",
        "matched_paired_cdr3aa",
        "query_paired_v_call",
        "matched_paired_v_call",
    ],
)
def test_serialized_incomplete_positive_pair_is_rejected(field):
    query, raw = fixture()
    evidence = annotate_vdjdb(
        query, load_vdjdb_reference(raw, release_label="synthetic"), match_mode="paired_exact"
    )
    evidence.attrs.clear()
    evidence.loc[0, field] = None
    with pytest.raises(ValueError, match="Paired evidence"):
        summarize_vdjdb_evidence(query, evidence)


def test_incomplete_saved_schema_and_conflicting_paired_policy_rejected():
    query, raw = fixture()
    evidence = annotate_vdjdb(
        query, load_vdjdb_reference(raw, release_label="synthetic"), match_mode="paired_exact"
    )
    with pytest.raises(ValueError, match="complete paired evidence"):
        summarize_vdjdb_evidence(query, evidence.drop(columns="matched_paired_cdr3aa"))
    evidence.attrs["vdjdb_paired_v_gene_used"] = False
    with pytest.raises(ValueError, match="paired-V policy"):
        summarize_vdjdb_evidence(query, evidence)


def test_paired_v_alleles_follow_declared_policy_and_empty_counts_are_integer():
    query, raw = fixture()
    query["paired_v_call"] = "TRAV1*02"
    reference = load_vdjdb_reference(raw, release_label="synthetic")
    stripped = annotate_vdjdb(query, reference, match_mode="paired_exact")
    assert summarize_vdjdb_evidence(query, stripped).row_summary.has_vdjdb_evidence.all()
    exact = annotate_vdjdb(query, reference, match_mode="paired_exact", v_gene_mode="exact")
    assert exact.empty
    result = summarize_vdjdb_evidence(query, exact, v_gene_mode="exact")
    for table in [result.sequence_summary, result.row_summary]:
        for field in ["evidence_record_count", "distinct_epitope_count"]:
            assert table[field].dtype.kind == "i" and table[field].eq(0).all()
    serialized = pd.read_csv(io.StringIO(exact.to_csv(index=False)))
    assert not summarize_vdjdb_evidence(
        query, serialized, v_gene_mode="exact"
    ).row_summary.has_vdjdb_evidence.any()
