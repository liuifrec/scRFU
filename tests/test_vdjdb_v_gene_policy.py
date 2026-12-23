"""Exact-allele matching must survive evidence and context summaries."""

import io

import pandas as pd
import pytest

from scrfu.tl import (
    annotate_vdjdb,
    load_vdjdb_reference,
    summarize_antigen_context,
    summarize_vdjdb_evidence,
)


def fixture():
    query = pd.DataFrame(
        {
            "input_row_id": ["row1", "row2", "row3"],
            "unique_sequence_id": ["seq1", "seq1", "seq2"],
            "cell_id": ["cell1", "cell2", "cell3"],
            "cdr3aa": ["CASSF"] * 3,
            "v_call": ["TRBV1*01", "TRBV1*01", "TRBV1*02"],
            "chain": ["TRB"] * 3,
            "rfu_label": ["RFU1"] * 3,
            "sample": ["sample1", "sample2", "sample2"],
            "donor": ["donor1", "donor2", "donor2"],
            "phenotype": ["T1"] * 3,
        }
    )
    reference = load_vdjdb_reference(
        pd.DataFrame(
            {
                "cdr3aa": ["CASSF", "CASSF"],
                "v_call": ["TRBV1*01", "TRBV1*02"],
                "chain": ["TRB", "TRB"],
                "epitope": ["invented1", "invented2"],
                "evidence_score": [1, 2],
            }
        ),
        release_label="synthetic",
    )
    return query, reference


@pytest.mark.parametrize("expand", [True, False])
@pytest.mark.parametrize("serialized", [True, False])
def test_exact_policy_preserves_row_sequence_and_context_counts(expand, serialized):
    query, reference = fixture()
    before = query.copy(deep=True)
    evidence = annotate_vdjdb(
        query, reference, match_mode="cdr3_v", v_gene_mode="exact", expand_rows=expand
    )
    assert evidence.attrs["vdjdb_v_gene_mode"] == "exact"
    if serialized:
        evidence = pd.read_csv(io.StringIO(evidence.to_csv(index=False)))
        assert not evidence.attrs
    original = evidence.copy(deep=True)
    summary = summarize_vdjdb_evidence(query, evidence, v_gene_mode="exact")
    assert summary.sequence_summary.has_vdjdb_evidence.tolist() == [True, True]
    assert summary.sequence_summary.evidence_record_count.tolist() == [1, 1]
    assert summary.row_summary.has_vdjdb_evidence.tolist() == [True, True, True]
    assert summary.row_summary.evidence_record_count.tolist() == [1, 1, 1]
    assert not summary.row_summary.antigen_ambiguity.any()
    assert summary.sequence_summary.v_call.tolist() == ["TRBV1*01", "TRBV1*02"]
    context = summarize_antigen_context(
        query,
        evidence,
        sample_key="sample",
        donor_key="donor",
        phenotype_key="phenotype",
        v_gene_mode="exact",
    )
    assert (
        context.sequence_prevalence.set_index("unique_sequence_id").loc[
            "seq1", "sample_prevalence_count"
        ]
        == 2
    )
    assert context.phenotype_abundance.matched_cell_count.sum() == 3
    assert context.phenotype_ambiguity["count"].sum() == 3
    assert context.phenotype_ambiguity["mean"].eq(0).all()
    pd.testing.assert_frame_equal(query, before)
    pd.testing.assert_frame_equal(evidence, original)


def test_strip_allele_default_is_unchanged():
    query, reference = fixture()
    evidence = annotate_vdjdb(query, reference)
    default = summarize_vdjdb_evidence(query, evidence)
    explicit = summarize_vdjdb_evidence(query, evidence, v_gene_mode="strip_allele")
    pd.testing.assert_frame_equal(default.row_summary, explicit.row_summary)
    assert default.row_summary.evidence_record_count.eq(2).all()
    assert default.row_summary.antigen_ambiguity.all()
    assert default.sequence_summary.v_call.eq("TRBV1").all()


@pytest.mark.parametrize(
    "annotated,requested", [("exact", "strip_allele"), ("strip_allele", "exact")]
)
@pytest.mark.parametrize("function", [summarize_vdjdb_evidence, summarize_antigen_context])
def test_known_policy_conflicts_raise_instead_of_false_absence(annotated, requested, function):
    query, reference = fixture()
    evidence = annotate_vdjdb(query, reference, v_gene_mode=annotated)
    with pytest.raises(ValueError, match="Evidence V-gene policy"):
        function(query, evidence, v_gene_mode=requested)


@pytest.mark.parametrize("function", [summarize_vdjdb_evidence, summarize_antigen_context])
def test_invalid_policy_is_rejected(function):
    query, reference = fixture()
    evidence = annotate_vdjdb(query, reference)
    with pytest.raises(ValueError, match="v_gene_mode must"):
        function(query, evidence, v_gene_mode="family")


def test_empty_exact_evidence_retains_declared_policy():
    query, reference = fixture()
    query["cdr3aa"] = "CATTF"
    evidence = annotate_vdjdb(query, reference, v_gene_mode="exact")
    assert evidence.empty and evidence.attrs["vdjdb_v_gene_mode"] == "exact"
    summary = summarize_vdjdb_evidence(query, evidence, v_gene_mode="exact")
    assert not summary.row_summary.has_vdjdb_evidence.any()
    with pytest.raises(ValueError, match="Evidence V-gene policy"):
        summarize_vdjdb_evidence(query, evidence)
