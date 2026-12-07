"""RFU namespaces are separate from genome build and genomic REF checks."""

import json

import numpy as np
import pandas as pd
import pytest

import scrfu


def associations(references=None):
    raw = pd.DataFrame(
        {
            "variant_id": ["1:10:A:G", "1:20:A:G"],
            "rfu_label": ["RFU1"] * 2,
            "source": ["synthetic"] * 2,
            "genome_build": ["GRCh38"] * 2,
        }
    )
    if references is not None:
        raw["reference_identity"] = pd.Series(references, dtype=object)
    return raw


def summary(reference=None):
    frame = pd.DataFrame(
        {"rfu_label": ["RFU1", "RFU2", "RFU1"], "cells": [5, 0, 2]}, index=[4, 2, 4]
    )
    if reference is not None:
        frame["reference_identity"] = reference
    return frame


def test_same_reference_annotation_and_serializable_audit():
    raw, left = associations(["reference_A"] * 2), summary("reference_A")
    copies = raw.copy(deep=True), left.copy(deep=True)
    result = scrfu.tl.regulatory_triangulation(raw)
    before = result.harmonized_rfu_qtl.copy(deep=True)
    joined = scrfu.tl.join_regulatory_summary(left, result, require_verified_reference=True)
    assert joined.n_variants.tolist()[::2] == [2, 2]
    assert pd.isna(joined.has_rfu_qtl.iloc[1])
    assert joined.index.tolist() == [4, 2, 4]
    audit = joined.attrs["scrfu_regulatory_join"]
    assert audit["status"] == "verified"
    assert audit["annotated_rows"] == 2 and audit["unannotated_rows"] == 1
    assert result.provenance["rfu_reference"]["observed_reference_identities"] == ["reference_A"]
    json.dumps(audit, allow_nan=False)
    json.dumps(result.provenance, allow_nan=False)
    for a, b in ((raw, copies[0]), (left, copies[1]), (result.harmonized_rfu_qtl, before)):
        pd.testing.assert_frame_equal(a, b)


@pytest.mark.parametrize("missing", [None, np.nan, pd.NA, "", "  "])
def test_wholly_missing_legacy_and_partial_reference_rejection(missing):
    raw = associations([missing] * 2)
    result = scrfu.tl.regulatory_triangulation(raw)
    joined = scrfu.tl.join_regulatory_summary(summary(), result)
    assert joined.attrs["scrfu_regulatory_join"]["status"] == "unverified"
    assert result.provenance["rfu_reference"]["missing_reference_rows"] == 2
    with pytest.raises(ValueError, match="unverified"):
        scrfu.tl.join_regulatory_summary(summary(), result, require_verified_reference=True)
    with pytest.raises(ValueError, match="partially missing"):
        scrfu.tl.regulatory_triangulation(associations(["A", missing]))
    left = summary("A")
    left.iloc[1, left.columns.get_loc("reference_identity")] = missing
    with pytest.raises(ValueError, match="partially missing"):
        scrfu.tl.join_regulatory_summary(left, result)


def test_absent_metadata_and_empty_legacy():
    for raw in (associations(), pd.DataFrame()):
        result = scrfu.tl.regulatory_triangulation(raw)
        assert result.provenance["rfu_reference"]["status"] == "unverified"
        assert (
            scrfu.tl.join_regulatory_summary(summary(), result).attrs["scrfu_regulatory_join"][
                "status"
            ]
            == "unverified"
        )


@pytest.mark.parametrize(
    "left,right",
    [
        ("reference_A", "reference_B"),
        ("A", None),
        (None, "A"),
        ("1", 1),
        (" A ", "A"),
        (1, 1.0),
        (True, 1),
    ],
)
def test_conflicting_or_one_sided_reference_does_not_annotate(left, right):
    result = scrfu.tl.regulatory_triangulation(associations(None if right is None else [right] * 2))
    with pytest.raises(ValueError, match="reference identities"):
        scrfu.tl.join_regulatory_summary(summary(left), result)


@pytest.mark.parametrize("references", [["reference_A", "reference_B"], [1, "1"], [1, 1.0]])
def test_mixed_reference_domains_cannot_be_pooled(references):
    with pytest.raises(ValueError, match="separate per-reference"):
        scrfu.tl.regulatory_triangulation(associations(references))


def test_external_genomic_evidence_does_not_require_an_rfu_namespace():
    raw = associations(["A"] * 2)
    external = associations().rename(columns={"rfu_label": "gene"})
    result = scrfu.tl.regulatory_triangulation(raw, eqtl=external)
    assert len(result.matched_evidence) == 2
    with pytest.raises(ValueError, match="genome builds"):
        scrfu.tl.regulatory_triangulation(raw, eqtl=external.assign(genome_build="GRCh37"))
