"""Public synthetic checks for the optimized regulatory path."""

import pandas as pd
import pytest

import scrfu
from benchmarks.regulatory import workloads


def test_record_ids_preserve_preoptimization_content_identity():
    # Frozen from public main 86bfddb, not biological input or manuscript counts.
    raw = pd.DataFrame(
        {
            "variant_id": ["chr1:0010:a:g", "rs123", "1:20:AT:A"],
            "rfu_label": ["invented_A", "invented_B", "invented_A"],
            "source": ["synthetic"] * 3,
            "genome_build": ["hg38"] * 3,
            "annotation": pd.Series([1, None, 2], dtype="Int64"),
        }
    )
    before = raw.copy(deep=True)
    result = scrfu.tl.regulatory_triangulation(raw)
    assert result.harmonized_rfu_qtl.record_id.tolist() == [
        "0af6594aad22b3c30f5f3cccea7d62296e5b101cf96f21271f832b5803785a1b",
        "3ffe507d368b011479e537029b518d645b89932602d7258109109ddc89e1fec3",
        "7081f56226a8346505dd2120c4f31f14f860282d87e7e5790771b923aa7dadf9",
    ]
    assert result.harmonized_rfu_qtl.annotation.dtype == raw.annotation.dtype
    pd.testing.assert_frame_equal(raw, before)


def test_small_benchmark_pairs_and_validation_of_nonmatching_records():
    _, inputs = next(workloads())
    tables = {k: pd.DataFrame(v) for k, v in inputs.items()}
    result = scrfu.tl.regulatory_triangulation(**tables)
    pairs = set(
        zip(
            result.matched_evidence.variant_key, result.matched_evidence.evidence_layer, strict=True
        )
    )
    assert pairs == {
        ("1:1000:A:G", "eqtl"),
        ("1:1001:A:G", "eqtl"),
        ("1:1002:A:G", "eqtl"),
        ("1:1002:A:G", "caqtl"),
        ("1:1003:A:G", "caqtl"),
    }
    assert len(result.matched_evidence) == 5
    outside = tables["eqtl"].iloc[[0]].assign(variant_id="1:99999:A:G", pip=2)
    with pytest.raises(ValueError, match="pip"):
        scrfu.tl.regulatory_triangulation(tables["rfu_qtl"], eqtl=outside)
