"""Position-based regression checks for threshold sensitivity."""

import numpy as np
import pandas as pd
import pytest

from scrfu.benchmark import threshold_sensitivity


def _direct(frame, thresholds, groupby):
    data = frame.reset_index(drop=True)
    scores = pd.to_numeric(data["score"], errors="coerce")
    groups = (
        [(None, data)] if groupby is None else data.groupby(groupby, observed=True, dropna=False)
    )
    rows = []
    for threshold in thresholds:
        for label, group in groups:
            eligible = scores.iloc[group.index].dropna()
            mask = eligible.ge(threshold)
            row = {
                "threshold": float(threshold),
                "eligible_score_count": len(mask),
                "threshold_pass_count": int(mask.sum()),
                "threshold_pass_fraction": float(mask.mean()) if len(mask) else np.nan,
            }
            if groupby is not None:
                row[groupby] = label
            rows.append(row)
    return pd.DataFrame(rows)


@pytest.mark.parametrize("groupby", [None, "group"])
def test_duplicate_labels_keep_only_rows_in_each_group(groupby):
    data = pd.DataFrame(
        {
            "score": ["0.5", "bad", "0.1", None, ".5", "inf", "-inf"],
            "group": pd.Categorical(
                ["b", "a", "b", "a", None, "c", "b"], categories=["c", "b", "a", "unused"]
            ),
        },
        index=[1, 1, 1, 2, 2, 1, 2],
    )
    original = data.copy(deep=True)
    cutoffs = [0.5, 0.0, 0.5, -1.0, 1.0]
    result = threshold_sensitivity(data, cutoffs, score_col="score", groupby=groupby)
    pd.testing.assert_frame_equal(result, _direct(data, cutoffs, groupby))
    single = threshold_sensitivity(data, [0.5], score_col="score", groupby=groupby)
    pd.testing.assert_frame_equal(single, _direct(data, [0.5], groupby))
    pd.testing.assert_frame_equal(data, original)


@pytest.mark.parametrize("dtype", ["float32", "Float32", "Float64", "float64"])
def test_float_thresholds_follow_scalar_precision(dtype):
    data = pd.DataFrame({"score": pd.Series([0.7, 0.69, None, 0.71], dtype=dtype)})
    cutoffs = [0.7, np.float32(0.7), np.float64(0.7), 1, 0]
    result = threshold_sensitivity(data, cutoffs, score_col="score")
    pd.testing.assert_frame_equal(result, _direct(data, cutoffs, None))


@pytest.mark.parametrize("dtype", ["UInt64", "Int64", "int64", "uint64"])
def test_integer_thresholds_preserve_boundaries(dtype):
    boundary = 2**53
    data = pd.DataFrame({"score": pd.Series([boundary, boundary + 1, boundary + 2], dtype=dtype)})
    cutoffs = [0.5, boundary, boundary + 1, np.uint64(boundary + 1), boundary + 2, -1, 2**63]
    result = threshold_sensitivity(data, cutoffs, score_col="score")
    pd.testing.assert_frame_equal(result, _direct(data, cutoffs, None))


@pytest.mark.parametrize("groupby", [None, "group"])
@pytest.mark.parametrize("cutoffs", [[], [0.3], [0.3, 0.5]])
def test_empty_input_matches_existing_schema(groupby, cutoffs):
    data = pd.DataFrame(columns=["group", "score"])
    result = threshold_sensitivity(data, cutoffs, score_col="score", groupby=groupby)
    pd.testing.assert_frame_equal(result, _direct(data, cutoffs, groupby))


@pytest.mark.parametrize("invalid", [np.nan, np.inf, -np.inf])
def test_invalid_threshold_even_for_empty_grouped_data(invalid):
    with pytest.raises(ValueError, match="finite"):
        threshold_sensitivity(
            pd.DataFrame(columns=["rfu_score", "group"]), [0.5, invalid], groupby="group"
        )


def test_optional_arrow_float32_follows_backend_comparison():
    pytest.importorskip("pyarrow")
    data = pd.DataFrame({"score": pd.Series([0.7, None, 0.9], dtype="float32[pyarrow]")})
    cutoffs = [0.7, np.float32(0.7), np.float64(0.7)]
    result = threshold_sensitivity(data, cutoffs, score_col="score")
    pd.testing.assert_frame_equal(result, _direct(data, cutoffs, None))
