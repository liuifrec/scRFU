"""Synthetic checks for comparing saved nearest-center calls."""

import numpy as np
import pandas as pd
import pytest

import scrfu


def fixture():
    return pd.DataFrame(
        {
            "cdr3aa": ["CAAF", "CBBF", "CCCF", "CDDDDF", "CEEF"],
            "rfu_id_nearest": [1, 2, 3, 4, None],
            "pass_thr": [True, False, True, False, None],
            "reference_id": "demo",
        },
        index=[1, 2, 1, 2, 3],
    )


def compare(left, right):
    return scrfu.tl.compare_rfu_assignments(left, right, reference_id="demo")


def test_compare_nearest_separately_from_threshold_and_missing_calls():
    left = fixture()
    right = fixture().assign(
        cdr3aa=["CAAF", "CBBF", "CCCF", "CFFFF", "CEEF"],
        rfu_id_nearest=pd.array([9, 2, 3, 7, 8], dtype="Int64"),
        pass_thr=pd.array([True, True, True, False, False], dtype="boolean"),
    )
    original = left.copy(deep=True)
    out = compare(left, right)
    pd.testing.assert_frame_equal(left, original)
    pd.testing.assert_frame_equal(out, compare(pd.concat([left, left]), right.iloc[::-1]))
    assert out.sequences.sum() == 6 and set(out.reference_id) == {"demo"}
    assert "cdr3aa" not in out and "rfu_id_nearest" not in out
    changed = out.query("nearest == 'different'")
    assert changed.sequences.sum() == 1
    assert changed.left_threshold.item() == changed.right_threshold.item() == "pass"
    assert out.query("nearest=='same' and left_threshold=='below'").right_threshold.item() == "pass"
    assert out.query("availability=='left_only'").length.item() == 6
    assert out.query("availability=='right_only'").length.item() == 5
    assert out.query("availability=='both' and nearest=='unavailable'").sequences.item() == 1


def test_annotations_without_cutoffs_are_unknown():
    data = fixture()
    out = compare(data, data.drop(columns="pass_thr"))
    assert set(out.right_threshold) == {"unknown"}
    assert out.query("nearest=='same'").sequences.sum() == 4
    assert not out.nearest.eq("different").any()


@pytest.mark.parametrize(
    "field,value",
    [
        ("rfu_id_nearest", 1.5),
        ("rfu_id_nearest", 0),
        ("rfu_id_nearest", np.inf),
        ("rfu_id_nearest", True),
        ("reference_id", "other"),
        ("cdr3aa", None),
        ("cdr3aa", " X"),
        ("pass_thr", "FALSE"),
    ],
)
def test_bad_calls(field, value):
    d = fixture().iloc[:2]
    with pytest.raises(ValueError):
        compare(d, d.assign(**{field: value}))


def test_ambiguous_or_incomplete_inputs():
    d = fixture()
    for bad in [
        pd.concat([d, d.iloc[:1].assign(rfu_id_nearest=5)]),
        d.assign(pass_thr=True),
        d.iloc[:0],
        d.drop(columns="reference_id"),
        d.assign(cdr3aa=pd.Categorical(["X", "Y", None, "Z", "A"])),
    ]:
        with pytest.raises(ValueError):
            compare(bad, d)
    with pytest.raises(ValueError):
        scrfu.tl.compare_rfu_assignments(d, d, reference_id=" ")
