import numpy as np
import pandas as pd
import pytest

from scrfu.tl import ReceptorRecurrenceResult, receptor_group_recurrence

POLICY = dict(
    counting_unit="reads",
    identity_definition="literal AA+V+J",
    reference_identity="synthetic reference A",
)


def fixture():
    return (
        pd.Series({"a": 6, "b": 4, "e": 2}),
        pd.Series({"a": 3, "c": 5, "f": 4}),
        pd.Series({"a": "R1", "b": "R2", "c": "R2", "e": "R3", "f": "R4"}),
    )


def test_independently_enumerated_recurrence_and_signed_masses():
    b, a, g = fixture()
    saved = [x.copy(deep=True) for x in (b, a, g)]
    result = receptor_group_recurrence(b, a, g, detection_threshold=2, **POLICY)
    assert isinstance(result, ReceptorRecurrenceResult)
    s = result.summary
    for key, value in {
        "U": 4,
        "P": 2,
        "H": 1,
        "P_U": 0.5,
        "H_U": 0.25,
        "H_P": 0.5,
        "exact_overlap": 0.25,
        "group_overlap": 7 / 12,
        "cancellation": 1 / 3,
        "overlap_in_recurrent_unshared": 1 / 3,
        "extra_in_recurrent_shared": 0,
        "extra_outside_recurrence": 0,
    }.items():
        assert s[key] == pytest.approx(value)
    t = result.groups.loc[["R1", "R2", "R3", "R4"]]
    np.testing.assert_allclose(t.lost_mass, [0, -4 / 12, -2 / 12, 0])
    np.testing.assert_allclose(t.shared_mass_change, [-3 / 12, 0, 0, 0])
    np.testing.assert_allclose(t.gained_mass, [0, 5 / 12, 0, 4 / 12])
    np.testing.assert_allclose(t.delta, t.lost_mass + t.shared_mass_change + t.gained_mass)
    assert t.shared_identities.tolist() == [1, 0, 0, 0]
    for original, copy in zip((b, a, g), saved, strict=True):
        pd.testing.assert_series_equal(original, copy)
    assert result.audit["reference_policy"] == "single_fixed_map_declared_by_caller"
    assert result.audit["excluded_mass_before"] == 0


def test_detection_does_not_filter_mass_or_receptors():
    args = fixture()
    low = receptor_group_recurrence(*args, detection_threshold=1, **POLICY)
    high = receptor_group_recurrence(*args, detection_threshold=10, **POLICY)
    assert high.summary["U"] == high.summary["P"] == high.summary["H"] == 0
    assert np.isnan(high.summary["H_U"])
    assert high.summary["cancellation"] == low.summary["cancellation"]
    assert high.summary["extra_outside_recurrence"] == pytest.approx(1 / 3)


def test_explicit_conditioning_retains_excluded_denominators():
    b, a, g = fixture()
    g = g.drop("e")
    with pytest.raises(ValueError, match="no group"):
        receptor_group_recurrence(b, a, g, **POLICY)
    r = receptor_group_recurrence(b, a, g, unmapped="condition", **POLICY)
    assert r.audit["excluded_mass_before"] == 2
    assert r.summary["coverage_before"] == pytest.approx(10 / 12)
    assert r.summary["total_mass_before"] == 12
    assert r.summary["mapped_mass_before"] == 10
    assert r.groups.p_before.sum() == pytest.approx(1)


def test_observed_empty_is_not_a_missing_visit():
    b, a, g = fixture()
    r = receptor_group_recurrence(b.iloc[:0], a, g, **POLICY)
    assert r.summary["U"] == 3 and r.summary["P"] == 0
    assert np.isnan(r.summary["group_overlap"])
    assert r.groups.lost_mass.isna().all()
    with pytest.raises(TypeError, match="missing visit"):
        receptor_group_recurrence(None, a, g, **POLICY)


def test_tuple_identities_are_not_string_collapsed():
    ids = pd.Index([("a|b", "c"), ("a", "b|c")], tupleize_cols=False)
    b = pd.Series([2, 0], index=ids)
    a = pd.Series([0, 2], index=ids)
    r = receptor_group_recurrence(b, a, pd.Series(["R", "R"], index=ids), **POLICY)
    assert r.summary["H"] == 1 and r.summary["exact_overlap"] == 0


@pytest.mark.parametrize("bad", [True, -1, 1.5, np.nan, np.inf, 2**53, "1"])
def test_invalid_count_units(bad):
    b, a, g = fixture()
    b = pd.Series({"a": bad})
    with pytest.raises(ValueError):
        receptor_group_recurrence(b, a, g, **POLICY)


@pytest.mark.parametrize("threshold", [0, -1, 1.5, True])
def test_invalid_threshold(threshold):
    with pytest.raises(ValueError, match="positive integer"):
        receptor_group_recurrence(*fixture(), detection_threshold=threshold, **POLICY)


def test_ambiguous_keys_and_unknown_reference_rejected():
    b, a, g = fixture()
    with pytest.raises(ValueError, match="unique"):
        receptor_group_recurrence(pd.concat([b, b]), a, g, **POLICY)
    with pytest.raises(ValueError, match="reference"):
        receptor_group_recurrence(b, a, g, **dict(POLICY, reference_identity="unknown"))
    with pytest.raises(ValueError, match="unique"):
        receptor_group_recurrence(b, a, pd.concat([g, g]), **POLICY)


def test_nullability_and_reordering():
    b, a, g = fixture()
    first = receptor_group_recurrence(b, a, g, **POLICY)
    second = receptor_group_recurrence(b[::-1].astype("Int64"), a[::-1], g[::-1], **POLICY)
    pd.testing.assert_frame_equal(first.groups.sort_index(), second.groups.sort_index())
    empty = receptor_group_recurrence(b.iloc[:0], a.iloc[:0], g, **POLICY)
    assert empty.groups.empty and empty.summary["U"] == 0
    assert np.isnan(empty.summary["P_U"])
