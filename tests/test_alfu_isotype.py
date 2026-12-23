"""Known, independently enumerated isotype examples; no biological data."""

import copy
import json

import numpy as np
import pandas as pd
import pytest

from scrfu import alfu
from scrfu.alfu_isotype import ALFUIsotypeChanges, summarize_alfu_isotype_changes


def prepared(rows):
    chains = []
    roster = []
    for i, (donor, visit, lineage, isotype) in enumerate(rows):
        key = dict(donor=donor, visit=visit, cell_id=f"cell_{i}")
        roster.append(key)
        for locus in ["IGH", "IGK"]:
            chains.append(
                dict(
                    **key,
                    sequence_id=locus,
                    locus=locus,
                    productive=True,
                    v_call=locus + "V1-1",
                    j_call=locus + "J1",
                    junction_aa_length=12,
                    lineage_id=lineage if locus == "IGH" else None,
                    c_call=isotype if locus == "IGH" else None,
                )
            )
    return alfu.prepare_alfu_cells(pd.DataFrame(chains), pd.DataFrame(roster), namespace="invented")


def labeled(rows):
    p = prepared(rows)
    ref = alfu.fit_alfu_reference(p, min_donors=1)
    return alfu.apply_alfu_reference(p, ref), ref


def visits(table):
    result = table[["donor", "visit"]].drop_duplicates()
    return result.assign(order=result.visit.map({"first": 0, "last": 1}), observed=True)


@pytest.fixture
def known():
    # First: L1 has 2 M, L2 has 1 G. Last: L1 has 1 M/1 G, L3 has 2 G.
    return labeled(
        [
            ("D", "first", "L1", "IGHM"),
            ("D", "first", "L1", "IGHM"),
            ("D", "first", "L2", "IGHG1"),
            ("D", "last", "L1", "IGHM"),
            ("D", "last", "L1", "IGHG1"),
            ("D", "last", "L3", "IGHG1"),
            ("D", "last", "L3", "IGHG1"),
        ]
    )


def test_independent_cell_and_lineage_decomposition(known):
    table, ref = known
    before = table.copy(deep=True)
    registry = visits(table)
    registry_before = registry.copy(deep=True)
    result = summarize_alfu_isotype_changes(table, registry, ref)
    pd.testing.assert_frame_equal(table, before)
    pd.testing.assert_frame_equal(registry, registry_before)
    assert isinstance(result, ALFUIsotypeChanges)
    x = result.changes.query("scope == 'all_assigned' and isotype == 'IgM'").set_index(
        "counting_unit"
    )
    np.testing.assert_allclose(
        x.loc[
            "cell",
            [
                "before_fraction",
                "after_fraction",
                "total_change",
                "remove_earlier_only",
                "within_shared",
                "add_later_only",
            ],
        ].to_numpy(float),
        [2 / 3, 1 / 4, -5 / 12, 1 / 3, -1 / 2, -1 / 4],
        atol=1e-12,
    )
    np.testing.assert_allclose(
        x.loc[
            "lineage",
            [
                "before_fraction",
                "after_fraction",
                "total_change",
                "remove_earlier_only",
                "within_shared",
                "add_later_only",
            ],
        ].to_numpy(float),
        [1 / 2, 1 / 4, -1 / 4, 1 / 2, -1 / 2, -1 / 4],
        atol=1e-12,
    )
    assert x.shared_lineages.eq(1).all()
    assert x.cells_before.eq(3).all() and x.cells_after.eq(4).all()
    np.testing.assert_allclose(
        result.changes[["remove_earlier_only", "within_shared", "add_later_only"]].sum(axis=1),
        result.changes.total_change,
        atol=1e-12,
    )
    assert result.audit["no_class_switch_direction_inferred"]
    json.dumps(result.audit, allow_nan=False)


def test_missing_isotype_is_in_denominator():
    table, ref = labeled(
        [("D", "first", "L1", "IGHM"), ("D", "first", "L2", None), ("D", "last", "L1", None)]
    )
    out = summarize_alfu_isotype_changes(table, visits(table), ref)
    x = out.coverage.set_index("visit")
    assert x.loc["first", "known_isotype_fraction"] == 0.5
    assert x.loc["last", "known_isotype_fraction"] == 0
    assert x.loc["last", "missing_isotype_cells"] == 1
    assert out.composition.loc[out.composition.isotype_missing, "isotype"].isna().all()
    sums = out.composition.groupby(["donor", "visit", "alfu_id", "counting_unit"]).fraction.sum()
    assert sums.eq(1).all()
    missing = out.changes.query(
        "scope=='all_assigned' and counting_unit=='cell' and isotype_missing"
    ).iloc[0]
    assert missing.total_change == 0.5


def test_all_isotypes_missing_still_measured():
    table, ref = labeled([("D", "first", "L", None), ("D", "last", "L", None)])
    out = summarize_alfu_isotype_changes(table, visits(table), ref)
    assert out.composition.isotype_missing.all()
    assert out.composition.fraction.eq(1).all()
    assert out.changes.total_change.eq(0).all()
    assert out.changes.status.eq("decomposable").all()


def test_zero_assigned_and_unobserved_remain_distinct():
    p = prepared([("D", "first", "L", "IGHM"), ("D", "last", "L", "IGHG1")])
    p.loc[p.visit.eq("last"), "pair_status"] = "missing_light"
    ref = alfu.fit_alfu_reference(p, min_donors=1)
    table = alfu.apply_alfu_reference(p, ref)
    registry = pd.DataFrame(
        {
            "donor": ["D"] * 3,
            "visit": ["first", "last", "absent"],
            "order": [0, 1, 2],
            "observed": [True, True, False],
        }
    )
    out = summarize_alfu_isotype_changes(table, registry, ref)
    cover = out.coverage.set_index("visit")
    assert cover.loc["last", "assigned_cells"] == 0
    assert pd.isna(cover.loc["last", "known_isotype_fraction"])
    assert not cover.loc["absent", "observed"] and pd.isna(cover.loc["absent", "assigned_cells"])
    assert out.changes.query("after=='last'").status.eq("no_assigned_cells").all()
    assert out.changes.query("after=='absent'").status.eq("unavailable_visit").all()
    assert out.changes.total_change.isna().all()


def test_no_shared_lineages_total_observed_but_components_undefined():
    table, ref = labeled([("D", "first", "L1", "IGHM"), ("D", "last", "L2", "IGHG1")])
    out = summarize_alfu_isotype_changes(table, visits(table), ref)
    assert out.changes.status.eq("no_shared_lineage").all()
    assert out.changes.shared_lineages.eq(0).all()
    assert (
        out.changes[["remove_earlier_only", "within_shared", "add_later_only"]].isna().all().all()
    )
    assert set(out.changes.total_change) == {-1, 0, 1}


def test_reused_lineage_labels_never_link_donors():
    table, ref = labeled(
        [
            ("A", "first", "same", "IGHM"),
            ("A", "last", "other", "IGHM"),
            ("B", "first", "other", "IGHG1"),
            ("B", "last", "same", "IGHG1"),
        ]
    )
    out = summarize_alfu_isotype_changes(table, visits(table), ref)
    assert out.changes.shared_lineages.eq(0).all()
    assert out.changes.total_change.eq(0).all()


def test_order_and_shuffling_deterministic(known):
    table, ref = known
    registry = visits(table).assign(order=lambda x: x.visit.map({"last": 0, "first": 1}))
    first = summarize_alfu_isotype_changes(table, registry, ref)
    second = summarize_alfu_isotype_changes(
        table.sample(frac=1, random_state=2), registry.iloc[::-1], ref
    )
    for field in ["coverage", "composition", "changes"]:
        pd.testing.assert_frame_equal(getattr(first, field), getattr(second, field))
    assert first.coverage.visit.tolist() == ["last", "first"]
    assert first.changes.before.eq("last").all()
    assert first.composition.visit.drop_duplicates().tolist() == ["last", "first"]


def test_growth_without_isotype_change_does_not_infer_change():
    table, ref = labeled([("D", "first", "L", "IGHM")] + [("D", "last", "L", "IGHM")] * 8)
    out = summarize_alfu_isotype_changes(table, visits(table), ref)
    assert out.changes.total_change.eq(0).all()
    assert out.changes.within_shared.eq(0).all()


@pytest.mark.parametrize(
    "column,value",
    [
        ("reference_id", "wrong"),
        ("namespace", "wrong"),
        ("alfu_id", "made_up"),
        ("isotype", "unknown"),
    ],
)
def test_invalid_assignment_or_isotype_rejected(known, column, value):
    table, ref = known
    table = table.copy()
    table.loc[0, column] = value
    with pytest.raises(ValueError):
        summarize_alfu_isotype_changes(table, visits(table), ref)


@pytest.mark.parametrize("value", [False, 0, -1, 1.5])
def test_invalid_max_rows(known, value):
    table, ref = known
    with pytest.raises(ValueError, match="max_rows"):
        summarize_alfu_isotype_changes(table, visits(table), ref, max_rows=value)


def test_max_rows_checked_before_expansion(known):
    table, ref = known
    with pytest.raises(ValueError, match="Expected"):
        summarize_alfu_isotype_changes(table, visits(table), ref, max_rows=1)


def test_missing_visit_and_duplicate_cells_rejected(known):
    table, ref = known
    with pytest.raises(ValueError):
        summarize_alfu_isotype_changes(table, visits(table).iloc[:1], ref)
    with pytest.raises(ValueError):
        summarize_alfu_isotype_changes(pd.concat([table, table.iloc[:1]]), visits(table), ref)


def test_one_visit_has_typed_empty_change_table():
    table, ref = labeled([("D", "first", "L", "IGHM")])
    out = summarize_alfu_isotype_changes(table, visits(table), ref)
    assert out.changes.empty
    assert {"reference_id", "status", "total_change", "within_shared"}.issubset(out.changes)


def test_reference_not_mutated(known):
    table, ref = known
    old = copy.deepcopy(ref.to_json())
    summarize_alfu_isotype_changes(table, visits(table), ref)
    assert ref.to_json() == old


def test_nullable_categorical_isotypes_preserve_missing():
    table, ref = labeled([("D", "first", "L", "IGHM"), ("D", "last", "L", None)])
    expected = summarize_alfu_isotype_changes(table, visits(table), ref)
    table["isotype"] = pd.Categorical(table.isotype, categories=["IgM"])
    actual = summarize_alfu_isotype_changes(table, visits(table), ref)
    pd.testing.assert_frame_equal(expected.changes, actual.changes)


def test_malformed_container_and_reference_have_clear_errors(known):
    table, ref = known
    with pytest.raises(TypeError, match="DataFrame"):
        summarize_alfu_isotype_changes(None, visits(table), ref)
    with pytest.raises(TypeError, match="ALFUReference"):
        summarize_alfu_isotype_changes(table, visits(table), None)
