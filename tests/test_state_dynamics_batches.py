"""Synthetic global-validation and complete-table parity for whole-RFU batches."""

import inspect
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scrfu import tl

TABLE_KEYS = {
    "profiles": ["reference_id", "donor", "tissue", "visit"],
    "intervals": ["reference_id", "donor", "tissue", "visit_before", "visit_after", "rfu"],
    "members": [
        "reference_id",
        "donor",
        "tissue",
        "visit_before",
        "visit_after",
        "rfu",
        "identity",
    ],
    "states": ["reference_id", "donor", "tissue", "visit", "rfu", "state"],
    "scores": [
        "reference_id",
        "donor",
        "tissue",
        "visit_before",
        "visit_after",
        "rfu",
        "score",
        "weighting",
    ],
    "support": ["reference_id", "tissue", "visit_before", "visit_after", "rfu"],
}


@pytest.fixture
def cells():
    rows = [
        ("A", "before", "RFU1", "a", "common", 0.0),
        ("A", "before", "RFU1", "a", "common", 2.0),
        ("A", "before", "RFU1", "b", "common", 4.0),
        ("A", "after", "RFU1", "a", "common", 5.0),
        ("A", "after", "RFU1", "c", "common", 8.0),
        ("A", "after", "RFU1", "c", "common", 10.0),
        ("B", "before", "RFU2", "d", "rare", 1.0),
        ("B", "before", "RFU2", "e", "common", 1.0),
        ("B", "after", "RFU2", "f", "rare", 2.0),
        ("A", "before", "RFU3", "g", "common", np.nan),
        ("A", "after", "RFU3", "g", "common", 3.0),
        ("A", "before", "RFU3", "h", "common", 4.0),
    ]
    frame = pd.DataFrame(rows, columns=["donor", "visit", "rfu", "key", "state", "score"])
    return frame.assign(
        cell_id=np.arange(len(frame)), tissue="tumor", chain="TRB", reference_id="synthetic"
    )


@pytest.fixture
def design(cells):
    result = cells[["donor", "tissue", "visit"]].drop_duplicates()
    # C is observed without cells; D has an explicitly unavailable second visit.
    result = pd.concat(
        [
            result,
            pd.DataFrame(
                {
                    "donor": ["C", "C", "D", "D"],
                    "tissue": "tumor",
                    "visit": ["before", "after", "before", "after"],
                }
            ),
        ],
        ignore_index=True,
    )
    result["observed"] = True
    result.loc[result.donor.eq("D") & result.visit.eq("after"), "observed"] = False
    return result


def options(**kwargs):
    return dict(
        visit_order=["before", "after"], identity_cols=["key"], score_cols=["score"], **kwargs
    )


def canonical(frame, name):
    assert not frame.duplicated(TABLE_KEYS[name]).any()
    return frame.sort_values(TABLE_KEYS[name]).reset_index(drop=True)


@pytest.mark.parametrize("batch_size", [1, 2, 20])
@pytest.mark.parametrize("with_design", [False, True])
def test_all_six_tables_and_global_audit_match_dense(cells, design, batch_size, with_design):
    kwargs = options(sample_metadata=design if with_design else None)
    dense = tl.rfu_state_dynamics(cells, **kwargs)
    stream = tl.rfu_state_dynamics_batches(cells, batch_size=batch_size, **kwargs)
    for key, value in dense.audit.items():
        assert stream.audit[key] == value
    assert stream.audit["state_levels"] == ["common", "rare"]
    batches = list(stream.batches)
    assert list(stream.batches) == []  # A documented single-pass iterator.
    assert [r for b in batches for r in b.rfus] == ["RFU1", "RFU2", "RFU3"]
    pd.testing.assert_frame_equal(dense.profiles, stream.profiles)
    for name in TABLE_KEYS.keys() - {"profiles"}:
        actual = pd.concat([getattr(b, name) for b in batches], ignore_index=True)
        pd.testing.assert_frame_equal(
            canonical(actual, name), canonical(getattr(dense, name), name)
        )
    states = pd.concat([b.states for b in batches], ignore_index=True)
    assert states.query("rfu == 'RFU1' and state == 'rare'").state_cells.dropna().eq(0).all()
    if with_design:
        assert states.query("donor == 'C'").total_cells.eq(0).all()
        assert states.query("donor == 'C'").cell_fraction.isna().all()
        assert states.query("donor == 'D' and visit == 'after'").total_cells.isna().all()
        support = pd.concat([b.support for b in batches])
        assert support.donors_in_design.eq(4).all()
        assert support.donors_both_observed.eq(3).all()


def test_bounded_path_retains_dense_guard_and_complete_denominators(cells, design):
    kwargs = options(sample_metadata=design)
    dense = tl.rfu_state_dynamics(cells, **kwargs)
    stream = tl.rfu_state_dynamics_batches(cells, batch_size=1, **kwargs)
    cap = stream.audit["max_batch_conservative_output_bound"]
    assert cap < dense.audit["conservative_output_bound"]
    with pytest.raises(ValueError, match="Conservative output bound"):
        tl.rfu_state_dynamics(cells, max_rows=cap, **kwargs)
    bounded = tl.rfu_state_dynamics_batches(cells, batch_size=1, max_rows=cap, **kwargs)
    for batch in bounded.batches:
        assert (
            sum(len(getattr(batch, name)) for name in TABLE_KEYS.keys() - {"profiles"})
            + len(bounded.profiles)
            <= cap
        )
        assert batch.support.donors_in_design.eq(4).all()


@pytest.mark.parametrize(
    "change,error",
    [
        ("cell", "Duplicate cell"),
        ("identity", "discordant RFU"),
        ("reference", "matching reference"),
        ("score", "Infinite"),
        ("unobserved", "unavailable profile"),
        ("chain", "primary TRB"),
        ("coverage", "covered assignments"),
    ],
)
def test_global_failures_precede_return_even_in_later_batch(cells, design, change, error):
    data = cells.copy()
    last = data.index[-1]
    if change == "cell":
        data.loc[last, "cell_id"] = data.loc[0, "cell_id"]
    elif change == "identity":
        data.loc[last, "key"] = data.loc[0, "key"]
        data.loc[last, "donor"] = "B"  # Fixed-map check spans donors too.
    elif change == "reference":
        data.loc[last, "reference_id"] = "other"
    elif change == "score":
        data.loc[last, "score"] = np.inf
    elif change == "unobserved":
        data.loc[last, ["donor", "visit"]] = ["D", "after"]
    else:
        col, valid = (
            ("chain", "TRB") if change == "chain" else ("reference_coverage_status", "covered")
        )
        data[col] = pd.Series(valid, index=data.index, dtype="string")
        data.loc[last, col] = pd.NA
    with pytest.raises(ValueError, match=error):
        tl.rfu_state_dynamics_batches(data, batch_size=1, **options(sample_metadata=design))


def test_all_batch_bounds_checked_before_return(cells, design):
    # Later RFU is larger than the first: fail at creation, never after a yield.
    extra = pd.concat([cells.loc[cells.rfu.eq("RFU3")]] * 2, ignore_index=True)
    extra["cell_id"] = np.arange(len(extra)) + 100
    data = pd.concat([cells, extra], ignore_index=True)
    assert data.cell_id.is_unique
    assert data.rfu.eq("RFU3").sum() > data.rfu.eq("RFU1").sum()
    full = tl.rfu_state_dynamics_batches(data, batch_size=1, **options(sample_metadata=design))
    cap = full.audit["max_batch_conservative_output_bound"] - 1
    with pytest.raises(ValueError, match="batch output bound"):
        tl.rfu_state_dynamics_batches(
            data, batch_size=1, max_rows=cap, **options(sample_metadata=design)
        )


@pytest.mark.parametrize("batch_size", [0, -1, True, 1.0, "1"])
def test_invalid_batch_size(cells, batch_size):
    with pytest.raises(ValueError, match="batch_size"):
        tl.rfu_state_dynamics_batches(cells, batch_size=batch_size, **options())


def test_no_state_or_scores_empty_input_and_snapshot(cells, design):
    kwargs = dict(
        visit_order=["before", "after"],
        identity_cols=["key"],
        state_col=None,
        sample_metadata=design,
    )
    empty = tl.rfu_state_dynamics_batches(cells.iloc[:0], reference_id="synthetic", **kwargs)
    assert not list(empty.batches)
    assert empty.audit["input_cells"] == empty.audit["batches"] == 0
    assert empty.profiles.loc[empty.profiles.observed, "cells"].eq(0).all()
    dense = tl.rfu_state_dynamics(cells, **kwargs)
    stream = tl.rfu_state_dynamics_batches(cells, batch_size=1, **kwargs)
    cells.loc[:, "rfu"] = "RFU999"
    design.loc[:, "observed"] = False
    batches = list(stream.batches)
    pd.testing.assert_frame_equal(dense.profiles, stream.profiles)
    assert all(b.states.empty and b.scores.empty for b in batches)
    assert {r for b in batches for r in b.rfus} == {"RFU1", "RFU2", "RFU3"}


@pytest.mark.parametrize("custom", [False, True])
@pytest.mark.parametrize("all_missing", [False, True])
@pytest.mark.parametrize("dtype", ["object", "string"])
def test_nullable_custom_chain_valid_and_missing(cells, custom, all_missing, dtype):
    col = "custom_chain" if custom else "chain"
    data = cells.rename(columns={"chain": col}).copy()
    data[col] = pd.Series("TRB", index=data.index, dtype=dtype)
    kwargs = options(chain_col=col)
    assert len(list(tl.rfu_state_dynamics_batches(data, batch_size=1, **kwargs).batches)) == 3
    assert tl.rfu_state_dynamics(data, **kwargs).audit["input_cells"] == len(data)
    data.loc[data.index if all_missing else data.index[-1:], col] = pd.NA
    for function in [tl.rfu_state_dynamics, tl.rfu_state_dynamics_batches]:
        with pytest.raises(ValueError, match="primary TRB chain"):
            function(data, **kwargs)


def test_stream_public_experimental_declarations():
    entries = json.loads((Path(__file__).parents[1] / "docs/public_api_0.5.json").read_text())[
        "entries"
    ]
    for name in ["rfu_state_dynamics_batches", "RFUStateDynamicsBatch", "RFUStateDynamicsStream"]:
        assert name in tl.__all__
        entry = next(x for x in entries if x["namespace"] == "scrfu.tl" and x["name"] == name)
        assert entry["stability"] == "experimental"
        assert entry["signature"] == str(inspect.signature(getattr(tl, name)))
