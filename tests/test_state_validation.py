"""Qualified observation contracts across independent state summaries."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from scrfu import tl


@pytest.fixture
def obs():
    return pd.DataFrame(
        {
            "cell_id": ["c1", "c2"],
            "donor": "synthetic",
            "tissue": "t",
            "visit": ["v1", "v2"],
            "state": ["a", "b"],
            "reference_id": "example",
            "chain": "TRB",
            "scrfu_rfu_label": "RFU1",
            "scrfu_threshold_pass": True,
            "TRBV": "V",
            "TRBJ": "J",
            "cdr3_nt": "fiction",
        }
    )


@pytest.fixture(params=["support", "comparison", "dynamics", "batches"])
def prepare(request):
    def run(data):
        kwargs = {"rfu_col": "scrfu_rfu_label"}
        if request.param == "support":
            return tl.rfu_state_support(data, **kwargs)
        if request.param == "comparison":
            return tl.rfu_state_comparison(
                data, states=("a", "b"), min_donors=1, inplace=False, **kwargs
            )
        fn = tl.rfu_state_dynamics if request.param == "dynamics" else tl.rfu_state_dynamics_batches
        return fn(data, visit_order=["v1", "v2"], **kwargs)

    return run


@pytest.mark.parametrize(
    ("name", "values", "error"),
    [
        ("scrfu_threshold_pass", pd.array([True, pd.NA], dtype="boolean"), "true"),
        ("threshold_pass", False, "true"),
        ("scrfu_assignment_status", "nearest_below_threshold", "nonqualified"),
        ("is_primary", False, "true"),
        ("chain", "TRA", "primary TRB"),
    ],
)
def test_no_silent_filtering(prepare, obs, name, values, error):
    frame = obs.assign(**{name: values})
    before = frame.copy(deep=True)
    with pytest.raises(ValueError, match=error):
        prepare(frame)
    pd.testing.assert_frame_equal(frame, before)


def test_native_reference_checked_only_when_declared(prepare, obs):
    obj = SimpleNamespace(obs=obs, uns={"scrfu": {"reference_identity": "different"}})
    with pytest.raises(ValueError, match="native scrfu reference_identity"):
        prepare(obj)
    obj.uns["scrfu"]["reference_identity"] = "example"
    prepare(obj)


@pytest.mark.parametrize("values", [[1, True], [np.bool_(True), 1]])
def test_no_boolean_integer_pseudorecurrence(prepare, obs, values):
    with pytest.raises(ValueError, match="Boolean"):
        prepare(obs.assign(cdr3_nt=pd.Series(values, dtype=object)))


def test_categorical_repeated_calls_and_checked_flags(obs):
    frame = obs.astype({"TRBV": "category", "TRBJ": "category"})
    args = dict(visit_order=["v1", "v2"], rfu_col="scrfu_rfu_label")
    dense = tl.rfu_state_dynamics(frame, **args)
    assert dense.intervals.shared_identities.item() == 1
    assert dense.audit["qualification_checks"] == ["scrfu_threshold_pass"]
    stream = tl.rfu_state_dynamics_batches(frame, **args)
    pd.testing.assert_frame_equal(next(stream.batches).intervals, dense.intervals)
    with pytest.raises(ValueError, match="unknown identity"):
        tl.rfu_state_dynamics(frame.assign(TRBV=pd.Categorical(["V", "unknown"])), **args)


def test_categorical_identifier_uses_observed_values_only(prepare, obs):
    prepare(obs.assign(cdr3_nt=pd.Categorical(["key", "key"], categories=["key", True])))
    with pytest.raises(ValueError, match="Boolean"):
        prepare(obs.assign(cdr3_nt=pd.Categorical(["key", True])))


def test_categorical_threshold_flags_require_complete_true_values(prepare, obs):
    prepare(obs.assign(pass_thr=pd.Categorical([True, True])))
    for other in [None, False]:
        with pytest.raises(ValueError, match="pass_thr"):
            prepare(obs.assign(pass_thr=pd.Categorical([True, other])))
