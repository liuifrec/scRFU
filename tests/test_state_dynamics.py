"""Independent synthetic checks for single-cell recurrence and state accounting."""

import inspect
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scrfu import tl


@pytest.fixture
def cells():
    rows = [
        ("A", "before", "RFU1", "shared", "memory", 0.0),
        ("A", "before", "RFU1", "shared", "naive", 2.0),
        ("A", "before", "RFU1", "earlier", "naive", 4.0),
        ("A", "after", "RFU1", "shared", "memory", 5.0),
        ("A", "after", "RFU1", "later", "naive", 8.0),
        ("A", "after", "RFU1", "later", "naive", 10.0),
        ("A", "after", "RFU1", "later", "naive", 12.0),
        ("B", "before", "RFU2", "old_B", "naive", 1.0),
        ("B", "after", "RFU2", "new_B", "memory", 2.0),
    ]
    d = pd.DataFrame(rows, columns=["donor", "visit", "rfu", "cdr3_nt", "state", "score"])
    return d.assign(
        cell_id=[f"synthetic{i}" for i in range(len(d))],
        tissue="tumor",
        TRBV="V1",
        TRBJ="J1",
        chain="TRB",
        pass_thr=True,
        reference_id="invented-ref",
    )


def run(cells, **kwargs):
    return tl.rfu_state_dynamics(
        cells, visit_order=["before", "after"], score_cols=["score"], **kwargs
    )


def test_counts_weights_and_conservation(cells):
    original = cells.copy(deep=True)
    r = run(cells)
    pd.testing.assert_frame_equal(cells, original)
    a = r.intervals.query("donor == 'A' and rfu == 'RFU1'").iloc[0]
    assert (a.before_cells, a.after_cells, a.before_identities, a.after_identities) == (3, 4, 2, 2)
    assert (a.shared_identities, a.earlier_only_identities, a.later_only_identities) == (1, 1, 1)
    assert a.recurrent and a.shared_and_later_only and not a.recurring_without_shared
    assert a.reobserved_cell_fraction_after == 0.25
    assert a.reobserved_identity_fraction_after == 0.5
    assert a.after_top_identity_cells == 3 and a.after_top_identity_fraction == 0.75
    score = r.scores.query("donor == 'A' and rfu == 'RFU1'").set_index("weighting")
    expected = {"cell": (2, 8.75, -1, 4, 3.75), "identity": (2.5, 7.5, -1.5, 4, 2.5)}
    for weight, values in expected.items():
        row = score.loc[weight]
        np.testing.assert_allclose(
            row[
                [
                    "before_mean",
                    "after_mean",
                    "earlier_only_component",
                    "within_shared_component",
                    "later_only_component",
                ]
            ].to_numpy(float),
            values,
        )
        assert row.total_change == pytest.approx(sum(values[2:]))
        assert row.before_mean_without_top == 4 and row.after_mean_without_top == 5
        assert row.status == "decomposed"
    members = r.members.query("donor == 'A' and rfu == 'RFU1'")
    assert set(members.history) == {"shared", "earlier_only", "later_only"}
    assert all(isinstance(value, tuple) and value[0] == "A" for value in members.identity)
    assert r.audit["identity_cols"] == ["donor", "TRBV", "TRBJ", "cdr3_nt"]
    assert r.audit["discarded_cells"] == 0
    assert (
        sum(
            len(getattr(r, name))
            for name in ["profiles", "intervals", "members", "states", "scores", "support"]
        )
        <= r.audit["conservative_output_bound"]
    )


def test_complete_replacement_is_not_shared_state_change(cells):
    r = run(cells)
    row = r.intervals.query("donor == 'B' and rfu == 'RFU2'").iloc[0]
    assert row.recurrent and row.recurring_without_shared and row.shared_identities == 0
    scores = r.scores.query("donor == 'B' and rfu == 'RFU2'")
    assert scores.total_change.eq(1).all()
    assert scores.status.eq("no_shared_identity").all()
    assert (
        scores[["earlier_only_component", "within_shared_component", "later_only_component"]]
        .isna()
        .all()
        .all()
    )


def test_state_fractions_and_dominant_removal(cells):
    states = run(cells).states.query("donor == 'A' and rfu == 'RFU1'").set_index(["visit", "state"])
    m = states.loc[("before", "memory")]
    assert m.cell_fraction == pytest.approx(1 / 3) and m.identity_fraction == 0.25
    n = states.loc[("after", "naive")]
    assert n.cell_fraction == 0.75 and n.identity_fraction == 0.5
    assert n.cell_fraction_without_top == n.identity_fraction_without_top == 0
    for _, df in states.groupby(level="visit"):
        assert df.cell_fraction.sum() == 1 and df.identity_fraction.sum() == 1
        assert df.cell_fraction_without_top.sum() == 1


def test_observed_zero_is_not_unavailable(cells):
    design = cells[["donor", "tissue", "visit"]].drop_duplicates()
    design = pd.concat(
        [design, pd.DataFrame({"donor": ["C"], "tissue": ["tumor"], "visit": ["before"]})],
        ignore_index=True,
    )
    r = run(cells, sample_metadata=design)
    c = r.profiles.query("donor == 'C'").set_index("visit")
    assert c.loc["before", "observed"] and c.loc["before", "cells"] == 0
    assert not c.loc["after", "observed"] and pd.isna(c.loc["after", "cells"])
    pairs = r.intervals.query("donor == 'C'")
    assert pairs.before_cells.eq(0).all() and pairs.after_cells.isna().all()
    assert pairs.recurrent.isna().all() and pairs.shared_identities.isna().all()
    assert r.members.query("donor == 'C'").empty
    states = r.states.query("donor == 'C' and visit == 'before'")
    assert states.state_cells.eq(0).all() and states.cell_fraction.isna().all()
    support = r.support
    assert support.donors_in_design.eq(3).all() and support.donors_both_observed.eq(2).all()
    # Adding a real observed empty endpoint changes availability, not the fraction.
    design = pd.concat(
        [design, pd.DataFrame({"donor": ["C"], "tissue": ["tumor"], "visit": ["after"]})],
        ignore_index=True,
    )
    r = run(cells, sample_metadata=design)
    zero = r.intervals.query("donor == 'C'")
    assert zero.after_cells.eq(0).all() and not zero.recurrent.any()
    assert zero.reobserved_identity_fraction_after.isna().all()


def test_adjacent_order_never_becomes_any_earlier_history(cells):
    d = cells.query("donor == 'A'").copy()
    d.loc[d.visit.eq("after"), "visit"] = "last"
    design = pd.DataFrame(
        {"donor": ["A"] * 3, "tissue": ["tumor"] * 3, "visit": ["before", "middle", "last"]}
    )
    r = tl.rfu_state_dynamics(d, visit_order=["before", "middle", "last"], sample_metadata=design)
    assert list(zip(r.intervals.visit_before, r.intervals.visit_after, strict=True)) == [
        ("before", "middle"),
        ("middle", "last"),
    ]
    assert r.intervals.shared_identities.eq(0).all()
    assert set(r.members.query("visit_after == 'last'").history) == {"later_only"}


def test_duplicate_barcodes_require_library_namespace(cells):
    d = cells.copy()
    d["library"] = d.donor + d.visit
    d.loc[3, "cell_id"] = d.loc[0, "cell_id"]
    with pytest.raises(ValueError, match="Duplicate cell"):
        run(d)
    r = run(d, library_col="library")
    assert r.profiles.cells.sum() == len(d)
    repeated = pd.concat([d, d.iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="Duplicate cell"):
        run(repeated, library_col="library")


def test_identity_in_other_donor_or_tissue_does_not_leak(cells):
    d = cells.query("donor == 'A'").copy()
    d.loc[d.visit.eq("after"), "donor"] = "B"
    design = pd.MultiIndex.from_product(
        [["A", "B"], ["tumor"], ["before", "after"]], names=["donor", "tissue", "visit"]
    ).to_frame(index=False)
    r = run(d, sample_metadata=design)
    assert r.intervals.shared_identities.eq(0).all()
    d = cells.query("donor == 'A'").copy()
    d.loc[d.visit.eq("after"), "tissue"] = "blood"
    design = pd.MultiIndex.from_product(
        [["A"], ["tumor", "blood"], ["before", "after"]], names=["donor", "tissue", "visit"]
    ).to_frame(index=False)
    r = run(d, sample_metadata=design)
    assert r.intervals.shared_identities.eq(0).all()


def test_anndata_and_exact_identifier_types(cells):
    obs = cells.set_index("cell_id").copy()
    obs.index = pd.Index(obs.index, name="barcode")
    obs["visit"] = obs.visit.map({"before": 1, "after": "1"}).astype(object)
    obj = ad.AnnData(obs=obs)
    original = obj.obs.copy(deep=True)
    r = tl.rfu_state_dynamics(obj, cell_col=None, visit_order=[1, "1"])
    pd.testing.assert_frame_equal(obj.obs, original)
    assert r.intervals.visit_before.map(type).eq(int).all()
    assert r.intervals.visit_after.map(type).eq(str).all()
    assert r.intervals.query("donor == 'A' and rfu == 'RFU1'").shared_identities.item() == 1


def test_score_missingness_uses_measured_denominators(cells):
    d = cells.copy()
    d["score"] = d.score.astype("Float64")
    d.loc[4, "score"] = pd.NA
    r = run(d)
    s = r.scores.query("donor == 'A' and rfu == 'RFU1'").set_index("weighting")
    assert s.loc["cell", "after_mean"] == 9
    assert s.loc["identity", "after_mean"] == 8
    assert s.after_measured_cells.eq(3).all() and s.after_measured_identities.eq(2).all()
    assert r.audit["score_missingness"] == {"score": 1}
    d.loc[d.cdr3_nt.eq("shared"), "score"] = pd.NA
    s = run(d).scores.query("donor == 'A' and rfu == 'RFU1'")
    assert (
        s.status.eq("insufficient_score_coverage").all() and s.within_shared_component.isna().all()
    )


def test_tied_dominant_identities_are_deterministic(cells):
    d = cells.query("donor == 'A' and visit == 'before'").iloc[[0, 2]].copy()
    d["visit"] = "before"
    design = pd.DataFrame(
        {"donor": ["A", "A"], "tissue": ["tumor", "tumor"], "visit": ["before", "after"]}
    )
    r = run(d, sample_metadata=design)
    a = run(d.iloc[::-1], sample_metadata=design)
    pd.testing.assert_frame_equal(r.states, a.states)
    assert r.states.query("visit == 'before'").top_identity_ties.eq(2).all()
    assert r.states.query("visit == 'before'").cell_fraction_without_top.sum() == 1


@pytest.mark.parametrize(
    "col,value,message",
    [
        ("TRBV", None, "Missing"),
        ("TRBJ", "unknown", "identity"),
        ("chain", "TRA", "primary TRB"),
        ("reference_id", "other", "reference"),
        ("reference_id", None, "Missing"),
        ("rfu", "RFU0", "canonical"),
        ("pass_thr", False, "true"),
        ("state", None, "Missing"),
        ("cell_id", " synthetic", "trimmed"),
        ("cdr3_nt", " shared", "trimmed"),
        ("score", np.inf, "Infinite"),
    ],
)
def test_invalid_records_are_not_silently_discarded(cells, col, value, message):
    d = cells.copy()
    d.loc[0, col] = value
    with pytest.raises(ValueError, match=message):
        run(d)


def test_multiple_chains_and_discordant_fixed_map(cells):
    d = pd.concat([cells, cells.iloc[[0]]], ignore_index=True)
    d.loc[len(d) - 1, "TRBV"] = "V2"
    with pytest.raises(ValueError, match="Duplicate cell"):
        run(d)
    d = cells.copy()
    d.loc[3, "rfu"] = "RFU2"
    with pytest.raises(ValueError, match="discordant"):
        run(d)


@pytest.mark.parametrize("change", ["duplicate", "unobserved", "missing", "mixed_reference"])
def test_design_consistency(cells, change):
    meta = cells[["donor", "tissue", "visit"]].drop_duplicates().reset_index(drop=True)
    if change == "duplicate":
        meta = pd.concat([meta, meta.iloc[[0]]])
    elif change == "unobserved":
        meta["observed"] = True
        meta.loc[0, "observed"] = False
    elif change == "missing":
        meta = meta.iloc[1:]
    else:
        meta["reference_id"] = "other"
    with pytest.raises(ValueError):
        run(cells, sample_metadata=meta)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"visit_order": ["before", "before"]},
        {"visit_order": ["after"]},
        {"identity_cols": []},
        {"identity_cols": "cdr3_nt"},
        {"donor_col": "visit"},
        {"max_rows": 0},
        {"max_rows": 1},
        {"reference_id": "other"},
        {"state_col": "not_here"},
    ],
)
def test_invalid_configuration(cells, kwargs):
    args = {"visit_order": ["before", "after"]}
    args.update(kwargs)
    with pytest.raises(ValueError):
        tl.rfu_state_dynamics(cells, **args)


def test_empty_input_with_explicit_observed_design(cells):
    design = pd.DataFrame(
        {
            "donor": ["A", "A"],
            "tissue": ["tumor", "tumor"],
            "visit": ["before", "after"],
            "reference_id": "invented-ref",
        }
    )
    r = run(cells.iloc[:0], sample_metadata=design)
    assert r.profiles.observed.all() and r.profiles.cells.eq(0).all()
    assert r.intervals.empty and r.members.empty and r.states.empty and r.scores.empty
    assert r.audit["input_cells"] == 0
    with pytest.raises(ValueError, match="reference"):
        run(cells.iloc[:0])


def test_custom_qualification_and_explicit_chain_declaration(cells):
    d = cells.drop(columns=["pass_thr", "chain"]).assign(saved_qualified=True)
    r = run(d, chain_col=None, qualification_col="saved_qualified")
    assert "saved_qualified" in r.audit["qualification_checks"]
    assert "caller-declared" in r.audit["chain_policy"]
    d.loc[0, "saved_qualified"] = False
    with pytest.raises(ValueError, match="true"):
        run(d, chain_col=None, qualification_col="saved_qualified")


def test_randomized_conservation_and_independent_means():
    rng = np.random.default_rng(61)
    n = 120
    d = pd.DataFrame(
        {
            "cell_id": np.arange(n),
            "donor": rng.choice(["A", "B"], n),
            "tissue": "tumor",
            "visit": rng.choice(["before", "after"], n),
            "key": rng.integers(0, 12, n),
            "state": rng.choice(["m", "n"], n),
            "score": rng.normal(size=n),
            "chain": "TRB",
            "reference_id": "synthetic",
        }
    )
    d["rfu"] = "RFU" + (1 + d.key % 3).astype(str)
    r = tl.rfu_state_dynamics(
        d, visit_order=["before", "after"], identity_cols=["key"], score_cols=["score"]
    )
    for row in r.scores.itertuples():
        a = d.query('donor == @row.donor and rfu == @row.rfu and visit == "before"')
        b = d.query('donor == @row.donor and rfu == @row.rfu and visit == "after"')
        fn = (
            (lambda z: z.score.mean())
            if row.weighting == "cell"
            else (lambda z: z.groupby("key").score.mean().mean())
        )
        assert row.total_change == pytest.approx(fn(b) - fn(a))
        assert (
            row.earlier_only_component + row.within_shared_component + row.later_only_component
            == pytest.approx(row.total_change)
        )


def test_public_experimental_declarations():
    entries = json.loads((Path(__file__).parents[1] / "docs/public_api_0.5.json").read_text())[
        "entries"
    ]
    for name in ["rfu_state_dynamics", "RFUStateDynamicsResult"]:
        assert name in tl.__all__
        entry = next(x for x in entries if x["namespace"] == "scrfu.tl" and x["name"] == name)
        assert entry["stability"] == "experimental"
        assert entry["signature"] == str(inspect.signature(getattr(tl, name)))


@pytest.mark.parametrize(
    ("column", "valid", "error"),
    [
        ("chain", "TRB", "primary TRB chain"),
        ("reference_coverage_status", "covered", "covered assignments"),
    ],
)
@pytest.mark.parametrize("all_missing", [False, True])
def test_state_dynamics_rejects_missing_nullable_labels(cells, column, valid, error, all_missing):
    data = cells.copy()
    data[column] = pd.Series(valid, index=data.index, dtype="string")
    run(data)
    data.loc[data.index if all_missing else data.index[:1], column] = pd.NA
    with pytest.raises(ValueError, match=error):
        run(data)
