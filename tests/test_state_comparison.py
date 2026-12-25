"""Descriptive RFU state comparisons with only invented records."""

import inspect
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scrfu import pl, tl

STATES = ("naive", "memory")


@pytest.fixture
def cells():
    # Two donors in each state of RFU1, only B contributes to both.
    records = [
        ("RFU1", "A", "n", "naive"),
        ("RFU1", "B", "n", "naive"),
        ("RFU1", "B", "m", "memory"),
        ("RFU1", "B", "m", "memory"),
        ("RFU1", "B", "m", "memory"),
        ("RFU1", "C", "m2", "memory"),
        ("RFU1", "B", "m", "other"),
        ("RFU1", "D", "z", "other"),
        ("RFU2", "A", "l", "memory"),
        ("RFU2", "B", "k", "memory"),
        ("RFU2", "A", "a", "naive"),
        ("RFU2", "B", "b", "naive"),
        ("RFU3", "A", "o", "other"),
    ]
    x = pd.DataFrame(records, columns=["rfu", "donor", "cdr3_nt", "state"])
    x.index = [f"id{i}" for i in range(len(x))]
    return x.assign(TRBV="V", TRBJ="J", reference_id="synthetic", chain="TRB", pass_thr=True)


def run(x, **kwargs):
    return tl.rfu_state_comparison(x, states=STATES, min_donors=2, inplace=False, **kwargs)


def test_paired_counts(cells):
    d = run(cells)
    t = d.pairs.set_index("rfu")
    assert len(t) == 3 and t.eligible.sum() == 2
    assert t.loc["RFU1", "total_cells"] == 8
    assert t.loc["RFU1", "first_top_share"] == 0.5
    assert t.loc["RFU1", "second_top_share"] == 0.75
    assert t.loc["RFU1", "delta_top_share"] == 0.25
    assert t.loc["RFU1", "second_cell_fraction"] == 0.5
    assert t.loc["RFU1", "second_cell_fraction_without_top"] == 0.25
    assert t.loc["RFU1", "second_identity_fraction"] == pytest.approx((0.75 + 1) / 5)
    assert t.loc["RFU1", "second_donor_fraction"] == pytest.approx((0.6 + 1) / 4)
    assert t.loc["RFU1", "shared_donors"] == 1
    assert t.loc["RFU2", "shared_donors"] == 2
    assert t.loc["RFU3", "first_state_cells"] == 0
    assert np.isnan(t.loc["RFU3", "first_top_share"])
    assert np.isnan(t.loc["RFU3", "delta_top_share"])
    assert d.counts.n_rfus.tolist() == [2, 2, 2, 1, 1]
    assert d.counts.first_dominant.sum() == 0
    assert d.counts.second_dominant.tolist() == [1, 1, 1, 0, 0]
    assert d.counts.iloc[0].neither == 1
    assert d.counts.iloc[0].first_higher == 0
    assert d.counts.iloc[0].second_higher == 1
    assert d.counts.iloc[0].tied == 1
    assert d.counts.iloc[0].forced_tie_one_cell_per_donor == 1
    assert t.loc["RFU2", "forced_tie_one_cell_per_donor"]
    assert run(cells, min_shared_donors=2).pairs.eligible.tolist() == [False, True, False]
    pd.testing.assert_frame_equal(d.pairs, run(cells.sample(frac=1, random_state=5)).pairs)


def test_ties_and_direction(cells):
    # A tie at one cell per donor is forced. With two per donor, a tie is possible
    # but no longer forced even when the numbers of cells and donors match.
    y = cells.copy()
    y.index = "copy-" + y.index
    result = run(pd.concat([cells, y]))
    c = result.counts.iloc[0]
    assert c.tied == 1 and c.forced_tie_one_cell_per_donor == 0
    reverse = tl.rfu_state_comparison(
        cells, states=STATES[::-1], min_donors=2, inplace=False
    ).counts
    assert reverse.iloc[0].first_higher == 1
    assert reverse.iloc[0].second_higher == 0
    assert (reverse.first_higher + reverse.second_higher + reverse.tied).equals(reverse.n_rfus)


def test_h5ad(tmp_path, cells):
    import matplotlib.pyplot as plt

    obj = ad.AnnData(
        obs=cells.astype({"state": "category", "rfu": "category", "donor": "category"})
    )
    obj.uns["scrfu"] = {"reference_identity": "synthetic"}
    obs = obj.obs.copy()
    assert tl.rfu_state_comparison(obj, states=STATES, min_donors=2, key_added="paired") is None
    pd.testing.assert_frame_equal(obj.obs, obs)
    assert obj.uns["scrfu"] == {"reference_identity": "synthetic"}
    assert obj.uns["paired"]["params"]["states"] == list(STATES)
    obj.write_h5ad(tmp_path / "cells.h5ad")
    result = ad.read_h5ad(tmp_path / "cells.h5ad")
    orig = obj.uns["paired"]
    for k in ["pairs", "counts"]:
        pd.testing.assert_frame_equal(
            orig[k], result.uns["paired"][k], check_dtype=False, check_categorical=False
        )
    assert "2 of 2" in pl.rfu_state_comparison(result, key="paired").get_title()
    with pytest.raises(ValueError, match="Stale"):
        pl.rfu_state_comparison(result[:-1], key="paired")
    result.obs["state"] = result.obs.state.astype(str)
    result.obs.loc["id1", "state"] = "memory"
    with pytest.raises(ValueError, match="Stale"):
        pl.rfu_state_comparison(result, key="paired")
    plt.close("all")


def test_storage_guards(cells):
    a = ad.AnnData(obs=cells)
    with pytest.raises(ValueError, match="materialized"):
        tl.rfu_state_comparison(a[:], states=STATES)
    assert isinstance(run(a[:]), tl.RFUStateComparisonResult)
    tl.rfu_state_comparison(a, states=STATES)
    with pytest.raises(ValueError, match="Existing"):
        tl.rfu_state_comparison(a, states=STATES)
    tl.rfu_state_comparison(a, states=STATES, overwrite=True)
    a.uns["other"] = {"already": "used"}
    with pytest.raises(ValueError, match="Existing"):
        tl.rfu_state_comparison(a, states=STATES, overwrite=True, key_added="other")
    a.uns["scrfu"] = {"reference_identity": "different"}
    with pytest.raises(ValueError, match="native"):
        run(a)
    with pytest.raises(ValueError, match="preserve"):
        tl.rfu_state_comparison(a, states=STATES, key_added="scrfu", overwrite=True)
    with pytest.raises(ValueError, match="inplace"):
        tl.rfu_state_comparison(cells, states=STATES)


@pytest.mark.parametrize(
    "states", ["ab", ("naive", "naive"), ("naive", "unknown"), ("naive",), ("naive", None)]
)
def test_labels(cells, states):
    with pytest.raises(ValueError):
        tl.rfu_state_comparison(cells, states=states, inplace=False)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(min_shared_donors=-1),
        dict(min_shared_donors=True),
        dict(max_rows=2),
        dict(reference_id="wrong"),
    ],
)
def test_invalid_options(cells, kwargs):
    with pytest.raises(ValueError):
        run(cells, **kwargs)


@pytest.mark.parametrize(
    "col,value",
    [
        ("chain", None),
        ("scrfu_threshold_pass", pd.NA),
        ("is_primary", False),
        ("scrfu_assignment_status", "nearest_below_threshold"),
        ("reference_id", "wrong"),
        ("TRBV", None),
    ],
)
def test_validation(cells, col, value):
    df = cells.rename(columns={"rfu": "scrfu_rfu_label"}).assign(
        scrfu_threshold_pass=True, scrfu_assignment_status="qualified", is_primary=True
    )
    df["scrfu_threshold_pass"] = df.scrfu_threshold_pass.astype("boolean")
    run(df, rfu_col="scrfu_rfu_label")
    df.loc["id0", col] = value
    with pytest.raises(ValueError):
        run(df, rfu_col="scrfu_rfu_label")


def test_direction_and_ambiguity(cells):
    z = tl.rfu_state_comparison(cells, states=STATES[::-1], min_donors=2, inplace=False)
    assert z.pairs.delta_top_share[0] == -0.25
    assert z.pairs.first_top_identity_ties[1] == 2
    cells.loc["id12", "cdr3_nt"] = "m"
    with pytest.raises(ValueError, match="multiple RFUs"):
        run(cells)


def test_plot(cells):
    import matplotlib.pyplot as plt

    ax = plt.subplots()[1]
    d = run(cells, min_shared_donors=3)
    assert pl.rfu_state_comparison(d, ax=ax, labels=("First", "Second")) is ax
    assert ax.get_xlabel() == "First" and "0 of 0" in ax.get_title()
    d = run(cells)
    assert (
        "1 of 1"
        in pl.rfu_state_comparison(
            d, match="equal_donor_cell_counts", metric="donor_fraction"
        ).get_title()
    )
    with pytest.raises(ValueError, match="metric"):
        pl.rfu_state_comparison(d, metric="not_a_metric")
    plt.close("all")


def test_snapshot():
    snap = json.loads((Path(__file__).parents[1] / "docs/public_api_0.5.json").read_text())
    for ns, name in [
        (tl, "rfu_state_comparison"),
        (pl, "rfu_state_comparison"),
        (tl, "RFUStateComparisonResult"),
    ]:
        assert name in ns.__all__
        record = [r for r in snap["entries"] if r["namespace"] == ns.__name__ and r["name"] == name]
        assert len(record) == 1 and record[0]["stability"] == "experimental"
        assert str(inspect.signature(getattr(ns, name))) == record[0]["signature"]


def test_disjoint_sets_and_per_donor_identity(cells):
    # Two contributors on each side, different sets, including an unrelated third state.
    x = cells.copy()
    x.loc[x.state.eq("memory"), "donor"] = "new-" + x.loc[x.state.eq("memory"), "donor"]
    z = run(x).pairs
    assert z.eligible.sum() == 2 and z.shared_donors.sum() == 0 and not z.same_donor_set.any()
    assert not run(x, min_shared_donors=1).pairs.eligible.any()
    assert z.first_top_share.iloc[0] == 0.5


def test_random_direct_counts():
    rng = np.random.default_rng(1061)
    d = pd.DataFrame(
        {
            "donor": rng.choice(list("abcde"), 500),
            "state": rng.choice(["naive", "memory", "other"], 500),
            "key": rng.integers(0, 70, size=500),
            "reference_id": "toy",
        }
    )
    d["rfu"] = "RFU" + (d.key % 12 + 1).astype(str)
    r = run(d, identity_cols=["key"])
    for row in r.pairs.itertuples():
        q = d[d.rfu == row.rfu]
        sets = []
        for label, side in zip(STATES, ["first", "second"], strict=True):
            group = q[q.state == label]
            sets.append(set(group.donor))
            sizes = group.groupby(["donor", "key"]).size()
            assert getattr(row, side + "_state_cells") == len(group)
            assert getattr(row, side + "_state_identities") == len(sizes)
            assert getattr(row, side + "_top_share") == pytest.approx(sizes.max() / len(group))
        assert row.shared_donors == len(sets[0] & sets[1])
        assert row.eligible == (min(map(len, sets)) >= 2)


def test_single_receptor_undefined_removal(cells):
    s = cells.iloc[[2, 6]].copy()
    r = tl.rfu_state_comparison(s, states=["memory", "other"], min_donors=1, inplace=False)
    assert r.pairs.first_top_share.iloc[0] == 1
    assert np.isnan(r.pairs.first_cell_fraction_without_top.iloc[0])


@pytest.mark.parametrize("role", ["donor", "cdr3_nt"])
def test_typed_identity_mutation_is_stale(role):
    import matplotlib.pyplot as plt

    df = pd.DataFrame(
        {
            "donor": ["A", "A", "A"],
            "cdr3_nt": ["same", "same", "memory"],
            "state": ["naive", "naive", "memory"],
            "rfu": ["RFU1"] * 3,
            "reference_id": ["synthetic"] * 3,
            "TRBV": ["V"] * 3,
            "TRBJ": ["J"] * 3,
        },
        index=["c1", "c2", "c3"],
    )
    df[role] = pd.Series([1, "1", "last"], index=df.index, dtype=object)
    a = ad.AnnData(obs=df)
    tl.rfu_state_comparison(a, states=STATES, min_donors=1)
    metric = "first_state_donors" if role == "donor" else "first_state_identities"
    assert a.uns["scrfu_state_comparison"]["pairs"][metric].iloc[0] == 2
    a.obs.loc["c1", role] = "1"
    with pytest.raises(ValueError, match="Stale"):
        pl.rfu_state_comparison(a)
    # Equal-looking identifiers are different biological grouping keys.
    recomputed = tl.rfu_state_comparison(a, states=STATES, min_donors=1, inplace=False)
    assert recomputed.pairs[metric].iloc[0] == 1
    if role == "cdr3_nt":
        assert recomputed.pairs.first_top_share.iloc[0] == 1
    plt.close("all")


@pytest.mark.parametrize(
    "flag,value",
    [
        ("chain", "TRA"),
        ("is_primary", False),
        ("pass_thr", False),
        ("rfu_pass_threshold", False),
        ("reference_coverage_status", pd.NA),
        ("scrfu_threshold_pass", False),
        ("scrfu_assignment_status", "nearest_below_threshold"),
    ],
)
def test_new_assignment_metadata_requires_recomputation(cells, flag, value):
    a = ad.AnnData(
        obs=cells.drop(columns=["chain", "pass_thr"]).rename(columns={"rfu": "scrfu_rfu_label"})
    )
    tl.rfu_state_comparison(a, states=STATES, rfu_col="scrfu_rfu_label")
    a.obs[flag] = value
    with pytest.raises(ValueError):
        pl.rfu_state_comparison(a)


@pytest.mark.parametrize("value", ["other-reference", None, pd.NA])
def test_changed_native_reference_rejected_at_plot(cells, value):
    a = ad.AnnData(obs=cells)
    a.uns["scrfu"] = {"reference_identity": "synthetic"}
    tl.rfu_state_comparison(a, states=STATES)
    a.uns["scrfu"]["reference_identity"] = value
    with pytest.raises(ValueError, match="native scrfu reference_identity"):
        pl.rfu_state_comparison(a)


def test_flag_schema_and_legacy_cache(cells):
    import matplotlib.pyplot as plt

    a = ad.AnnData(obs=cells)
    tl.rfu_state_comparison(a, states=STATES)
    a.obs["irrelevant_annotation"] = "new"
    pl.rfu_state_comparison(a)
    a.uns["scrfu"] = {"reference_identity": "synthetic"}
    pl.rfu_state_comparison(a)
    b = a.copy()
    b.obs = b.obs.drop(columns="chain")
    with pytest.raises(ValueError, match="Stale assignment"):
        pl.rfu_state_comparison(b)
    a.uns["scrfu_state_comparison"]["params"].pop("obs_digest_schema")
    with pytest.raises(ValueError, match="predates typed identifier"):
        pl.rfu_state_comparison(a)
    plt.close("all")


def test_native_records_and_supplied_axes_unchanged(cells, monkeypatch):
    ak = pytest.importorskip("awkward")
    import matplotlib.pyplot as plt

    a = ad.AnnData(obs=cells.copy())
    a.obsm["airr"] = ak.Array([[{"locus": "TRB", "junction": "invented"}]] * len(a))
    a.uns["scrfu"] = {"reference_identity": "synthetic", "custom_metadata": "retained"}
    before = a.obs.copy(deep=True)
    airr = ak.to_list(a.obsm["airr"])
    native = dict(a.uns["scrfu"])

    def forbidden(*args, **kwargs):
        raise AssertionError("No automatic backend, save or show")

    monkeypatch.setattr(tl, "assign_rfu", forbidden)
    monkeypatch.setattr(plt, "show", forbidden)
    monkeypatch.setattr(plt.Figure, "savefig", forbidden)
    result = run(a)
    assert "scrfu_state_comparison" not in a.uns
    fig, ax = plt.subplots()
    assert pl.rfu_state_comparison(result, ax=ax) is ax
    offsets = ax.collections[0].get_offsets()
    assert set(map(tuple, np.asarray(offsets))) == {(0.5, 0.75), (0.5, 0.5)}
    pd.testing.assert_frame_equal(a.obs, before)
    assert ak.to_list(a.obsm["airr"]) == airr and a.uns["scrfu"] == native
    plt.close(fig)


def test_sequence_only_and_donor_specific_counts_are_distinct(cells):
    # The exact sequence n/V/J appears in two donors; neither cells nor donors merge.
    result = run(cells)
    q = cells[cells.rfu.eq("RFU1") & cells.state.eq("naive")]
    assert len(q.drop_duplicates(["cdr3_nt", "TRBV", "TRBJ"])) == 1
    assert len(q.drop_duplicates(["donor", "cdr3_nt", "TRBV", "TRBJ"])) == 2
    assert q.donor.nunique() == len(q) == 2
    assert result.pairs.first_state_identities.iloc[0] == 2
    assert result.pairs.first_top_share.iloc[0] == 0.5


def test_missing_empty_and_duplicate_cell_records(cells):
    with pytest.raises(ValueError, match="nonempty"):
        run(cells.iloc[:0])
    with pytest.raises(ValueError, match="unique cell"):
        run(pd.concat([cells, cells.iloc[[0]]]))
    bad = cells.copy()
    bad.loc["id0", "donor"] = None
    with pytest.raises(ValueError, match="Missing donor"):
        run(bad)


def test_two_state_expansion_keeps_full_denominators(cells, monkeypatch):
    import scrfu.state_support as support

    cells["state"] = pd.Categorical(
        cells.state, categories=["other", "memory", "unused", "naive"], ordered=True
    )
    full = tl.rfu_state_support(cells, cell_col=None)
    expanded = []
    compose = support._composition

    def observe(*args, **kwargs):
        frame = compose(*args, **kwargs)
        expanded.append(len(frame))
        return frame

    monkeypatch.setattr(support, "_composition", observe)
    compared = run(cells, max_rows=30).pairs.set_index("rfu")
    # 7 donor-RFU pairs and 3 RFUs, each expanded for only the two requested states.
    assert sorted(expanded) == [6, 14]
    for prefix, label in zip(("first", "second"), STATES, strict=True):
        expected = full.summary.loc[full.summary.state == label].set_index("rfu")
        for column in expected.columns.drop("state"):
            name = (
                column
                if column.startswith("total_") or column == "reference_id"
                else f"{prefix}_{column}"
            )
            pd.testing.assert_series_equal(
                compared[name], expected[column].rename(name), check_exact=True
            )
    with pytest.raises(ValueError, match="Expected 30 rows"):
        run(cells, max_rows=20)


@pytest.mark.parametrize("labels, missing", [(("x", "y"), "x"), (("naive", "unused"), "unused")])
def test_unobserved_comparison_labels(cells, labels, missing):
    cells["state"] = pd.Categorical(cells.state, categories=[*STATES, "other", "unused"])
    with pytest.raises(ValueError, match=f"No observations for state '{missing}'"):
        tl.rfu_state_comparison(cells, states=labels, inplace=False)
