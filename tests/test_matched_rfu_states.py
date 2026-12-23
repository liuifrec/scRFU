"""Hand checks for the synthetic paired-state tutorial."""

from pathlib import Path
from runpy import run_path

import pandas as pd
import pytest

demo = run_path(str(Path(__file__).parents[1] / "examples" / "matched_rfu_states.py"))


def test_whole_rfu_versus_state_and_contributor_sets():
    pooled, units, donors = demo["compare"](demo["example"]())
    result = pooled.set_index("rfu")
    assert result.loc["RFU1", "second_cell_fraction"] == pytest.approx(9 / 19)
    assert result.loc["RFU1", "second_top_share"] == pytest.approx(4 / 9)
    assert result.loc["RFU3", "equal_donor_counts"]
    assert not result.loc["RFU3", "same_donor_set"]
    assert result.loc["RFU3", "shared_donors"] == 1
    assert units.xs("RFU3", level="rfu").delta.isna().all()
    assert result.loc["RFU4", "second_state_cells"] == 0
    assert pd.isna(result.loc["RFU4", "second_top_share"])
    assert pd.isna(donors.loc["D3"])


def test_equal_counts_can_give_distinct_leading_shares():
    _, units, donors = demo["compare"](demo["example"]())
    assert len(units) == 9 and units.comparable.sum() == 4
    first = units.loc[("D1", "RFU1", "gut")]
    assert first["Naive CD8_cells"] == first["Memory CD8_cells"] == 6
    assert first["Naive CD8_identities"] == first["Memory CD8_identities"] == 3
    assert first.delta == pytest.approx(4 / 6 - 2 / 6)
    tie = units.loc[("D1", "RFU1", "blood")]
    assert tie.one_cell_each and tie.delta == 0
    assert donors.loc["D1"] == pytest.approx(((1 / 3 + 0) / 2 - 1 / 2) / 2)
    assert donors.loc["D2"] == pytest.approx(1 / 2)
    assert donors.mean() == pytest.approx(1 / 6)
    assert units.delta.mean() == pytest.approx(1 / 12)


def test_unsupported_contrasts_are_missing():
    a = demo["example"]()
    _, units, donors = demo["compare"](a[a.obs.rfu.isin(["RFU3", "RFU4"])].copy())
    assert len(units) == 5 and not units.comparable.any()
    assert donors.isna().all() and pd.isna(donors.mean())


def test_order_invariance_and_unobserved_categories():
    a = demo["example"]()
    a.obs["tissue"] = pd.Categorical(a.obs.tissue, categories=["gut", "blood", "unused"])
    p, u, d = demo["compare"](a)
    q, v, e = demo["compare"](a[::-1].copy())
    pd.testing.assert_frame_equal(p, q)
    pd.testing.assert_frame_equal(u, v)
    pd.testing.assert_series_equal(d, e)
    assert len(u) == 9


def test_missing_tissue_requires_an_explicit_decision():
    a = demo["example"]()
    a.obs.loc[a.obs.index[0], "tissue"] = None
    with pytest.raises(ValueError, match="tissue label"):
        demo["compare"](a)
