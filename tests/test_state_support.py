"""Independent examples for the single-cell RFU state support API."""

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
    # Receptor x appears in two donors. In donor B it spans two states.
    return pd.DataFrame(
        {
            "cell_id": list("abcdefghij"),
            "rfu": ["RFU1"] * 8 + ["RFU2"] * 2,
            "donor": list("AAABBBCCAA"),
            "state": list("MMMNMMNNMM"),
            "cdr3_nt": list("xxyxxxyyzz"),
            "TRBV": "V1",
            "TRBJ": "J1",
            "reference_id": "synthetic",
        }
    )


def test_cell_identity_and_donor_weights(cells):
    before = cells.copy(deep=True)
    result = tl.rfu_state_support(cells, reference_id="synthetic")
    pd.testing.assert_frame_equal(cells, before)
    row = result.summary.set_index(["rfu", "state"]).loc[("RFU1", "M")]
    assert (row.state_cells, row.total_cells) == (5, 8)
    assert (row.state_identities, row.total_identities) == (3, 4)
    assert (row.state_donors, row.total_donors) == (2, 3)
    assert row.cell_fraction == 5 / 8
    assert row.identity_fraction == pytest.approx((1 + 1 + 2 / 3 + 0) / 4)
    assert row.donor_fraction == pytest.approx((1 + 2 / 3 + 0) / 3)
    assert (row.top_identity_cells, row.top_identity_ties) == (2, 2)
    assert row.top_identity_total_cells == 3
    assert row.cell_fraction_without_top == (5 - 2) / (8 - 3)
    totals = result.summary.groupby("rfu")[
        ["cell_fraction", "identity_fraction", "donor_fraction"]
    ].sum()
    np.testing.assert_allclose(totals, 1)


def test_zeros_donors_and_missing_denominators(cells):
    result = tl.rfu_state_support(cells)
    detail = result.by_donor.set_index(["rfu", "donor", "state"])
    assert len(result.summary) == 4 and len(detail) == 8
    assert ("RFU2", "B", "N") not in detail.index
    empty = detail.loc[("RFU2", "A", "N")]
    assert empty.total_cells == 2
    assert empty.state_cells == empty.state_identities == empty.top_identity_ties == 0
    assert empty.cell_fraction == empty.identity_fraction == empty.cell_fraction_without_top == 0
    assert np.isnan(detail.loc[("RFU1", "B", "N")].cell_fraction_without_top)
    assert np.isnan(detail.loc[("RFU2", "A", "M")].cell_fraction_without_top)
    assert result.summary.reference_id.eq("synthetic").all()


def test_anndata_categories_shuffle_and_custom_names(cells):
    obs = cells.set_index("cell_id").rename(
        columns={"rfu": "label", "state": "lineage", "donor": "patient", "reference_id": "ref"}
    )
    obs["lineage"] = pd.Categorical(obs.lineage, categories=["M", "N", "unused"])
    adata = ad.AnnData(obs=obs.sample(frac=1, random_state=22))
    before = adata.obs.copy(deep=True)
    result = tl.rfu_state_support(
        adata,
        cell_col=None,
        donor_col="patient",
        state_col="lineage",
        reference_col="ref",
        rfu_col="label",
        identity_cols=["cdr3_nt"],
    )
    pd.testing.assert_frame_equal(adata.obs, before)
    expected = tl.rfu_state_support(cells)
    for name in ("summary", "by_donor"):
        obtained = getattr(result, name).astype({"state": cells.state.dtype})
        pd.testing.assert_frame_equal(obtained, getattr(expected, name))


def test_full_key_and_nonunique_table_index(cells):
    cells.loc[1, "TRBV"] = "V2"
    cells.loc[2, "cdr3_nt"] = "x"
    cells.loc[2, "TRBJ"] = "J2"
    cells.index = [1] * len(cells)
    result = tl.rfu_state_support(cells)
    assert result.summary.query("rfu == 'RFU1'").total_identities.eq(5).all()
    with pytest.raises(ValueError, match="unique cell"):
        tl.rfu_state_support(cells, cell_col=None)


@pytest.mark.parametrize(
    "col,value,error",
    [
        ("cell_id", "b", "unique cell"),
        ("reference_id", "another", "reference_id"),
        ("reference_id", "unverified", "unknown"),
        ("rfu", "RFU2", "multiple RFUs"),
        ("rfu", "RFU0", "canonical"),
        ("donor", " ", "unknown"),
        ("state", None, "Missing"),
        ("cdr3_nt", " x", "Whitespace"),
        ("TRBV", None, "Missing"),
        ("TRBJ", "unknown", "unknown"),
    ],
)
def test_reject_invalid_input(cells, col, value, error):
    cells.loc[0, col] = value
    with pytest.raises(ValueError, match=error):
        tl.rfu_state_support(cells)


@pytest.mark.parametrize(
    "kwargs,error",
    [
        ({"identity_cols": "cdr3_nt"}, "identity_cols"),
        ({"identity_cols": []}, "identity_cols"),
        ({"state_col": "missing"}, "distinct"),
        ({"donor_col": "rfu"}, "distinct"),
        ({"reference_id": "another"}, "reference_id"),
        ({"max_rows": 11}, "Expected 12 rows"),
        ({"max_rows": True}, "positive integer"),
    ],
)
def test_reject_invalid_configuration(cells, kwargs, error):
    with pytest.raises(ValueError, match=error):
        tl.rfu_state_support(cells, **kwargs)


@pytest.mark.parametrize(
    "col, bad",
    [
        ("assignment_status", "below_threshold"),
        ("pass_thr", False),
        ("rfu_pass_threshold", "False"),
        ("reference_coverage_status", "below_threshold"),
    ],
)
def test_reject_unqualified_assignments(cells, col, bad):
    cells[col] = bad
    with pytest.raises(ValueError):
        tl.rfu_state_support(cells)


def test_randomized_direct_enumeration():
    rng = np.random.default_rng(37)
    cells = pd.DataFrame(
        {
            "cell_id": np.arange(600),
            "state": rng.choice(list("ABC"), 600),
            "donor": rng.choice(list("abcd"), 600),
            "key": rng.integers(0, 55, 600),
            "reference_id": "sim",
        }
    )
    cells["rfu"] = "RFU" + (1 + cells.key % 5).astype(str)
    result = tl.rfu_state_support(cells, identity_cols=["key"])
    for row in result.summary.itertuples():
        frame = cells[cells.rfu == row.rfu]
        identities = [x.state.eq(row.state) for _, x in frame.groupby(["donor", "key"])]
        scores = [(int(x.sum()), len(x)) for x in identities]
        leader, total = max(scores)
        assert row.identity_fraction == pytest.approx(np.mean([x.mean() for x in identities]))
        assert row.donor_fraction == pytest.approx(
            np.mean([x.state.eq(row.state).mean() for _, x in frame.groupby("donor")])
        )
        assert row.top_identity_ties == sum(n == leader for n, _ in scores)
        assert row.cell_fraction_without_top == pytest.approx(
            (frame.state.eq(row.state).sum() - leader) / (len(frame) - total)
        )


def test_public_snapshot():
    docs = Path(__file__).parents[1] / "docs"
    entries = json.loads((docs / "public_api_0.5.json").read_text())["entries"]
    for name in ("rfu_state_support", "RFUStateSupportResult"):
        assert name in tl.__all__
        (entry,) = [e for e in entries if (e["namespace"], e["name"]) == ("scrfu.tl", name)]
        assert entry["stability"] == "experimental"
        assert entry["signature"] == str(inspect.signature(getattr(tl, name)))
