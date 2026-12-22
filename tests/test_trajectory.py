import numpy as np
import pandas as pd
import pytest

from scrfu.trajectory import dosage_slope_contrasts, link_reference, paired_trajectories


def demo():
    return pd.DataFrame(
        [
            dict(
                donor=f"d{i}",
                compartment=comp,
                rfu=f"RFU{j}",
                unit="counts",
                reference_id="A",
                count=10 + (i * j * t if comp == "CD8" else 0),
                total=10000,
                visit=v,
                elapsed_years=t,
            )
            for i in range(4)
            for j in [1, 2]
            for comp in ["CD4", "CD8"]
            for v, t in enumerate([0, 2, 10])
        ]
    )


def run(d):
    return paired_trajectories(d, visit_order=[0, 1, 2], panels={"both": ["RFU1", "RFU2"]})


def test_slope_and_panels_and_order():
    a = run(demo())
    np.testing.assert_allclose(
        a.donors.loc[a.donors.rfu.eq("both"), "paired_slope"], [0, 30, 60, 90]
    )
    x = a.summary.set_index("rfu").loc["both"]
    assert x.paired_change_median == 45 and x.sign_p == 0.25 and x.slope_holm == 0.75
    assert x.paired_change_loo_min == 30 and x.paired_change_loo_max == 60
    pd.testing.assert_frame_equal(a.summary, run(demo().sample(frac=1, random_state=13)).summary)


@pytest.mark.parametrize(
    "field,value",
    [
        ("unit", "other"),
        ("reference_id", "B"),
        ("count", -1),
        ("count", 9999),
        ("count", None),
        ("total", 0),
        ("total", 12000),
        ("elapsed_years", 1),
        ("compartment", "CD3"),
        ("donor", "  "),
    ],
)
def test_bad_data(field, value):
    d = demo()
    d.loc[0, field] = value
    with pytest.raises(ValueError):
        run(d)


def test_missing_zero_duplicate_times_and_panel():
    d = demo()
    for bad in (
        d.iloc[1:],
        pd.concat([d, d.iloc[:1]]),
        d.assign(elapsed_years=0),
        d.assign(total=0),
        d.assign(count=1.5),
    ):
        with pytest.raises(ValueError):
            run(bad)
    for p in (["RFU1", "RFU1"], ["RFU3"], []):
        with pytest.raises(ValueError):
            paired_trajectories(d, visit_order=[0, 1, 2], panels={"p": p})
    d["count"] = 0
    assert run(d).summary.slope_holm.isna().all()
    assert (run(d).summary.paired_change_ties == 4).all()


def mapping():
    return pd.DataFrame(
        [
            dict(
                reference_id="A",
                rfu="RFU1",
                target_reference="B",
                target_rfu="RFU9",
                status="verified",
                evidence="fixture:v1",
            )
        ]
    )


def linked_inputs():
    donor = run(demo()).donors.query('rfu=="RFU1"')
    linked = link_reference(donor, mapping(), target="B")
    a = pd.DataFrame(
        [dict(target_reference="B", target_rfu="RFU9", build="GRCh38", variant="1:2:A:T")]
    )
    g = pd.DataFrame(
        dict(
            donor=["d0", "d1", "d2", "d3"],
            alt_dosage=[0, 0.5, 1, 1.5],
            build="GRCh38",
            variant="1:2:A:T",
        )
    )
    return linked, a, g


def test_crosswalk():
    r = run(demo()).donors.query('rfu=="RFU1"')
    m = mapping()
    for other in [
        m.assign(reference_id="other"),
        m.assign(status="unverified"),
        m.assign(evidence=""),
        pd.concat([m, m]),
        m.assign(target_reference="C"),
        m.assign(rfu="other"),
    ]:
        with pytest.raises(ValueError):
            link_reference(r, other, target="B")


def test_dosage_and_direction():
    linked_data, a, g = linked_inputs()
    res = dosage_slope_contrasts(linked_data, a, g).iloc[0]
    assert res.paired_slope_per_alt == pytest.approx(20)
    assert res.loo_defined == 4
    assert (
        dosage_slope_contrasts(linked_data, a, g.assign(variant="1:2:T:A")).iloc[0].n_genotyped == 0
    )
    assert np.isnan(
        dosage_slope_contrasts(linked_data, a, g.assign(alt_dosage=1)).iloc[0].paired_slope_per_alt
    )
    assert dosage_slope_contrasts(linked_data, a, g.iloc[1:]).iloc[0].n_genotyped == 3
    for other in [
        g.assign(build="hg19"),
        g.assign(alt_dosage=3),
        pd.concat([g, g]),
        g.assign(variant="rs0"),
    ]:
        with pytest.raises(ValueError):
            dosage_slope_contrasts(linked_data, a, other)


@pytest.mark.parametrize("n", [1, 2, 3, 4, 7, 8, 17])
def test_summary_matches_explicit_deletions(n):
    rng = np.random.default_rng(176)
    d = pd.concat([demo().iloc[:12].assign(donor=f"p{i}") for i in range(n)])
    d["count"] = rng.integers(0, 8, size=len(d))
    d["visit"] = d.visit.map({0: 5, 1: 1, 2: 3})
    result = paired_trajectories(
        d.sample(frac=1, random_state=3), visit_order=[5, 1, 3], panels={"p": ["RFU2", "RFU1"]}
    )
    for row in result.summary.itertuples():
        subset = result.donors.loc[result.donors.rfu == row.rfu]
        for col in ["paired_change", "paired_slope"]:
            y = subset[col].to_numpy()
            assert getattr(row, col + "_median") == np.median(y)
            assert getattr(row, col + "_positive") == (y > 1e-9).sum()
            assert getattr(row, col + "_negative") == (y < -1e-9).sum()
            assert getattr(row, col + "_ties") == (np.abs(y) <= 1e-9).sum()
            leave = [np.median(np.delete(y, i)) for i in range(n)] if n > 1 else [np.nan]
            np.testing.assert_equal(getattr(row, col + "_loo_min"), min(leave))
            np.testing.assert_equal(getattr(row, col + "_loo_max"), max(leave))


def test_excess_counts_cannot_wrap_signed_int64():
    base = demo().iloc[:6]
    n = 1025
    data = base.iloc[np.repeat(np.arange(6), n)].assign(
        rfu=np.tile([str(i) for i in range(n)], 6), count=2**53 - 1, total=2**53 - 1
    )
    # Confirm both compartments are present for each visit.
    data["compartment"] = np.repeat(["CD4", "CD8"], 3 * n)
    with pytest.raises(ValueError, match="excess counts"):
        paired_trajectories(data, visit_order=[0, 1, 2])
