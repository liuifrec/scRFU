"""Regression tests of ALFU observation layers on invented metadata."""

import itertools
from collections import Counter

import pandas as pd
import pytest

from scrfu import alfu
from scrfu.alfu_recurrence import _members, audit_alfu_recurrence


def study(ambiguous=False, missing=False, support=1):
    roster = []
    chains = []
    visits = []
    for donor in ["A", "B"]:
        for t in range(3):
            present = not (t == 1 and missing)
            visits.append({"donor": donor, "visit": str(t), "order": t, "observed": present})
            if not present:
                continue
            for i in range(5):
                cell = {"donor": donor, "visit": str(t), "cell_id": str(i)}
                roster.append(cell)
                line = ["one", "one", "two", "two", "three"][i]
                if donor == "B" and t == 2:
                    line = "different" + line
                if donor == "A" and t == 2 and line == "two":
                    line = "four"
                for k in ["IGH", "IGK"]:
                    v = k + "V1-1"
                    if ambiguous and t == 1 and k == "IGK":
                        v += ",IGKV2-2"
                    chains.append(
                        dict(
                            **cell,
                            sequence_id=k,
                            locus=k,
                            v_call=v,
                            j_call=k + "J1",
                            junction_aa_length=8,
                            productive=True,
                            lineage_id=line if k == "IGH" else None,
                        )
                    )
    x = alfu.prepare_alfu_cells(pd.DataFrame(chains), pd.DataFrame(roster), namespace="tests")
    r = alfu.fit_alfu_reference(x, min_donors=support)
    return alfu.apply_alfu_reference(x, r), pd.DataFrame(visits), r


def test_endpoint_and_ties():
    out = audit_alfu_recurrence(*study())
    t = out.profiles.query("before=='0' and after=='2'").set_index("donor")
    assert t.loc["A", "recovered_lineages"] == 2 and t.loc["A", "state"] == "mixed"
    assert t.loc["A", "after_removal_min"] == 1 and t.loc["A", "after_removal_max"] == 3
    assert t.loc["B", "state"] == "different_lineages" and t.loc["B", "returning_cells"] == 0
    for table in [out.coverage, out.intervals, out.profiles, out.paths]:
        assert not set(table) & {"cell_id", "lineage_id"}


def test_global_vs_strict():
    y = audit_alfu_recurrence(*study(ambiguous=True))
    assert y.paths.query("layer=='heavy'").path.str.contains(r"\?").sum() == 0
    assert y.paths.query("layer=='assigned'").path.str.get(1).eq("?").all()
    assert y.intervals.query("before=='1' and layer=='heavy'").status.eq("observed").all()
    assert y.intervals.query("before=='1' and layer=='assigned'").recovered_lineages.isna().all()


def test_missing_and_no_coverage():
    y = audit_alfu_recurrence(*study(missing=True))
    assert y.paths.path.str.get(1).eq("?").all()
    assert y.intervals.status.eq("unavailable_visit").sum() == 12
    y = audit_alfu_recurrence(*study(support=3))
    assert y.profiles.empty
    assert y.intervals.query("layer=='assigned'").status.eq("no_usable_cells").all()
    assert y.intervals.query("layer=='eligible'").status.eq("observed").all()


def test_reference_validation_and_input_order():
    x, v, r = study()
    out = audit_alfu_recurrence(x, v, r)
    rev = audit_alfu_recurrence(x.iloc[::-1], v.iloc[::-1], r)
    for k in ["coverage", "intervals", "profiles", "paths"]:
        pd.testing.assert_frame_equal(getattr(out, k), getattr(rev, k))
    with pytest.raises(ValueError):
        audit_alfu_recurrence(x.assign(reference_id="wrong"), v, r)
    with pytest.raises(ValueError):
        audit_alfu_recurrence(x.assign(n_heavy=2), v, r)
    with pytest.raises(ValueError):
        audit_alfu_recurrence(x, v.assign(order=0), r)


def test_removal_by_exhaustion():
    for values in itertools.product(range(1, 5), repeat=3):
        right = Counter(dict(enumerate(values)))
        for present in itertools.product([False, True], repeat=3):
            left = Counter([k for k in range(3) if present[k]])
            result = _members(left, right)
            after = [
                sum(n for k, n in right.items() if k != removed and k in left)
                for removed in right
                if right[removed] == max(values)
            ]
            assert (min(after), max(after)) == (
                result["after_removal_min"],
                result["after_removal_max"],
            )


def test_transfer_never_trains_on_self():
    from scrfu.alfu_transfer import audit_alfu_transfer

    cells, _, _ = study()
    result = audit_alfu_transfer(cells)
    assert result.covered_cells.eq(0).all()
    changed = cells.copy()
    changed.loc[changed.donor == "B", "light_v"] = "IGKV1-2"
    t = audit_alfu_transfer(changed, min_donors=1)
    assert t.covered_cells.tolist() == [
        0,
        len(cells),
        len(cells),
        len(cells),
        len(cells),
    ]
    assert t.colliding_pairs.eq(18).all() and t.paired_lineages.eq(18).all()
    with pytest.raises(ValueError):
        audit_alfu_transfer(cells[cells.donor == "A"])


def test_registry_and_layer_counts_match_summary():
    x, visits, reference = study(missing=True)
    extra = pd.DataFrame([dict(donor="Z", visit="0", order=0, observed=False)])
    visits = pd.concat([visits, extra], ignore_index=True)
    out = audit_alfu_recurrence(x, visits, reference)
    summary = alfu.summarize_alfu(x, visits, reference)
    counts = ["eligible_cells", "assigned_cells", "eligible_lineages", "assigned_lineages"]
    pd.testing.assert_frame_equal(out.coverage[counts].astype("Int64"), summary.visits[counts])
    assert out.coverage.query("donor=='Z'")[counts].isna().all().all()
    assert out.intervals.query("status=='observed'").recovered_lineages.tolist() == [
        2,
        2,
        2,
        0,
        0,
        0,
    ]
    for invalid in [visits.iloc[1:], visits.assign(observed=True)]:
        with pytest.raises(ValueError, match="roster"):
            audit_alfu_recurrence(x, invalid, reference)


def test_recurrence_keeps_profiles_separate_at_one_sided_endpoints():
    x, visits, _ = study()
    cells = x.drop(columns=["alfu_id", "alfu_status", "reference_id"])
    cells.loc[cells.lineage_id.eq("two"), "heavy_length"] = 15
    cells.loc[cells.lineage_id.eq("four"), "heavy_length"] = 16
    ref = alfu.fit_alfu_reference(cells, min_donors=1)
    audit = audit_alfu_recurrence(alfu.apply_alfu_reference(cells, ref), visits, ref)
    paired = audit.profiles.query("donor=='A' and before=='0' and after=='2'").set_index("state")
    assert set(paired.index) == {"baseline_only", "followup_only", "returning_only"}
    assert paired.loc["baseline_only", "followup_cells"] == 0
    assert paired.loc["followup_only", "baseline_cells"] == 0
    assert paired.loc["returning_only", "remaining_cells"] == 1
    assert paired.loc["returning_only", "residual_share_min"] == 1
    assert pd.isna(paired.loc["followup_only", "residual_share_min"])


def test_categorical_metadata_preserves_label_order_and_unassigned_cells():
    cells, visits, ref = study(ambiguous=True)
    expected = audit_alfu_recurrence(cells, visits, ref)
    raw = cells.drop(columns=["alfu_id", "alfu_status", "reference_id"])
    raw["pair_status"] = raw.pair_status.astype("category")
    assigned = alfu.apply_alfu_reference(raw, ref)
    assigned["alfu_id"] = assigned.alfu_id.astype("category")
    visits["donor"] = pd.Categorical(visits.donor, categories=["B", "A", "unused"])
    result = audit_alfu_recurrence(assigned, visits, ref)
    for key in ("coverage", "intervals", "profiles", "paths"):
        pd.testing.assert_frame_equal(
            getattr(result, key), getattr(expected, key), check_exact=True
        )
