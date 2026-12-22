"""Synthetic checks for compartment- and tissue-matched RFU evaluation."""

import unittest

import numpy as np
import pandas as pd

from scrfu.tissue import (
    _holm,
    _two_sided_sign,
    tissue_associations,
    tissue_associations_from_counts,
    tissue_counts,
)


def fixture():
    records = []
    for donor in ["d1", "d2"]:
        for tissue, a, b in [("blood", 10, 20), ("node", 30, 10)]:
            for comp, k in [("CD4", a), ("CD8", b)]:
                for label, v in [("RFU1", k), ("RFU2", 100 - k)]:
                    records.append(
                        dict(
                            donor=donor,
                            tissue=tissue,
                            compartment=comp,
                            unit="cell",
                            rfu=label,
                            count=v,
                            reference_id="ref1",
                        )
                    )
    return pd.DataFrame(records)


TARGETS = pd.DataFrame(dict(rfu=["RFU1", "RFU3"], reference_id="ref1"))


def evaluate(c, targets=TARGETS):
    return tissue_associations_from_counts(
        c, targets, reference_id="ref1", min_donors=2, return_donors=True
    )


def get(frame, name, where):
    return frame[(frame.contrast == name) & (frame.tissue == where) & (frame.rfu == "RFU1")].iloc[0]


class Tissue(unittest.TestCase):
    def test_equal_tissue_weight_and_interaction(self):
        x = fixture()
        x.loc[x.tissue == "node", "count"] *= 100
        a, _ = evaluate(x)
        self.assertEqual(len(a), 18)
        self.assertEqual(get(a, "CD8_minus_CD4", "blood").mean_delta_per_10000, 1000)
        self.assertEqual(get(a, "CD8_minus_CD4", "all paired tissues").mean_delta_per_10000, -500)
        self.assertEqual(get(a, "CD4_tissue_minus_rest", "blood").mean_delta_per_10000, -2000)
        self.assertEqual(get(a, "CD8_tissue_minus_rest", "blood").mean_delta_per_10000, 1000)
        self.assertEqual(get(a, "tissue_by_compartment", "blood").mean_delta_per_10000, 3000)
        self.assertEqual(get(a, "tissue_by_compartment", "node").mean_delta_per_10000, -3000)

    def test_incomplete_donor_and_support(self):
        d = fixture()
        x = d[~((d.donor == "d1") & (d.compartment == "CD4") & (d.tissue == "node"))]
        a, b = evaluate(x)
        self.assertEqual(get(a, "CD8_minus_CD4", "node").donors_eligible, 1)
        self.assertEqual(get(a, "CD8_minus_CD4", "all paired tissues").donors_eligible, 2)
        q = get(a, "CD4_tissue_minus_rest", "blood")
        self.assertEqual(q.status, "insufficient_eligible_donors")
        self.assertTrue(np.isnan(q.p_sign))
        self.assertTrue(b[~b.eligible].delta_per_10000.isna().all())
        d.loc[(d.compartment == "CD8") & (d.tissue == "node"), "count"] = 1
        a, b = evaluate(d)
        q = get(a, "CD8_minus_CD4", "node")
        self.assertEqual(q.donors_eligible, 0)
        self.assertTrue(np.isnan(q.mean_delta_per_10000))
        self.assertEqual(get(a, "CD4_tissue_minus_rest", "blood").donors_eligible, 0)

    def test_measured_zeros_ties_and_missing(self):
        a, b = evaluate(fixture(), TARGETS.iloc[1:])
        self.assertTrue(a.ties.eq(2).all())
        self.assertTrue(a.mean_delta_per_10000.eq(0).all())
        self.assertTrue(a.p_sign.isna().all())
        self.assertTrue(a.status.eq("insufficient_nonzero_donors").all())
        self.assertEqual(b.paired_tissues_used.max(), 2)

    def test_donor_unit_and_omission(self):
        d = fixture()
        d.loc[(d.donor == "d1") & (d.compartment == "CD8") & (d.tissue == "blood"), "count"] = [
            5,
            95,
        ]
        a, _ = evaluate(d)
        q = get(a, "CD8_minus_CD4", "blood")
        self.assertEqual((q.positive, q.negative, q.ties), (1, 1, 0))
        self.assertEqual((q.omit_one_mean_min, q.omit_one_mean_max), (-500, 1000))
        self.assertEqual(q.p_sign, 1)

    def test_exact_sign_and_holm(self):
        self.assertEqual(_two_sided_sign(6, 0), 0.03125)
        self.assertEqual(_two_sided_sign(1, 5), 0.21875)
        np.testing.assert_allclose(
            _holm(pd.Series([0.20, 0.025, 0.01, np.nan])), [0.4, 0.075, 0.04, np.nan]
        )

    def test_references_and_input_counts(self):
        d = fixture()
        for t in [
            TARGETS.assign(reference_id="pub"),
            TARGETS.assign(reference_id=None),
            TARGETS.assign(rfu="RFU1"),
        ]:
            with self.assertRaises(ValueError):
                evaluate(d, t)
        for t in [
            d.assign(count=-1),
            d.assign(count=0.5),
            d.assign(unit="reads"),
            d.assign(donor=""),
            d.assign(reference_id="unverified"),
            d.assign(assignment_status="uncertain"),
            d.assign(rfu=b"RFU1"),
            pd.concat([d, d]),
        ]:
            with self.assertRaises(ValueError):
                evaluate(t)

    def test_count_and_identity_units(self):
        fields = dict(
            donor="d",
            tissue="blood",
            compartment="CD8",
            rfu="RFU1",
            reference_id="ref1",
            v_call="v1",
            j_call="j1",
            junction="nt1",
            assignment_status="qualified",
        )
        f = pd.DataFrame([dict(fields, cell_id=i) for i in range(3)])
        f.loc[1, "junction"] = "nt2"
        f.loc[2, "tissue"] = "node"
        cells = tissue_counts(f, reference_id="ref1", unit="cell")
        self.assertEqual(cells["count"].sum(), 3)
        native = f.assign(assignment_status="nearest_threshold_qualified", rfu_pass_threshold=True)
        pd.testing.assert_frame_equal(
            tissue_counts(native, reference_id="ref1", unit="cell"), cells
        )
        with self.assertRaises(ValueError):
            tissue_counts(native.assign(pass_thr=False), reference_id="ref1")
        f.loc[1, "junction"] = "nt1"
        self.assertEqual(tissue_counts(f, reference_id="ref1")["count"].sum(), 2)
        result = tissue_associations(f, TARGETS, reference_id="ref1", min_units=1)
        self.assertTrue(result.donors_eligible.eq(0).all())
        for bad in [
            f.assign(cell_id="same"),
            f.assign(assignment_status="missing"),
            f.assign(junction=None),
            f.assign(rfu=["RFU1", "RFU1", "RFU2"]),
        ]:
            with self.assertRaises(ValueError):
                tissue_counts(bad, reference_id="ref1")

    def test_missing_population_does_not_change_target_universe(self):
        c = fixture()
        x, _ = evaluate(c)
        y, _ = evaluate(c.sample(frac=1, random_state=7))
        pd.testing.assert_frame_equal(x, y)

    def test_summary_only_matches_detail_with_unused_categories(self):
        x = fixture()
        x["count"] = x["count"].astype("Int64")
        for column in ["donor", "tissue", "compartment", "rfu"]:
            x[column] = x[column].astype("category").cat.add_categories(["unused"])
        targets = TARGETS.iloc[::-1]
        expected, donors = evaluate(x, targets)
        actual = tissue_associations_from_counts(x, targets, reference_id="ref1", min_donors=2)
        pd.testing.assert_frame_equal(expected, actual)
        self.assertEqual(list(actual.rfu[:2]), ["RFU3", "RFU1"])
        self.assertEqual(len(donors), 36)
        self.assertTrue(actual.family_size.eq(18).all())
        self.assertTrue(actual.loc[actual.rfu.eq("RFU3"), "ties"].eq(2).all())

    def test_unknown_reference_cannot_self_match(self):
        for placeholder in ["unverified", "UNKNOWN", "ref1 "]:
            with self.assertRaises(ValueError):
                tissue_associations_from_counts(
                    fixture().assign(reference_id=placeholder),
                    TARGETS.assign(reference_id=placeholder),
                    reference_id=placeholder,
                )
