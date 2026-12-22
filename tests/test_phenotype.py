"""Exact donor occupancy compared with small enumerated nulls."""

import itertools
import unittest
from math import comb

import numpy as np
import pandas as pd

from scrfu.phenotype import _occupancy_p, _probability_hit, phenotype_associations

TARGETS = pd.DataFrame({"rfu": ["RFU1", "RFU3"], "reference_id": "ref1"})


def cells():
    rows = []
    for d in range(6):
        for label, group, nt in [
            ("RFU1", "A", "a"),
            ("RFU2", "B", "b"),
            ("RFU2", "B", "c"),
            ("RFU2", "B", "d"),
        ]:
            rows.append(
                dict(
                    reference_id="ref1",
                    rfu=label,
                    donor=str(d),
                    tissue="blood",
                    phenotype=group,
                    v_call="V",
                    j_call="J",
                    junction=nt,
                )
            )
    return pd.DataFrame(rows).assign(cell_id=lambda df: range(len(df)))


def call(x, t=TARGETS, **kwargs):
    return phenotype_associations(x, t, reference_id="ref1", focal="A", comparator="B", **kwargs)


class Phenotype(unittest.TestCase):
    def test_exact_probabilities_by_enumeration(self):
        subsets = list(itertools.combinations(range(10), 3))
        p = sum(bool(set(s) & {0, 1, 2, 3}) for s in subsets) / len(subsets)
        self.assertAlmostEqual(_probability_hit(10, 4, 3), p)
        self.assertEqual(_probability_hit(10, 9, 2), 1)
        probabilities = np.array([0.1, 0.2, 0.3])
        # Two successes, or three, under three heterogeneous Bernoulli draws.
        p2 = 0.1 * 0.2 * 0.7 + 0.1 * 0.8 * 0.3 + 0.9 * 0.2 * 0.3 + 0.1 * 0.2 * 0.3
        self.assertAlmostEqual(_occupancy_p(probabilities, 2), 2 * p2)
        self.assertEqual(_occupancy_p(np.array([0.0, 1.0]), 1), 1)

    def test_backend_qualification(self):
        qualified = cells().assign(assignment_status="nearest_threshold_qualified", pass_thr=True)
        pd.testing.assert_frame_equal(call(qualified), call(cells()))
        for bad in (
            qualified.assign(assignment_status="nearest_below_threshold"),
            qualified.assign(pass_thr=False),
            qualified.assign(rfu_pass_threshold="true"),
        ):
            with self.assertRaises(ValueError):
                call(bad)

    def test_simple_occupancy_and_sign(self):
        a, d = call(cells(), return_donors=True)
        r = a.iloc[0]
        self.assertEqual((r.positive, r.negative, r.ties), (6, 0, 0))
        self.assertEqual(r.mean_delta_per_10000, 10000)
        self.assertAlmostEqual(r.p_sign_holm, 0.0625)
        self.assertEqual(r.observed_focal_donors, 6)
        self.assertEqual(r.expected_focal_donors, 1.5)
        self.assertAlmostEqual(r.p_occupancy, 2 * 0.25**6)
        self.assertAlmostEqual(r.p_occupancy_holm, 4 * 0.25**6)
        self.assertTrue(pd.isna(a.iloc[1].p_occupancy))
        self.assertEqual(a.iloc[1].ties, 6)
        self.assertEqual(len(d), 12)

    def test_repeated_tissues_duplicates_and_unpaired_observations(self):
        x = cells()
        extra = x[x.phenotype == "A"].assign(tissue="unpaired", junction="e")
        y = pd.concat([x, x, x.assign(tissue="marrow"), extra], ignore_index=True)
        y.cell_id = range(len(y))
        a = call(y).iloc[0]
        self.assertEqual(a.paired_donor_tissues, 12)
        self.assertEqual(a.left_total, 6)
        self.assertEqual(a.right_total, 18)
        self.assertAlmostEqual(a.p_occupancy, 2 * 0.25**6)
        with self.assertRaises(ValueError):
            call(y, min_units=2)

    def test_exact_tissue_pattern_matching_and_dual_phenotype_removal(self):
        x = cells()
        y = x[x.junction.isin(["a", "b"])].assign(tissue="marrow")
        both = x[x.junction.eq("d")].assign(phenotype="A")
        t = pd.concat([x, y, both], ignore_index=True)
        t.cell_id = range(len(t))
        r = call(t).iloc[0]
        self.assertEqual(r.dual_phenotype_identities_excluded, 6)
        self.assertEqual(r.identities_randomized, 18)
        self.assertEqual(r.left_total, 12)
        self.assertEqual(r.right_total, 18)
        self.assertAlmostEqual(r.p_occupancy, 2 * 0.5**6)

    def test_missing_labels_empty_randomization_and_pools(self):
        x = cells()
        r = call(x, TARGETS.iloc[1:]).iloc[0]
        self.assertEqual(r.ties, 6)
        r = call(x, pools={"both": ["RFU1", "RFU3"]}).iloc[0]
        self.assertEqual(r.family_size, 1)
        self.assertEqual(r.rfu, "both")
        self.assertAlmostEqual(r.p_occupancy_holm, 2 * 0.25**6)
        both = x.assign(phenotype=x.phenotype.map({"A": "B", "B": "A"}))
        t = pd.concat([x, both], ignore_index=True)
        t.cell_id = range(len(t))
        r = call(t).iloc[0]
        self.assertEqual(r.identities_randomized, 0)
        self.assertTrue(pd.isna(r.p_occupancy))

    def test_invalid_records(self):
        x = cells()
        for bad in [
            x.assign(reference_id="ref2"),
            x.assign(cell_id="same"),
            x.assign(junction="same"),
            x.assign(phenotype="A"),
            x.assign(assignment_status="uncertain"),
        ]:
            with self.assertRaises(ValueError):
                call(bad)
        for pool in [{"both": []}, {"mix": ["RFU1", "RFU2"]}, {"RFU1": ["RFU1"]}]:
            with self.assertRaises(ValueError):
                call(x, pools=pool)

    def test_near_certain_hit_keeps_complement_and_variable_donors(self):
        # F=K=30 of 60. One of choose(60, 30) assignments misses every target.
        x = cells().iloc[:1].loc[[0] * 120].reset_index(drop=True)
        x["cell_id"] = range(120)
        x["donor"] = np.repeat(["first", "second"], 60)
        x["junction"] = [f"id{i % 60}" for i in range(120)]
        x["phenotype"] = np.where(x.index % 60 < 30, "A", "B")
        x["rfu"] = np.where(x.phenotype.eq("A"), "RFU2", "RFU1")
        row = call(x, min_donors=2).iloc[0]
        self.assertEqual(row.donors_variable_under_null, 2)
        self.assertEqual(row.observed_focal_donors, 0)
        self.assertEqual(row.occupancy_status, "tested")
        np.testing.assert_allclose(row.p_occupancy, 2 / comb(60, 30) ** 2, rtol=1e-12, atol=0)

    def test_target_order_and_categories_match_donor_rows(self):
        x = cells()
        for column in ["rfu", "phenotype", "donor", "tissue"]:
            x[column] = x[column].astype("category").cat.add_categories(["unused"])
        t = TARGETS.iloc[::-1]
        summary, donors = call(x, t, return_donors=True)
        pd.testing.assert_frame_equal(summary, call(x, t))
        self.assertEqual(list(summary.rfu), ["RFU3", "RFU1"])
        for col in ["left_total", "right_total", "left_target", "right_target"]:
            self.assertEqual(list(summary[col]), list(donors.groupby("rfu", sort=False)[col].sum()))
        self.assertEqual(list(summary.observed_focal_donors), [0, 6])
        self.assertAlmostEqual(summary.iloc[1].p_occupancy, 2 * 0.25**6)

    def test_forced_hit_overrides_variable_site(self):
        x = cells()
        extra = x[x.junction.isin(["a", "b"])].assign(tissue="node")
        # Both identities in the second site belong to RFU1, forcing a hit.
        extra = extra.assign(junction="extra" + extra.junction, rfu="RFU1")
        y = pd.concat([x, extra], ignore_index=True)
        y["cell_id"] = range(len(y))
        row = call(y).iloc[0]
        self.assertEqual(row.donors_variable_under_null, 0)
        self.assertEqual(row.expected_focal_donors, 6)
        self.assertTrue(pd.isna(row.p_occupancy))
