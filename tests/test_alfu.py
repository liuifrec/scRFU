"""ALFU tests use invented metadata. No input sequence or clone data required."""

from __future__ import annotations

import ast
import copy
import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from scrfu import alfu as a

NS = "demo human / genes v1 / caller v1 / AIRR junction lengths"


def demo():
    roster, chains = [], []
    for donor in ["A", "B", "C"]:
        for visit in ["first", "last"]:
            for suffix in ["1", "2"]:
                cell = f"{donor}.{visit}.{suffix}"
                family = "K" if suffix == "1" else "L"
                # A, K changes lineage at last, preserving the paired profile.
                line = family + ("2" if (donor, suffix, visit) == ("A", "1", "last") else "1")
                idx = dict(donor=donor, visit=visit, cell_id=cell)
                roster.append(dict(**idx, cell_state="memory" if suffix == "2" else None))
                for locus in ("IGH", "IG" + family):
                    heavy = locus == "IGH"
                    chains.append(
                        dict(
                            **idx,
                            sequence_id=locus,
                            locus=locus,
                            lineage_id=line if heavy else None,
                            v_call=locus + "V1-1*01",
                            j_call=locus + "J2",
                            junction_aa_length=12 if heavy else 9,
                            productive="T",
                            c_call=("IGHM" if visit == "first" else "IGHG1*01") if heavy else None,
                            shm=0.02 if heavy and suffix == "1" else None,
                        )
                    )
    return pd.DataFrame(chains), pd.DataFrame(roster)


def registry(roster):
    visits = roster[["donor", "visit"]].drop_duplicates()
    visits["order"] = visits.visit.map(dict(first=0, last=2))
    return visits.assign(observed=True)


def prepared():
    chains, roster = demo()
    return a.prepare_alfu_cells(chains, roster, namespace=NS)


def labeled():
    panel = prepared()
    ref = a.fit_alfu_reference(panel)
    return a.apply_alfu_reference(panel, ref), ref


class Cells(unittest.TestCase):
    def test_supported_pairs_and_cell_weight(self):
        table = prepared()
        self.assertEqual(len(table), 12)
        self.assertTrue(table.pair_status.eq("eligible").all())
        self.assertEqual(table.isotype.value_counts().to_dict(), {"IgM": 6, "IgG1": 6})
        self.assertEqual(table.shm.notna().sum(), 6)
        self.assertEqual(table.cell_state.notna().sum(), 6)

    def test_incomplete_and_ambiguous(self):
        chains, roster = demo()
        chains.loc[[0, 3], "productive"] = "F"
        chains.loc[4, "lineage_id"] = None
        chains.loc[7, "lineage_id"] = "other"
        chains.loc[9, "v_call"] = "IGKV1,IGKV2"
        chains = pd.concat([chains, chains.iloc[[10, 13]].assign(sequence_id="extra")])
        table = a.prepare_alfu_cells(chains, roster, namespace=NS)
        self.assertEqual(
            table.pair_status.tolist()[:7],
            [
                "missing_heavy",
                "missing_light",
                "missing_lineage",
                "discordant_lineage",
                "unresolved_profile",
                "ambiguous_heavy",
                "ambiguous_light",
            ],
        )

    def test_unobserved_and_missing(self):
        chains, roster = demo()
        no_calls = a.prepare_alfu_cells(chains.iloc[:0], roster, namespace=NS)
        self.assertTrue(no_calls.pair_status.eq("missing_heavy").all())
        ref = a.fit_alfu_reference(no_calls)
        res = a.summarize_alfu(a.apply_alfu_reference(no_calls, ref), registry(roster), ref)
        self.assertTrue(res.families.empty)
        self.assertTrue(res.turnover.lineage_overlap.isna().all())
        self.assertTrue(res.turnover.status.eq("no_assigned_cells").all())

    def test_scope_and_ambiguity(self):
        chains, roster = demo()
        chains.loc[6, "v_call"] = "IGHV8"
        table = a.prepare_alfu_cells(chains, roster, namespace=NS)
        self.assertEqual(table.pair_status.eq("inconsistent_lineage").sum(), 2)
        self.assertTrue(table.loc[table.donor.ne("A"), "pair_status"].eq("eligible").all())

    def test_bad_inputs(self):
        chains, roster = demo()
        for frame in [
            chains.assign(locus="TRB"),
            chains.assign(shm=-0.1),
            chains.assign(shm=99),
            chains.assign(shm=False),
            chains.assign(productive="maybe"),
            chains.assign(cell_id="missing"),
            pd.concat([chains, chains.iloc[:1]]),
        ]:
            with self.assertRaises(ValueError):
                a.prepare_alfu_cells(frame, roster, namespace=NS)

    def test_adapter(self):
        chains, roster = demo()
        canon = chains.rename(
            columns={
                "locus": "chain",
                "shm": "mutation_frequency",
                "lineage_id": "clonal_family_id",
                "c_call": "isotype",
            }
        ).assign(cdr3aa=chains.junction_aa_length.map(lambda n: "x" * n))
        table = a.alfu_from_bcr(SimpleNamespace(receptors=canon), roster, namespace=NS)
        pd.testing.assert_frame_equal(prepared(), table)
        self.assertNotIn("cdr3aa", table)
        with self.assertRaises(ValueError):
            a.alfu_from_bcr(canon, roster.assign(cell_id="same"), namespace=NS)

    def test_anndata_copy_keyed_alignment(self):
        cells, ref = labeled()
        obj = SimpleNamespace(obs=demo()[1].iloc[::-1], uns={})
        obj.copy = lambda: copy.deepcopy(obj)
        new = a.annotate_alfu(obj, cells, ref)
        self.assertNotIn("alfu_id", obj.obs)
        self.assertEqual(new.obs.alfu_id.tolist(), cells.alfu_id.tolist()[::-1])
        self.assertEqual(new.uns["alfu"]["reference_id"], ref.reference_id)
        obj.obs = obj.obs.iloc[:-1]
        with self.assertRaises(ValueError):
            a.annotate_alfu(obj, cells, ref)


class Profiles(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec("anndata"), "Requires AnnData")
    def test_real_annotated_h5ad_roundtrip(self):
        import anndata as ad

        cells, ref = labeled()
        frame = demo()[1].copy().set_index("cell_id", drop=False).iloc[::-1]
        # AnnData itself requires a separate index name if stored as a column.
        frame.index.name = "row_id"
        adata = ad.AnnData(X=np.ones((len(frame), 1)), obs=frame)
        labeled_obj = a.annotate_alfu(adata, cells, ref)
        with tempfile.TemporaryDirectory() as folder:
            filename = Path(folder) / "test.h5ad"
            labeled_obj.write_h5ad(filename)
            loaded = ad.read_h5ad(filename)
        self.assertEqual(loaded.obs.alfu_id.tolist(), cells.alfu_id.tolist()[::-1])
        self.assertEqual(loaded.uns["alfu"]["reference_id"], ref.reference_id)
        self.assertFalse(loaded.uns["alfu"]["functional_validation"])

    def test_observed_lineage_composition(self):
        cells, ref = labeled()
        cells.loc[cells.visit.eq("last") & cells.shm.notna(), "shm"] = 0.03
        cells.loc[cells.donor.eq("C") & cells.visit.eq("first"), "isotype"] = None
        summary = a.summarize_alfu(cells, registry(cells), ref)
        changes = summary.lineage_changes
        self.assertEqual(len(changes), 5)
        self.assertEqual(changes.isotype_set_changed.isna().sum(), 2)
        self.assertEqual(changes.isotype_set_changed.sum(), 3)
        np.testing.assert_allclose(changes.shm_change.dropna().values, [0.01, 0.01])
        self.assertEqual(changes.shm_change.isna().sum(), 3)

    def test_support_counts_scoped_by_donor(self):
        panel = prepared()
        ref = a.fit_alfu_reference(panel)
        self.assertEqual(len(ref.profiles), 2)
        self.assertEqual(sorted(ref.profiles.training_lineages), [3, 4])
        self.assertTrue(ref.profiles.training_donors.eq(3).all())
        self.assertTrue(ref.profiles.training_cells.eq(6).all())
        self.assertFalse(any(k in ref.to_json() for k in ("A.first.1", "L1", "K1")))

    def test_reference_roundtrip_and_order(self):
        panel = prepared()
        ref = a.fit_alfu_reference(panel)
        self.assertEqual(a.ALFUReference.from_json(ref.to_json()), ref)
        self.assertEqual(a.fit_alfu_reference(panel.iloc[::-1]), ref)
        fake = dict(json.loads(ref.to_json()), fit_donors=131)
        with self.assertRaises(ValueError):
            a.ALFUReference.from_json(json.dumps(fake))
        with self.assertRaises(ValueError):
            a.ALFUReference(NS, 2, 3, ref.rows + ref.rows)

    def test_unseen_and_namespace(self):
        panel = prepared()
        ref = a.fit_alfu_reference(panel, min_donors=4)
        self.assertTrue(a.apply_alfu_reference(panel, ref).alfu_status.eq("unrepresented").all())
        with self.assertRaises(ValueError):
            a.apply_alfu_reference(panel.assign(namespace="other"), ref)
        with self.assertRaises(ValueError):
            a.fit_alfu_reference(panel, min_donors=True)

    def test_held_out_excludes_all_visits(self):
        panel = prepared()
        panel.loc[panel.donor.eq("B"), "heavy_length"] = 32
        cv = a.evaluate_alfu_reference(panel)
        self.assertEqual(cv.profiles.tolist(), [0, 2, 0])
        self.assertTrue(cv.lineage_coverage.eq(0).all())
        self.assertTrue(cv.fit_donors.eq(2).all())
        self.assertTrue(a.evaluate_alfu_reference(prepared()).cell_coverage.eq(1).all())
        with self.assertRaises(ValueError):
            a.evaluate_alfu_reference(panel[panel.donor.eq("A")])

    def test_evaluation_matches_explicit_refits(self):
        # A has two different lineages under the same profile. Its first
        # lineage expands, B carries a private profile and D has no usable pair.
        panel = prepared()
        panel.loc[panel.donor.eq("B") & panel.light_locus.eq("IGK"), "heavy_length"] = 34
        extra = panel.iloc[[0]].assign(cell_id="expanded")
        rejected = panel.iloc[[0]].assign(donor="D", pair_status="missing_light")
        panel = pd.concat([panel, extra, rejected]).sample(frac=1, random_state=41)
        panel["donor"] = pd.Categorical(panel.donor, categories=["D", "C", "B", "A", "unused"])
        for threshold in [1, np.int64(2), 3, 9]:
            result = a.evaluate_alfu_reference(panel, min_donors=threshold)
            self.assertEqual(result.donor.tolist(), ["A", "B", "C", "D"])
            for row in result.itertuples():
                held = panel.donor.eq(row.donor)
                ref = a.fit_alfu_reference(panel.loc[~held], min_donors=threshold)
                obs = a.apply_alfu_reference(panel.loc[held], ref)
                self.assertEqual(row.reference_id, ref.reference_id)
                self.assertEqual(row.fit_donors, ref.fit_donors)
                self.assertEqual(row.profiles, len(ref.rows))
                self.assertEqual(row.source_cells, len(obs))
                eligible = obs[obs.pair_status.eq("eligible")]
                assigned = obs[obs.alfu_id.notna()]
                self.assertEqual(row.eligible_cells, len(eligible))
                self.assertEqual(row.assigned_cells, len(assigned))
                self.assertEqual(row.eligible_lineages, eligible.lineage_id.nunique())
                self.assertEqual(row.assigned_lineages, assigned.lineage_id.nunique())
                if eligible.empty:
                    self.assertTrue(np.isnan(row.cell_coverage) and np.isnan(row.lineage_coverage))
                else:
                    self.assertEqual(row.cell_coverage, len(assigned) / len(eligible))
                    self.assertEqual(
                        row.lineage_coverage, row.assigned_lineages / row.eligible_lineages
                    )

    def test_evaluation_empty_and_invalid(self):
        panel = prepared().assign(pair_status="missing_light")
        result = a.evaluate_alfu_reference(panel)
        self.assertTrue(result.profiles.eq(0).all())
        self.assertTrue(result.cell_coverage.isna().all())
        self.assertTrue(result.lineage_coverage.isna().all())
        with self.assertRaisesRegex(ValueError, "unannotated"):
            a.evaluate_alfu_reference(labeled()[0])
        for invalid in [True, 0, 1.5]:
            with self.assertRaisesRegex(ValueError, "min_donors"):
                a.evaluate_alfu_reference(panel, min_donors=invalid)

    def test_coverage_denominator(self):
        chains, roster = demo()
        cells = a.prepare_alfu_cells(chains.iloc[2:], roster, namespace=NS)
        ref = a.fit_alfu_reference(cells)
        res = a.summarize_alfu(a.apply_alfu_reference(cells, ref), registry(roster), ref)
        self.assertEqual(res.visits.iloc[0].source_cells, 2)
        self.assertEqual(res.visits.iloc[0].cell_coverage, 0.5)
        self.assertEqual(res.families.iloc[0].source_fraction, 0.5)
        self.assertEqual(res.families.iloc[0].assigned_fraction, 1)
        self.assertTrue(res.prevalence.detected_donors.eq(3).all())
        self.assertTrue(res.prevalence.prevalence.eq(1).all())
        self.assertEqual(res.composition.cells.sum(), 11)
        self.assertEqual(res.families.shm_known.sum(), 5)
        self.assertEqual(res.families.shm_mean.isna().sum(), 6)

    def test_turnover(self):
        cells, ref = labeled()
        res = a.summarize_alfu(cells, registry(cells), ref)
        self.assertEqual(res.turnover.lineage_tv.tolist(), [0.5, 0.0, 0.0])
        self.assertEqual(res.turnover.family_tv.tolist(), [0.0] * 3)
        self.assertEqual(res.turnover.families_without_shared_lineage.tolist(), [1, 0, 0])

    def test_missing_visits(self):
        cells, ref = labeled()
        reg = registry(cells)
        reg.loc[100] = ["C", "middle", 1, False]
        res = a.summarize_alfu(cells, reg, ref)
        self.assertEqual(res.turnover.status.eq("unavailable_visit").sum(), 2)
        self.assertEqual(res.visits.source_cells.isna().sum(), 1)
        self.assertEqual(res.turnover.lineage_tv.isna().sum(), 2)
        for bad in [reg.iloc[1:], reg.assign(observed=True), reg.assign(order=0)]:
            with self.assertRaises(ValueError):
                a.summarize_alfu(cells, bad, ref)

    def test_reject_mixed_assignments(self):
        cells, ref = labeled()
        for bad in [cells.assign(reference_id="other"), cells.assign(alfu_id="other")]:
            with self.assertRaises(ValueError):
                a.summarize_alfu(bad, registry(cells), ref)


def check_dandelion(source: bytes) -> dict:
    """Optional offline integration. Parse literals only, never import third-party fixture code."""
    from scrfu.bcr import prepare_bcr_table

    blob = hashlib.sha1(f"blob {len(source)}\0".encode() + source).hexdigest()
    if blob != "9c8fe0c04713ba7111da4be4db33f4a6207f29de":
        raise ValueError("Dandelion fixture changed")
    fn = next(
        x
        for x in ast.parse(source).body
        if isinstance(x, ast.FunctionDef) and x.name == "annotation_10x"
    )
    expr = next(x.value for x in fn.body if isinstance(x, ast.Assign))
    headers = next(v.value for v in expr.keywords if v.arg == "columns")
    frame = pd.DataFrame(ast.literal_eval(expr.args[0]), columns=ast.literal_eval(headers))
    bcr = prepare_bcr_table(frame)
    roster = pd.DataFrame({"cell_id": frame.barcode.unique(), "donor": "example", "visit": "only"})
    cells = a.alfu_from_bcr(
        bcr,
        roster,
        namespace="Dandelion 10x raw clonotype software test",
        lineage_key="clonotype_id",
    )
    ref = a.fit_alfu_reference(cells)
    labels = a.apply_alfu_reference(cells, ref)
    return dict(
        chains=len(frame),
        cells=len(cells),
        productive=int(frame.productive.eq("True").sum()),
        status=labels.pair_status.value_counts().to_dict(),
        cross_donor_profiles=len(ref.rows),
    )
