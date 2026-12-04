"""The plotting example consumes saved synthetic assignments, never a backend."""

from __future__ import annotations

import hashlib
import json
import runpy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import scrfu
from scrfu.tutorial import run_tutorial


@pytest.fixture
def example():
    return runpy.run_path(str(Path(__file__).parents[1] / "examples/plot_saved_assignments.py"))


def test_saved_tutorial_plots_export_independent_expected_counts(example, tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("Saved-assignment visualization must not run RFU assignment")

    for name in ["assign_rfu", "call_rfu_table", "call_rfu", "call_rfu_repo"]:
        monkeypatch.setattr(scrfu.tl, name, forbidden)
    source, out = tmp_path / "tutorial", tmp_path / "figures"
    run_tutorial(outdir=source)
    manifest = example["run"](
        source / "assigned_receptors.tsv",
        out,
        sample_order=["0", "1"],
        donor="d1",
        assignment_manifest=source / "run_manifest.json",
        max_identities=1,
    )
    assert manifest["assignment_executed"] is False
    assert manifest["assignment_provenance"]["backend"] == "mock"
    assert manifest["assignment_provenance"]["synthetic_inputs"] is True
    assert manifest["software"]["version"] == scrfu.__version__
    assert manifest["reference_policy"]["status"] == "unverified"
    assert manifest["identity_cols"] == ["rfu_label"]
    assert manifest["unit"] == "cell"
    assert manifest["filters"] == {
        "chain": "TRB",
        "multi_chain": "error",
        "productive_only": False,
        "qualified_only": True,
        "qualification_col": "pass_thr",
    }

    def read(name):
        return pd.read_csv(out / name, sep="\t")

    # Independently enumerated from the installed tutorial's twelve saved rows:
    # r04/r08 fail the saved qualification flag; the other ten are included.
    assert read("selection_exclusions.tsv").input_row_id.tolist() == ["r04", "r08"]
    assert read("vj_denominators.tsv").set_index("group").denominator.to_dict() == {
        "d1": 3,
        "d2": 3,
        "d3": 4,
    }
    assert read("v_counts.tsv").set_index("group").sum(axis=1).tolist() == [3, 3, 4]
    assert read("j_counts.tsv").set_index("group")["Missing J"].tolist() == [3, 3, 4]
    assert read("vj_literal_pairs.tsv").value.sum() == 10
    assert read("spectratype_counts.tsv").set_index("group")["0"].tolist() == [3, 3, 4]
    assert read("spectratype_bins.tsv")[["left", "right"]].values.tolist() == [[6.5, 7.5]]
    assert read("spectratype_exclusions.tsv")[["missing", "invalid"]].to_numpy().sum() == 0
    assert read("spectratype_denominators.tsv").valid_denominator.sum() == 10
    assert read("presence_denominators.tsv").set_index("donor").values.tolist() == [
        [2, 1],
        [2, 1],
        [2, 2],
    ]
    counts = read("presence_counts.tsv")
    assert counts["count"].sum() == 10
    assert len(counts) == 12  # All identities, even when the figure displays one.
    assert counts.loc[counts.donor.eq("d1"), "identity_json"].nunique() == 2
    flows = read("presence_flows.tsv")
    assert flows.loc[flows.status.eq("Both"), "identities"].tolist() == [1, 1, 1]
    assert flows.denominator.eq(2).all()
    audits = json.loads((out / "audits.json").read_text())
    assert audits["preparation"]["selected_rows"] == 10
    assert audits["longitudinal_presence"]["identity_cols"] == ["rfu_label"]
    for name, record in manifest["outputs"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == record["sha256"]
    for ext in ("pdf", "svg", "png"):
        assert (out / f"saved_assignment_views.{ext}").stat().st_size > 1000
    assert set(read("presence_observed_samples.tsv").iloc[:, 1:].to_numpy().ravel()) == {True}


def _compound_rows():
    return pd.DataFrame(
        {
            "cell_id": ["001", "002"],
            "input_row_id": ["01", "02"],
            "chain": ["TRB", "TRB"],
            "cdr3aa": ["CAAF", "CATF"],
            "v_call": ["TRBV1", "TRBV1"],
            "rfu_label": ["c", "b|c"],
            "reference_identity": ["a|b", "a"],
            "pass_thr": [True, True],
            "donor": ["synthetic_subject", "synthetic_subject"],
            "time": ["0", "1"],
        }
    )


def test_saved_compound_identities_round_trip_without_delimiter_collisions(example, tmp_path):
    source, out = tmp_path / "saved.tsv", tmp_path / "views"
    _compound_rows().to_csv(source, sep="\t", index=False)
    manifest = example["run"](
        source,
        out,
        sample_order=["0", "1"],
        donor="synthetic_subject",
        identity_cols=("reference_identity", "rfu_label"),
        max_identities=1,
    )
    assert manifest["assignment_provenance"]["backend"] == "unknown"
    assert manifest["reference_policy"]["status"] == "reference_qualified"
    counts = pd.read_csv(out / "presence_counts.tsv", sep="\t")
    identities = {tuple(json.loads(value)) for value in counts.identity_json}
    assert identities == {("a|b", "c"), ("a", "b|c")}
    assert counts["count"].sum() == 2
    assert manifest["input"]["sha256"] == hashlib.sha256(source.read_bytes()).hexdigest()


def test_saved_assignment_manifest_hash_mismatch_is_rejected(example, tmp_path):
    source = tmp_path / "saved.tsv"
    _compound_rows().to_csv(source, sep="\t", index=False)
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"outputs": {"saved.tsv": {"sha256": "incorrect"}}}))
    with pytest.raises(ValueError, match="does not match"):
        example["run"](
            source,
            tmp_path / "out",
            sample_order=["0", "1"],
            donor="synthetic_subject",
            assignment_manifest=manifest,
        )
    assert not (tmp_path / "out").exists()


def test_saved_assignment_example_rejects_source_import(example, tmp_path, monkeypatch):
    monkeypatch.setattr(scrfu, "__file__", str(tmp_path / "src/scrfu/__init__.py"))
    with pytest.raises(RuntimeError, match="non-editable installed"):
        example["_installed_software"]()


@pytest.mark.parametrize(
    "problem", ["duplicate_record", "missing_record_column", "mixed_reference"]
)
def test_saved_assignments_invalid_identifiers_fail_before_export(example, tmp_path, problem):
    rows = _compound_rows()
    if problem == "duplicate_record":
        rows["input_row_id"] = "same"
    elif problem == "missing_record_column":
        rows = rows.drop(columns="input_row_id")
    source, out = tmp_path / "saved.tsv", tmp_path / "views"
    rows.to_csv(source, sep="\t", index=False)
    with pytest.raises(ValueError):
        example["run"](source, out, sample_order=["0", "1"], donor="synthetic_subject")
    assert not out.exists()


@pytest.mark.parametrize("observed_after", [True, False])
def test_saved_observed_zero_and_unavailable_visits(example, tmp_path, monkeypatch, observed_after):
    rows = _compound_rows().assign(
        donor="d1",
        cdr3aa="CAAF",
        v_call="TRBV1",
        rfu_label="RFU1",
        reference_identity="ref_A",
        time=["before", "after"],
        pass_thr=[True, False],
    )
    if not observed_after:
        rows = rows.iloc[:1]
    source, out = tmp_path / "saved.tsv", tmp_path / "views"
    rows.to_csv(source, sep="\t", index=False)
    captured = []
    prepare = scrfu.tl.prepare_rfu_longitudinal_presence

    def capture(*args, **kwargs):
        result = prepare(*args, **kwargs)
        captured.append(result)
        return result

    monkeypatch.setattr(scrfu.tl, "prepare_rfu_longitudinal_presence", capture)
    manifest = example["run"](source, out, sample_order=["before", "after"], donor="d1")
    result = captured[0]
    assert result.observed.loc["d1"].tolist() == [True, observed_after]
    assert result.denominators.loc["d1", "before"] == 1
    assert result.matrices["d1"].iloc[0, 0] == 1
    if observed_after:
        assert result.denominators.loc["d1", "after"] == 0
        assert result.matrices["d1"].iloc[0, 1] == 0
        assert result.presence_flows.set_index("status").identities.to_dict() == {
            "First only": 1,
            "Both": 0,
            "Last only": 0,
        }
        assert result.presence_flows.denominator.eq(1).all()
    else:
        assert np.isnan(result.denominators.loc["d1", "after"])
        assert np.isnan(result.matrices["d1"].iloc[0, 1])
        assert result.presence_flows.empty
    assert result.audit["reference_policy"]["status"] == "shared_reference"
    assert manifest["observation_design"]["observed_combinations"] == len(rows)
    observed = pd.read_csv(out / "presence_observed_samples.tsv", sep="\t")
    assert observed[["before", "after"]].iloc[0].tolist() == [True, observed_after]
    excluded = pd.read_csv(out / "selection_exclusions.tsv", sep="\t", dtype=str)
    assert excluded.input_row_id.tolist() == (["02"] if observed_after else [])
    design = pd.read_csv(out / "observed_design.tsv", sep="\t")
    assert design.time.tolist() == (["before", "after"] if observed_after else ["before"])
    import matplotlib.pyplot as plt

    ax = scrfu.pl.rfu_longitudinal_presence(result, measure="abundance", normalize=True)
    assert np.ma.getmaskarray(ax.collections[0].get_array()).ravel().tolist() == [False, True]
    plt.close(ax.figure)


@pytest.mark.parametrize("column", ["donor", "time"])
def test_saved_observed_design_validates_rejected_rows(example, tmp_path, column):
    rows = _compound_rows().assign(reference_identity="ref_A", pass_thr=[True, False])
    rows.loc[1, column] = " "
    source = tmp_path / "saved.tsv"
    rows.to_csv(source, sep="\t", index=False)
    with pytest.raises(ValueError, match="Observed design"):
        example["run"](
            source, tmp_path / "views", sample_order=["0", "1"], donor="synthetic_subject"
        )
