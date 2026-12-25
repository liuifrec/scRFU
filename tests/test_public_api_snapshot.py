from __future__ import annotations

import importlib
import inspect
import json
import runpy
import sys
from pathlib import Path

import pytest


def test_generator_matches_current_registry_and_preserves_history(tmp_path, monkeypatch) -> None:
    root = Path(__file__).resolve().parents[1]
    generator = root / "examples/generate_public_api_snapshot.py"
    docs = tmp_path / "docs"
    docs.mkdir()
    historical = docs / "public_api_0.4.json"
    historical.write_text("historical snapshot")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", [str(generator)])
    runpy.run_path(str(generator), run_name="__main__")
    assert historical.read_text() == "historical snapshot"

    def by_key(path):
        snapshot = json.loads(path.read_text())
        entries = snapshot["entries"]
        snapshot["entries"] = {(e["namespace"], e["name"]): e for e in entries}
        assert len(snapshot["entries"]) == len(entries)
        return snapshot

    assert by_key(docs / "public_api_0.5.json") == by_key(root / "docs/public_api_0.5.json")

    monkeypatch.setattr(sys, "argv", [str(generator), "--release-line", "0.4"])
    with pytest.raises(SystemExit) as error:
        runpy.run_path(str(generator), run_name="__main__")
    assert error.value.code == 2
    assert historical.read_text() == "historical snapshot"


def test_stable_public_api_snapshot_has_no_removals() -> None:
    snapshot_path = Path(__file__).parents[1] / "docs" / "public_api_0.4.json"
    snapshot = json.loads(snapshot_path.read_text())
    assert snapshot["schema_version"] == 1
    assert snapshot["release_line"] == "0.4"
    stable = [entry for entry in snapshot["entries"] if entry["stability"] == "stable"]
    assert stable
    for entry in stable:
        assert entry["has_docstring"], (
            f"Stable public API lacks a docstring: {entry['namespace']}.{entry['name']}"
        )
        module = importlib.import_module(entry["namespace"])
        assert hasattr(module, entry["name"]), (
            f"Stable public API removed: {entry['namespace']}.{entry['name']}"
        )


def test_public_api_snapshot_fields_and_classifications() -> None:
    snapshot_path = Path(__file__).parents[1] / "docs" / "public_api_0.4.json"
    snapshot = json.loads(snapshot_path.read_text())
    required = {
        "namespace",
        "name",
        "signature",
        "stability",
        "result_type",
        "module",
        "has_docstring",
    }
    keys: set[tuple[str, str]] = set()
    for entry in snapshot["entries"]:
        assert required == set(entry)
        assert entry["stability"] in {"stable", "experimental", "compatibility"}
        key = (entry["namespace"], entry["name"])
        assert key not in keys
        keys.add(key)
        if entry["namespace"] == "scrfu.bcr":
            assert entry["stability"] == "experimental"


def test_scverse_0_5_snapshot_extends_0_4_without_stable_removals() -> None:
    docs = Path(__file__).parents[1] / "docs"
    old = json.loads((docs / "public_api_0.4.json").read_text())
    new = json.loads((docs / "public_api_0.5.json").read_text())
    assert new["release_line"] == "0.5"
    old_stable = {
        (entry["namespace"], entry["name"])
        for entry in old["entries"]
        if entry["stability"] == "stable"
    }
    new_entries = {(entry["namespace"], entry["name"]): entry for entry in new["entries"]}
    assert old_stable.issubset(new_entries)
    for name in ("assign_rfu", "concat_scrfu", "validate_scrfu_schema"):
        assert new_entries[("scrfu.tl", name)]["stability"] == "stable"


def test_umap_unreleased_development_signature_matches_snapshot() -> None:
    import scrfu

    docs = Path(__file__).parents[1] / "docs"
    snapshot = json.loads((docs / "public_api_0.5.json").read_text())
    entry = next(
        e for e in snapshot["entries"] if (e["namespace"], e["name"]) == ("scrfu.pl", "rfu_umap")
    )
    assert str(inspect.signature(scrfu.pl.rfu_umap)) == entry["signature"]
    for name in ["category_order", "color_mode", "norm", "cax", "legend_ncols", "rasterized"]:
        assert (
            inspect.signature(scrfu.pl.rfu_umap).parameters[name].kind
            is inspect.Parameter.KEYWORD_ONLY
        )


@pytest.mark.parametrize(
    "name",
    [
        "rfu_bar",
        "rfu_heatmap",
        "rfu_metric_heatmap",
        "rfu_overlap_heatmap",
        "rfu_phenotype_heatmap",
        "regulatory_evidence_heatmap",
    ],
)
def test_composition_development_signatures_match_snapshot(name) -> None:
    import scrfu

    snapshot = json.loads((Path(__file__).parents[1] / "docs/public_api_0.5.json").read_text())
    entry = next(
        e for e in snapshot["entries"] if (e["namespace"], e["name"]) == ("scrfu.pl", name)
    )
    signature = inspect.signature(getattr(scrfu.pl, name))
    assert str(signature) == entry["signature"]
    options = (
        ["palette", "rfu_order", "group_order", "legend"]
        if name == "rfu_bar"
        else ["cmap", "norm", "vmin", "vmax", "colorbar", "cax"]
    )
    for option in options:
        assert signature.parameters[option].kind is inspect.Parameter.KEYWORD_ONLY


@pytest.mark.parametrize(
    ("namespace", "name"),
    [
        ("scrfu.doctor", "doctor_report"),
        ("scrfu.tl", "assign_rfu"),
        ("scrfu.tl", "call_rfu"),
        ("scrfu.tl", "call_rfu_repo"),
        ("scrfu.tl", "call_rfu_table"),
    ],
)
def test_backend_development_signatures_match_snapshot(namespace: str, name: str) -> None:
    snapshot = json.loads((Path(__file__).parents[1] / "docs/public_api_0.5.json").read_text())
    entry = next(
        item
        for item in snapshot["entries"]
        if (item["namespace"], item["name"]) == (namespace, name)
    )
    signature = inspect.signature(getattr(importlib.import_module(namespace), name))
    assert str(signature) == entry["signature"]
    assert signature.parameters["wrapper_r_path"].default is None
    if name == "doctor_report":
        assert signature.parameters["rfu_dir"].default is None
        assert signature.parameters["rscript_bin"].default == "Rscript"
