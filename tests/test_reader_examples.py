"""Synthetic checks of reader recipes; no public dataset/network/R needed."""

import json
import runpy
from contextlib import nullcontext
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import scrfu

ROOT = Path(__file__).parents[1]


@pytest.fixture
def panels():
    pytest.importorskip("matplotlib")
    return runpy.run_path(str(ROOT / "examples/publication_panels.py"))


def test_saved_panel_values_and_denominators_are_not_recomputed(panels, monkeypatch):
    import matplotlib.pyplot as plt

    monkeypatch.setattr(scrfu.tl, "assign_rfu", lambda *a, **k: pytest.fail("assignment"))
    pairs, counts, matrix = panels["synthetic_tables"]()
    originals = [x.copy(deep=True) for x in (pairs, counts, matrix)]
    long = panels["longitudinal_panel"](pairs, title="Synthetic")
    reg = panels["regulatory_panel"](counts, matrix, title="Synthetic")
    np.testing.assert_allclose(
        long.figure.axes[0].images[0].get_array(),
        [[0.7, 0.4, 0.8], [0.5, 0.3, 0.6], [0.2, 0.1, 0.2]],
    )
    assert long.figure.axes[0].images[0].colorbar.ax is long.figure.axes[1]
    images = [a.images[0] for a in reg.figure.axes if a.images]
    assert len(images) == 3
    assert images[0].get_array().tolist() == [[5], [7], [2]]
    assert images[1].get_array().tolist() == [[1, 2], [2, 1]]
    assert images[2].get_array().tolist() == [[3], [4]]
    assert reg.tables["counts"].denominator_variants.tolist() == [50, 50, 50]
    for actual, expected in zip((pairs, counts, matrix), originals, strict=True):
        pd.testing.assert_frame_equal(actual, expected)
    plt.close("all")


def test_panel_missing_estimand_is_not_observed_zero(panels):
    import matplotlib.pyplot as plt

    pairs, counts, matrix = panels["synthetic_tables"]()
    pairs.loc[0, ["d_clone", "d_group", "aggregation_cancellation"]] = np.nan
    result = panels["longitudinal_panel"](pairs, title="Synthetic")
    assert np.ma.getmaskarray(result.figure.axes[0].images[0].get_array())[:, 0].all()
    counts.loc[0, "variants"] = np.nan
    with pytest.raises(ValueError, match="unknown evidence"):
        panels["regulatory_panel"](counts, matrix, title="Synthetic")
    plt.close("all")


def test_panel_rejects_mismatched_both_layer_summary(panels):
    _, counts, matrix = panels["synthetic_tables"]()
    matrix.loc[1, "caqtl_records"] = 0
    with pytest.raises(ValueError, match="same-variant"):
        panels["regulatory_panel"](counts, matrix, title="Synthetic")


@pytest.fixture
def native_example(tmp_path, monkeypatch):
    pytest.importorskip("scirpy")
    md = pytest.importorskip("mudata")
    from anndata import AnnData

    tutorial = runpy.run_path(str(ROOT / "examples/tutorial_scverse_native.py"))
    module = runpy.run_path(str(ROOT / "examples/public_scverse.py"))
    airr = tutorial["_airr"]()
    gex = AnnData(obs=airr.obs.copy())
    gex.obs["source"] = ["mock tissue A", "mock tissue A", "mock tissue B", "mock tissue B"]
    gex.obsm["X_umap_orig"] = airr.obsm["X_umap"].copy()
    data = md.MuData({"airr": airr, "gex": gex})
    source = tmp_path / "source.h5mu"
    data.write_h5mu(source)
    rfu, wrapper = tutorial["_external_files"](tmp_path)
    monkeypatch.setattr("scrfu.backends.rfu_repo.RFURepoBackend.run", tutorial["_synthetic_run"])
    scrfu.tl.assign_rfu(
        data,
        rfu_dir=rfu,
        wrapper_r_path=wrapper,
        cell_summary=True,
        summary_policy="ambiguity_aware",
        mode="standard",
        threshold=0.6,
    )
    saved = tmp_path / "saved.h5mu"
    data.write_h5mu(saved)
    reference = scrfu.tl.validate_scrfu_schema(data)["reference_identity"]
    # Replace only pinned acquisition expectations with synthetic fixture hashes.
    globals_ = module["load_example"].__globals__
    monkeypatch.setitem(globals_, "SOURCE_SHA256", module["sha256"](source))
    monkeypatch.setitem(globals_, "REFERENCE_IDENTITY", reference)
    manifest = {
        "input_sha256": module["sha256"](source),
        "output_sha256": module["sha256"](saved),
        "reference_identity": reference,
        "assignment_parameters": {
            "mode": "standard",
            "threshold": 0.6,
            "summary_policy": "ambiguity_aware",
        },
    }
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest))
    return module, source, saved, manifest_path, manifest, data


def test_reader_saved_mode_verifies_source_and_never_assigns(native_example, tmp_path, monkeypatch):
    import matplotlib.pyplot as plt

    module, source, saved, manifest_path, _, _ = native_example
    monkeypatch.setattr(scrfu.tl, "assign_rfu", lambda *a, **k: pytest.fail("saved mode assigned"))
    data, provenance = module["load_example"](
        source, mode="saved", saved=saved, saved_manifest=manifest_path
    )
    views = module["prepare_views"](data)
    assert views.coverage.cells.sum() == 4
    assert views.abundance.to_numpy().sum() == 4
    assert views.prepared.audit["input_rows"] == 8
    assert views.prepared.audit["multi_chain"] == "all"
    assert views.spectra.denominators.sum() == 4  # AA+V: same AA with different V stays separate.
    fig = module["plot_views"](views)
    result = module["export_review"](data, views, provenance, fig, tmp_path / "review")
    assert result["reload_validation"]["chain_count"] == 8
    assert result["counting_units"]["coverage"] == "all selected cells"
    assert result["saved_execution_version"] == scrfu.__version__
    plt.close("all")


@pytest.mark.parametrize(
    "field", ["input_sha256", "output_sha256", "reference_identity", "threshold"]
)
def test_reader_rejects_unmatched_saved_provenance(native_example, field):
    module, source, saved, _, manifest, data = native_example
    if field == "threshold":
        manifest["assignment_parameters"][field] = 0.7
    else:
        manifest[field] = "mismatch"
    with pytest.raises(ValueError):
        module["validate_saved"](data, manifest, module["sha256"](source), module["sha256"](saved))


def test_reader_requires_explicit_fresh_assets_and_has_no_fallback(native_example, monkeypatch):
    module, source, _, _, _, _ = native_example
    monkeypatch.setattr(scrfu.tl, "assign_rfu", lambda *a, **k: pytest.fail("unexpected backend"))
    with pytest.raises(ValueError, match="no mock"):
        module["load_example"](source, mode="mock")
    with pytest.raises(ValueError, match="explicit external"):
        module["load_example"](source, mode="fresh")
    with pytest.raises(ValueError, match="requires an assignment"):
        module["load_example"](source, mode="saved")


@pytest.mark.parametrize("name", ["public_scverse", "application_gallery"])
def test_public_notebook_contains_no_executed_outputs_or_local_paths(name):
    notebook = json.loads((ROOT / f"examples/{name}.ipynb").read_text())
    for cell in notebook["cells"]:
        assert not cell.get("outputs")
        assert cell.get("execution_count") is None
        text = "".join(cell["source"])
        assert all(prefix not in text for prefix in ("/home/", "/Users/", "manuscript/"))


def test_reader_saved_mode_with_modality_local_mudata_metadata(native_example):
    import mudata as md

    module, source, saved, manifest_path, _, _ = native_example
    options = getattr(md, "set_options", None)
    with options(pull_on_update=False) if options else nullcontext():
        data, _ = module["load_example"](
            source, mode="saved", saved=saved, saved_manifest=manifest_path
        )
        views = module["prepare_views"](data)
        assert views.coverage.cells.sum() == 4
        assert views.abundance.to_numpy().sum() == 4
        assert views.spectra.denominators.sum() == 4


def test_reader_import_guard_uses_distribution_location_not_script_parent(tmp_path, monkeypatch):
    pytest.importorskip("mudata")
    module = runpy.run_path(str(ROOT / "examples/public_scverse.py"))
    package_path = Path(scrfu.__file__).resolve()
    # A copied script can share an ancestor with a valid installed environment.
    monkeypatch.setitem(
        module["require_installed_package"].__globals__,
        "__file__",
        str(package_path.parents[3] / "outside/public_scverse.py"),
    )
    module["require_installed_package"]()
    monkeypatch.setattr(scrfu, "__file__", str(tmp_path / "src/scrfu/__init__.py"))
    with pytest.raises(RuntimeError, match="non-editably"):
        module["require_installed_package"]()
