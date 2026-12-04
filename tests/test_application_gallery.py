"""Independent expectations for redistributable application compositions."""

import hashlib
import json
import runpy
from contextlib import nullcontext
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import scrfu


@pytest.fixture
def gallery(monkeypatch):
    pytest.importorskip("matplotlib")
    examples = Path(__file__).parents[1] / "examples"
    monkeypatch.syspath_prepend(str(examples))  # Example helpers only, never package src.
    return runpy.run_path(str(examples / "application_gallery.py"))


@pytest.mark.parametrize("legacy_option_present", [True, False])
def test_five_applications_export_independently_known_quantities(
    gallery, tmp_path, monkeypatch, legacy_option_present
):
    pytest.importorskip("scirpy")
    md = pytest.importorskip("mudata")
    out = tmp_path / "applications"
    # On 0.3 emulate 0.4's default while removing its retired public option.
    # On actual 0.4 the same numerical assertions run against the native default.
    options = getattr(md, "set_options", None)
    with options(pull_on_update=False) if options else nullcontext():
        if not legacy_option_present and options:
            monkeypatch.delattr(md, "set_options")
        manifest = gallery["render_gallery"](out)
    assert manifest["synthetic"] is True
    assert len(manifest["applications"]) == 5
    for application in ["native", "sequence", "longitudinal", "context", "regulatory"]:
        for suffix in ["pdf", "svg", "png"]:
            name = f"{application}.{suffix}"
            assert (
                hashlib.sha256((out / name).read_bytes()).hexdigest() == manifest["outputs"][name]
            )

    def table(name):
        return pd.read_csv(out / f"{name}.tsv", sep="\t")

    assert table("native_abundance").filter(like="mock_RFU").to_numpy().sum() == 4
    with options(pull_on_update=False) if options else nullcontext():
        native = md.read_h5mu(out / "synthetic_native/synthetic_scverse_tutorial.h5mu")
        assert native.mod["airr"].obs.scrfu_threshold_pass.sum() == 4
        assert "scrfu_rfu_label" not in native.obs  # No reliance on automatic pulling.
        assert "airr:scrfu_rfu_label" not in native.obs
        assert scrfu.tl.validate_scrfu_schema(native)["status"] == "ok"
    assert table("sequence_vj_denominators").cells.tolist() == [7, 5]
    assert table("sequence_v_counts")["Other V"].tolist() == [0, 4]
    assert table("sequence_spectratype_denominators").identities.tolist() == [2, 3]
    assert table("sequence_spectratype_exclusions").iloc[:, 1:].to_numpy().sum() == 0
    assert len(table("sequence_membership_receptors")) == 5
    assert len(table("sequence_membership_edges")) == 5
    for name, counts, union in [("receptor", [1, 1, 2], 4), ("rfu", [0, 1, 1], 2)]:
        flows = table(f"longitudinal_{name}_flows").query("donor == 'invented_donor_a'")
        assert flows.identities.tolist() == counts
        assert flows.denominator.tolist() == [union] * 3
        assert table(f"longitudinal_{name}_denominators").iloc[:, 1:].to_numpy().tolist() == [
            [3, 3],
            [3, 3],
        ]
        assert table(f"longitudinal_{name}_observed").iloc[:, 1:].to_numpy().all()
    coupling = table("context_coupling")
    assert coupling.total_abundance.tolist() == [24] * 6
    assert coupling.phenotype_specific_abundance.tolist() == [12] * 6
    assert coupling.phenotype_specific_proportion.tolist() == [0.5] * 6
    variants = table("regulatory_variant_support")
    assert variants[["eQTL", "caQTL"]].values.tolist() == [[1, 0], [0, 1]]
    assert not (variants["eQTL"] & variants["caQTL"]).any()
    summary = table("regulatory_rfu_summary")
    assert summary.has_eqtl.all() and summary.has_caqtl.all()
    assert len(table("regulatory_matched_evidence")) == 2


def test_gallery_draws_prepared_values_without_reassignment(gallery, monkeypatch):
    import matplotlib.pyplot as plt

    monkeypatch.setattr(scrfu.tl, "assign_rfu", lambda *a, **k: pytest.fail("assignment"))
    rows, prepared = gallery["receptor_inputs"]()
    before = rows.copy(deep=True)
    fig, tables, _ = gallery["sequence_panel"](rows, prepared)
    np.testing.assert_array_equal(fig.axes[0].collections[0].get_array(), [[5, 2, 0], [0, 1, 4]])
    pd.testing.assert_frame_equal(rows, before)
    fig, _, _ = gallery["context_panel"]()
    np.testing.assert_allclose(fig.axes[2].images[0].get_array(), np.full((3, 2), 0.5))
    fig, tables, _ = gallery["regulatory_panel"]()
    np.testing.assert_array_equal(fig.axes[1].images[0].get_array(), [[1, 0], [0, 1]])
    assert tables["variant_support"].index.tolist() == ["1:101:A:G", "1:202:C:T"]
    plt.close("all")


def test_gallery_export_compound_identities_without_delimiter_collisions(gallery, tmp_path):
    identities = [("a|b", "c"), ("a", "b|c")]
    frame = pd.DataFrame(
        {"count": [1, 2]}, index=pd.Index(identities, tupleize_cols=False, name="identity")
    )
    path = tmp_path / "counts.tsv"
    gallery["write_table"](frame, path)
    saved = pd.read_csv(path, sep="\t")
    assert saved.identity.map(lambda value: tuple(json.loads(value))).tolist() == identities
    assert saved["count"].tolist() == [1, 2]
