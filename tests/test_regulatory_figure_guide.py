"""Check the worked example against the invented records, independently of the art."""

import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree

import pandas as pd
import pytest

from examples.regulatory_figure_guide import prepare_example, run


def test_one_changed_peak_preserves_union_but_changes_the_intersection():
    before, first, original, _, region = prepare_example()
    after, second, changed, _, other_region = prepare_example(move_peak=True)
    for layer in ("rfu_qtl", "eqtl"):
        pd.testing.assert_frame_equal(before[layer], after[layer])
    assert before["caqtl"].compare(after["caqtl"]).values.tolist() == [["1:200:C:T", "1:100:A:G"]]
    for result, summary, locus, peak_key, expected in (
        (first, original, region, "1:200:C:T", [1, 2, 2]),
        (second, changed, other_region, "1:100:A:G", [2, 3, 3]),
    ):
        assert len(result.matched_evidence) == 10
        assert result.matched_evidence.shared_variant_exact.all()
        assert summary.rfus.eqtl_caqtl_union.sum() == 3
        assert summary.rfus.has_gwas.isna().all()
        same = summary.counts.loc[summary.counts.metric.eq("same_variant_eqtl_caqtl")]
        assert same.n.tolist() == expected
        assert same.denominator.tolist() == [4, 5, 5]
        assert locus.points.loc[locus.points.layer.eq("caqtl"), "variant_key"].item() == peak_key
        assert sorted(locus.points.plot_value) == [2, 2, 3, 3]
    assert original.rfus.loc[
        original.rfus.rfu_label.eq("split_R"), "different_variants_only"
    ].item()
    assert not changed.rfus.different_variants_only.any()


def test_figure_guide_exports_and_preserves_plotted_evidence(tmp_path):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    figures = plt.get_fignums()
    run(tmp_path)
    assert plt.get_fignums() == figures
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["synthetic"]
    for name, digest in manifest["files"].items():
        assert hashlib.sha256((tmp_path / name).read_bytes()).hexdigest() == digest
    for case, move in (("original", False), ("changed", True)):
        _, _, _, display, _ = prepare_example(move_peak=move)
        counts = pd.read_csv(tmp_path / f"{case}_counts.tsv", sep="\t")
        pd.testing.assert_frame_equal(counts, display.counts, check_dtype=False)
        assert manifest[case]["summary"]["include_reversed"] is False
    for case, keys, n in (("split", {"1:100:A:G", "1:200:C:T"}, 4), ("shared", {"1:300:G:A"}, 6)):
        edges = pd.read_csv(tmp_path / f"{case}_edges.tsv", sep="\t")
        assert set(edges.variant_key) == keys and len(edges) == n
    for stem, required in (
        ("network", {"split_R", "shared_R", "shared_S", "1:300:G:A"}),
        ("overlap", {"1 / 4", "2 / 5", "N/A", "0 / 5"}),
        ("locus", {"Original keys", "Changed peak key", "1:100:A:G", "1:200:C:T"}),
    ):
        for ext in ("svg", "pdf", "png"):
            assert f"{stem}.{ext}" in manifest["files"]
        # Check editable labels in the committed guide and the new render.
        for folder in (tmp_path, Path(__file__).parents[1] / "docs/images/regulatory"):
            root = ElementTree.parse(folder / f"{stem}.svg")
            assert required <= {node.text for node in root.findall(".//{*}text")}
    with pytest.raises(FileExistsError):
        run(tmp_path)
