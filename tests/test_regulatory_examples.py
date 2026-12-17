from __future__ import annotations

import json

import pandas as pd
import pytest

import scrfu


def test_lookup_locus_integration_retains_coverage_limits(tmp_path):
    from examples.regulatory_local_files import synthetic_inputs

    tables = synthetic_inputs()
    path = tmp_path / "evidence.tsv"
    tables["eqtl"].to_csv(path, sep="\t", index=False)
    lookup = scrfu.tl.lookup_regulatory_evidence(
        [scrfu.tl.RegulatoryEvidenceSource(path, "eqtl", "tsv", "GRCh38", "synthetic", "ref-alt")],
        tables["rfu_qtl"],
    )
    kwargs = lookup.as_triangulation_inputs()
    kwargs.pop("allow_allele_reversal")
    locus = scrfu.tl.prepare_regulatory_locus(
        tables["rfu_qtl"],
        **kwargs,
        genome_build="GRCh38",
        chromosome="1",
        start=900,
        end=3500,
        rfu_label="mock_A",
        measure="beta",
    )
    assert locus.coverage.set_index("layer").loc["eqtl", "source_scope"] == "selective_lookup"
    assert locus.provenance["input_metadata"]["eqtl"]["regulatory_lookup"]["rows_scanned"] == 27
    assert locus.coverage.set_index("layer").loc["eqtl", "selected_records"] == 9


def test_complete_synthetic_export_matches_prepared_objects_and_manifest(tmp_path):
    pytest.importorskip("matplotlib")
    import hashlib

    from examples.regulatory_local_files import run

    lookup, overlap, locus, network = run(tmp_path)
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    for name, sha in manifest["files"].items():
        assert hashlib.sha256((tmp_path / name).read_bytes()).hexdigest() == sha
    assert manifest["synthetic"] and manifest["software_version"] == scrfu.__version__
    for name, expected in (
        ("overlap_counts", overlap.counts),
        ("locus_coverage", locus.coverage),
        ("network_edges", network.edges),
    ):
        exported = pd.read_csv(tmp_path / f"{name}.tsv", sep="\t")
        pd.testing.assert_frame_equal(exported, expected, check_dtype=False)
    coverage = pd.read_csv(tmp_path / "lookup_coverage.tsv", sep="\t")
    assert all(json.loads(value) == {} for value in coverage.column_map)
    assert len(pd.read_csv(tmp_path / "locus_points.tsv", sep="\t")) == len(locus.points)
    for stem in ("regulatory_locus", "regulatory_overlap", "regulatory_network"):
        for extension in ("pdf", "svg", "png"):
            assert (tmp_path / f"{stem}.{extension}").stat().st_size > 0
    with pytest.raises(FileExistsError):
        run(tmp_path)


def test_regulatory_notebook_is_output_free_and_uses_public_workflow():
    from pathlib import Path

    path = Path(__file__).parents[1] / "examples/regulatory_qtl.ipynb"
    notebook = json.loads(path.read_text())
    code = "\n".join(
        "".join(cell["source"]) for cell in notebook["cells"] if cell["cell_type"] == "code"
    )
    for cell in notebook["cells"]:
        if cell["cell_type"] == "code":
            assert cell["execution_count"] is None and cell["outputs"] == []
    for name in (
        "lookup_regulatory_evidence",
        "regulatory_triangulation",
        "regulatory_overlap_summary",
        "prepare_regulatory_locus",
        "prepare_regulatory_network",
    ):
        assert f"scrfu.tl.{name}" in code
    assert "sys.path" not in code and "/home/" not in code
