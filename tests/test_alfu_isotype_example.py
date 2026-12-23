"""Check the exported synthetic ALFU example using hand-counted endpoints."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def test_alfu_isotype_example(tmp_path):
    script = Path(__file__).parents[1] / "examples" / "alfu_isotype_changes.py"
    out = tmp_path / "isotypes"
    subprocess.run([sys.executable, str(script), "--outdir", str(out)], cwd=tmp_path, check=True)
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["synthetic"] is True
    assert manifest["audit"]["rejected_cells_by_status"] == {"missing_light": 1}
    assert manifest["audit"]["no_class_switch_direction_inferred"]
    for filename, digest in manifest["files"].items():
        assert hashlib.sha256((out / filename).read_bytes()).hexdigest() == digest

    coverage = pd.read_csv(out / "coverage.tsv", sep="\t").set_index("visit")
    assert coverage.loc["heavy_only", "source_cells"] == 1
    assert coverage.loc["heavy_only", "assigned_cells"] == 0
    assert pd.isna(coverage.loc["heavy_only", "known_isotype_fraction"])
    assert pd.isna(coverage.loc["unavailable", "assigned_cells"])
    assert coverage.loc["followup", "known_isotype_fraction"] == 4 / 5

    composition = pd.read_csv(out / "composition.tsv", sep="\t")
    missing = composition.loc[composition.isotype_missing & composition.visit.eq("followup")]
    # One unknown among five cells, half the vote of one of two lineages.
    np.testing.assert_allclose(
        missing.set_index("counting_unit").fraction.loc[["cell", "lineage"]], [1 / 5, 1 / 4]
    )
    changes = pd.read_csv(out / "changes.tsv", sep="\t")
    igm = changes.query(
        "scope == 'all_assigned' and before == 'baseline' and after == 'followup' and isotype == 'IgM'"
    ).set_index("counting_unit")
    assert igm.shared_lineages.tolist() == [1, 1]
    fields = [
        "before_fraction",
        "after_fraction",
        "total_change",
        "remove_earlier_only",
        "within_shared",
        "add_later_only",
    ]
    np.testing.assert_allclose(
        igm.loc["cell", fields].to_numpy(float), [3 / 4, 1 / 5, -11 / 20, 1 / 4, -1 / 2, -3 / 10]
    )
    np.testing.assert_allclose(
        igm.loc["lineage", fields].to_numpy(float), [1 / 2, 1 / 4, -1 / 4, 1 / 2, -1 / 2, -1 / 4]
    )
