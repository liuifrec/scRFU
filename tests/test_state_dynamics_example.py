"""Executable synthetic export from the installed package outside its checkout."""

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def test_state_dynamics_example_exports_same_prepared_quantities(tmp_path):
    source = Path(__file__).parents[1] / "examples/single_cell_state_dynamics.py"
    out = tmp_path / "output"
    subprocess.run(
        [sys.executable, str(source), "--outdir", str(out)],
        cwd=tmp_path,
        env=dict(os.environ, MPLBACKEND="Agg"),
        check=True,
    )
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["synthetic"] is True
    score = pd.read_csv(out / "scores.tsv", sep="\t")
    components = ["earlier_only_component", "within_shared_component", "later_only_component"]
    np.testing.assert_allclose(score[components].sum(axis=1), [4, 4])
    members = pd.read_csv(out / "members.tsv", sep="\t")
    assert members.identity.map(json.loads).map(len).eq(4).all()
    assert set(members.history) == {"shared", "earlier_only", "later_only"}
    audit = json.loads((out / "audit.json").read_text())
    assert audit["observed_design"] == "caller-supplied observation design"
    assert audit["discarded_cells"] == 0
    for ext in ["pdf", "svg", "png"]:
        assert (out / f"synthetic_state_dynamics.{ext}").stat().st_size > 0
    assert "<text" in (out / "synthetic_state_dynamics.svg").read_text()
