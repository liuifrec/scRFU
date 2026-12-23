"""Export an entirely synthetic example of recurrence and state accounting.

Run this script from an installed scRFU environment with the plotting extra.
The source checkout is needed for this script only, not for package imports.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

import scrfu


def synthetic_cells() -> pd.DataFrame:
    """Return invented identifiers and scores; no sequence model or real observations."""
    return pd.DataFrame(
        {
            "cell_id": ["b0", "b1", "a0", "a1"],
            "donor": "invented donor",
            "tissue": "invented tissue",
            "visit": ["before", "before", "after", "after"],
            "TRBV": "V1",
            "TRBJ": "J1",
            "cdr3_nt": ["identity A", "identity B", "identity A", "identity C"],
            "rfu": "RFU1",
            "reference_id": "synthetic fixed map",
            "chain": "TRB",
            "pass_thr": True,
            "state": ["low", "low", "high", "high"],
            "invented_score": [0.0, 2.0, 4.0, 6.0],
        }
    )


def run(outdir: Path) -> None:
    """Save plot-ready result tables, explicitly serialized identities and editable plots."""
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    outdir.mkdir(parents=True, exist_ok=False)
    cells = synthetic_cells()
    design = cells[["donor", "tissue", "visit"]].drop_duplicates()
    result = scrfu.tl.rfu_state_dynamics(
        cells,
        visit_order=["before", "after"],
        sample_metadata=design,
        score_cols=["invented_score"],
    )
    components = ["earlier_only_component", "within_shared_component", "later_only_component"]
    np.testing.assert_allclose(result.scores[components].sum(axis=1), result.scores.total_change)
    assert result.intervals.shared_identities.item() == 1
    assert result.intervals.earlier_only_identities.item() == 1
    assert result.intervals.later_only_identities.item() == 1
    assert result.scores.total_change.eq(4).all()
    cells.to_csv(outdir / "synthetic_cells.tsv", sep="\t", index=False)
    design.to_csv(outdir / "observed_design.tsv", sep="\t", index=False)
    for name in ["profiles", "intervals", "members", "states", "scores", "support"]:
        table = getattr(result, name).copy()
        if name == "members":
            table["identity"] = table.identity.map(lambda x: json.dumps(list(x)))
        table.to_csv(outdir / f"{name}.tsv", sep="\t", index=False)
    (outdir / "audit.json").write_text(json.dumps(result.audit, indent=2, allow_nan=False) + "\n")
    with mpl.rc_context(
        {"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none"}
    ):
        fig, axes = plt.subplots(1, 3, figsize=(10, 3), layout="constrained")
        members = result.intervals.iloc[0]
        axes[0].bar(
            ["Shared", "Earlier only", "Later only"],
            [
                members.shared_identities,
                members.earlier_only_identities,
                members.later_only_identities,
            ],
            color=["#0072B2", "#D55E00", "#009E73"],
        )
        axes[0].set(title="A  Exact identity history", ylabel="Observed identities", ylim=(0, 2))
        axes[0].tick_params(axis="x", labelsize=8)
        states = result.states.query("state == 'high'").set_index("visit")
        axes[1].plot(
            [0, 1],
            states.loc[["before", "after"], "cell_fraction"],
            marker="o",
            color="#0072B2",
            label="Cell weighted",
        )
        axes[1].plot(
            [0, 1],
            states.loc[["before", "after"], "identity_fraction"],
            marker="x",
            linestyle="--",
            color="#D55E00",
            label="Identity weighted",
        )
        axes[1].set(
            title="B  Supplied state fraction",
            xticks=[0, 1],
            xticklabels=["Before", "After"],
            ylabel="Fraction in invented high state",
            ylim=(-0.05, 1.05),
        )
        axes[1].legend(frameon=False, fontsize=8)
        score = result.scores.query("weighting == 'identity'").iloc[0]
        axes[2].bar(
            ["Earlier selection", "Within shared", "Later inclusion"],
            score[components].to_numpy(float),
            color=["#D55E00", "#0072B2", "#009E73"],
        )
        axes[2].axhline(0, color=".5", linewidth=0.6)
        axes[2].set(title="C  Equal-identity decomposition", ylabel="Invented score units")
        axes[2].tick_params(axis="x", rotation=20, labelsize=8)
        fig.suptitle("Synthetic recurrence and transcriptional-state demonstration")
        for ext in ["pdf", "svg", "png"]:
            fig.savefig(outdir / f"synthetic_state_dynamics.{ext}", dpi=300)
        plt.close(fig)
    manifest = {
        "synthetic": True,
        "scrfu": scrfu.__version__,
        "matplotlib": mpl.__version__,
        "identity": result.audit["identity_cols"],
        "expected_shared_earlier_later": [1, 1, 1],
        "expected_score_change": 4,
        "analysis": "descriptive synthetic example; no biological inference",
        "files": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(outdir.iterdir())
        },
    }
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    run(parser.parse_args().outdir)
