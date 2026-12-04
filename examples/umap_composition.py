"""Entirely synthetic color/composition review; no fitted biological UMAP.

Run this checkout script with a non-editable installed scRFU, from any directory:
python /path/to/scRFU/examples/umap_composition.py --outdir /tmp/umap-review
Add --point-cloud-cells 20000 to export an opt-in rasterized synthetic cloud.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
from importlib.metadata import distribution
from pathlib import Path

import numpy as np
import pandas as pd

import scrfu

SEED = 20261204


def synthetic_input(n: int = 72) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Invent coordinates, metadata and literal mock receptors in fixed cell order."""
    if n < 3:
        raise ValueError("Use at least three invented cells.")
    rng = np.random.default_rng(SEED)
    groups = np.arange(n) % 3
    centers = np.array([[-1.8, 0.6], [0, -0.5], [1.8, 0.6]])
    ids = pd.Index([f"invented_{i:05d}" for i in range(n)], name="cell_id")
    xy = pd.DataFrame(centers[groups] + rng.normal(0, 0.32, (n, 2)), index=ids, columns=["x", "y"])
    score = pd.array(np.linspace(-2, 4, n), dtype="Float64")
    score[::11] = pd.NA
    rows = pd.DataFrame(
        {
            "cell_id": ids,
            "chain": "TRB",
            "cdr3aa": ["C" + "A" * (3 + g + (i // 3) % 2) + "F" for i, g in enumerate(groups)],
            "v_call": [f"TRBV{g + 1}" for g in groups],
            "rfu_label": np.array(["mock_A", "mock_B", "mock_C"])[groups],
            "saved_score": score,
        }
    )
    return xy, rows


def _hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def render_comparison(outdir: Path, *, point_cloud_cells: int = 0) -> dict:
    """Export public-API figures plus synthetic inputs, settings and source hashes."""
    package = distribution("scrfu")
    installed = Path(scrfu.__file__).resolve()
    if not installed.is_relative_to(Path(package.locate_file("")).resolve()):
        raise RuntimeError(
            "Use a non-editable installed scRFU, without source PYTHONPATH injection."
        )
    if point_cloud_cells != 0 and point_cloud_cells < 3:
        raise ValueError("point_cloud_cells must be zero or at least three.")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outdir.mkdir(parents=True, exist_ok=False)
    xy, rows = synthetic_input()
    data = scrfu.tl.prepare_rfu_embedding(coordinates=xy, metadata=rows, cell_col="cell_id")
    subset = rows.loc[rows.rfu_label.ne("mock_A"), "cell_id"].iloc[:36].tolist()
    limits = {
        axis: [float(xy[axis].min() - 0.3), float(xy[axis].max() + 0.3)] for axis in ["x", "y"]
    }
    with plt.rc_context(
        {
            "font.size": 9,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "scrfu-synthetic-umap-comparison",
        }
    ):
        fig, grid = plt.subplots(2, 2, figsize=(12.5, 8), layout="constrained")
        axes = grid.ravel()
        cax = axes[3].inset_axes([1.03, 0, 0.045, 1])
        shared = dict(
            size=25, legend_loc="upper left", legend_bbox_to_anchor=(1.02, 1), legend_fontsize=8
        )
        scrfu.pl.rfu_umap(data, ax=axes[0], title="A  All 72 invented cells", **shared)
        scrfu.pl.rfu_umap(
            data,
            ax=axes[1],
            highlight=["mock_B"],
            highlight_size=30,
            title="B  Highlight mock_B; unchanged color",
            **shared,
        )
        scrfu.pl.rfu_umap(
            data,
            ax=axes[2],
            display_cells=subset,
            title="C  36 mock_B/C cells; same colors",
            **shared,
        )
        scrfu.pl.rfu_umap(
            data,
            ax=axes[3],
            color="saved_score",
            color_mode="continuous",
            cax=cax,
            colorbar_label="Invented saved score (arbitrary units)",
            size=25,
            legend_loc="lower right",
            legend_fontsize=8,
            title="D  Numeric values; gray = missing",
        )
        # Overlap opaque colorbar segments to avoid PDF/SVG viewer hairline seams.
        cax.collections[-1].set_edgecolor("face")
        for ax in axes:
            ax.set(
                xlim=limits["x"],
                ylim=limits["y"],
                xlabel="Invented coordinate 1",
                ylabel="Invented coordinate 2",
            )
        fig.suptitle(
            "Entirely synthetic: mock RFUs, saved scores and invented coordinates\nNo fitted biological UMAP; saved scores are not calibrated probabilities",
            fontsize=12,
        )
        for extension in ["pdf", "svg", "png"]:
            fig.savefig(outdir / f"synthetic_umap_comparison.{extension}", dpi=180)
        plt.close(fig)
        if point_cloud_cells:
            cloud_xy, cloud_rows = synthetic_input(point_cloud_cells)
            fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
            scrfu.pl.rfu_umap(
                coordinates=cloud_xy,
                metadata=cloud_rows,
                cell_col="cell_id",
                highlight=["mock_B"],
                rasterized=True,
                size=1.5,
                highlight_size=2,
                ax=ax,
                legend_loc="upper left",
                legend_bbox_to_anchor=(1.02, 1),
                title=f"{point_cloud_cells:,} invented cells — rasterized points",
            )
            ax.set(xlabel="Invented coordinate 1", ylabel="Invented coordinate 2")
            fig.suptitle("Synthetic point cloud; no subsampling or fitted embedding")
            for extension in ["pdf", "svg", "png"]:
                fig.savefig(outdir / f"synthetic_point_cloud.{extension}", dpi=180)
            plt.close(fig)
            cloud_xy.to_csv(outdir / "point_cloud_coordinates.tsv", sep="\t")
            cloud_rows.to_csv(outdir / "point_cloud_metadata.tsv", sep="\t", index=False)
    xy.to_csv(outdir / "coordinates.tsv", sep="\t")
    rows.to_csv(outdir / "metadata.tsv", sep="\t", index=False)
    direct = json.loads(package.read_text("direct_url.json") or "{}")
    manifest = {
        "synthetic": True,
        "embedding_fitted": False,
        "rfu_assignment_executed": False,
        "seed": SEED,
        "source_cells": len(rows),
        "display_cells_panel_C": subset,
        "rfu_counts": rows.rfu_label.value_counts().sort_index().to_dict(),
        "missing_scores": int(rows.saved_score.isna().sum()),
        "limits": limits,
        "category_order": "sorted full-input domain: mock_A, mock_B, mock_C",
        "continuous_limits": [float(rows.saved_score.min()), float(rows.saved_score.max())],
        "continuous_cmap": "cividis",
        "missing_color": "#8A8F98",
        "point_cloud_cells": point_cloud_cells,
        "point_cloud_rasterized": bool(point_cloud_cells),
        "software": {
            "scrfu": scrfu.__version__,
            "python": platform.python_version(),
            "matplotlib": matplotlib.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "installed_commit": direct.get("vcs_info", {}).get("commit_id", "unknown"),
            "plot_module_sha256": _hash(installed.parent / "_vdj_plots.py"),
            "example_sha256": _hash(Path(__file__)),
        },
        "files": {p.name: _hash(p) for p in sorted(outdir.iterdir()) if p.is_file()},
    }
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--point-cloud-cells", type=int, default=0)
    args = parser.parse_args()
    render_comparison(args.outdir, point_cloud_cells=args.point_cloud_cells)
