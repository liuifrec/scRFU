"""Compose two figures from saved summaries, using redistributable synthetic inputs.

This recipe draws supplied estimands; it does not compute longitudinal distances,
fit models or search for regulatory associations. Real source tables stay local.
Run from anywhere with a non-editable installed scRFU plotting extra.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
from importlib.metadata import distribution
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize

import scrfu


def _numeric(table, columns):
    result = table.loc[:, columns].apply(pd.to_numeric, errors="raise")
    if np.isinf(result.to_numpy(dtype=float)).any():
        raise ValueError("Infinite summary values are unsupported.")
    return result


def _heatmap(values, ax, *, label, norm, cax=None, decimals=0):
    # The DataFrame interface draws a supplied numeric matrix. Explicit axis
    # names retain its actual units; these rows need not be RFU identifiers.
    scrfu.pl.rfu_metric_heatmap(
        values.T,
        top_n=None,
        row_standardize=False,
        value_label=label,
        ax=ax,
        cax=cax,
        norm=norm,
        cmap="cividis",
    )
    ax.set_title("")
    ax.tick_params(axis="x", rotation=0, labelsize=8)
    ax.tick_params(axis="y", labelsize=8)
    image = ax.images[0]
    np.testing.assert_allclose(image.get_array().filled(np.nan), values, equal_nan=True)
    for (y, x), value in np.ndenumerate(values.to_numpy(dtype=float)):
        missing = np.isnan(value)
        ax.text(
            x,
            y,
            "NA" if missing else f"{value:.{decimals}f}",
            ha="center",
            va="center",
            fontsize=8,
            color="black" if missing or image.norm(value) > 0.55 else "white",
        )


def longitudinal_panel(pairs: pd.DataFrame, *, title: str):
    """Draw one row per saved donor pair; no donor pooling or distance calculation."""
    required = [
        "donor",
        "d_clone",
        "d_group",
        "aggregation_cancellation",
        "total_mass_before",
        "total_mass_after",
    ]
    if pairs.empty or pairs.donor.isna().any() or pairs.donor.duplicated().any():
        raise ValueError("Supply one saved pair per unique, nonmissing donor.")
    values = _numeric(pairs, required[1:])
    if (values < 0).any().any() or (values.iloc[:, :3] > 1).any().any():
        raise ValueError("Expected TV values in [0, 1] and nonnegative saved cell mass.")
    np.testing.assert_allclose(
        values.d_clone - values.d_group,
        values.aggregation_cancellation,
        atol=1e-12,
        rtol=0,
        equal_nan=True,
    )
    display = values.iloc[:, :3].copy()
    display.columns = ["Receptor TV", "RFU TV", "Within-pair difference"]
    display.columns.name = "Saved metric"

    def mass(value):
        return "unknown" if pd.isna(value) else f"{value:g}"

    display.index = pd.Index(
        [
            f"{donor}\n{mass(before)} → {mass(after)}"
            for donor, before, after in zip(
                pairs.donor, values.total_mass_before, values.total_mass_after, strict=True
            )
        ],
        name="Donor; qualified cells before → after",
    )
    with plt.rc_context({"font.size": 8}):
        fig, (ax, cax) = plt.subplots(
            1, 2, figsize=(7.1, 3.2), width_ratios=[1, 0.035], layout="constrained"
        )
        _heatmap(
            display.T,
            ax,
            label="Total variation / difference",
            norm=Normalize(0, 1),
            cax=cax,
            decimals=3,
        )
        ax.set_title(title, fontsize=10)
        fig.supxlabel(
            "Same qualified universe at both resolutions; NA is unavailable. No causal contrast.",
            fontsize=8,
        )
    return SimpleNamespace(figure=fig, tables={"pairs": pairs.copy(), "displayed_values": display})


def regulatory_panel(counts: pd.DataFrame, matrix: pd.DataFrame, *, title: str):
    """Display supplied conditional counts with rows keyed by the exact same variant.

    Caller must establish shared-variant evidence from approved source records.
    This recipe cannot establish colocalization or join variants through an RFU.
    """
    categories = ["conditional_eQTL", "conditional_caQTL", "same_variant_both"]
    if (
        counts.category.duplicated().any()
        or matrix.variant.isna().any()
        or matrix.variant.duplicated().any()
    ):
        raise ValueError("Evidence categories and exact variant identifiers must be unique.")
    summary = counts.set_index("category").loc[categories]
    numbers = _numeric(summary, ["variants", "denominator_variants"])
    records = _numeric(matrix, ["eqtl_records", "caqtl_records", "rfu_count"])
    if numbers.isna().any().any() or records.isna().any().any():
        raise ValueError("Counts must be explicit; unknown evidence is not zero support.")
    if (numbers < 0).any().any() or (records < 0).any().any():
        raise ValueError("Counts must be nonnegative.")
    if (numbers.variants > numbers.denominator_variants).any():
        raise ValueError("Variant count exceeds its saved denominator.")
    if (
        numbers.loc["same_variant_both", "variants"] != len(matrix)
        or (records.iloc[:, :2] < 1).any().any()
    ):
        raise ValueError("The same-variant matrix must match the supplied both-layer count.")
    if numbers.loc["same_variant_both", "variants"] > numbers.variants.iloc[:2].min():
        raise ValueError("Both-layer overlap cannot exceed either layer count.")
    support = numbers[["variants"]].copy()
    support.columns = pd.Index(["Unique variants"], name="Count unit")
    support.index = pd.Index(
        [
            f"{label}\n/{den:g} source variants"
            for label, den in zip(
                ["Conditional eQTL", "Conditional caQTL", "Same variant, both"],
                numbers.denominator_variants,
                strict=True,
            )
        ],
        name="Overlapping evidence sets",
    )
    targets = records.iloc[:, :2].copy()
    targets.index = pd.Index(matrix.variant, name="Exact source variant")
    targets.columns = pd.Index(["eQTL", "caQTL"], name="Conditional layer")
    rfus = records[["rfu_count"]].copy()
    rfus.index = targets.index
    rfus.columns = pd.Index(["RFUs"], name="Associated RFUs")
    with plt.rc_context({"font.size": 8}):
        fig = plt.figure(figsize=(7.1, 4.2), layout="constrained")
        grid = fig.add_gridspec(1, 3, width_ratios=[1, 1.5, 0.6])
        axes = [fig.add_subplot(grid[0, i]) for i in range(3)]
        # Separate scales retain the distinct count units.
        for ax, table, label in zip(
            axes,
            [support, targets, rfus],
            ["Variants", "Target/rank records", "RFUs per variant"],
            strict=True,
        ):
            _heatmap(table, ax, label=label, norm=Normalize(0, max(1, table.to_numpy().max())))
        axes[2].set_yticklabels([])
        axes[2].set_ylabel("")
        fig.suptitle(title, fontsize=10)
        fig.supxlabel(
            "Overlap sets are not additive. Same-variant association is not colocalization.\nRFUs may recur across variants; no effect-direction or functional inference.",
            fontsize=8,
        )
    return SimpleNamespace(figure=fig, tables={"counts": counts.copy(), "matrix": matrix.copy()})


def synthetic_tables():
    """Invented, deterministic summaries, not a biological analysis."""
    pairs = pd.DataFrame(
        {
            "donor": ["mock-A", "mock-B", "mock-C"],
            "d_clone": [0.7, 0.4, 0.8],
            "d_group": [0.5, 0.3, 0.6],
            "aggregation_cancellation": [0.2, 0.1, 0.2],
            "total_mass_before": [100, 120, 150],
            "total_mass_after": [90, 130, 140],
        }
    )
    counts = pd.DataFrame(
        {
            "category": ["conditional_eQTL", "conditional_caQTL", "same_variant_both"],
            "variants": [5, 7, 2],
            "denominator_variants": [50, 50, 50],
        }
    )
    matrix = pd.DataFrame(
        {
            "variant": ["mock-variant-A", "mock-variant-B"],
            "eqtl_records": [1, 2],
            "caqtl_records": [2, 1],
            "rfu_count": [3, 4],
        }
    )
    return pairs, counts, matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    installed_root = Path(distribution("scrfu").locate_file("")).resolve()
    if not Path(scrfu.__file__).resolve().is_relative_to(installed_root):
        raise RuntimeError("Use a non-editable installed package, without source-path injection.")
    args.outdir.mkdir(parents=True, exist_ok=False)
    pairs, counts, matrix = synthetic_tables()
    manifest = {
        "synthetic": True,
        "scrfu_version": scrfu.__version__,
        "python": platform.python_version(),
        "assignment_execution": "none",
        "reference_identity": "synthetic example; no RFU model",
        "artifacts": {},
    }
    for name, result in [
        ("longitudinal", longitudinal_panel(pairs, title="Synthetic paired summary")),
        ("regulatory", regulatory_panel(counts, matrix, title="Synthetic conditional evidence")),
    ]:
        with plt.rc_context({"pdf.fonttype": 42, "svg.fonttype": "none"}):
            for extension in ("pdf", "svg", "png"):
                result.figure.savefig(args.outdir / f"{name}.{extension}", dpi=300)
        plt.close(result.figure)
        for key, table in result.tables.items():
            table.to_csv(args.outdir / f"{name}_{key}.tsv", sep="\t", index=True)
    for file in sorted(args.outdir.iterdir()):
        manifest["artifacts"][file.name] = hashlib.sha256(file.read_bytes()).hexdigest()
    (args.outdir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
