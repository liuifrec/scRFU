"""Display tables drawn directly from validated regulatory overlap summaries."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass
from typing import Any

import pandas as pd

from .regulatory_summary import RegulatoryOverlapSummary


@dataclass(frozen=True)
class RegulatoryOverlapPlot:
    """Complete plotted counts/denominators and the original summary policy."""

    counts: pd.DataFrame
    provenance: dict[str, Any]


def prepare_regulatory_overlap_plot(
    summary: RegulatoryOverlapSummary,
    *,
    level: str = "variant",
    view: str = "exclusive",
) -> RegulatoryOverlapPlot:
    """Select existing counts; never reconstruct evidence from RFU unions.

    level is variant, variant_rfu, rfu or all. The all view stacks the three
    sets of rows in that order and stores a mapping of denominators by level.
    Each row retains its own denominator. The exclusive view partitions observed
    eQTL/caQTL support; RFUs distinguish both at the same variant from support
    only at different variants. Other views are overlapping marginals:
    marginal (observed records), high_pip (supplied thresholded PIP), or
    conditional (explicit Boolean source status). GWAS is a separate marginal.
    Unknown counts remain nullable and fractions keep complete denominators.
    """
    if not isinstance(summary, RegulatoryOverlapSummary):
        raise TypeError("Expected RegulatoryOverlapSummary")
    levels = ("variant", "variant_rfu", "rfu")
    if level != "all" and level not in levels:
        raise ValueError("level must be variant, variant_rfu, rfu or all")
    if view == "exclusive":
        categories = {
            "eqtl_only": "eQTL only",
            "caqtl_only": "caQTL only",
            "same_variant_eqtl_caqtl": "Both at same variant",
        }
        if level in ("rfu", "all"):
            categories["different_variants_only"] = "Both, different variants only"
        categories["neither_eqtl_caqtl"] = "Neither observed"
    elif view in {"marginal", "high_pip", "conditional"}:
        categories = {
            f"has_{layer}" if view == "marginal" else f"{layer}_{view}": name
            for layer, name in (("eqtl", "eQTL"), ("caqtl", "caQTL"), ("gwas", "GWAS"))
        }
    else:
        raise ValueError("view must be exclusive, marginal, high_pip or conditional")
    # No placeholder rows for inapplicable intersections. The RFU-only
    # category cannot be observed (even as zero) for a single variant.
    keys = [
        (metric, unit)
        for unit in (levels if level == "all" else (level,))
        for metric in categories
        if metric != "different_variants_only" or unit == "rfu"
    ]
    counts = summary.counts.set_index(["metric", "level"]).loc[keys].reset_index()
    counts["label"] = counts.metric.map(categories)
    counts["status"] = "observed_count"
    supplied = summary.provenance["layer_supplied"]
    for index, row in counts.iterrows():
        if pd.isna(row.n):
            layers = (
                ["eqtl", "caqtl"]
                if view == "exclusive"
                else [next(layer for layer in supplied if layer in row.metric)]
            )
            counts.at[index, "status"] = (
                "unsupplied_layer"
                if not all(supplied[layer] for layer in layers)
                else "unknown_conditional_metadata"
            )
    return RegulatoryOverlapPlot(
        counts,
        {
            "schema_version": 1,
            "method": "regulatory_overlap_display",
            "level": level,
            "view": view,
            "denominator": (
                dict(summary.provenance["denominators"])
                if level == "all"
                else summary.provenance["denominators"][level]
            ),
            "exclusive": view == "exclusive",
            "metrics": list(categories),
            "summary": deepcopy(summary.provenance),
            "interpretation": "Exclusive categories partition supplied eQTL/caQTL support; other views overlap. Unknown is not zero; neither observed is not a negative association test.",
        },
    )
