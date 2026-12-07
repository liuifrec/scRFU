"""Preparation of aligned, descriptive genomic tracks from supplied evidence."""

from __future__ import annotations

import hashlib
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from ._version import __version__
from .regulatory import (
    _build,
    _chromosome,
    _deduplicate,
    _lookup_metadata,
    _ordered,
    _rfu_reference_audit,
    _signature,
    normalize_regulatory_variants,
)

_TARGETS = {"rfu_qtl": "rfu_label", "eqtl": "gene", "caqtl": "peak", "gwas": "trait"}
_MEASURES = {
    "neg_log10_pvalue": "pvalue",
    "beta": "beta",
    "pip": "pip",
    "odds_ratio": "odds_ratio",
    "supplied_neg_log10_pvalue": "neg_log10_pvalue",
}


@dataclass(frozen=True)
class RegulatoryLocusResult:
    """Selected canonical records, independent tracks, complete counts and audit.

    points retains raw measures and plot_value separately. Tracks separate
    layer, source, release, context and target; effects are never rescaled or
    oriented across outcomes. Unavailable and empty inputs remain explicit.
    """

    points: pd.DataFrame
    tracks: pd.DataFrame
    coverage: pd.DataFrame
    provenance: dict[str, Any]


def prepare_regulatory_locus(
    rfu_qtl: pd.DataFrame,
    *,
    genome_build: str,
    chromosome: str,
    start: int,
    end: int,
    eqtl: pd.DataFrame | None = None,
    caqtl: pd.DataFrame | None = None,
    gwas: pd.DataFrame | None = None,
    rfu_label: str | None = None,
    gene: str | None = None,
    peak: str | None = None,
    trait: str | None = None,
    source: str | None = None,
    context: str | None = None,
    reference_identity: Any = None,
    measure: str | Mapping[str, str] = "neg_log10_pvalue",
    zero_pvalue: str = "raise",
    pvalue_floor: float | None = None,
    input_metadata: Mapping[str, Mapping[str, Any]] | None = None,
) -> RegulatoryLocusResult:
    """Prepare a one-based inclusive locus without new statistical analyses.

    Canonical validation precedes declared build/locus/target/source/context
    filters. Reference compatibility is checked on included RFU records after
    an optional exact, type-preserving reference_identity selection. Legacy
    unannotated references remain unverified. Selected lookup audits propagate.

    measure is one name or an explicit layer-to-measure mapping. Other layers
    default to neg_log10_pvalue (computed from supplied pvalue). The explicit
    supplied_neg_log10_pvalue mode reads a saved neg_log10_pvalue column without
    reconstructing p-values; finite nonnegative values or missing are required.
    beta/odds_ratio remain on original outcome
    scales: compose separate track Axes, never a combined effect scale. PIP is
    supplied evidence, not a newly inferred probability or credible set.

    A zero p-value raises by default. zero_pvalue='floor' requires an explicit
    0 < pvalue_floor < 1; only zeros use that display floor, retain raw zero and
    are marked as censored in points. 'exclude' retains/audits them without
    drawing. Positive p-values are never clipped. No threshold is inferred.
    Exact shared highlights require identical ordered REF/ALT, build and locus
    across selected RFU and external records, irrespective of missing measures.
    """
    build, chrom = _build(genome_build), _chromosome(chromosome)
    if build is None or chrom is None:
        raise ValueError("An explicit genome build and chromosome are required")
    if (
        any(
            isinstance(x, (bool, np.bool_)) or not isinstance(x, (int, np.integer))
            for x in (start, end)
        )
        or not 1 <= start <= end <= 2**53
    ):
        raise ValueError("start/end must be one-based integers with 1 <= start <= end <= 2**53")
    if zero_pvalue not in {"raise", "floor", "exclude"}:
        raise ValueError("zero_pvalue must be 'raise', 'floor' or 'exclude'")
    if zero_pvalue == "floor":
        if (
            isinstance(pvalue_floor, bool)
            or pvalue_floor is None
            or not np.isfinite(pvalue_floor)
            or not 0 < pvalue_floor < 1
        ):
            raise ValueError("zero_pvalue='floor' requires finite 0 < pvalue_floor < 1")
    elif pvalue_floor is not None:
        raise ValueError("pvalue_floor is only meaningful with zero_pvalue='floor'")
    measures = dict(measure) if isinstance(measure, Mapping) else dict.fromkeys(_TARGETS, measure)
    if set(measures) - set(_TARGETS) or any(value not in _MEASURES for value in measures.values()):
        raise ValueError(
            "Measures must be neg_log10_pvalue, supplied_neg_log10_pvalue, beta, pip or odds_ratio for known layers"
        )
    if any(value == "odds_ratio" and layer != "gwas" for layer, value in measures.items()):
        raise ValueError("odds_ratio is supported only on a GWAS track")
    inputs = {"rfu_qtl": rfu_qtl, "eqtl": eqtl, "caqtl": caqtl, "gwas": gwas}
    metadata = dict(input_metadata or {})
    if set(metadata) - set(inputs):
        raise ValueError("input_metadata keys must be evidence layer names")
    target_filters = {"rfu_qtl": rfu_label, "eqtl": gene, "caqtl": peak, "gwas": trait}
    selected, audits, coverage = {}, {}, []
    reference = None
    for layer, table in inputs.items():
        meta = dict(metadata.get(layer, {}))
        lookup = _lookup_metadata(table, meta, layer)
        available = table is not None and (lookup is None or lookup["accessed_files"] > 0)
        normalized = normalize_regulatory_variants(
            table if table is not None else pd.DataFrame(),
            layer=layer,
            genome_build=build if table is None or "genome_build" not in table else None,
            source=meta.get("source"),
            release=meta.get("release"),
        )
        m = measures.get(layer, "neg_log10_pvalue")
        if m == "supplied_neg_log10_pvalue":
            if len(normalized) and "neg_log10_pvalue" not in normalized:
                raise ValueError(f"{layer}: supplied mode requires neg_log10_pvalue column")
            saved = normalized.get(
                "neg_log10_pvalue", pd.Series(index=normalized.index, dtype=float)
            )
            try:
                numeric = pd.to_numeric(saved, errors="raise").astype(float)
            except (ValueError, TypeError) as exc:
                raise ValueError(f"{layer}: neg_log10_pvalue must be numeric or missing") from exc
            if (
                saved.map(lambda v: isinstance(v, (bool, np.bool_))).any()
                or (numeric.notna() & (~np.isfinite(numeric) | numeric.lt(0))).any()
            ):
                raise ValueError(
                    f"{layer}: neg_log10_pvalue must be finite and nonnegative or missing"
                )
            normalized["neg_log10_pvalue"] = numeric
        unique, _ = _deduplicate(normalized, layer)
        valid_build = unique.genome_build.eq(build)
        resolved = unique.variant_key.notna()
        locus = (
            valid_build
            & resolved
            & unique.chromosome.eq(chrom)
            & unique.position.between(start, end)
        )
        keep = locus.copy()
        for column, value in (
            (_TARGETS[layer], target_filters[layer]),
            ("source", source),
            ("context", context),
        ):
            if value is not None:
                keep &= unique[column].eq(value)
        if layer == "rfu_qtl" and reference_identity is not None:
            if "reference_identity" not in unique:
                raise ValueError("Explicit reference_identity selection requires that column")
            requested = _rfu_reference_audit(
                pd.DataFrame({"reference_identity": [reference_identity]}), context="locus filter"
            )
            if requested["status"] != "verified":
                raise ValueError("Reference selection requires a nonmissing identifier")

            def same(value, expected=requested["observed_reference_identities"][0]):
                if isinstance(value, np.generic):
                    value = value.item()
                return type(value) is type(expected) and value == expected

            keep &= unique.reference_identity.map(same).fillna(False)
        included = unique.loc[keep].copy()
        if layer == "rfu_qtl":
            reference = _rfu_reference_audit(included, context="regulatory locus")
        m = measures.get(layer, "neg_log10_pvalue")
        raw = included[_MEASURES[m]]
        zero = raw.eq(0) if m == "neg_log10_pvalue" else pd.Series(False, index=included.index)
        if zero.any() and zero_pvalue == "raise":
            raise ValueError(
                f"{layer}: zero p-values require an explicit floor or exclude plotting policy"
            )
        included["plot_value"] = raw.astype(float)
        included["plot_status"] = np.where(raw.isna(), "missing_measure", "plotted")
        included["zero_p_censored"] = zero & (zero_pvalue == "floor")
        if m == "neg_log10_pvalue":
            display = raw.mask(zero, pvalue_floor if zero_pvalue == "floor" else np.nan)
            included["plot_value"] = -np.log10(display)
            if zero_pvalue == "exclude":
                included.loc[zero, "plot_status"] = "zero_pvalue_excluded"
        included["layer"] = layer
        included["measure"] = m
        selected[layer], audits[layer] = included, meta
        coverage.append(
            {
                "layer": layer,
                "supplied": available,
                "input_records": len(normalized),
                "duplicate_records": len(normalized) - len(unique),
                "unique_records": len(unique),
                "excluded_build": int((~valid_build).sum()),
                "unresolved_in_build": int((valid_build & ~resolved).sum()),
                "outside_locus": int((valid_build & resolved & ~locus).sum()),
                "excluded_filters": int((locus & ~keep).sum()),
                "selected_records": len(included),
                "plotted_records": int(included.plot_status.eq("plotted").sum()),
                "missing_measure": int(included.plot_status.eq("missing_measure").sum()),
                "zero_pvalue_excluded": int(included.plot_status.eq("zero_pvalue_excluded").sum()),
                "zero_pvalue_censored": int(included.zero_p_censored.sum()),
                "source_scope": "selective_lookup"
                if lookup is not None
                else "supplied_table"
                if available
                else "unavailable_or_unsupplied",
            }
        )
    rfu_keys = set(selected["rfu_qtl"].variant_key)
    external_keys = set().union(
        *(set(selected[layer].variant_key) for layer in ("eqtl", "caqtl", "gwas"))
    )
    tracks, points = [], []
    for layer, table in selected.items():
        scope = ["source", "release", "context", _TARGETS[layer]]
        table["shared_exact"] = table.variant_key.isin(
            external_keys if layer == "rfu_qtl" else rfu_keys
        )
        table["track_id"] = pd.Series(index=table.index, dtype=object)
        groups = table.groupby(scope, dropna=False, sort=True, observed=True)
        for key, group in groups:
            identity = {"layer": layer, **dict(zip(scope, key, strict=True))}
            track_id = hashlib.sha256(_signature(identity).encode()).hexdigest()
            table.loc[group.index, "track_id"] = track_id
            tracks.append(
                {
                    "track_id": track_id,
                    "layer": layer,
                    "target": key[-1],
                    "source": key[0],
                    "release": None if pd.isna(key[1]) else key[1],
                    "context": None if pd.isna(key[2]) else key[2],
                    "measure": measures.get(layer, "neg_log10_pvalue"),
                    "selected_records": len(group),
                    "plotted_records": int(group.plot_status.eq("plotted").sum()),
                    "status": "selected_records",
                }
            )
        if table.empty:
            tracks.append(
                {
                    "track_id": hashlib.sha256(layer.encode()).hexdigest(),
                    "layer": layer,
                    "target": target_filters[layer],
                    "source": source,
                    "release": None,
                    "context": context,
                    "measure": measures.get(layer, "neg_log10_pvalue"),
                    "selected_records": 0,
                    "plotted_records": 0,
                    "status": "no_selected_records"
                    if coverage[list(inputs).index(layer)]["supplied"]
                    else "unsupplied_or_unavailable",
                }
            )
        points.append(table)
    # Avoid dtype inference across heterogeneous optional metadata in empty layers.
    nonempty = [table for table in points if len(table)]
    combined = _ordered(pd.concat(nonempty, ignore_index=True)) if nonempty else points[0].copy()
    return RegulatoryLocusResult(
        combined,
        pd.DataFrame(tracks),
        pd.DataFrame(coverage),
        {
            "schema_version": 1,
            "scrfu_version": __version__,
            "method": "descriptive_regulatory_locus",
            "genome_build": build,
            "chromosome": chrom,
            "start": int(start),
            "end": int(end),
            "coordinate_system": "one-based inclusive",
            "reference_compatibility": reference,
            "filters": {
                "rfu_label": rfu_label,
                "gene": gene,
                "peak": peak,
                "trait": trait,
                "source": source,
                "context": context,
                "reference_identity": reference_identity,
            },
            "measure": {layer: measures.get(layer, "neg_log10_pvalue") for layer in inputs},
            "zero_pvalue": zero_pvalue,
            "pvalue_floor": pvalue_floor,
            "input_metadata": audits,
            "shared_definition": "exact ordered variant key in selected RFU and external records; not LD or colocalization",
            "effect_policy": "unmodified supplied outcome scales; separate track axes; no allele reorientation",
            "inference": "none; no significance, credible sets, LD or reference correspondence inferred",
        },
    )
