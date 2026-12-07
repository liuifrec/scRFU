"""Descriptive exact-variant summaries of validated pairwise regulatory evidence."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from ._version import __version__
from .regulatory import RegulatoryTriangulationResult, _records, _rfu_reference_audit


@dataclass(frozen=True)
class RegulatoryOverlapSummary:
    """Unique-variant, variant–RFU and RFU tables, counts, coverage and provenance.

    Counts include explicit denominators and nullable fractions. Unknown or
    unsupplied evidence is not a negative association test. RFU unions across
    variants remain distinct from same-variant eQTL/caQTL support.
    """

    variants: pd.DataFrame
    variant_rfu: pd.DataFrame
    rfus: pd.DataFrame
    counts: pd.DataFrame
    coverage: pd.DataFrame
    provenance: dict[str, Any]


def regulatory_overlap_summary(
    result: RegulatoryTriangulationResult,
    *,
    include_reversed: bool = False,
    conditional_col: str | None = None,
) -> RegulatoryOverlapSummary:
    """Summarize supplied evidence at three explicitly different counting units.

    Use only exact ordered REF/ALT matches by default. include_reversed=True
    also admits reversals already present in result, without merging distinct
    ordered keys; exact/reversed pair counts remain separate. No rematching,
    significance filtering, liftover or colocalization is performed.

    conditional_col names an explicit external Boolean metadata column (before
    the ``evidence_`` prefix), e.g. 'independent' from the Matos adapter. No column
    is guessed and PIP never implies conditional association. Missing conditional
    metadata remains unknown unless positive support exists for that unit.
    Unsupplied layers are nullable, with supplied status and full input counts
    in coverage. Fractions at a zero denominator are undefined (NaN).
    """
    if not isinstance(result, RegulatoryTriangulationResult):
        raise TypeError("result must be a RegulatoryTriangulationResult")
    base, all_pairs = result.harmonized_rfu_qtl, result.matched_evidence
    reference = _rfu_reference_audit(base, context="regulatory overlap summary")
    pairs = all_pairs if include_reversed else all_pairs.loc[all_pairs.shared_variant_exact]
    conditional = f"evidence_{conditional_col}" if conditional_col is not None else None
    if conditional is not None:
        if conditional not in all_pairs:
            raise ValueError(f"No retained external metadata column {conditional_col!r}")
        if any(not isinstance(v, (bool, np.bool_)) for v in all_pairs[conditional].dropna()):
            raise ValueError("Conditional association metadata must be Boolean or missing")
    layers = ("eqtl", "caqtl", "gwas")
    supplied = {k: bool(result.provenance["inputs"][k]["supplied"]) for k in layers}
    scopes: dict[str, dict[tuple, dict]] = {"variant": {}, "variant_rfu": {}, "rfu": {}}

    def state():
        return {
            "records": set(),
            "evidence": set(),
            "exact_pairs": 0,
            "reversed_pairs": 0,
            **{
                k: False
                for layer in layers
                for k in (layer, f"{layer}_high_pip", f"{layer}_conditional")
            },
        }

    def keys(row):
        answer = [("rfu", (row["rfu_label"],))]
        if pd.notna(row["variant_key"]):
            variant = (row["genome_build"], row["variant_key"])
            answer.extend([("variant", variant), ("variant_rfu", (*variant, row["rfu_label"]))])
        return answer

    for row in _records(base):
        for scope, key in keys(row):
            scopes[scope].setdefault(key, state())["records"].add(row["record_id"])
    for pair in _records(pairs):
        layer = pair["evidence_layer"]
        for scope, key in keys(pair):
            item = scopes[scope][key]
            item["evidence"].add((layer, pair["evidence_record_id"]))
            item["exact_pairs" if pair["shared_variant_exact"] else "reversed_pairs"] += 1
            item[layer] = True
            item[f"{layer}_high_pip"] |= bool(pair["evidence_finemapped"])
            if conditional is not None:
                name, value = f"{layer}_conditional", pair[conditional]
                if pd.notna(value) and bool(value):
                    item[name] = True
                elif pd.isna(value) and item[name] is not True:
                    item[name] = None
    columns = {
        "variant": ["genome_build", "variant_key"],
        "variant_rfu": ["genome_build", "variant_key", "rfu_label"],
        "rfu": ["rfu_label"],
    }
    numeric = [
        "n_rfu_qtl_records",
        "n_evidence_records",
        "n_matched_pairs",
        "n_exact_pairs",
        "n_reversed_pairs",
    ]
    flags = [
        k for layer in layers for k in (f"has_{layer}", f"{layer}_high_pip", f"{layer}_conditional")
    ]
    tables = {}
    for scope, items in scopes.items():
        rows = []
        for key, item in sorted(items.items()):
            row = dict(zip(columns[scope], key, strict=True))
            row.update(
                n_rfu_qtl_records=len(item["records"]),
                n_evidence_records=len(item["evidence"]),
                n_matched_pairs=item["exact_pairs"] + item["reversed_pairs"],
                n_exact_pairs=item["exact_pairs"],
                n_reversed_pairs=item["reversed_pairs"],
            )
            for layer in layers:
                row[f"has_{layer}"] = item[layer] if supplied[layer] else pd.NA
                row[f"{layer}_high_pip"] = item[f"{layer}_high_pip"] if supplied[layer] else pd.NA
                row[f"{layer}_conditional"] = (
                    item[f"{layer}_conditional"]
                    if supplied[layer] and conditional is not None
                    else pd.NA
                )
            rows.append(row)
        table = pd.DataFrame(rows, columns=[*columns[scope], *numeric, *flags])
        table[numeric] = table[numeric].astype("int64")
        table[flags] = table[flags].astype("boolean")
        table["eqtl_only"] = table.has_eqtl & ~table.has_caqtl
        table["caqtl_only"] = table.has_caqtl & ~table.has_eqtl
        table["eqtl_caqtl_union"] = table.has_eqtl & table.has_caqtl
        table["neither_eqtl_caqtl"] = ~table.has_eqtl & ~table.has_caqtl
        tables[scope] = table
    for scope in ("variant", "variant_rfu"):
        tables[scope]["same_variant_eqtl_caqtl"] = tables[scope].eqtl_caqtl_union.copy()
    same = set(
        tables["variant_rfu"].loc[
            tables["variant_rfu"].same_variant_eqtl_caqtl.fillna(False), "rfu_label"
        ]
    )
    rfus = tables["rfu"]
    rfus["same_variant_eqtl_caqtl"] = pd.array(
        rfus.rfu_label.isin(same)
        if all(supplied[k] for k in ("eqtl", "caqtl"))
        else [pd.NA] * len(rfus),
        dtype="boolean",
    )
    rfus["different_variants_only"] = rfus.eqtl_caqtl_union & ~rfus.same_variant_eqtl_caqtl

    counts = []
    for scope, table in tables.items():
        metrics = [
            *flags,
            "eqtl_only",
            "caqtl_only",
            "eqtl_caqtl_union",
            "neither_eqtl_caqtl",
            "same_variant_eqtl_caqtl",
        ]
        if scope == "rfu":
            metrics.append("different_variants_only")
        for metric in metrics:
            # All joint categories require both supplied layers, even on empty inputs.
            needed = [k for k in layers if k in metric] if metric in flags else ["eqtl", "caqtl"]
            known = all(supplied[k] for k in needed) and not table[metric].isna().any()
            if metric.endswith("_conditional") and conditional is None:
                known = False
            n = int(table[metric].sum()) if known else pd.NA
            counts.append(
                {
                    "level": scope,
                    "metric": metric,
                    "n": n,
                    "denominator": len(table),
                    "fraction": n / len(table) if known and len(table) else np.nan,
                }
            )
    count_table = pd.DataFrame(counts)
    count_table["n"] = count_table.n.astype("Int64")
    coverage = []
    for layer, info in result.provenance["inputs"].items():
        ids = (
            pairs.rfu_record_id
            if layer == "rfu_qtl"
            else pairs.loc[pairs.evidence_layer.eq(layer), "evidence_record_id"]
        )
        unresolved = result.unmatched_variants.loc[
            result.unmatched_variants.layer.eq(layer)
            & result.unmatched_variants.reason.eq("unresolved_variant_identity")
        ]
        coverage.append(
            {
                "layer": layer,
                "supplied": info["supplied"],
                "input_rows": info["input_rows"],
                "unique_records": info["unique_rows"],
                "duplicate_rows": info["input_rows"] - info["unique_rows"],
                "included_matched_records": ids.nunique(),
                "not_included_records": info["unique_rows"] - ids.nunique(),
                "unresolved_unique_records": len(unresolved),
            }
        )
    provenance = {
        "schema_version": 1,
        "scrfu_version": __version__,
        "method": "descriptive_variant_regulatory_overlap",
        "include_reversed": include_reversed,
        "variant_identity": ["genome_build", "variant_key (ordered REF/ALT)"],
        "variant_rfu_identity": ["genome_build", "variant_key (ordered REF/ALT)", "rfu_label"],
        "rfu_reference": reference,
        "conditional_col": conditional_col,
        "pip_threshold": result.provenance["parameters"]["pip_threshold"],
        "input_matched_pairs": len(all_pairs),
        "included_matched_pairs": len(pairs),
        "included_exact_pairs": int(pairs.shared_variant_exact.sum()),
        "included_reversed_pairs": int(pairs.alleles_reversed.sum()),
        "excluded_reversed_pairs": int(all_pairs.alleles_reversed.sum())
        if not include_reversed
        else 0,
        "unresolved_rfu_records": int(base.variant_key.isna().sum()),
        "layer_supplied": supplied,
        "source_provenance": deepcopy(result.provenance),
        "denominators": {k: len(v) for k, v in tables.items()},
        "conditional_definition": "explicit supplied Boolean metadata; not inferred from PIP or pvalue",
        "absence_definition": "no observed evidence in supplied inputs; not a negative association test",
        "significance_filter": None,
        "formal_colocalization": False,
        "causal_inference": False,
    }
    return RegulatoryOverlapSummary(
        tables["variant"],
        tables["variant_rfu"],
        rfus,
        count_table,
        pd.DataFrame(coverage),
        provenance,
    )
