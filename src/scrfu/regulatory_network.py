"""Exact supplied variant-to-target associations, with separately bounded display."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Sequence
from copy import deepcopy
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from .regulatory import RegulatoryTriangulationResult, _rfu_reference_audit


@dataclass(frozen=True)
class RegulatoryNetworkResult:
    """Complete graph tables, separate display tables and selection provenance.

    Nodes are build-qualified variants, reference-qualified RFUs and source /
    release / context-qualified genes, peaks or traits. Edges are individual
    supplied association records. Full graph scope is the validated RFU input
    plus exact matched external records; unmatched external sources are not
    reconstructed from incomplete result fields. This is not a causal graph.
    """

    nodes: pd.DataFrame
    edges: pd.DataFrame
    display_nodes: pd.DataFrame
    display_edges: pd.DataFrame
    provenance: dict[str, Any]


def prepare_regulatory_network(
    result: RegulatoryTriangulationResult,
    *,
    rfu_labels: Sequence[str] | None = None,
    variant_keys: Sequence[str] | None = None,
    max_variants: int | None = 8,
    max_nodes: int = 60,
) -> RegulatoryNetworkResult:
    """Build only supplied variant-to-RFU/gene/peak/trait association edges.

    Use exact ordered matches only; reversed pairs are explicitly excluded.
    Complete graph tables precede all display filtering. Explicit RFU/key
    selection and lexicographic (build, ordered key) limits affect only display
    tables. A node overflow raises rather than dropping associations within a
    selected variant. No gene-to-peak, gene-to-RFU or mediation edge is invented.
    RFUs with unresolved variants remain isolated nodes in the complete table.
    """
    if not isinstance(result, RegulatoryTriangulationResult):
        raise TypeError("Expected RegulatoryTriangulationResult")
    if max_variants is not None and (
        isinstance(max_variants, bool) or not isinstance(max_variants, int) or max_variants < 1
    ):
        raise ValueError("max_variants must be a positive integer or None")
    if isinstance(max_nodes, bool) or not isinstance(max_nodes, int) or max_nodes < 1:
        raise ValueError("max_nodes must be a positive integer")
    reference = _rfu_reference_audit(result.harmonized_rfu_qtl, context="regulatory network")
    namespace = [reference["observed_reference_types"], reference["observed_reference_identities"]]
    node_map, edges = {}, []

    def node(kind, identity, label, build=None, key=None, source=None, release=None, context=None):
        encoded = json.dumps(identity, ensure_ascii=True, allow_nan=False)
        identifier = kind + ":" + hashlib.sha256(encoded.encode()).hexdigest()
        node_map[identifier] = {
            "node_id": identifier,
            "kind": kind,
            "identity_json": encoded,
            "label": label,
            "genome_build": build,
            "variant_key": key,
            "source": source,
            "release": release,
            "context": context,
        }
        return identifier

    def variant(build, key):
        return node("variant", [build, key], key, build=build, key=key)

    def edge(layer, row, target, matched=None):
        source_id = variant(row["genome_build"], row["variant_key"])
        edges.append(
            {
                "edge_id": f"{layer}:{row['record_id']}",
                "source": source_id,
                "target": target,
                "layer": layer,
                "record_id": row["record_id"],
                "genome_build": row["genome_build"],
                "variant_key": row["variant_key"],
                "source_name": row["source"],
                "release": row["release"],
                "context": row["context"],
                "beta": row["beta"],
                "odds_ratio": row["odds_ratio"],
                "pvalue": row["pvalue"],
                "pip": row["pip"],
                "effect_allele": row["effect_allele"],
                "matched_rfu_record_ids": json.dumps(
                    sorted(set(matched)) if matched is not None else []
                ),
                "relationship": "supplied_association",
            }
        )

    for row in result.harmonized_rfu_qtl.to_dict("records"):
        target = node("rfu", [namespace, row["rfu_label"]], row["rfu_label"])
        if pd.notna(row["variant_key"]):
            edge("rfu_qtl", row, target)
    exact = result.matched_evidence.loc[result.matched_evidence.shared_variant_exact]
    for (layer, _record), group in exact.groupby(
        ["evidence_layer", "evidence_record_id"], sort=True, observed=True
    ):
        pair = group.iloc[0]
        row = {
            name.removeprefix("evidence_"): value
            for name, value in pair.items()
            if name.startswith("evidence_")
        }
        kind = {"eqtl": "gene", "caqtl": "peak", "gwas": "trait"}[layer]
        identity = [
            None if pd.isna(value) else value
            for value in (row["source"], row["release"], row["context"], row[kind])
        ]
        target = node(
            kind,
            identity,
            row[kind],
            source=row["source"],
            release=row["release"],
            context=row["context"],
        )
        edge(layer, row, target, group.rfu_record_id)
    nodes = pd.DataFrame(
        node_map.values(),
        columns=[
            "node_id",
            "kind",
            "identity_json",
            "label",
            "genome_build",
            "variant_key",
            "source",
            "release",
            "context",
        ],
    )
    nodes = nodes.sort_values(["kind", "identity_json"], kind="stable").reset_index(drop=True)
    edge_columns = [
        "edge_id",
        "source",
        "target",
        "layer",
        "record_id",
        "genome_build",
        "variant_key",
        "source_name",
        "release",
        "context",
        "beta",
        "odds_ratio",
        "pvalue",
        "pip",
        "effect_allele",
        "matched_rfu_record_ids",
        "relationship",
    ]
    complete = (
        pd.DataFrame(edges, columns=edge_columns)
        .sort_values("edge_id", kind="stable")
        .reset_index(drop=True)
    )

    def selection(values, observed, name):
        if values is None:
            return set(observed)
        if isinstance(values, (str, bytes)) or any(not isinstance(value, str) for value in values):
            raise ValueError(f"{name} requires a sequence of canonical strings without conversion")
        values = set(values)
        if values - set(observed):
            raise ValueError(f"Unknown {name}: {sorted(values - set(observed))}")
        return values

    labels = selection(rfu_labels, nodes.loc[nodes.kind.eq("rfu"), "label"], "rfu_labels")
    requested_keys = selection(
        variant_keys, nodes.loc[nodes.kind.eq("variant"), "variant_key"], "variant_keys"
    )
    target_ids = set(nodes.loc[nodes.kind.eq("rfu") & nodes.label.isin(labels), "node_id"])
    eligible = complete.loc[
        complete.layer.eq("rfu_qtl")
        & complete.target.isin(target_ids)
        & complete.variant_key.isin(requested_keys)
    ]
    keys = sorted(set(zip(eligible.genome_build, eligible.variant_key, strict=True)))
    selected_keys = keys[:max_variants] if max_variants is not None else keys
    kept = set(selected_keys)
    display = complete.loc[
        [key in kept for key in zip(complete.genome_build, complete.variant_key, strict=True)]
    ].copy()
    display = display.loc[~display.layer.eq("rfu_qtl") | display.target.isin(target_ids)].copy()
    displayed_ids = set(display.source) | set(display.target)
    if rfu_labels is not None:
        isolated = target_ids - set(complete.target)
        displayed_ids |= isolated
    selected_nodes = nodes.loc[nodes.node_id.isin(displayed_ids)].copy()
    if len(selected_nodes) > max_nodes:
        raise ValueError(
            f"Selected associations require {len(selected_nodes)} nodes, exceeding max_nodes={max_nodes}; narrow RFUs/variants or explicitly raise the limit"
        )
    selected_nodes["x"] = selected_nodes.kind.map(
        {"rfu": 0.0, "variant": 1.0, "gene": 2.0, "peak": 2.0, "trait": 2.0}
    )
    selected_nodes["y"] = pd.Series(index=selected_nodes.index, dtype=float)
    for x in (0.0, 1.0, 2.0):
        index = selected_nodes.index[selected_nodes.x.eq(x)]
        selected_nodes.loc[index, "y"] = (
            np.linspace(0.95, 0.05, len(index)) if len(index) > 1 else 0.5
        )
    return RegulatoryNetworkResult(
        nodes,
        complete,
        selected_nodes.reset_index(drop=True),
        display.reset_index(drop=True),
        {
            "schema_version": 1,
            "method": "supplied_variant_target_associations",
            "reference_compatibility": reference,
            "complete_nodes": len(nodes),
            "complete_edges": len(complete),
            "displayed_nodes": len(selected_nodes),
            "displayed_edges": len(display),
            "input_matched_pairs": len(result.matched_evidence),
            "exact_matched_pairs": len(exact),
            "excluded_reversed_pairs": int(result.matched_evidence.alleles_reversed.sum()),
            "unresolved_rfu_records": int(result.harmonized_rfu_qtl.variant_key.isna().sum()),
            "eligible_variants": len(keys),
            "displayed_variants": len(selected_keys),
            "rfu_labels": None if rfu_labels is None else sorted(labels),
            "variant_keys": None if variant_keys is None else sorted(requested_keys),
            "max_variants": max_variants,
            "max_nodes": max_nodes,
            "selected_variant_identities": [list(key) for key in selected_keys],
            "selection": "explicit filters then lexicographic build and ordered key; whole association records retained",
            "graph_scope": "all RFU-QTL records plus exact-matched external records from the supplied result; unmatched external records not reconstructed",
            "node_unit": "distinct typed entity identifier; variants include build, RFUs include reference, targets include source/release/context",
            "edge_unit": "one supplied normalized association record; multiple RFU matches do not duplicate an external association",
            "triangulation": deepcopy(result.provenance),
            "interpretation": "association display only; no inferred gene-peak, gene-RFU or causal/colocalization/sequence edges",
        },
    )
