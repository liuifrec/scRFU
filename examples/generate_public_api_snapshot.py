"""Generate a machine-readable scRFU public API snapshot."""

from __future__ import annotations

import argparse
import importlib
import inspect
import json
from pathlib import Path

EXPERIMENTAL_TL = {
    "compare_rfu_assignments",
    "MultiscaleChangeResult",
    "multiscale_repertoire_change",
    "permute_fixed_groups",
    "ReceptorRecurrenceResult",
    "receptor_group_recurrence",
    "RFUStateComparisonResult",
    "RFUStateDynamicsBatch",
    "RFUStateDynamicsResult",
    "RFUStateDynamicsStream",
    "RFUStateSupportResult",
    "rfu_state_comparison",
    "rfu_state_dynamics",
    "rfu_state_dynamics_batches",
    "rfu_state_support",
    "RegulatoryOverlapSummary",
    "RegulatoryOverlapPlot",
    "prepare_regulatory_overlap_plot",
    "regulatory_overlap_summary",
    "RegulatoryEvidenceSource",
    "RegulatoryLookupResult",
    "lookup_regulatory_evidence",
    "RegulatoryLocusResult",
    "prepare_regulatory_locus",
    "RegulatoryNetworkResult",
    "prepare_regulatory_network",
    "RegulatoryEvidenceSchema",
    "RegulatoryTriangulationResult",
    "credible_set_overlap",
    "join_regulatory_summary",
    "normalize_regulatory_variants",
    "regulatory_evidence_schema",
    "regulatory_triangulation",
    "CohortHarmonizationResult",
    "ComparatorRepresentation",
    "FrozenRFUReference",
    "HeldOutValidationManifest",
    "LongitudinalCompartmentResult",
    "LongitudinalDesign",
    "LongitudinalDynamicsResult",
    "LongitudinalResamplingResult",
    "RFULongitudinalResult",
    "StabilityBenchmarkResult",
    "TransferCohortResult",
    "benchmark_representation_stability",
    "bootstrap_longitudinal_statistic",
    "create_heldout_validation_manifest",
    "deterministic_subsample",
    "donor_leave_one_out",
    "donor_retrieval",
    "harmonize_cohort_metadata",
    "list_comparators",
    "longitudinal_compartment_comparison",
    "longitudinal_similarity",
    "multinomial_abundance_resample",
    "permute_longitudinal_labels",
    "reference_coverage",
    "register_comparator",
    "repertoire_representation",
    "rfu_longitudinal_dynamics",
    "rfu_longitudinal_matrix",
    "shuffle_input_order",
    "summarize_longitudinal_similarity",
    "threshold_sensitivity",
    "transfer_cohort",
    "validate_frozen_reference",
    "validate_longitudinal_design",
}
COMPATIBILITY_TL = {"aggregate_rfu", "rfu_summary"}
# These registry entries describe the returned object, while the signature
# records the constructor's None annotation or the optional in-place return.
TL_RESULT_TYPES = {
    "EmbeddingPlotData": "EmbeddingPlotData",
    "LongitudinalPresenceResult": "LongitudinalPresenceResult",
    "MembershipResult": "MembershipResult",
    "ReceptorPlotData": "ReceptorPlotData",
    "ReceptorRecurrenceResult": "ReceptorRecurrenceResult",
    "SpectratypeResult": "SpectratypeResult",
    "VJUsageResult": "VJUsageResult",
    "rfu_state_comparison": "RFUStateComparisonResult",
}


def _result_type(obj: object) -> str | None:
    try:
        annotation = inspect.signature(obj).return_annotation
    except (TypeError, ValueError):
        return None
    if annotation is inspect.Signature.empty:
        return None
    return str(annotation)


def _entry(namespace: str, name: str, stability: str) -> dict[str, object]:
    module = importlib.import_module(namespace)
    obj = getattr(module, name)
    try:
        signature = str(inspect.signature(obj))
    except (TypeError, ValueError):
        signature = None
    result_type = TL_RESULT_TYPES.get(name) if namespace == "scrfu.tl" else None
    return {
        "namespace": namespace,
        "name": name,
        "signature": signature,
        "stability": stability,
        "result_type": result_type or _result_type(obj),
        "module": getattr(obj, "__module__", namespace),
        "has_docstring": bool(inspect.getdoc(obj)),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Defaults to docs/public_api_0.5.json for 0.5")
    parser.add_argument("--release-line", default="0.5")
    args = parser.parse_args()
    if args.output is None:
        if args.release_line != "0.5":
            parser.error("Supply --output for a different release line")
        args.output = Path("docs/public_api_0.5.json")
    entries: list[dict[str, object]] = []
    for namespace in ("scrfu.pp", "scrfu.adapters", "scrfu.io", "scrfu.tl", "scrfu.pl"):
        module = importlib.import_module(namespace)
        for name in sorted(module.__all__):
            obj = getattr(module, name)
            if namespace == "scrfu.adapters" and name == "ReceptorAdapter":
                continue
            if not (inspect.isfunction(obj) or inspect.isclass(obj)):
                continue
            stability = "stable"
            if namespace == "scrfu.tl" and name in EXPERIMENTAL_TL:
                stability = "experimental"
            elif namespace == "scrfu.tl" and name in COMPATIBILITY_TL:
                stability = "compatibility"
            elif namespace == "scrfu.pl" and (
                name.startswith("regulatory_") or name == "rfu_state_comparison"
            ):
                stability = "experimental"
            entries.append(_entry(namespace, name, stability))
    bcr = importlib.import_module("scrfu.bcr")
    for name in sorted(bcr.__all__):
        entries.append(_entry("scrfu.bcr", name, "experimental"))
    experimental = []
    if args.release_line == "0.5":
        experimental.extend(
            [
                "scrfu.alfu",
                "scrfu.alfu_isotype",
                "scrfu.alfu_recurrence",
                "scrfu.alfu_transfer",
                "scrfu.trajectory",
                "scrfu.tissue",
                "scrfu.phenotype",
            ]
        )
    for namespace in experimental:
        module = importlib.import_module(namespace)
        for name in sorted(getattr(module, "__all__", vars(module))):
            obj = getattr(module, name)
            if name.startswith("_") or not (inspect.isfunction(obj) or inspect.isclass(obj)):
                continue
            if not hasattr(module, "__all__") and obj.__module__ != namespace:
                continue
            entries.append(_entry(namespace, name, "experimental"))
    entries.extend(
        [
            _entry("scrfu.cli", "build_parser", "stable"),
            _entry("scrfu.cli", "entrypoint", "stable"),
            _entry("scrfu.cli", "main", "stable"),
            _entry("scrfu.doctor", "doctor_report", "stable"),
        ]
    )
    payload = {
        "schema_version": 1,
        "release_line": args.release_line,
        "removal_policy": "Stable entries may not be removed without an explicit API review.",
        "entries": sorted(entries, key=lambda item: (item["namespace"], item["name"])),
    }
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
