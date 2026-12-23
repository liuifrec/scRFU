"""Descriptive receptor recurrence under a single fixed grouping (experimental)."""

from __future__ import annotations

from dataclasses import dataclass
from numbers import Integral
from typing import Any, Literal

import numpy as np
import pandas as pd

from .multiscale import multiscale_repertoire_change


@dataclass(frozen=True)
class ReceptorRecurrenceResult:
    """Aggregate recurrence, group-level mass accounting, and declared provenance."""

    summary: dict[str, Any]
    groups: pd.DataFrame
    audit: dict[str, Any]


def receptor_group_recurrence(
    before: pd.Series,
    after: pd.Series,
    grouping: pd.Series,
    *,
    counting_unit: str,
    identity_definition: str,
    reference_identity: str,
    detection_threshold: int = 1,
    unmapped: Literal["error", "condition"] = "error",
) -> ReceptorRecurrenceResult:
    """Measure recurrence and observed constituent replacement without reassignment.

    Supply integer counts indexed by exact observed receptor identities and one
    fixed receptor-to-group map. Use tuples, not delimiter-joined keys, for
    compound identities. Counts are normalized within each observed endpoint;
    mapping exclusions condition both endpoints only with ``unmapped='condition'``.
    The threshold applies to group detection, not to receptor sharing or mass
    normalization. Shared receptors have positive counts at both endpoints.

    U is the detected group union, P the detected intersection, and H the
    recurrent groups with no shared observed receptor. H does not prove lineage
    replacement or loss of function. The three mass components (lost, shared,
    gained) sum to the normalized group change. Cancellation is the difference
    between group and exact-receptor overlap, independent of detection threshold.

    The reference identifier declares the namespace of the *single supplied map*.
    The caller must establish that both inputs use it. This function never maps
    labels between references or verifies publication-specific correspondence.
    Missing visits must not be passed as empty series. Explicitly observed empty
    samples have undefined normalized masses, even though counts remain defined.
    Inputs are not modified; no receptor-level output or resampling is produced.
    """
    for name, value in (
        ("counting_unit", counting_unit),
        ("identity_definition", identity_definition),
        ("reference_identity", reference_identity),
    ):
        if not isinstance(value, str) or not value.strip() or value != value.strip():
            raise ValueError(f"Declare a nonempty, trimmed {name}.")
    if reference_identity.lower() in {"unknown", "unverified", "none", "null", "na"}:
        raise ValueError(
            "Declare the fixed map's reference identity; do not invent correspondence."
        )
    if (
        isinstance(detection_threshold, bool)
        or not isinstance(detection_threshold, Integral)
        or detection_threshold < 1
    ):
        raise ValueError("detection_threshold must be a positive integer.")
    for value in (before, after):
        if not isinstance(value, pd.Series):
            raise TypeError(
                "Provide observed count Series; a missing visit is not an empty sample."
            )
        if (
            not pd.api.types.is_numeric_dtype(value.dtype)
            or pd.api.types.is_bool_dtype(value.dtype)
            or pd.api.types.is_complex_dtype(value.dtype)
            or value.isna().any()
        ):
            raise ValueError("Counts must be finite nonnegative integers, not missing or boolean.")
        array = value.to_numpy(dtype=float)
        if (
            not np.isfinite(array).all()
            or (array < 0).any()
            or (array % 1 != 0).any()
            or (array > 2**53 - 1).any()
            or sum(int(x) for x in array) > 2**53 - 1
        ):
            raise ValueError("Counts and totals must be nonnegative integers at most 2**53-1.")
    base = multiscale_repertoire_change(before, after, grouping, unmapped=unmapped)
    r = base.clone_changes
    out = base.group_changes.copy()
    shared = r.before.gt(0) & r.after.gt(0)
    for name, values in {
        "before_count": r.before,
        "after_count": r.after,
        "before_identities": r.before.gt(0).astype(int),
        "after_identities": r.after.gt(0).astype(int),
        "shared_identities": shared.astype(int),
    }.items():
        out[name] = values.groupby(r.group, sort=False, observed=True).sum().astype("int64")
    out["lost_identities"] = out.before_identities - out.shared_identities
    out["gained_identities"] = out.after_identities - out.shared_identities
    detected_before = out.before_count.ge(detection_threshold)
    detected_after = out.after_count.ge(detection_threshold)
    out["detected_union"] = detected_before | detected_after
    out["recurrent"] = detected_before & detected_after
    out["recurrent_without_shared"] = out.recurrent & out.shared_identities.eq(0)
    for name, values in {
        "lost_mass": -r.p_before.where(r.after.eq(0), 0.0),
        "shared_mass_change": r.delta.where(shared, 0.0),
        "gained_mass": r.p_after.where(r.before.eq(0), 0.0),
        "exact_overlap": pd.Series(np.minimum(r.p_before, r.p_after), index=r.index),
    }.items():
        out[name] = values.groupby(r.group, sort=False, observed=True).sum(min_count=1)
    out["group_overlap"] = np.minimum(out.p_before, out.p_after)
    out["cancellation"] = out.group_overlap - out.exact_overlap
    u, p, h = (
        int(out[k].sum()) for k in ["detected_union", "recurrent", "recurrent_without_shared"]
    )
    summary = dict(
        base.summary,
        U=u,
        P=p,
        H=h,
        P_U=p / u if u else np.nan,
        H_U=h / u if u else np.nan,
        H_P=h / p if p else np.nan,
    )
    mass_keys = ["exact_overlap", "group_overlap", "cancellation"]
    if base.summary["status"] == "valid":
        for key in mass_keys:
            summary[key] = float(out[key].sum())
        summary["extra_in_recurrent_shared"] = float(
            out.loc[out.recurrent & out.shared_identities.gt(0), "cancellation"].sum()
        )
        summary["overlap_in_recurrent_unshared"] = float(
            out.loc[out.recurrent_without_shared, "group_overlap"].sum()
        )
        summary["extra_outside_recurrence"] = float(out.loc[~out.recurrent, "cancellation"].sum())
        if not np.allclose(
            out.lost_mass + out.shared_mass_change + out.gained_mass, out.delta, atol=1e-12, rtol=0
        ):
            raise ArithmeticError("Constituent mass accounting did not close.")
    else:
        mass_keys += [
            "extra_in_recurrent_shared",
            "overlap_in_recurrent_unshared",
            "extra_outside_recurrence",
        ]
        summary.update({key: np.nan for key in mass_keys})
        out[
            [
                "lost_mass",
                "shared_mass_change",
                "gained_mass",
                "exact_overlap",
                "group_overlap",
                "cancellation",
            ]
        ] = np.nan
    audit = {
        "counting_unit": counting_unit,
        "identity_definition": identity_definition,
        "reference_identity": reference_identity,
        "reference_policy": "single_fixed_map_declared_by_caller",
        "cross_reference_correspondence": "not_established_by_this_function",
        "detection_threshold": int(detection_threshold),
        "normalization": "each_endpoint_mapped_total"
        if unmapped == "condition"
        else "each_endpoint_total",
        "unmapped_policy": unmapped,
        "excluded_mass_before": summary["total_mass_before"] - summary["mapped_mass_before"],
        "excluded_mass_after": summary["total_mass_after"] - summary["mapped_mass_after"],
    }
    return ReceptorRecurrenceResult(summary, out, audit)
