"""Shared checks for preselected, qualified single-cell RFU observations."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .tissue import _require_qualified


def _reject_boolean_ids(values: pd.Series, role: str) -> None:
    # True and 1 (or False and 0) collapse before validation in drop_duplicates.
    if isinstance(values.dtype, pd.CategoricalDtype):
        # Only observed categories contribute IDs. Mixed categories can include bools.
        values = pd.Series(values.unique(), dtype=object)
    if pd.api.types.is_bool_dtype(values) or (
        pd.api.types.is_object_dtype(values.dtype)
        and any(isinstance(x, (bool, np.bool_)) for x in values)
    ):
        raise ValueError(f"Boolean {role} identifiers are ambiguous.")


def _assignment_flags(obs: pd.DataFrame, rfu_col: str) -> list[str]:
    # Keep the comparison fingerprint column order stable across serialization.
    flags = [
        "pass_thr",
        "rfu_pass_threshold",
        "assignment_status",
        "reference_coverage_status",
        "is_primary",
        "chain",
        "threshold_pass",
    ]
    if rfu_col.endswith("_rfu_label"):
        prefix = rfu_col.removesuffix("_rfu_label")
        flags.extend([prefix + "_threshold_pass", prefix + "_assignment_status"])
    return [name for name in flags if name in obs]


def _check_flags(
    obs: pd.DataFrame,
    rfu_col: str,
    *,
    chain_col: str | None = "chain",
    qualification_col: str | None = None,
) -> list[str]:
    """Check all declared evidence and return the checked non-chain flags."""
    _require_qualified(obs)
    if chain_col is not None and chain_col in obs and not obs[chain_col].isin(["TRB"]).all():
        raise ValueError("Select one primary TRB chain per cell explicitly.")
    checks = [c for c in _assignment_flags(obs, rfu_col) if c != "chain"]
    if qualification_col is not None and qualification_col not in checks:
        checks.append(qualification_col)
    for name in checks:
        s = obs[name]
        if name == "reference_coverage_status" and not s.isin(["covered"]).all():
            raise ValueError("Filter to covered assignments first.")
        if (
            name.endswith("_assignment_status")
            and not s.isin(["qualified", "nearest_threshold_qualified"]).all()
        ):
            raise ValueError(f"Filter nonqualified assignments in {name}.")
        if (name.endswith("threshold_pass") or name in ("is_primary", qualification_col)) and (
            not pd.api.types.is_bool_dtype(s) or s.isna().any() or not s.astype(bool).all()
        ):
            raise ValueError(f"{name} must be true for every supplied cell.")
    return checks


def _check_native_reference(data: Any, reference: str) -> None:
    native = getattr(data, "uns", {}).get("scrfu", {})
    if isinstance(native, dict) and "reference_identity" in native:
        value = native["reference_identity"]
        if not isinstance(value, str) or value != reference:
            raise ValueError(
                "Observation reference conflicts with native scrfu reference_identity. "
                "Reconcile provenance and recompute the result."
            )
