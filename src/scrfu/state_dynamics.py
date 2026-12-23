"""Descriptive single-cell RFU recurrence and state accounting (experimental)."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from ._state_validation import _check_flags, _check_native_reference, _reject_boolean_ids


@dataclass(frozen=True)
class RFUStateDynamicsResult:
    """Observed profiles, interval counts, members, states, scores, support and audit.

    The members table contains donor-specific receptor identities. Treat exports
    according to the permissions of the input, rather than as anonymous summaries.
    """

    profiles: pd.DataFrame
    intervals: pd.DataFrame
    members: pd.DataFrame
    states: pd.DataFrame
    scores: pd.DataFrame
    support: pd.DataFrame
    audit: dict[str, Any]


def _sort_key(value: Any) -> tuple[str, str]:
    return type(value).__name__, repr(value)


def _labels(values: pd.Series, role: str) -> None:
    if values.isna().any():
        raise ValueError(f"Missing {role}; select complete identities and annotations explicitly.")
    _reject_boolean_ids(values, role)
    for value in values.drop_duplicates():
        if not pd.api.types.is_scalar(value):
            raise ValueError(f"{role} must contain scalar identifiers.")
        try:
            hash(value)
        except TypeError as e:
            raise ValueError(f"{role} must contain hashable scalar identifiers.") from e
        if isinstance(value, str) and (not value or value.strip() != value):
            raise ValueError(f"Use nonempty, trimmed {role} identifiers.")
        if isinstance(value, (float, np.floating)) and not np.isfinite(value):
            raise ValueError(f"Non-finite {role} identifier.")


def _sequence(value: Sequence, role: str, minimum: int = 0) -> list:
    if isinstance(value, str) or not isinstance(value, Sequence) or len(value) < minimum:
        raise ValueError(f"{role} must be a sequence with at least {minimum} entries.")
    out = list(value)
    _labels(pd.Series(out, dtype=object), role)
    if len(set(out)) != len(out):
        raise ValueError(f"Duplicate {role} entries.")
    return out


def _reference(values: pd.Series, requested: str | None) -> str:
    _labels(values, "reference")
    observed = list(values.drop_duplicates())
    ref = requested if requested is not None else observed[0] if observed else None
    if (
        not isinstance(ref, str)
        or ref.strip() != ref
        or ref.lower() in {"", "unknown", "unverified", "none", "na", "null", "nan"}
        or any(value != ref for value in observed)
    ):
        raise ValueError("Require one complete, explicit matching reference identity.")
    return ref


def _mean(frame: pd.DataFrame, weighting: str) -> float:
    if frame.empty:
        return np.nan
    valid = frame.n.gt(0)
    if not valid.any():
        return np.nan
    if weighting == "cell":
        return float(frame.loc[valid, "total"].sum() / frame.loc[valid, "n"].sum())
    return float((frame.loc[valid, "total"] / frame.loc[valid, "n"]).mean())


@dataclass(frozen=True)
class RFUStateDynamicsBatch:
    """Disjoint whole-RFU tables; concatenate by table keys, never average fractions.

    The members table contains donor-specific receptor identities and requires
    the same permissions as the input. Global profiles belong to the stream.
    """

    rfus: tuple[str, ...]
    intervals: pd.DataFrame
    members: pd.DataFrame
    states: pd.DataFrame
    scores: pd.DataFrame
    support: pd.DataFrame


@dataclass(frozen=True)
class RFUStateDynamicsStream:
    """Complete profiles and audit, with a single-pass iterator of whole-RFU batches.

    All input validation and every batch row-bound check finish before this
    object is returned. Consume and release each batch to bound output memory;
    retaining batches retains their tables. No files are written automatically.
    """

    profiles: pd.DataFrame
    audit: dict[str, Any]
    batches: Iterator[RFUStateDynamicsBatch]


@dataclass(frozen=True)
class _PreparedStateDynamics:
    data: pd.DataFrame
    order: list
    scores: list
    observed: dict
    strata: list
    rfus: list
    states: list
    reference_id: str
    profiles: pd.DataFrame
    audit: dict[str, Any]


def _output_bound(prepared: _PreparedStateDynamics, rfus: Sequence[str], cells: int) -> int:
    profiles = len(prepared.strata) * len(prepared.order)
    intervals = len(prepared.strata) * (len(prepared.order) - 1) * len(rfus)
    return (
        profiles * (1 + len(rfus) * len(prepared.states))
        + intervals * (2 + 2 * len(prepared.scores))
        + 2 * cells
    )


def rfu_state_dynamics(
    data: Any,
    *,
    visit_order: Sequence,
    donor_col: str = "donor",
    tissue_col: str = "tissue",
    visit_col: str = "visit",
    cell_col: str | None = "cell_id",
    library_col: str | None = None,
    rfu_col: str = "rfu",
    identity_cols: Sequence[str] = ("TRBV", "TRBJ", "cdr3_nt"),
    state_col: str | None = "state",
    score_cols: Sequence[str] = (),
    reference_col: str = "reference_id",
    reference_id: str | None = None,
    sample_metadata: pd.DataFrame | None = None,
    chain_col: str | None = "chain",
    qualification_col: str | None = None,
    max_rows: int = 5_000_000,
) -> RFUStateDynamicsResult:
    """Separate RFU recurrence, receptor reobservation and transcriptional change.

    Supply already selected qualified primary TRB cells as a DataFrame or AnnData
    ``obs``. No expression matrix, assignment, clone caller or statistical model
    is accessed. Donor is automatically prepended to ``identity_cols``. The default
    uses literal V/J calls and nucleotide junction; it is not a paired-chain clone.
    Reused barcodes require an explicit library column or globally unique IDs.

    Comparisons use adjacent pairs in ``visit_order`` within each donor and tissue.
    ``sample_metadata`` declares observed donor/tissue/visit combinations before
    filtering. An optional boolean ``observed`` column can declare unavailable
    visits. Without metadata only profiles with input cells are known observed.
    No Cartesian product creates observations. Empty observed profiles have zero
    counts but undefined fractions; unavailable endpoints have missing counts.

    Score change is decomposed into all-before to shared-before, shared-before to
    shared-after, and shared-after to all-after. Components sum to total change
    under the same cell or equal-identity weights when shared scores are available.
    With no shared identity the components are undefined, even if the total change
    is measurable. Changes within shared receptors can include abundance shifts;
    they do not prove intrinsic transcriptional reprogramming or cell survival.

    Nullable scores exclude only those measurements and report their denominators.
    Infinite or nonnumeric scores fail. Reference checks verify one declared label
    namespace, not publication correspondence. Inputs remain unchanged.
    """
    prepared = _prepare_state_dynamics(
        data,
        visit_order=visit_order,
        donor_col=donor_col,
        tissue_col=tissue_col,
        visit_col=visit_col,
        cell_col=cell_col,
        library_col=library_col,
        rfu_col=rfu_col,
        identity_cols=identity_cols,
        state_col=state_col,
        score_cols=score_cols,
        reference_col=reference_col,
        reference_id=reference_id,
        sample_metadata=sample_metadata,
        chain_col=chain_col,
        qualification_col=qualification_col,
        max_rows=max_rows,
    )
    estimate = prepared.audit["conservative_output_bound"]
    if estimate > max_rows:
        raise ValueError(f"Conservative output bound {estimate} exceeds max_rows={max_rows}.")
    batch = _render_state_dynamics(prepared, prepared.rfus)
    return RFUStateDynamicsResult(
        prepared.profiles,
        batch.intervals,
        batch.members,
        batch.states,
        batch.scores,
        batch.support,
        prepared.audit,
    )


def rfu_state_dynamics_batches(
    data: Any,
    *,
    visit_order: Sequence,
    donor_col: str = "donor",
    tissue_col: str = "tissue",
    visit_col: str = "visit",
    cell_col: str | None = "cell_id",
    library_col: str | None = None,
    rfu_col: str = "rfu",
    identity_cols: Sequence[str] = ("TRBV", "TRBJ", "cdr3_nt"),
    state_col: str | None = "state",
    score_cols: Sequence[str] = (),
    reference_col: str = "reference_id",
    reference_id: str | None = None,
    sample_metadata: pd.DataFrame | None = None,
    chain_col: str | None = "chain",
    qualification_col: str | None = None,
    batch_size: int = 32,
    max_rows: int = 5_000_000,
) -> RFUStateDynamicsStream:
    """Prepare globally validated state dynamics in bounded whole-RFU batches.

    Input roles and scientific definitions match :func:`rfu_state_dynamics`.
    The complete input and design remain in memory; this bounds generated
    output, not input loading. ``batch_size`` limits the number of complete RFUs
    per batch. ``max_rows`` bounds each batch conservatively, including the one
    shared profiles table, and every batch is checked before returning. A single
    RFU that exceeds the bound fails; no identities or states are split or lost.

    Read ``stream.profiles`` once and iterate over ``stream.batches``. Each batch
    contains five disjoint RFU-specific tables with the complete global state
    categories and observation design. Concatenate each table by its documented
    keys if needed; fractions and donor support are already complete, so they
    must not be averaged across batches. Holding or concatenating all batches
    requires memory for the complete output. No files are written automatically.

    Cell keys, literal identity-to-RFU consistency, reference, selection flags,
    scores and observation design are validated globally before any result is
    returned. The iterator uses a normalized copy, so later input edits do not
    change the prepared stream. Its audit retains the full-input semantics and
    adds batch execution metadata. Members remain receptor-level information.
    """
    if isinstance(batch_size, bool) or not isinstance(batch_size, int) or batch_size < 1:
        raise ValueError("batch_size must be a positive integer.")
    prepared = _prepare_state_dynamics(
        data,
        visit_order=visit_order,
        donor_col=donor_col,
        tissue_col=tissue_col,
        visit_col=visit_col,
        cell_col=cell_col,
        library_col=library_col,
        rfu_col=rfu_col,
        identity_cols=identity_cols,
        state_col=state_col,
        score_cols=score_cols,
        reference_col=reference_col,
        reference_id=reference_id,
        sample_metadata=sample_metadata,
        chain_col=chain_col,
        qualification_col=qualification_col,
        max_rows=max_rows,
    )
    groups = tuple(
        tuple(prepared.rfus[i : i + batch_size]) for i in range(0, len(prepared.rfus), batch_size)
    )
    counts = prepared.data.groupby("rfu", observed=True, sort=False).size()
    bounds = [
        _output_bound(prepared, labels, int(counts.reindex(labels).sum())) for labels in groups
    ]
    largest = max(bounds, default=_output_bound(prepared, (), 0))
    if largest > max_rows:
        raise ValueError(
            f"Conservative batch output bound {largest} exceeds max_rows={max_rows}; "
            "reduce batch_size if multiple RFUs are present."
        )
    audit = dict(
        prepared.audit,
        execution="whole-RFU batches; complete input validated before iteration",
        batch_size=batch_size,
        batches=len(groups),
        max_batch_conservative_output_bound=largest,
        state_levels=list(prepared.states),
        profile_policy="computed once from the complete input and observation design",
    )
    batches = (_render_state_dynamics(prepared, labels) for labels in groups)
    return RFUStateDynamicsStream(prepared.profiles, audit, batches)


def _prepare_state_dynamics(
    data: Any,
    *,
    visit_order: Sequence,
    donor_col: str = "donor",
    tissue_col: str = "tissue",
    visit_col: str = "visit",
    cell_col: str | None = "cell_id",
    library_col: str | None = None,
    rfu_col: str = "rfu",
    identity_cols: Sequence[str] = ("TRBV", "TRBJ", "cdr3_nt"),
    state_col: str | None = "state",
    score_cols: Sequence[str] = (),
    reference_col: str = "reference_id",
    reference_id: str | None = None,
    sample_metadata: pd.DataFrame | None = None,
    chain_col: str | None = "chain",
    qualification_col: str | None = None,
    max_rows: int = 5_000_000,
) -> _PreparedStateDynamics:
    source = data if isinstance(data, pd.DataFrame) else getattr(data, "obs", None)
    if not isinstance(source, pd.DataFrame) or source.columns.has_duplicates:
        raise ValueError("Supply a DataFrame or .obs with unique column names.")
    if isinstance(max_rows, bool) or not isinstance(max_rows, int) or max_rows < 1:
        raise ValueError("max_rows must be a positive integer.")
    order = _sequence(visit_order, "visit_order", 2)
    identities = _sequence(identity_cols, "identity_cols", 1)
    scores = _sequence(score_cols, "score_cols")
    columns = [donor_col, tissue_col, visit_col, rfu_col, reference_col, *identities]
    columns += [
        x for x in [cell_col, library_col, state_col, chain_col, qualification_col] if x is not None
    ]
    columns += scores
    if any(not isinstance(x, str) or x not in source for x in columns) or len(set(columns)) != len(
        columns
    ):
        raise ValueError("Supply distinct existing columns for all input roles.")
    checks = _check_flags(source, rfu_col, chain_col=chain_col, qualification_col=qualification_col)
    for col in [
        donor_col,
        tissue_col,
        visit_col,
        rfu_col,
        *identities,
        *([state_col] if state_col else []),
    ]:
        _labels(source[col], col)
    for col in identities:
        if any(
            isinstance(x, str)
            and x.lower() in {"unknown", "unverified", "none", "null", "na", "nan"}
            for x in source[col].unique()
        ):
            raise ValueError(f"Missing or unknown identity component {col}.")
    if (
        any(not isinstance(x, str) for x in source[rfu_col])
        or not source[rfu_col].astype("string").str.fullmatch(r"RFU[1-9][0-9]*").all()
    ):
        raise ValueError("Use canonical RFU labels such as RFU12.")
    if not source[visit_col].isin(order).all():
        raise ValueError("All input visits must occur in visit_order.")
    cell_keys = pd.DataFrame(
        {"cell": source.index if cell_col is None else source[cell_col].to_numpy()}
    )
    _labels(cell_keys.cell, "cell")
    if library_col is not None:
        _labels(source[library_col], library_col)
        cell_keys["library"] = source[library_col].to_numpy()
    if cell_keys.duplicated().any():
        raise ValueError(
            "Duplicate cell key; declare libraries for reused barcodes and select one primary chain."
        )
    keys = [donor_col, tissue_col, visit_col]
    if sample_metadata is None:
        design = source[keys].drop_duplicates().copy()
        design["observed"] = True
        design_origin = (
            "profiles with selected input cells only; observed zeros require sample_metadata"
        )
    else:
        if (
            not isinstance(sample_metadata, pd.DataFrame)
            or sample_metadata.columns.has_duplicates
            or not set(keys).issubset(sample_metadata)
        ):
            raise ValueError("sample_metadata needs unique donor, tissue and visit columns.")
        design = sample_metadata[keys].copy()
        if "observed" in sample_metadata:
            flag = sample_metadata["observed"]
            if not pd.api.types.is_bool_dtype(flag) or flag.isna().any():
                raise ValueError("sample_metadata observed must contain complete boolean flags.")
            design["observed"] = flag.to_numpy(dtype=bool)
        else:
            design["observed"] = True
        design_origin = "caller-supplied observation design"
    for k in keys:
        _labels(design[k], k)
    if design.duplicated(keys).any() or not design[visit_col].isin(order).all():
        raise ValueError("Duplicate design profile or visit outside visit_order.")
    reference_values = source[reference_col]
    if sample_metadata is not None and reference_col in sample_metadata:
        reference_values = pd.concat(
            [reference_values, sample_metadata[reference_col]], ignore_index=True
        )
    ref = _reference(reference_values, reference_id)
    _check_native_reference(data, ref)
    design.columns = ["donor", "tissue", "visit", "observed"]
    d = source[[donor_col, tissue_col, visit_col, rfu_col]].reset_index(drop=True).copy()
    d.columns = ["donor", "tissue", "visit", "rfu"]
    literal = list(source[identities].itertuples(index=False, name=None))
    # Global fixed-map consistency is stricter than the donor-specific observation key.
    calls = pd.DataFrame({"key": literal, "rfu": d.rfu})
    if not calls.empty and calls.groupby("key", sort=False).rfu.nunique().gt(1).any():
        raise ValueError("One exact receptor identity has discordant RFU labels in this reference.")
    d["identity"] = [(donor, *key) for donor, key in zip(d.donor, literal, strict=True)]
    if state_col is not None:
        d["state"] = source[state_col].to_numpy()
    for i, col in enumerate(scores):
        values = source[col]
        if (
            not pd.api.types.is_numeric_dtype(values)
            or pd.api.types.is_bool_dtype(values)
            or pd.api.types.is_complex_dtype(values)
        ):
            raise ValueError(f"{col} must be numeric or nullable numeric.")
        x = values.to_numpy(dtype=float, na_value=np.nan)
        if np.isinf(x).any():
            raise ValueError(f"Infinite score in {col}.")
        d[f"score_{i}"] = x
    observed = {tuple(row[:3]): bool(row[3]) for row in design.itertuples(index=False, name=None)}
    for row in d[["donor", "tissue", "visit"]].drop_duplicates().itertuples(index=False, name=None):
        if not observed.get(tuple(row), False):
            raise ValueError("Input cells occur in an undeclared or unavailable profile.")
    strata = sorted(
        set(design[["donor", "tissue"]].itertuples(index=False, name=None)),
        key=lambda x: tuple(map(_sort_key, x)),
    )
    rfus = sorted(d.rfu.unique(), key=_sort_key)
    states = sorted(d.state.unique(), key=_sort_key) if state_col is not None else []
    intervals_n = len(strata) * (len(order) - 1) * len(rfus)
    estimate = (
        len(strata) * len(order) * (1 + len(rfus) * len(states))
        + intervals_n * (2 + 2 * len(scores))
        + 2 * len(d)
    )
    grouped_profiles = {
        tuple(k): (len(x), x.identity.nunique())
        for k, x in d.groupby(["donor", "tissue", "visit"], sort=False, observed=True)
    }
    profile_rows = []
    for donor, tissue in strata:
        for visit in order:
            obs = observed.get((donor, tissue, visit), False)
            cells, identity_count = grouped_profiles.get((donor, tissue, visit), (0, 0))
            profile_rows.append(
                dict(
                    reference_id=ref,
                    donor=donor,
                    tissue=tissue,
                    visit=visit,
                    observed=obs,
                    cells=cells if obs else np.nan,
                    identities=identity_count if obs else np.nan,
                )
            )
    profiles = pd.DataFrame(
        profile_rows,
        columns=["reference_id", "donor", "tissue", "visit", "observed", "cells", "identities"],
    )
    audit = dict(
        reference_id=ref,
        reference_status="single_declared_namespace",
        identity_cols=[donor_col, *identities],
        cell_key_cols=[x for x in [library_col, cell_col or "<obs index>"] if x is not None],
        visit_order=order,
        interval_policy="adjacent declared visits only; no any-earlier history",
        observed_design=design_origin,
        input_cells=len(source),
        discarded_cells=0,
        filtering="caller-selected qualified primary TRB; no implicit filtering",
        qualification_checks=checks,
        qualification_status="verified supplied flags"
        if checks
        else "caller-declared; no status flags supplied",
        chain_policy="TRB column verified"
        if chain_col
        else "caller-declared primary TRB; no chain column checked",
        rfu_domain="all RFUs observed anywhere in supplied selected input; no RFU refit",
        score_missingness={name: int(source[name].isna().sum()) for name in scores},
        state_col=state_col,
        score_cols=scores,
        weights=["cell", "equal donor-specific identity within endpoint RFU"],
        dominant_identity="largest endpoint cell count; ties resolved by literal typed identity ordering; remove from all states",
        decomposition="conditional shared-identity telescope; undefined without a measured shared anchor",
        inference="none; descriptive accounting only",
        max_rows=max_rows,
        conservative_output_bound=estimate,
    )
    return _PreparedStateDynamics(
        d,
        order,
        scores,
        observed,
        strata,
        rfus,
        states,
        ref,
        profiles,
        audit,
    )


def _render_state_dynamics(
    prepared: _PreparedStateDynamics,
    rfus: Sequence[str],
) -> RFUStateDynamicsBatch:
    d = prepared.data.loc[prepared.data.rfu.isin(rfus)]
    order, scores = prepared.order, prepared.scores
    observed, strata, states = prepared.observed, prepared.strata, prepared.states
    ref = prepared.reference_id
    grouped = {
        tuple(k): x
        for k, x in d.groupby(["donor", "tissue", "visit", "rfu"], sort=False, observed=True)
    }
    empty = d.iloc[:0]
    empty_sizes = pd.Series([], index=pd.Index([], dtype=object), dtype="int64")
    empty_scores = pd.DataFrame({"total": pd.Series(dtype=float), "n": pd.Series(dtype="int64")})
    empty_endpoints = {
        obs: dict(
            sizes=empty_sizes,
            top=None,
            observed=obs,
            top_cells=0,
            top_ties=0,
            score_frames=[empty_scores] * len(scores),
        )
        for obs in [False, True]
    }
    empty_state_values = {
        obs: dict(
            observed=obs,
            total_cells=0 if obs else np.nan,
            total_identities=0 if obs else np.nan,
            state_cells=0 if obs else np.nan,
            state_identities=0 if obs else np.nan,
            cell_fraction=np.nan,
            identity_fraction=np.nan,
            top_identity_cells=0 if obs else np.nan,
            top_identity_ties=0 if obs else np.nan,
            cell_fraction_without_top=np.nan,
            identity_fraction_without_top=np.nan,
        )
        for obs in [False, True]
    }
    endpoints = {}
    state_rows = []
    for donor, tissue in strata:
        for visit in order:
            obs = observed.get((donor, tissue, visit), False)
            for rfu in rfus:
                part = grouped.get((donor, tissue, visit, rfu), empty)
                if part.empty:
                    endpoints[(donor, tissue, visit, rfu)] = empty_endpoints[obs]
                    state_rows.extend(
                        dict(
                            donor=donor,
                            tissue=tissue,
                            visit=visit,
                            rfu=rfu,
                            state=state,
                            **empty_state_values[obs],
                        )
                        for state in states
                    )
                    continue
                sizes = part.groupby("identity", sort=False).size() if len(part) else empty_sizes
                top = (
                    sorted(sizes.index[sizes.eq(sizes.max())], key=_sort_key)[0]
                    if len(sizes)
                    else None
                )
                endpoint = dict(
                    score_frames=[
                        part.groupby("identity", sort=False)[f"score_{i}"].agg(
                            total="sum", n="count"
                        )
                        if len(part)
                        else empty_scores
                        for i in range(len(scores))
                    ],
                    sizes=sizes,
                    top=top,
                    observed=obs,
                    top_cells=int(sizes.max()) if len(sizes) else 0,
                    top_ties=int(sizes.eq(sizes.max()).sum()) if len(sizes) else 0,
                )
                endpoints[(donor, tissue, visit, rfu)] = endpoint
                by_state = (
                    {
                        state: rows.groupby("identity", sort=False)
                        .size()
                        .reindex(sizes.index, fill_value=0)
                        for state, rows in part.groupby("state", sort=False, observed=True)
                    }
                    if states and len(part)
                    else {}
                )
                zero_counts = pd.Series(0, index=sizes.index, dtype="int64")
                for state in states:
                    counts = by_state.get(state, zero_counts)
                    other = sizes.index != top
                    remaining = sizes.loc[other] if len(sizes) else empty_sizes
                    numerator = int(counts.sum()) if len(sizes) else 0
                    state_rows.append(
                        dict(
                            donor=donor,
                            tissue=tissue,
                            visit=visit,
                            rfu=rfu,
                            state=state,
                            observed=obs,
                            total_cells=len(part) if obs else np.nan,
                            total_identities=len(sizes) if obs else np.nan,
                            state_cells=numerator if obs else np.nan,
                            state_identities=(int(counts.gt(0).sum()) if len(sizes) else 0)
                            if obs
                            else np.nan,
                            cell_fraction=numerator / len(part) if len(part) else np.nan,
                            identity_fraction=float((counts / sizes).mean())
                            if len(sizes)
                            else np.nan,
                            top_identity_cells=endpoint["top_cells"] if obs else np.nan,
                            top_identity_ties=endpoint["top_ties"] if obs else np.nan,
                            cell_fraction_without_top=float(
                                counts.loc[other].sum() / remaining.sum()
                            )
                            if len(remaining)
                            else np.nan,
                            identity_fraction_without_top=float(
                                (counts.loc[other] / remaining).mean()
                            )
                            if len(remaining)
                            else np.nan,
                        )
                    )
    interval_rows = []
    member_rows = []
    score_rows = []
    for donor, tissue in strata:
        for first, last in zip(order[:-1], order[1:], strict=True):
            for rfu in rfus:
                a, b = (endpoints[(donor, tissue, visit, rfu)] for visit in (first, last))
                ka, kb = set(a["sizes"].index), set(b["sizes"].index)
                shared = ka & kb
                valid = a["observed"] and b["observed"]
                meta = dict(
                    donor=donor, tissue=tissue, visit_before=first, visit_after=last, rfu=rfu
                )
                row = dict(meta, observed_before=a["observed"], observed_after=b["observed"])
                for side, x in [("before", a), ("after", b)]:
                    n = int(x["sizes"].sum()) if len(x["sizes"]) else 0
                    row.update(
                        {
                            f"{side}_cells": n if x["observed"] else np.nan,
                            f"{side}_identities": len(x["sizes"]) if x["observed"] else np.nan,
                            f"{side}_top_identity_cells": x["top_cells"]
                            if x["observed"]
                            else np.nan,
                            f"{side}_top_identity_ties": x["top_ties"] if x["observed"] else np.nan,
                            f"{side}_top_identity_fraction": x["top_cells"] / n if n else np.nan,
                        }
                    )
                row.update(
                    shared_identities=len(shared) if valid else np.nan,
                    earlier_only_identities=len(ka - kb) if valid else np.nan,
                    later_only_identities=len(kb - ka) if valid else np.nan,
                    recurrent=bool(ka and kb) if valid else pd.NA,
                    recurring_without_shared=bool(ka and kb and not shared) if valid else pd.NA,
                    shared_and_later_only=bool(shared and kb - ka) if valid else pd.NA,
                    reobserved_cell_fraction_after=float(
                        b["sizes"].loc[b["sizes"].index.isin(shared)].sum() / b["sizes"].sum()
                    )
                    if valid and kb
                    else np.nan,
                    reobserved_identity_fraction_after=len(shared) / len(kb)
                    if valid and kb
                    else np.nan,
                    status="observed_pair" if valid else "unavailable_endpoint",
                )
                interval_rows.append(row)
                for identity in sorted(ka | kb, key=_sort_key):
                    member_rows.append(
                        dict(
                            meta,
                            identity=identity,
                            before_cells=int(a["sizes"].get(identity, 0))
                            if a["observed"]
                            else np.nan,
                            after_cells=int(b["sizes"].get(identity, 0))
                            if b["observed"]
                            else np.nan,
                            history=(
                                "shared"
                                if identity in shared
                                else "earlier_only"
                                if identity in ka
                                else "later_only"
                            )
                            if valid
                            else "unavailable",
                        )
                    )
                for i, name in enumerate(scores):
                    frame_a, frame_b = a["score_frames"][i], b["score_frames"][i]
                    for weighting in ["cell", "identity"]:
                        if frame_a.empty and frame_b.empty:
                            score_rows.append(
                                dict(
                                    meta,
                                    score=name,
                                    weighting=weighting,
                                    before_mean=np.nan,
                                    after_mean=np.nan,
                                    before_measured_cells=0 if a["observed"] else np.nan,
                                    after_measured_cells=0 if b["observed"] else np.nan,
                                    before_measured_identities=0 if a["observed"] else np.nan,
                                    after_measured_identities=0 if b["observed"] else np.nan,
                                    shared_before_mean=np.nan,
                                    shared_after_mean=np.nan,
                                    earlier_only_component=np.nan,
                                    within_shared_component=np.nan,
                                    later_only_component=np.nan,
                                    total_change=np.nan,
                                    before_mean_without_top=np.nan,
                                    after_mean_without_top=np.nan,
                                    status="no_shared_identity"
                                    if valid
                                    else "unavailable_endpoint",
                                )
                            )
                            continue
                        start, end = _mean(frame_a, weighting), _mean(frame_b, weighting)
                        sa, sb = (
                            (
                                _mean(frame_a.loc[frame_a.index.isin(shared)], weighting),
                                _mean(frame_b.loc[frame_b.index.isin(shared)], weighting),
                            )
                            if shared
                            else (np.nan, np.nan)
                        )
                        anchor = valid and bool(shared) and np.isfinite([start, end, sa, sb]).all()
                        score_rows.append(
                            dict(
                                meta,
                                score=name,
                                weighting=weighting,
                                before_mean=start,
                                after_mean=end,
                                before_measured_cells=(int(frame_a.n.sum()) if len(frame_a) else 0)
                                if a["observed"]
                                else np.nan,
                                after_measured_cells=(int(frame_b.n.sum()) if len(frame_b) else 0)
                                if b["observed"]
                                else np.nan,
                                before_measured_identities=(
                                    int(frame_a.n.gt(0).sum()) if len(frame_a) else 0
                                )
                                if a["observed"]
                                else np.nan,
                                after_measured_identities=(
                                    int(frame_b.n.gt(0).sum()) if len(frame_b) else 0
                                )
                                if b["observed"]
                                else np.nan,
                                shared_before_mean=sa if valid else np.nan,
                                shared_after_mean=sb if valid else np.nan,
                                earlier_only_component=sa - start if anchor else np.nan,
                                within_shared_component=sb - sa if anchor else np.nan,
                                later_only_component=end - sb if anchor else np.nan,
                                total_change=end - start if valid else np.nan,
                                before_mean_without_top=_mean(
                                    frame_a.loc[frame_a.index != a["top"]], weighting
                                )
                                if len(frame_a)
                                else np.nan,
                                after_mean_without_top=_mean(
                                    frame_b.loc[frame_b.index != b["top"]], weighting
                                )
                                if len(frame_b)
                                else np.nan,
                                status="decomposed"
                                if anchor
                                else "unavailable_endpoint"
                                if not valid
                                else "no_shared_identity"
                                if not shared
                                else "insufficient_score_coverage",
                            )
                        )
    meta_columns = ["donor", "tissue", "visit_before", "visit_after", "rfu"]
    interval_columns = [*meta_columns, "observed_before", "observed_after"]
    interval_columns += [
        f"{side}_{name}"
        for side in ["before", "after"]
        for name in [
            "cells",
            "identities",
            "top_identity_cells",
            "top_identity_ties",
            "top_identity_fraction",
        ]
    ]
    interval_columns += [
        "shared_identities",
        "earlier_only_identities",
        "later_only_identities",
        "recurrent",
        "recurring_without_shared",
        "shared_and_later_only",
        "reobserved_cell_fraction_after",
        "reobserved_identity_fraction_after",
        "status",
    ]
    column_sets = [
        interval_columns,
        [*meta_columns, "identity", "before_cells", "after_cells", "history"],
        [
            "donor",
            "tissue",
            "visit",
            "rfu",
            "state",
            "observed",
            "total_cells",
            "total_identities",
            "state_cells",
            "state_identities",
            "cell_fraction",
            "identity_fraction",
            "top_identity_cells",
            "top_identity_ties",
            "cell_fraction_without_top",
            "identity_fraction_without_top",
        ],
        [
            *meta_columns,
            "score",
            "weighting",
            "before_mean",
            "after_mean",
            "before_measured_cells",
            "after_measured_cells",
            "before_measured_identities",
            "after_measured_identities",
            "shared_before_mean",
            "shared_after_mean",
            "earlier_only_component",
            "within_shared_component",
            "later_only_component",
            "total_change",
            "before_mean_without_top",
            "after_mean_without_top",
            "status",
        ],
    ]
    tables = [
        pd.DataFrame(rows, columns=columns)
        for rows, columns in zip(
            [interval_rows, member_rows, state_rows, score_rows],
            column_sets,
            strict=True,
        )
    ]
    for table in tables:
        table.insert(0, "reference_id", ref)
    intervals, members, state_table, score_table = tables
    for col in ["recurrent", "recurring_without_shared", "shared_and_later_only"]:
        intervals[col] = pd.array(intervals[col], dtype="boolean")
    if intervals.empty:
        support = pd.DataFrame(
            columns=[
                "reference_id",
                "tissue",
                "visit_before",
                "visit_after",
                "rfu",
                "donors_in_design",
                "donors_both_observed",
                "donors_recurrent",
                "donors_with_shared",
            ]
        )
    else:
        support = (
            intervals.assign(
                both=intervals.observed_before & intervals.observed_after,
                recurrent_count=intervals.recurrent.fillna(False).astype(bool),
                shared_count=intervals.shared_identities.gt(0),
            )
            .groupby(
                ["reference_id", "tissue", "visit_before", "visit_after", "rfu"],
                observed=True,
                sort=False,
            )
            .agg(
                donors_in_design=("donor", "size"),
                donors_both_observed=("both", "sum"),
                donors_recurrent=("recurrent_count", "sum"),
                donors_with_shared=("shared_count", "sum"),
            )
            .reset_index()
        )
    return RFUStateDynamicsBatch(tuple(rfus), intervals, members, state_table, score_table, support)
