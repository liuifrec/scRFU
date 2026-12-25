"""Measure how many cells, receptor identities and donors support an RFU state."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import pandas as pd

from ._state_validation import _check_flags, _check_native_reference, _reject_boolean_ids
from .tissue import _columns, _refs


@dataclass(frozen=True)
class RFUStateSupportResult:
    """State composition of observed RFUs, pooled and within each contributing donor."""

    summary: pd.DataFrame
    by_donor: pd.DataFrame


def _counts(
    data: Any,
    donor_col: str,
    cell_col: str | None,
    state_col: str,
    rfu_col: str,
    identity_cols: Sequence[str],
    reference_col: str,
    reference_id: str | None,
) -> pd.DataFrame:
    source = data if isinstance(data, pd.DataFrame) else getattr(data, "obs", None)
    if not isinstance(source, pd.DataFrame) or source.columns.has_duplicates:
        raise ValueError("Supply a DataFrame or .obs table with unique column names.")
    if (
        isinstance(identity_cols, str)
        or not isinstance(identity_cols, Sequence)
        or not identity_cols
    ):
        raise ValueError("identity_cols must be a nonempty sequence of column names.")
    columns = [donor_col, state_col, rfu_col, reference_col, *identity_cols]
    receptors = [f"key_{i}" for i in range(len(identity_cols))]
    names = ["donor", "state", "rfu", "reference_id", *receptors]
    if cell_col is not None:
        columns.append(cell_col)
        names.append("cell_id")
    if not all(isinstance(k, str) and k and k in source for k in columns) or len(
        set(columns)
    ) != len(columns):
        raise ValueError(f"Supply distinct, existing columns for all roles: {columns!r}.")
    _check_flags(source, rfu_col)
    cells = source[columns].reset_index(drop=True)
    cells.columns = names
    if cell_col is None:
        cells["cell_id"] = source.index
    _columns(cells, list(cells.columns))
    for name in ["cell_id", "donor", "state", *receptors]:
        _reject_boolean_ids(cells[name], name)
    _refs(cells, cells.reference_id.iloc[0] if reference_id is None else reference_id)
    _check_native_reference(data, cells.reference_id.iloc[0])
    if not cells.cell_id.is_unique:
        raise ValueError(
            "Supply one qualified primary TRB per unique cell. Prefix reused barcodes."
        )
    codes = cells.groupby(receptors, sort=False, observed=True).ngroup()
    if cells.rfu.groupby(codes).nunique().gt(1).any():
        raise ValueError("One receptor identity maps to multiple RFUs in this reference.")
    cells["receptor"] = codes
    keys = ["rfu", "donor", "receptor"]
    members = (
        cells.groupby([*keys, "state"], sort=False, observed=True).size().rename("n").reset_index()
    )
    members["size"] = members.groupby(keys, sort=False, observed=True).n.transform("sum")
    members["vote"] = members.n / members["size"]
    members["reference_id"] = cells.reference_id.iloc[0]
    return members


def _composition(
    units: pd.DataFrame, members: pd.DataFrame, keys: list[str], states: pd.DataFrame
) -> pd.DataFrame:
    # Identity totals always include cells from the entire observation table.
    totals = units.groupby(keys, observed=True).agg(
        total_cells=("size", "sum"), total_identities=("size", "size")
    )
    strata = [*keys, "state"]
    groups = members.groupby(strata, observed=True)
    counts = groups.agg(
        state_cells=("n", "sum"), state_identities=("n", "size"), votes=("vote", "sum")
    )
    leading = members.loc[members.n.eq(groups.n.transform("max"))]
    leaders = leading.groupby(strata, observed=True).agg(
        top_identity_cells=("n", "max"),
        top_identity_ties=("n", "size"),
        top_identity_total_cells=("size", "max"),
    )
    out = totals.reset_index().merge(states, how="cross")
    out = out.join(counts.join(leaders), on=strata)
    for name in [*counts.columns, *leaders.columns]:
        if name != "votes":
            out[name] = out[name].fillna(0).astype("int64")
    out["cell_fraction"] = out.state_cells / out.total_cells
    out["identity_fraction"] = out.pop("votes").fillna(0) / out.total_identities
    remaining = out.total_cells - out.top_identity_total_cells
    out["cell_fraction_without_top"] = (out.state_cells - out.top_identity_cells) / remaining.where(
        remaining > 0
    )
    out.insert(0, "reference_id", members.reference_id.iloc[0])
    return out


def rfu_state_support(
    data: Any,
    *,
    donor_col: str = "donor",
    cell_col: str | None = "cell_id",
    state_col: str = "state",
    rfu_col: str = "rfu",
    identity_cols: Sequence[str] = ("cdr3_nt", "TRBV", "TRBJ"),
    reference_col: str = "reference_id",
    reference_id: str | None = None,
    max_rows: int = 5_000_000,
) -> RFUStateSupportResult:
    """Compare cell, receptor and donor support for states within each RFU.

    Supply a DataFrame or AnnData with observation columns, one row per
    qualified primary TRB and a single explicit reference. Use cell_col=None
    for globally unique observation names. If supplied, reference_id must
    match the reference column. No expression matrix is accessed. Use consistent
    RFU assignments, full receptor keys and harmonized state labels.

    Each donor-specific receptor contributes one vote split across states in
    proportion to its cell counts. The pooled donor fraction averages the state
    fractions of donors carrying that RFU. Each row also recomputes the cell
    fraction after removing the identity with most cells in the target state
    from *all* states. Ties use the largest total identity size. A zero remaining
    denominator gives NaN. Results describe representation, not enrichment.

    The summary and donor tables cover all observed states for each RFU and
    contributing donor. max_rows limits the combined output size before
    expanding zero states. Unobserved donor-RFU pairs are never imputed.
    """
    return _state_support(
        data,
        donor_col=donor_col,
        cell_col=cell_col,
        state_col=state_col,
        rfu_col=rfu_col,
        identity_cols=identity_cols,
        reference_col=reference_col,
        reference_id=reference_id,
        max_rows=max_rows,
        selected_states=None,
    )


def _state_support(
    data: Any,
    *,
    donor_col: str,
    cell_col: str | None,
    state_col: str,
    rfu_col: str,
    identity_cols: Sequence[str],
    reference_col: str,
    reference_id: str | None,
    max_rows: int,
    selected_states: Sequence[str] | None,
) -> RFUStateSupportResult:
    if isinstance(max_rows, bool) or not isinstance(max_rows, int) or max_rows < 1:
        raise ValueError("max_rows must be a positive integer.")
    members = _counts(
        data, donor_col, cell_col, state_col, rfu_col, identity_cols, reference_col, reference_id
    )
    states = members[["state"]].drop_duplicates().sort_values("state")
    pairs = members[["rfu", "donor"]].drop_duplicates()
    rows = (len(pairs) + pairs.rfu.nunique()) * len(states)
    if rows > max_rows:
        raise ValueError(
            f"Expected {rows} rows, exceeding max_rows={max_rows}. Check state labels."
        )
    # Apply the original row guard before limiting the comparison grid. Preserve
    # every donor and the full size of identities that span multiple states.
    units = members.drop_duplicates(["rfu", "donor", "receptor"])
    if selected_states is not None:
        for label in selected_states:
            if not states.state.eq(label).any():
                raise ValueError(f"No observations for state {label!r}. Check the exact spelling.")
        if len(states) > len(selected_states):
            states = states.loc[states.state.isin(selected_states)]
            members = members.loc[members.state.isin(selected_states)]
    detail = _composition(units, members, ["rfu", "donor"], states)
    pooled = _composition(units, members, ["rfu"], states)
    donors = (
        detail.assign(present=detail.state_cells.gt(0))
        .groupby(["rfu", "state"], observed=True)
        .agg(
            state_donors=("present", "sum"),
            total_donors=("donor", "size"),
            donor_fraction=("cell_fraction", "mean"),
        )
    )
    return RFUStateSupportResult(pooled.join(donors, on=["rfu", "state"]), detail)
