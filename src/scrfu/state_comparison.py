"""Paired comparisons of TCRβ sequence concentration across two cell states."""

from __future__ import annotations

import hashlib
from collections.abc import Sequence
from dataclasses import dataclass
from numbers import Integral, Real
from typing import Any

import numpy as np
import pandas as pd

from ._state_validation import _assignment_flags, _check_native_reference
from ._version import __version__
from .state_support import rfu_state_support

_KIND = "scrfu.rfu_state_comparison.v1"
_DIGEST_SCHEMA = "typed-v2"


@dataclass(frozen=True)
class RFUStateComparisonResult:
    """Per-RFU values, support sensitivities and parameters. No donor-level rows."""

    pairs: pd.DataFrame
    counts: pd.DataFrame
    params: dict[str, Any]


def _scalar_kind(value: Any) -> str:
    # Treat Python/NumPy storage conversions alike, but never merge text and numbers.
    if isinstance(value, str):
        return "text"
    if isinstance(value, (bool, np.bool_)):
        return "boolean"
    if isinstance(value, Integral):
        return "integer"
    if isinstance(value, Real):
        return "real"
    if isinstance(value, bytes):
        return "bytes"
    return type(value).__module__ + "." + type(value).__qualname__


def _fingerprint(obs: pd.DataFrame, cols: Sequence[str]) -> str:
    # Ignore encoding changes and unused categories after H5AD serialization.
    if any(c not in obs for c in cols):
        raise ValueError("Missing comparison columns. Recompute the comparison.")
    h = hashlib.sha256(_DIGEST_SCHEMA.encode("ascii"))
    for s in [obs.index.to_series(), *(obs[c] for c in cols)]:
        values = s.astype(object)
        kinds = values.map(_scalar_kind)
        h.update(pd.util.hash_pandas_object(kinds, index=False).values.tobytes())
        h.update(pd.util.hash_pandas_object(values, index=False).values.tobytes())
    return h.hexdigest()


def _pair_table(summary, states, minimum, shared=None, min_shared=0):
    """Pair within RFU after computing denominators over all states."""
    totals = ["reference_id", "total_cells", "total_identities", "total_donors"]
    pairs = summary.drop_duplicates("rfu").set_index("rfu")[totals].sort_index()
    for prefix, state in zip(("first", "second"), states, strict=True):
        arm = summary.loc[summary.state.eq(state)].set_index("rfu").drop(columns=[*totals, "state"])
        if arm.empty:
            raise ValueError(f"No observations for state {state!r}. Check the exact spelling.")
        arm["top_share"] = arm.top_identity_cells / arm.state_cells.where(arm.state_cells > 0)
        arm["supported"] = arm.state_donors.ge(minimum)
        pairs = pairs.join(arm.add_prefix(prefix + "_"), validate="1:1")
    pairs["eligible"] = pairs.first_supported & pairs.second_supported
    if shared is not None:
        pairs["shared_donors"] = shared.reindex(pairs.index, fill_value=0).astype("int64")
        pairs["eligible"] &= pairs.shared_donors.ge(min_shared)
    elif min_shared:
        raise ValueError("Shared-donor counts are required.")
    same_n = pairs.first_state_donors.eq(pairs.second_state_donors)
    masks = {
        "equal_donor_counts": same_n,
        "equal_donor_identity_counts": same_n
        & pairs.first_state_identities.eq(pairs.second_state_identities),
        "equal_donor_cell_counts": same_n & pairs.first_state_cells.eq(pairs.second_state_cells),
    }
    if shared is not None:
        masks["same_donor_set"] = same_n & pairs.first_state_donors.eq(pairs.shared_donors)
    for rule, mask in masks.items():
        pairs[rule] = pairs.eligible & mask
    pairs["delta_top_share"] = (pairs.second_top_share - pairs.first_top_share).where(
        pairs.eligible
    )
    # One cell per donor in both states precludes repeat observations of a
    # donor-specific receptor. Equal denominators then force identical shares.
    pairs["forced_tie_one_cell_per_donor"] = (
        pairs.equal_donor_cell_counts & pairs.first_state_cells.eq(pairs.first_state_donors)
    )
    rows = []
    for match in ["eligible", *masks]:
        q = pairs[pairs[match]]
        first = 2 * q.first_top_identity_cells > q.first_state_cells
        second = 2 * q.second_top_identity_cells > q.second_state_cells
        rows.append(
            dict(
                match=match,
                n_rfus=len(q),
                first_dominant=int(first.sum()),
                second_dominant=int(second.sum()),
                both=int((first & second).sum()),
                first_only=int((first & ~second).sum()),
                second_only=int((~first & second).sum()),
                neither=int((~first & ~second).sum()),
                first_higher=int(q.delta_top_share.lt(0).sum()),
                second_higher=int(q.delta_top_share.gt(0).sum()),
                tied=int(q.delta_top_share.eq(0).sum()),
                forced_tie_one_cell_per_donor=int(q.forced_tie_one_cell_per_donor.sum()),
            )
        )
    return pairs.reset_index(), pd.DataFrame(rows)


def rfu_state_comparison(
    adata: Any,
    *,
    states: Sequence[str],
    state_col: str = "state",
    donor_col: str = "donor",
    rfu_col: str = "rfu",
    cell_col: str | None = None,
    identity_cols: Sequence[str] = ("cdr3_nt", "TRBV", "TRBJ"),
    reference_col: str = "reference_id",
    reference_id: str | None = None,
    min_donors: int = 3,
    min_shared_donors: int = 0,
    max_rows: int = 5_000_000,
    key_added: str = "scrfu_state_comparison",
    inplace: bool = True,
    overwrite: bool = False,
) -> RFUStateComparisonResult | None:
    """Compare two exact state labels within RFUs on qualified primary TRB cells.

    Pass AnnData with cell-level fields in obs. For a DataFrame use inplace=False.
    Cell IDs default to the unique observation index. All input states contribute to
    the RFU denominators. The leading share uses only the cells of one state.
    A donor is one person with a qualifying cell in that RFU and state. Supply a
    stable person ID across tissues and libraries. Each identity combines this ID
    with the identity_cols fields, by default the recorded TCRβ CDR3 nucleotide
    sequence and TRBV and TRBJ calls. Identical sequences in different people
    count separately. This definition does not establish paired αβ clonotypes.
    For each state, divide the largest cell count for one donor-specific identity
    by all cells of that state in the RFU. Leading identities can differ by state.
    A strict majority means greater than half. The difference is second minus first.

    min_donors applies separately to each state. min_shared_donors requires donors
    contributing to both, without restricting the cell pool to those donors.
    These are descriptive comparisons without hypothesis tests.

    Store pairs, counts and params in adata.uns[key_added] or return the result with
    inplace=False. The observation table stays unchanged. Recompute after subsetting.
    """
    if (
        isinstance(states, (str, bytes))
        or not isinstance(states, Sequence)
        or len(states) != 2
        or not all(isinstance(x, str) and x.strip() for x in states)
        or states[0] == states[1]
    ):
        raise ValueError("states must contain two distinct nonempty strings.")
    for n, bound in [(min_donors, 1), (min_shared_donors, 0)]:
        if isinstance(n, bool) or not isinstance(n, int) or n < bound:
            raise ValueError(
                "Require positive min_donors and nonnegative min_shared_donors integers."
            )
    if (
        not isinstance(key_added, str)
        or not key_added.strip()
        or "/" in key_added
        or key_added in ("scrfu", ".", "..")
    ):
        raise ValueError("Use a distinct, nonempty uns key and preserve scrfu provenance.")
    if not isinstance(inplace, bool) or not isinstance(overwrite, bool):
        raise ValueError("inplace and overwrite must be boolean.")
    obs = adata if isinstance(adata, pd.DataFrame) else getattr(adata, "obs", None)
    if (
        not isinstance(obs, pd.DataFrame)
        or obs.columns.has_duplicates
        or not isinstance(rfu_col, str)
    ):
        raise ValueError("Supply an observation table with unique columns and a named RFU column.")
    if inplace:
        if (
            isinstance(adata, pd.DataFrame)
            or not hasattr(adata, "uns")
            or getattr(adata, "is_view", False)
            or getattr(adata, "isbacked", False)
        ):
            raise ValueError("Use inplace=False or a materialized AnnData copy.")
        if key_added in adata.uns:
            prev = adata.uns[key_added]
            if not overwrite or not isinstance(prev, dict) or prev.get("kind") != _KIND:
                raise ValueError(
                    "Existing uns key. Choose a new key or overwrite a comparison explicitly."
                )
    flags = _assignment_flags(obs, rfu_col)
    support = rfu_state_support(
        adata,
        donor_col=donor_col,
        cell_col=cell_col,
        state_col=state_col,
        rfu_col=rfu_col,
        identity_cols=identity_cols,
        reference_col=reference_col,
        reference_id=reference_id,
        max_rows=max_rows,
    )
    ref = support.summary.reference_id.iloc[0]
    d = support.by_donor
    observed = d[d.state.isin(states) & d.state_cells.gt(0)]
    shared = (
        observed.groupby(["rfu", "donor"], observed=True)
        .size()
        .eq(2)
        .groupby(level=0, observed=True)
        .sum()
    )
    pairs, counts = _pair_table(support.summary, states, min_donors, shared, min_shared_donors)
    cols = list(
        dict.fromkeys(
            [state_col, donor_col, rfu_col, reference_col, *identity_cols, *flags]
            + ([] if cell_col is None else [cell_col])
        )
    )
    params = dict(
        states=list(states),
        min_donors=min_donors,
        min_shared_donors=min_shared_donors,
        reference_id=ref,
        identity_cols=list(identity_cols),
        state_col=state_col,
        donor_col=donor_col,
        rfu_col=rfu_col,
        cell_col=cell_col or "",
        reference_col=reference_col,
        obs_cols=cols,
        n_obs=len(obs),
        obs_digest=_fingerprint(obs, cols),
        obs_digest_schema=_DIGEST_SCHEMA,
        assignment_flags=flags,
        version=__version__,
    )
    if not inplace:
        return RFUStateComparisonResult(pairs, counts, params)
    for frame in (pairs, counts):
        frame.index = frame.index.astype(str)
        for c in frame:
            if pd.api.types.is_string_dtype(frame[c].dtype) or isinstance(
                frame[c].dtype, pd.CategoricalDtype
            ):
                frame[c] = frame[c].astype(object)
    adata.uns[key_added] = dict(kind=_KIND, pairs=pairs, counts=counts, params=params)
    return None


def _result(data: Any, key: str) -> RFUStateComparisonResult:
    if isinstance(data, RFUStateComparisonResult):
        return data
    stored = getattr(data, "uns", {}).get(key)
    if not isinstance(stored, dict) or stored.get("kind") != _KIND:
        raise ValueError("Run tl.rfu_state_comparison first or select the correct key.")
    params = stored["params"]
    if params.get("obs_digest_schema") != _DIGEST_SCHEMA:
        raise ValueError("Stored comparison predates typed identifier checks. Recompute it.")
    if list(_assignment_flags(data.obs, params["rfu_col"])) != list(params["assignment_flags"]):
        raise ValueError("Stale assignment flag columns. Recompute the comparison.")
    _check_native_reference(data, params["reference_id"])
    if (
        len(data.obs) != params["n_obs"]
        or _fingerprint(data.obs, params["obs_cols"]) != params["obs_digest"]
    ):
        raise ValueError("Stale result after subsetting or editing. Recompute the comparison.")
    return RFUStateComparisonResult(stored["pairs"], stored["counts"], params)
