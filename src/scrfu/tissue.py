"""Donor-paired RFU contrasts for multi-tissue T-cell repertoires."""

from __future__ import annotations

from functools import lru_cache
from math import comb
from typing import Literal

import numpy as np
import pandas as pd

_DESIGN = ["donor", "tissue", "compartment"]
_ID = ["v_call", "j_call", "junction"]
_OBS = [*_DESIGN, "rfu", "reference_id"]
_EPS = 1e-9


def _columns(data: pd.DataFrame, columns: list[str]) -> None:
    if not isinstance(data, pd.DataFrame) or data.empty or data.columns.has_duplicates:
        raise ValueError("Expected a nonempty data frame with unique columns.")
    if any(k not in data for k in columns):
        raise ValueError(f"Required fields are {columns!r}.")
    for k in columns:
        s = data[k]
        if s.isna().any():
            raise ValueError(f"Missing {k}.")
        if k == "count":
            continue
        # Atlas tables repeat metadata and labels across many cells.
        labels = s if k in ("cell_id", "junction") else s.drop_duplicates()
        text = labels.astype("string")
        stripped = text.str.strip()
        if (
            stripped.str.lower()
            .isin(["", "na", "nan", "none", "null", "unknown", "unverified"])
            .any()
        ):
            raise ValueError(f"Missing or unknown {k}.")
        if not stripped.equals(text):
            raise ValueError(f"Whitespace around {k} labels is not allowed.")


def _refs(data: pd.DataFrame, reference_id: str) -> None:
    if (
        not isinstance(reference_id, str)
        or not reference_id
        or not data.reference_id.eq(reference_id).all()
    ):
        raise ValueError(
            "Require a single explicit matching reference_id. Reconcile other namespaces first."
        )
    labels = data.rfu.drop_duplicates()
    if (
        not all(isinstance(label, str) for label in labels)
        or not labels.astype("string").str.fullmatch(r"RFU[1-9][0-9]*").all()
    ):
        raise ValueError("Use canonical RFU labels such as RFU12.")


def _require_qualified(data: pd.DataFrame) -> None:
    """Accept the atlas and scRFU status names, rejecting conflicting evidence."""
    if (
        "assignment_status" in data
        and not data.assignment_status.isin(["qualified", "nearest_threshold_qualified"]).all()
    ):
        raise ValueError("Filter to qualified assignments first.")
    for key in ("rfu_pass_threshold", "pass_thr"):
        if key in data and (
            not pd.api.types.is_bool_dtype(data[key])
            or data[key].isna().any()
            or not data[key].astype(bool).all()
        ):
            raise ValueError(f"{key} must be true for all supplied assignments.")


def tissue_counts(
    cells: pd.DataFrame, *, reference_id: str, unit: Literal["identity", "cell"] = "identity"
) -> pd.DataFrame:
    """Count selected units from the complete qualified population before target filtering.

    Identity counts collapse nucleotide junction plus V and J within donor,
    tissue and compartment. Cell counts retain one primary TRB record per cell.
    """
    if unit not in ("cell", "identity"):
        raise ValueError("unit must be 'cell' or 'identity'.")
    extra = _ID if unit == "identity" else []
    _columns(cells, ["cell_id", *_OBS, *extra])
    _refs(cells, reference_id)
    if not cells.cell_id.is_unique:
        raise ValueError("Supply exactly one qualified primary TRB record per cell.")
    if not set(cells.compartment).issubset({"CD4", "CD8"}):
        raise ValueError("Restrict inputs to the declared CD4 and CD8 populations.")
    _require_qualified(cells)
    obs = cells
    if unit == "identity":
        if (cells.groupby(_ID, observed=True).rfu.nunique() > 1).any():
            raise ValueError("The same receptor identity has conflicting labels.")
        obs = cells.drop_duplicates([*_DESIGN, *_ID])
    rows = obs.groupby(_OBS, observed=True, sort=True).size().rename("count").reset_index()
    rows["unit"] = unit
    return rows


@lru_cache(maxsize=4096)
def _two_sided_sign(positive: int, negative: int) -> float:
    n = positive + negative
    if n == 0:
        return np.nan
    tail = sum(comb(n, j) for j in range(min(positive, negative) + 1))
    return min(1.0, (2 * tail) / (1 << n))


def _holm(p: pd.Series) -> np.ndarray:
    """Holm correction over all requested contrasts. Unavailable rows consume slots."""
    values = p.fillna(1.0).to_numpy(dtype=float)
    ix = np.argsort(values, kind="stable")
    out = np.empty(len(values))
    out[ix] = np.minimum(1.0, np.maximum.accumulate(values[ix] * np.arange(len(ix), 0, -1)))
    out[p.isna().to_numpy()] = np.nan
    return out


def _summary(
    names, contrast, tissue, eligible, left, right, minimum, reference_id, unit, min_units
) -> pd.DataFrame:
    """Reduce one donor-by-target contrast. Eligibility is shared across targets."""
    a, b = left[eligible], right[eligible]
    effect = a - b
    n = len(effect)
    pos = (effect > _EPS).sum(axis=0)
    neg = (effect < -_EPS).sum(axis=0)
    tested = pos + neg >= minimum
    status = np.where(
        tested,
        "tested",
        "insufficient_eligible_donors" if n < minimum else "insufficient_nonzero_donors",
    )
    p = np.full(len(names), np.nan)
    for i in np.flatnonzero(tested):
        p[i] = _two_sided_sign(int(pos[i]), int(neg[i]))
    # Omitting a maximum (minimum) yields the smallest (largest) remaining mean.
    total = effect.sum(axis=0)
    return pd.DataFrame(
        {
            "reference_id": reference_id,
            "unit": unit,
            "rfu": names,
            "contrast": contrast,
            "tissue": tissue,
            "minimum_units": min_units,
            "minimum_donors": minimum,
            "donors_eligible": n,
            "donors_excluded": len(eligible) - n,
            "positive": pos,
            "negative": neg,
            "ties": n - pos - neg,
            "mean_left_per_10000": a.mean(axis=0) if n else np.nan,
            "mean_right_per_10000": b.mean(axis=0) if n else np.nan,
            "mean_delta_per_10000": total / n if n else np.nan,
            "median_delta_per_10000": np.median(effect, axis=0) if n else np.nan,
            "omit_one_mean_min": (total - effect.max(axis=0)) / (n - 1) if n >= 2 else np.nan,
            "omit_one_mean_max": (total - effect.min(axis=0)) / (n - 1) if n >= 2 else np.nan,
            "status": status,
            "p_sign": p,
        }
    )


def _adjust(out: pd.DataFrame) -> pd.DataFrame:
    """Adjust only after all contrasts in a family have been collected."""
    out["p_holm"] = _holm(out.p_sign)
    out["family_size"] = len(out)
    return out


def tissue_associations_from_counts(
    counts: pd.DataFrame,
    targets: pd.DataFrame,
    *,
    reference_id: str,
    min_units: int = 50,
    min_donors: int = 6,
    return_donors: bool = False,
) -> pd.DataFrame | tuple[pd.DataFrame, pd.DataFrame]:
    """Contrast each local RFU using equal donor weight and paired tissue support.

    Counts must include non-target RFUs in the denominators. An RFU absent
    from a measured stratum has zero numerator. Missing and undersupported
    strata contribute no observations. Return donor-level contrasts optionally.

    Tests are two-sided exact sign tests on the direction of observed rates
    among donors with nonzero differences. Holm correction includes all
    targets, tissues and contrasts in the call.
    """
    if type(min_units) is not int or min_units < 1 or type(min_donors) is not int or min_donors < 2:
        raise ValueError("Use a positive integer min_units and min_donors of at least two.")
    _columns(counts, [*_OBS, "unit", "count"])
    _columns(targets, ["rfu", "reference_id"])
    _refs(counts, reference_id)
    _refs(targets, reference_id)
    _require_qualified(counts)
    if counts.duplicated(_OBS).any() or not targets.rfu.is_unique:
        raise ValueError("Duplicate stratum-RFU or target record.")
    if counts.unit.nunique() != 1 or counts.unit.iloc[0] not in ("cell", "identity"):
        raise ValueError("Use a single count unit per call.")
    if not set(counts.compartment).issubset({"CD4", "CD8"}):
        raise ValueError("Use only CD4 and CD8 compartments.")
    if not pd.api.types.is_integer_dtype(counts["count"]) or counts["count"].le(0).any():
        raise ValueError("Supply positive integral sparse counts.")
    if "all paired tissues" in set(counts.tissue):
        raise ValueError("Reserved tissue label 'all paired tissues'.")
    if sum(map(int, counts["count"])) >= 2**53:
        raise ValueError("Count range exceeds numerical precision.")
    donors = sorted(counts.donor.unique(), key=str)
    tissues = sorted(counts.tissue.unique(), key=str)
    units = counts.unit.iloc[0]
    label = list(targets.rfu)
    shape = (len(donors), len(tissues), 2)
    ix = pd.MultiIndex.from_product([donors, tissues, ["CD4", "CD8"]], names=_DESIGN)
    totals = counts.groupby(_DESIGN, observed=True)["count"].sum().reindex(ix, fill_value=0)
    den = totals.to_numpy(dtype=float).reshape(shape)
    obs = counts[counts.rfu.isin(label)]
    ns = obs.pivot(index=_DESIGN, columns="rfu", values="count").reindex(index=ix, columns=label)
    num = ns.fillna(0).to_numpy(dtype=float).reshape(*shape, len(label))
    measured = (den >= min_units).all(axis=2)
    rate = np.divide(
        num * 1e4, den[..., None], out=np.zeros_like(num), where=measured[:, :, None, None]
    )
    nd = measured.sum(axis=1)
    total_rates = rate.sum(axis=1)
    data = []
    summaries = []

    def add(kind, where, eligible, left, right, n_tissues):
        summaries.append(
            _summary(
                label,
                kind,
                where,
                eligible,
                left,
                right,
                min_donors,
                reference_id,
                units,
                min_units,
            )
        )
        if not return_donors:
            return
        n, k = left.shape
        valid = np.repeat(eligible, k)
        a = np.where(valid, left.ravel(), np.nan)
        b = np.where(valid, right.ravel(), np.nan)
        data.append(
            pd.DataFrame(
                {
                    "rfu": np.tile(label, n),
                    "donor": np.repeat(np.asarray(donors, dtype=object), k),
                    "contrast": kind,
                    "tissue": where,
                    "eligible": valid,
                    "paired_tissues_used": np.where(valid, np.repeat(n_tissues, k), 0),
                    "left_per_10000": a,
                    "right_per_10000": b,
                    "delta_per_10000": a - b,
                }
            )
        )

    avg = total_rates / np.maximum(nd[:, None, None], 1)
    add("CD8_minus_CD4", "all paired tissues", nd > 0, avg[:, 1], avg[:, 0], nd)
    for j, tissue in enumerate(tissues):
        ok = measured[:, j]
        focal = rate[:, j]
        add("CD8_minus_CD4", tissue, ok, focal[:, 1], focal[:, 0], np.ones_like(nd))
        rest = (total_rates - focal) / np.maximum((nd - 1)[:, None, None], 1)
        for c, sub in enumerate(["CD4", "CD8"]):
            add(f"{sub}_tissue_minus_rest", tissue, ok & (nd > 1), focal[:, c], rest[:, c], nd)
        add(
            "tissue_by_compartment",
            tissue,
            ok & (nd > 1),
            focal[:, 1] - focal[:, 0],
            rest[:, 1] - rest[:, 0],
            nd,
        )
    out = _adjust(pd.concat(summaries, ignore_index=True))
    if return_donors:
        donor_table = pd.concat(data, ignore_index=True)
        donor_table.insert(0, "unit", units)
        donor_table.insert(0, "reference_id", reference_id)
        return out, donor_table
    return out


def tissue_associations(
    cells: pd.DataFrame,
    targets: pd.DataFrame,
    *,
    reference_id: str,
    unit: Literal["identity", "cell"] = "identity",
    min_units: int = 50,
    min_donors: int = 6,
    return_donors: bool = False,
) -> pd.DataFrame | tuple[pd.DataFrame, pd.DataFrame]:
    """From qualified cells to per-target contrasts. See tissue_associations_from_counts."""
    counts = tissue_counts(cells, reference_id=reference_id, unit=unit)
    return tissue_associations_from_counts(
        counts,
        targets,
        reference_id=reference_id,
        min_units=min_units,
        min_donors=min_donors,
        return_donors=return_donors,
    )
