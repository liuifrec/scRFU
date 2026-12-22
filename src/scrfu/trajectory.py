"""Paired longitudinal counts and reference-aware genetic follow-up (experimental)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .tissue import _holm, _two_sided_sign

__all__ = [
    "PairedTrajectories",
    "dosage_slope_contrasts",
    "link_reference",
    "paired_trajectories",
]


@dataclass(frozen=True)
class PairedTrajectories:
    """Visit counts, within-donor contrasts, and equal-donor summaries."""

    visits: pd.DataFrame
    donors: pd.DataFrame
    summary: pd.DataFrame


def _clean(frame, required, text):
    if (
        not isinstance(frame, pd.DataFrame)
        or frame.empty
        or not frame.columns.is_unique
        or not set(required) <= set(frame)
    ):
        raise ValueError(f"Expected nonempty data with fields {required}")
    d = frame[list(required)].copy()
    if d.isna().any().any():
        raise ValueError(
            "Missing value. Provide complete observed counts or separate incomplete donors."
        )
    for k in text:
        if not d[k].map(lambda x: isinstance(x, str) and bool(x) and x.strip() == x).all():
            raise ValueError(f"Expected nonempty trimmed strings in {k}")
        d[k] = d[k].astype(str)
    for k in set(required) - set(text):
        if (
            not pd.api.types.is_numeric_dtype(d[k])
            or pd.api.types.is_bool_dtype(d[k])
            or pd.api.types.is_complex_dtype(d[k])
            or not np.isfinite(d[k]).all()
        ):
            raise ValueError(f"Non-finite or non-numeric {k}")
    return d


def paired_trajectories(
    counts: pd.DataFrame,
    *,
    visit_order: Sequence[int],
    panels: Mapping[str, Sequence[str]] | None = None,
) -> PairedTrajectories:
    """Compare CD8 minus CD4 change in counts per 10,000 at matched visits.

    Supply one explicit count (including observed zero) per donor, compartment,
    ordered visit and mutually exclusive RFU. Every donor must have the full
    requested grid. A missing value is never treated as absence. Optional
    panels are summed within sample before computing differences. Each RFU
    appears at most once per panel. Denominators may include non-panel units.
    """
    fields = [
        "donor",
        "compartment",
        "visit",
        "elapsed_years",
        "rfu",
        "count",
        "total",
        "unit",
        "reference_id",
    ]
    d = _clean(counts, fields, ["donor", "compartment", "rfu", "unit", "reference_id"])
    order = list(visit_order)
    if (
        len(order) < 2
        or any(type(v) is bool or not isinstance(v, (int, np.integer)) for v in order)
        or len(set(order)) != len(order)
        or set(d.visit) != set(order)
    ):
        raise ValueError("Provide all observed visits once in chronological order.")
    if (
        d.reference_id.nunique() != 1
        or d.unit.nunique() != 1
        or set(d.compartment) != {"CD4", "CD8"}
    ):
        raise ValueError("Use one reference and unit, CD4 and CD8 only.")
    key = ["donor", "compartment", "visit"]
    if (
        d.duplicated(key + ["rfu"]).any()
        or len(d) != d.donor.nunique() * 2 * len(order) * d.rfu.nunique()
    ):
        raise ValueError("Duplicate or incomplete paired grid.")
    if (
        (d.total <= 0).any()
        or (d["count"] < 0).any()
        or (d[["count", "total"]] % 1 != 0).any().any()
        or (d[["count", "total"]] > 2**53 - 1).any().any()
    ):
        raise ValueError("Invalid integer counts or denominators.")
    d[["count", "total"]] = d[["count", "total"]].astype("int64")
    g = d.groupby(key, observed=True)
    # Summing more than 1,024 valid individual integers can overflow int64.
    amounts = d["count"]
    if int(amounts.max()) * d.rfu.nunique() > np.iinfo(np.int64).max:
        sums = amounts.astype(object).groupby([d[c] for c in key], observed=True).sum()
    else:
        sums = g["count"].sum()
    if (g.total.nunique() != 1).any() or (sums > g.total.first()).any():
        raise ValueError("Inconsistent denominator or excess counts.")
    clock = d.groupby(["donor", "visit"], observed=True).elapsed_years
    if (
        (clock.nunique() != 1).any()
        or (d.elapsed_years < 0).any()
        or (np.diff(clock.first().unstack()[order].to_numpy(dtype=float), axis=1) <= 0).any()
    ):
        raise ValueError("CD4 and CD8 require the same strictly increasing times per donor.")
    d["kind"] = "rfu"
    rfus = set(d.rfu)
    all_frames = [d]
    for name, members in (panels or {}).items():
        if (
            not isinstance(name, str)
            or not name.strip()
            or name.strip() != name
            or name in rfus
            or isinstance(members, str)
            or not len(members)
            or len(set(members)) != len(members)
            or not set(members) <= rfus
        ):
            raise ValueError("Invalid panel name or membership.")
        grouped = d[d.rfu.isin(members)].groupby(key, as_index=False, observed=True)
        combined = grouped.agg(
            {
                "count": "sum",
                "total": "first",
                "elapsed_years": "first",
                "unit": "first",
                "reference_id": "first",
            }
        )
        all_frames.append(combined.assign(rfu=name, kind="panel"))
    d = pd.concat(all_frames, ignore_index=True)
    d["per_10000"] = 10000.0 * d["count"] / d.total
    d["ordinal"] = d.visit.map({v: i for i, v in enumerate(order)})
    d = d.sort_values(["rfu", "donor", "compartment", "ordinal"]).reset_index(drop=True)
    n = len(order)
    years = d.elapsed_years.to_numpy(dtype=float).reshape(-1, 2, n)
    y = d.per_10000.to_numpy(dtype=float).reshape(-1, 2, n)
    x = years - years.mean(axis=2, keepdims=True)
    slopes = 10 * (x * (y - y.mean(axis=2, keepdims=True))).sum(axis=2) / (x * x).sum(axis=2)
    meta = ["reference_id", "unit", "kind", "rfu"]
    base = d.iloc[:: 2 * n][meta + ["donor"]].reset_index(drop=True)
    for j, k in enumerate(["CD4", "CD8"]):
        base[k + "_first"] = y[:, j, 0]
        base[k + "_last"] = y[:, j, -1]
        base[k + "_change"] = y[:, j, -1] - y[:, j, 0]
        base[k + "_slope"] = slopes[:, j]
        base[k + "_changes_direction"] = (np.diff(y[:, j, :], axis=1) > 0).any(axis=1) & (
            np.diff(y[:, j, :], axis=1) < 0
        ).any(axis=1)
    for what in ["change", "slope"]:
        base["paired_" + what] = base["CD8_" + what] - base["CD4_" + what]
    # The complete grid above gives a dense RFU x donor block for each measure.
    # Deleting a maximum minimizes the median. Deleting a minimum maximizes it.
    # Sorting once therefore replaces a full jackknife loop per RFU.
    n_donors = d.donor.nunique()
    summary = base.iloc[::n_donors][meta].reset_index(drop=True)
    summary["n_donors"] = n_donors
    for col in (
        "CD4_change",
        "CD8_change",
        "CD4_slope",
        "CD8_slope",
        "paired_change",
        "paired_slope",
    ):
        values = base[col].to_numpy(float).reshape(-1, n_donors)
        summary[col + "_median"] = np.median(values, axis=1)
        negative = (values < -1e-9).sum(axis=1)
        summary[col + "_negative"] = negative
        if col.startswith("paired_"):
            positive = (values > 1e-9).sum(axis=1)
            summary[col + "_positive"] = positive
            summary[col + "_ties"] = n_donors - positive - negative
            if n_donors > 1:
                ordered = np.sort(values, axis=1)
                summary[col + "_loo_min"] = np.median(ordered[:, :-1], axis=1)
                summary[col + "_loo_max"] = np.median(ordered[:, 1:], axis=1)
            else:
                summary[col + "_loo_min"] = np.nan
                summary[col + "_loo_max"] = np.nan
    summary["sign_p"] = [
        _two_sided_sign(pos, neg)
        for pos, neg in zip(
            summary.paired_slope_positive, summary.paired_slope_negative, strict=True
        )
    ]
    summary["slope_holm"] = _holm(summary.sign_p)
    return PairedTrajectories(d, base, summary)


def link_reference(rows: pd.DataFrame, crosswalk: pd.DataFrame, *, target: str) -> pd.DataFrame:
    """Translate explicitly verified one-to-one RFU assignments. Keep original keys.

    The evidence column records a provenance locator. The caller must audit
    the biological correspondence. A string alone cannot verify a mapping.
    """
    names = ["reference_id", "rfu", "target_reference", "target_rfu", "status", "evidence"]
    m = _clean(crosswalk, names, names)
    if (
        set(m.status) != {"verified"}
        or m.reference_id.nunique() != 1
        or set(m.target_reference) != {target}
        or m.rfu.duplicated().any()
        or m.target_rfu.duplicated().any()
    ):
        raise ValueError("Expected a verified one-to-one reference map.")
    _clean(rows, ["reference_id", "rfu"], ["reference_id", "rfu"])
    if (
        set(rows.reference_id) != set(m.reference_id)
        or not set(rows.rfu) <= set(m.rfu)
        or (set(names[2:]) & set(rows))
    ):
        raise ValueError("Unexpected source reference, incomplete map or reserved columns.")
    return rows.merge(m, how="left", on=["reference_id", "rfu"], validate="m:1")


def dosage_slope_contrasts(
    linked: pd.DataFrame, associations: pd.DataFrame, dosage: pd.DataFrame
) -> pd.DataFrame:
    """Estimate descriptive per-ALT differences in paired slopes for matched genotypes.

    One donor contributes one longitudinal contrast. Only externally verified
    RFU links are accepted. Genotype records are indexed by exact build and
    chrom:position:REF:ALT. Require harmonized ALT dosages from the caller.
    No imputation, ancestry adjustment, inference or causal identification.
    """
    keys = ["target_reference", "target_rfu"]
    fields = keys + ["donor", "status", "evidence", "unit", "reference_id"]
    linked_data = _clean(linked, fields + ["paired_slope"], fields)
    ids = ["build", "variant"]
    a = _clean(associations, keys + ids, keys + ids)
    g = _clean(dosage, ids + ["donor", "alt_dosage"], ids + ["donor"])
    if (
        set(linked_data.status) != {"verified"}
        or linked_data.duplicated(keys + ["donor"]).any()
        or linked_data.unit.nunique() != 1
        or linked_data.reference_id.nunique() != 1
        or linked_data.target_reference.nunique() != 1
    ):
        raise ValueError("Use verified, unique RFU donor estimates from one analysis.")
    if (
        a.duplicated(keys + ids).any()
        or g.duplicated(ids + ["donor"]).any()
        or not g.alt_dosage.between(0, 2).all()
    ):
        raise ValueError("Duplicate association or dosage, or dosage outside [0,2].")
    if (
        a.build.nunique() != 1
        or set(g.build) != set(a.build)
        or not set(a.target_reference) == set(linked_data.target_reference)
        or not set(a.target_rfu) <= set(linked_data.target_rfu)
    ):
        raise ValueError("Incompatible genome build or reference.")
    for v in (a.variant, g.variant):
        if not v.str.fullmatch(r"[A-Za-z0-9_.-]+:[1-9][0-9]*:[ACGT]+:[ACGT]+").all() or any(
            s.split(":")[2] == s.split(":")[3] for s in v
        ):
            raise ValueError("Require exact chromosome:position:REF:ALT.")
    data = linked_data.merge(a, on=keys).merge(g, how="left", on=ids + ["donor"], validate="m:1")
    records = []
    for key, group in data.groupby(keys + ids, sort=True):
        d = group.dropna(subset=["alt_dosage"])
        defined = len(d) >= 3 and d.alt_dosage.nunique() > 1

        def coef(sample):
            x = sample.alt_dosage.to_numpy(dtype=float)
            x = x - x.mean()
            return np.dot(x, sample.paired_slope) / np.dot(x, x) if np.dot(x, x) > 0 else np.nan

        leave = [coef(d.drop(i)) for i in d.index] if defined else []
        valid = [v for v in leave if np.isfinite(v)]
        records.append(
            dict(
                zip(keys + ids, key, strict=True),
                unit=linked_data.unit.iloc[0],
                n_paired=len(group),
                n_genotyped=len(d),
                paired_slope_per_alt=coef(d) if defined else np.nan,
                loo_defined=len(valid),
                loo_min=min(valid, default=np.nan),
                loo_max=max(valid, default=np.nan),
                status="descriptive" if defined else "insufficient_variation_or_donors",
            )
        )
    return pd.DataFrame(records)
