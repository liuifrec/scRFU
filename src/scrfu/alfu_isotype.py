"""Observed isotype composition within fixed, externally labelled B-cell lineages.

This module measures distributions. It infers neither lineage trees nor the
direction of class switching and does not use a TCR reference.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from .alfu import ALFUReference, _assigned, _visit_registry

__all__ = ["ALFUIsotypeChanges", "summarize_alfu_isotype_changes"]

_ISOTYPES = ("IgM", "IgD", "IgG", "IgG1", "IgG2", "IgG3", "IgG4", "IgA", "IgA1", "IgA2", "IgE")
_COVERAGE = [
    "donor",
    "visit",
    "observed",
    "source_cells",
    "eligible_cells",
    "assigned_cells",
    "assigned_lineages",
    "known_isotype_cells",
    "missing_isotype_cells",
    "known_isotype_fraction",
]
_COMPOSITION = [
    "donor",
    "visit",
    "alfu_id",
    "counting_unit",
    "isotype",
    "isotype_missing",
    "isotype_cells",
    "total_cells",
    "isotype_lineages",
    "total_lineages",
    "fraction",
]
_CHANGES = [
    "donor",
    "before",
    "after",
    "scope",
    "alfu_id",
    "counting_unit",
    "status",
    "isotype",
    "isotype_missing",
    "cells_before",
    "cells_after",
    "lineages_before",
    "lineages_after",
    "shared_lineages",
    "shared_cells_before",
    "shared_cells_after",
    "before_fraction",
    "after_fraction",
    "total_change",
    "remove_earlier_only",
    "within_shared",
    "add_later_only",
]


@dataclass(frozen=True)
class ALFUIsotypeChanges:
    """Coverage, paired-profile composition, interval accounting and audit metadata.

    Tables include donor identifiers but no cell, sequence or lineage identifiers.
    Treat donor tables as participant-level data when preparing shared reports.
    """

    coverage: pd.DataFrame
    composition: pd.DataFrame
    changes: pd.DataFrame
    audit: dict[str, Any]


def _matrix(frame: pd.DataFrame, categories: list[str]) -> pd.DataFrame:
    if frame.empty:
        return pd.DataFrame(0, index=pd.Index([], name="lineage_id"), columns=categories)
    return (
        frame.groupby(["lineage_id", "_isotype"], observed=True, sort=True)
        .size()
        .unstack(fill_value=0)
        .reindex(columns=categories, fill_value=0)
    )


def _fraction(matrix: pd.DataFrame, unit: str) -> np.ndarray:
    if matrix.empty:
        return np.full(len(matrix.columns), np.nan)
    values = matrix.to_numpy(dtype=float)
    sizes = values.sum(axis=1)
    if unit == "cell":
        return values.sum(axis=0) / sizes.sum()
    return (values / sizes[:, None]).mean(axis=0)


def summarize_alfu_isotype_changes(
    cells: pd.DataFrame,
    visits: pd.DataFrame,
    reference: ALFUReference,
    *,
    max_rows: int = 5_000_000,
) -> ALFUIsotypeChanges:
    """Measure isotype changes under cell and equal-lineage weighting.

    Use the full output of :func:`scrfu.alfu.apply_alfu_reference`, including
    rejected cells, and an independent donor/visit/order/observed registry.
    Existing ALFU reference and visit validation rules apply. Lineage labels
    must have a consistent external definition across visits within a donor;
    labels from independent libraries must not be joined merely by spelling.

    Missing isotype is an explicit category with isotype=None and
    isotype_missing=True. It remains in every denominator. Each lineage's one
    vote is split across its cells' isotypes for equal-lineage weighting.
    An observed visit with no assignments has zero assigned counts and an
    undefined fraction; an unobserved visit has missing counts and fractions.

    For each adjacent and first-to-last interval, report the whole assigned
    repertoire and the union of observed paired profiles. Where a shared
    lineage exists, first restrict the earlier distribution to shared lineages,
    compare those lineages at both visits, then include all later lineages.
    These three differences sum to total_change for the same weights. A pair
    without shared lineages has an observed total change but undefined
    components. This accounting is not a causal decomposition or evidence of
    class-switch direction, antibody function or conserved cell ancestry.
    """
    if not isinstance(cells, pd.DataFrame):
        raise TypeError("Supply assigned cells as a pandas DataFrame")
    if not isinstance(reference, ALFUReference):
        raise TypeError("Supply an ALFUReference")
    if type(max_rows) is not int or max_rows < 1:
        raise ValueError("max_rows must be a positive integer")
    obs = _assigned(cells, reference)
    timeline = _visit_registry(obs, visits)
    if not obs.isotype.dropna().isin(_ISOTYPES).all():
        raise ValueError("Use normalized isotypes from prepare_alfu_cells or missing values")
    obs = obs.copy()
    obs["_isotype"] = obs.isotype.astype(object).where(obs.isotype.notna(), "")
    assigned = obs.loc[obs.alfu_id.notna()]
    categories = [s for s in _ISOTYPES if assigned._isotype.eq(s).any()] + [""]
    sources = {k: g for k, g in obs.groupby(["donor", "visit"], observed=True, sort=False)}
    empty = assigned.iloc[:0]
    sample = {k: g for k, g in assigned.groupby(["donor", "visit"], observed=True, sort=False)}
    profile = {
        k: g for k, g in assigned.groupby(["donor", "visit", "alfu_id"], observed=True, sort=False)
    }
    pairs = []
    for donor, group in timeline.groupby("donor", observed=True, sort=True):
        times = group.visit.tolist()
        intervals = list(itertools.pairwise(times))
        if len(times) > 2:
            intervals.append((times[0], times[-1]))
        for before, after in intervals:
            ids = sorted(
                set(sample.get((donor, before), empty).alfu_id)
                | set(sample.get((donor, after), empty).alfu_id)
            )
            pairs.append((donor, before, after, ids))
    expected = len(timeline) + 2 * len(categories) * (
        len(profile) + sum(1 + len(ids) for _, _, _, ids in pairs)
    )
    if expected > max_rows:
        raise ValueError(f"Expected {expected} output rows exceeds max_rows={max_rows}")

    coverage = []
    for row in timeline.itertuples(index=False):
        source = sources.get((row.donor, row.visit))
        good = sample.get((row.donor, row.visit), empty)
        n = len(good)
        known = int(good.isotype.notna().sum())
        coverage.append(
            dict(
                donor=row.donor,
                visit=row.visit,
                observed=bool(row.observed),
                source_cells=len(source) if row.observed else None,
                eligible_cells=int(source.pair_status.eq("eligible").sum())
                if row.observed
                else None,
                assigned_cells=n if row.observed else None,
                assigned_lineages=good.lineage_id.nunique() if row.observed else None,
                known_isotype_cells=known if row.observed else None,
                missing_isotype_cells=n - known if row.observed else None,
                known_isotype_fraction=known / n if n else np.nan,
            )
        )
    composition = []
    ordered_profiles = [
        (r.donor, r.visit, p)
        for r in timeline.itertuples(index=False)
        for p in sorted(set(sample.get((r.donor, r.visit), empty).alfu_id))
    ]
    for key in ordered_profiles:
        matrix = _matrix(profile[key], categories)
        for unit in ("cell", "lineage"):
            values = _fraction(matrix, unit)
            for i, label in enumerate(categories):
                composition.append(
                    dict(
                        donor=key[0],
                        visit=key[1],
                        alfu_id=key[2],
                        counting_unit=unit,
                        isotype=label or None,
                        isotype_missing=not label,
                        isotype_cells=int(matrix[label].sum()),
                        total_cells=int(matrix.to_numpy().sum()),
                        isotype_lineages=int(matrix[label].gt(0).sum()),
                        total_lineages=len(matrix),
                        fraction=float(values[i]),
                    )
                )
    changes = []
    for donor, before, after, ids in pairs:
        observed = (donor, before) in sources and (donor, after) in sources
        for label in [None, *ids]:
            left = (
                sample.get((donor, before), empty)
                if label is None
                else profile.get((donor, before, label), empty)
            )
            right = (
                sample.get((donor, after), empty)
                if label is None
                else profile.get((donor, after, label), empty)
            )
            a, b = _matrix(left, categories), _matrix(right, categories)
            shared = a.index.intersection(b.index)
            status = (
                "unavailable_visit"
                if not observed
                else "no_assigned_cells"
                if a.empty or b.empty
                else "no_shared_lineage"
                if shared.empty
                else "decomposable"
            )
            for unit in ("cell", "lineage"):
                fa, fb = _fraction(a, unit), _fraction(b, unit)
                if status == "decomposable":
                    sa, sb = _fraction(a.loc[shared], unit), _fraction(b.loc[shared], unit)
                    components = (sa - fa, sb - sa, fb - sb)
                    if not np.allclose(sum(components), fb - fa, rtol=0, atol=1e-12):
                        raise ArithmeticError("Nonconserving isotype decomposition")
                else:
                    components = [np.full(len(categories), np.nan)] * 3
                for i, isotype in enumerate(categories):
                    changes.append(
                        dict(
                            donor=donor,
                            before=before,
                            after=after,
                            scope="all_assigned" if label is None else "profile",
                            alfu_id=label,
                            counting_unit=unit,
                            status=status,
                            isotype=isotype or None,
                            isotype_missing=not isotype,
                            cells_before=len(left) if (donor, before) in sources else None,
                            cells_after=len(right) if (donor, after) in sources else None,
                            lineages_before=len(a) if (donor, before) in sources else None,
                            lineages_after=len(b) if (donor, after) in sources else None,
                            shared_lineages=len(shared) if observed else None,
                            shared_cells_before=int(a.loc[shared].to_numpy().sum())
                            if observed
                            else None,
                            shared_cells_after=int(b.loc[shared].to_numpy().sum())
                            if observed
                            else None,
                            before_fraction=float(fa[i]),
                            after_fraction=float(fb[i]),
                            total_change=float(fb[i] - fa[i]),
                            remove_earlier_only=float(components[0][i]),
                            within_shared=float(components[1][i]),
                            add_later_only=float(components[2][i]),
                        )
                    )
    tables = [
        pd.DataFrame(rows, columns=columns)
        for rows, columns in [
            (coverage, _COVERAGE),
            (composition, _COMPOSITION),
            (changes, _CHANGES),
        ]
    ]
    for table in tables:
        table.insert(0, "reference_id", reference.reference_id)
    audit = dict(
        schema="scrfu.alfu.isotype.v1",
        reference_id=reference.reference_id,
        namespace=reference.namespace,
        source_cells=len(obs),
        eligible_cells=int(obs.pair_status.eq("eligible").sum()),
        assigned_cells=len(assigned),
        counting_units=["cell", "lineage"],
        missing_isotype_policy="explicit category in complete assigned-cell/lineage denominator",
        lineage_scope="externally supplied donor-specific labels, jointly defined across visits",
        denominator="all assigned cells or all assigned lineages within the reported stratum",
        intervals="adjacent and first-to-last ordered visits; no imputed observations",
        components="earlier shared restriction, shared change, later full inclusion",
        no_class_switch_direction_inferred=True,
        rejected_cells_by_status={
            str(k): int(v)
            for k, v in obs.loc[~obs.pair_status.eq("eligible"), "pair_status"]
            .value_counts()
            .items()
        },
    )
    return ALFUIsotypeChanges(*tables, audit)
