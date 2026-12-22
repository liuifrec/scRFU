"""Track externally supplied B-cell lineages alongside paired ALFU assignments.

Uses supplied lineage labels without inferring antibody function, class-switch
direction or ancestry.
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import Any

import pandas as pd

from .alfu import ALFUReference, _assigned, _text, _visit_registry

__all__ = ["ALFURecurrence", "audit_alfu_recurrence"]


@dataclass(frozen=True)
class ALFURecurrence:
    """Donor-level tables. No cell or lineage identifiers in output."""

    coverage: pd.DataFrame
    intervals: pd.DataFrame
    profiles: pd.DataFrame
    paths: pd.DataFrame


def _members(left: Counter, right: Counter) -> dict[str, Any]:
    old = set(left)
    new = set(right)
    hit = old & new
    total = sum(right.values())
    old_cells = sum(right[x] for x in hit)
    top = max(right.values(), default=0)
    leaders = {x for x in right if right[x] == top}
    remainder = total - top
    least = old_cells - (top if leaders & old else 0)
    most = old_cells - (top if leaders and leaders <= old else 0)
    if not 0 <= least <= most <= remainder:
        raise ArithmeticError("Nonconserving leader decomposition")
    return {
        "baseline_lineages": len(old),
        "followup_lineages": len(new),
        "recovered_lineages": len(hit),
        "not_seen_again": len(old - new),
        "followup_only": len(new - old),
        "baseline_cells": sum(left.values()),
        "followup_cells": total,
        "returning_cells": old_cells,
        "remaining_cells": remainder,
        "after_removal_min": least,
        "after_removal_max": most,
        "lineage_recovery": len(hit) / len(old) if old else None,
        "returning_cell_share": old_cells / total if total else None,
        "residual_share_min": least / remainder if remainder else None,
        "residual_share_max": most / remainder if remainder else None,
    }


def _stages(g: pd.DataFrame) -> tuple[dict[str, Counter], dict[str, Counter]]:
    # The heavy layer only requires an external label on a unique productive heavy chain.
    valid = g.n_heavy.eq(1) & g.lineage_id.astype(object).map(_text)
    eligible = g.pair_status.eq("eligible")
    assigned = g.alfu_id.notna()
    if (eligible & ~valid).any() or (assigned & ~eligible).any():
        raise ValueError("Invalid nesting of heavy labels and paired assignments")
    layers = {
        "heavy": Counter(g.loc[valid, "lineage_id"]),
        "eligible": Counter(g.loc[eligible, "lineage_id"]),
        "assigned": Counter(g.loc[assigned, "lineage_id"]),
    }
    profiles: dict[str, Counter] = defaultdict(Counter)
    for profile, lineage in zip(
        g.loc[assigned, "alfu_id"], g.loc[assigned, "lineage_id"], strict=True
    ):
        profiles[profile][lineage] += 1
    return layers, profiles


def audit_alfu_recurrence(
    cells: pd.DataFrame, visits: pd.DataFrame, reference: ALFUReference
) -> ALFURecurrence:
    """Separate upstream observation, paired eligibility and reference membership.

    Pass the full output of apply_alfu_reference, including rejected cells, and
    an independent donor, visit, order, observed registry. All supplied visits
    for each donor must use jointly harmonized external lineage labels.
    An absent sample or an empty analysis layer is uninformative at that layer.
    A zero in paths means no detected match in an evaluable layer. A question
    mark means that layer was unavailable. Paths count baseline lineages and
    never combine donors. Intervals use adjacent and first-to-last visits.
    """
    if "n_heavy" not in cells:
        raise ValueError("Use full prepared cells with n_heavy")
    obs = _assigned(cells, reference)
    timeline = _visit_registry(obs, visits)
    # Group donors by their string labels, independent of category ordering.
    if isinstance(timeline.donor.dtype, pd.CategoricalDtype):
        timeline["donor"] = timeline.donor.astype(object)
    # Reuse counts across paths and all intervals involving each visit.
    source = {}
    by_profile = {}
    for key, group in obs.groupby(["donor", "visit"], observed=True, sort=False):
        source[key], by_profile[key] = _stages(group)
    coverage = []
    paths = []
    intervals = []
    profiles = []
    layers = ("heavy", "eligible", "assigned")
    for d, z in timeline.groupby("donor", observed=True, sort=True):
        times = z.visit.tolist()
        pairs = list(itertools.pairwise(times))
        if len(times) > 2:
            pairs.append((times[0], times[-1]))
        for visit in times:
            data = source.get((d, visit))
            line = {"donor": d, "visit": visit, "observed": data is not None}
            for name in layers:
                line[name + "_cells"] = data[name].total() if data is not None else None
                line[name + "_lineages"] = len(data[name]) if data is not None else None
            coverage.append(line)
        for name in layers:
            seen = {t: source[d, t][name] if (d, t) in source else None for t in times}
            patterns = Counter(
                "".join("?" if not seen[t] else ("1" if lineage in seen[t] else "0") for t in times)
                for lineage in (seen[times[0]] or set())
            )
            for mask, n in sorted(patterns.items()):
                paths.append(
                    {
                        "donor": d,
                        "layer": name,
                        "visits": tuple(times),
                        "path": mask,
                        "baseline_lineages": n,
                    }
                )
        for start, end in pairs:
            key = {"donor": d, "before": start, "after": end}
            for name in layers:
                row = {**key, "layer": name}
                if (d, start) not in source or (d, end) not in source:
                    intervals.append({**row, "status": "unavailable_visit"})
                    continue
                left, right = source[d, start][name], source[d, end][name]
                if not left or not right:
                    intervals.append({**row, "status": "no_usable_cells"})
                    continue
                detail = _members(left, right)
                # Leader removal is ALWAYS within profile, never over an entire donor.
                omit = (
                    "remaining_cells",
                    "after_removal_min",
                    "after_removal_max",
                    "residual_share_min",
                    "residual_share_max",
                )
                intervals.append(
                    {
                        **row,
                        "status": "observed",
                        **{k: v for k, v in detail.items() if k not in omit},
                    }
                )
                if name != "assigned":
                    continue
                a, b = by_profile[d, start], by_profile[d, end]
                for profile in sorted(a.keys() | b.keys()):
                    stats = _members(a.get(profile, Counter()), b.get(profile, Counter()))
                    state = (
                        "followup_only"
                        if profile not in a
                        else "baseline_only"
                        if profile not in b
                        else "different_lineages"
                        if not stats["recovered_lineages"]
                        else "mixed"
                        if stats["followup_only"]
                        else "returning_only"
                    )
                    profiles.append({**key, "alfu_id": profile, "state": state, **stats})
    cols = ["donor", "before", "after"]
    allmetrics = list(_members(Counter(), Counter()))
    detailcols = allmetrics[:8] + ["lineage_recovery", "returning_cell_share"]
    result = ALFURecurrence(
        pd.DataFrame(coverage),
        pd.DataFrame(intervals, columns=cols + ["layer", "status"] + detailcols),
        pd.DataFrame(profiles, columns=cols + ["alfu_id", "state"] + allmetrics),
        pd.DataFrame(paths, columns=["donor", "layer", "visits", "path", "baseline_lineages"]),
    )
    reference_id = reference.reference_id
    for table in (result.coverage, result.intervals, result.profiles, result.paths):
        table["reference_id"] = reference_id
    return result
