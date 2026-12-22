"""Profile coverage and within-library merging in a leave-one-person-out audit."""

from __future__ import annotations

import pandas as pd

from .alfu import _SIG, _prepared

__all__ = ["audit_alfu_transfer"]


def audit_alfu_transfer(cells: pd.DataFrame, *, min_donors: int = 2) -> pd.DataFrame:
    """Return cumulative held-out coverage and within-visit collision counts.

    Input is prepare_alfu_cells output. Numeric V families are required for
    the coarsened descriptors. Each donor and every associated visit are held
    out as a unit. Each count of colliding pairs refers to distinct external
    lineages within a single donor and visit. The descriptors do not replace
    the original labels or claim antibody function.
    """
    if type(min_donors) is not int or min_donors < 1:
        raise ValueError("min_donors must be a positive integer")
    raw = _prepared(cells)
    if raw.donor.nunique() < 2:
        raise ValueError("Two or more distinct donors required")
    d = raw.loc[raw.pair_status.eq("eligible")].copy().reset_index(drop=True)
    if d.empty:
        raise ValueError("No eligible paired profiles")
    d["heavy_fam"] = d.heavy_v.str.extract(r"^(IGHV[0-9]+)", expand=False)
    d["light_fam"] = d.light_v.str.extract(r"^(IG[KL]V[0-9]+)", expand=False)
    if d[["heavy_fam", "light_fam"]].isna().any().any():
        raise ValueError("A numeric V family is required for this audit")
    for chain in ["heavy", "light"]:
        d[chain + "_band"] = (pd.to_numeric(d[chain + "_length"]) - 1) // 3
    fam = ["heavy_fam", "light_locus", "light_fam", "heavy_j"]
    paired = [*fam, "light_j"]
    tiers = [
        ("paired_exact", _SIG),
        ("paired_V_families", [*paired, "heavy_length", "light_length"]),
        ("paired_bands", [*paired, "heavy_band", "light_band"]),
        ("paired_families_no_length", paired),
        ("paired_families_heavy_J", fam),
    ]
    by_visit = d.drop_duplicates(["donor", "visit", "lineage_id"])
    total = by_visit.groupby(["donor", "visit"], observed=True).size()
    denom = int((total * (total - 1) // 2).sum())
    prior = pd.Series(False, index=d.index)
    records = []
    for level, keys in tiers:
        # Distinct donors supporting each eligible row, excluding its own donor.
        other = d.groupby(keys, observed=True).donor.transform("nunique") - 1
        hit = other.ge(min_donors)
        if (prior & ~hit).any():
            raise ArithmeticError("Inconsistent resolution ladder")
        n = by_visit.groupby(["donor", "visit", *keys], observed=True).size()
        count = int((n * (n - 1) // 2).sum())
        records.append(
            {
                "descriptor": level,
                "min_donors": min_donors,
                "source_cells": len(raw),
                "donors": raw.donor.nunique(),
                "eligible_donors": d.donor.nunique(),
                "eligible_cells": len(d),
                "covered_cells": int(hit.sum()),
                "newly_covered": int((hit & ~prior).sum()),
                "mean_donor_coverage": float(hit.groupby(d.donor, observed=True).mean().mean()),
                "donors_with_hit": d.loc[hit, "donor"].nunique(),
                "paired_lineages": denom,
                "colliding_pairs": count,
                "collision_rate": count / denom if denom else float("nan"),
            }
        )
        prior = hit
    return pd.DataFrame(records)
