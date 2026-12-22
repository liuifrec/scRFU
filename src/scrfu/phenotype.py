"""Matched phenotype comparisons of local RFUs using donor-level replication."""

from __future__ import annotations

from collections.abc import Sequence
from functools import lru_cache
from math import comb

import numpy as np
import pandas as pd

from .tissue import _ID, _adjust, _columns, _holm, _refs, _require_qualified, _summary


@lru_cache(maxsize=4096)
def _hit_and_miss(population: int, focal: int, hits: int) -> tuple[float, float]:
    """Compute both tails before rounding, even for near-certain hits."""
    if not 0 <= focal <= population or not 0 <= hits <= population:
        raise ValueError("Invalid margins.")
    if hits == 0 or focal == 0:
        return 0.0, 1.0
    if population - focal < hits:
        return 1.0, 0.0
    # Exchanging the two subsets preserves the probability of no overlap.
    hits, focal = sorted((hits, focal))
    total = comb(population, hits)
    miss = comb(population - focal, hits)
    return (total - miss) / total, miss / total


def _probability_hit(population: int, focal: int, hits: int) -> float:
    """Pr(at least one hit) under exchangeability within one stratum."""
    return _hit_and_miss(population, focal, hits)[0]


def _occupancy_p(
    probabilities: np.ndarray, observed: int, misses: np.ndarray | None = None
) -> float:
    """Doubled smaller inclusive tail of the Poisson-binomial donor count."""
    if not 0 <= observed <= len(probabilities) or not np.all(
        (probabilities >= 0) & (probabilities <= 1)
    ):
        raise ValueError("Invalid probability or observed donor count.")
    distribution = np.array([1.0])
    if misses is None:
        misses = 1 - probabilities
    for p, miss in zip(probabilities, misses, strict=True):
        distribution = np.convolve(distribution, [miss, p])
    return min(1.0, 2 * min(distribution[: observed + 1].sum(), distribution[observed:].sum()))


def _hits(frame, keys, names, members):
    counts = frame.groupby(keys, observed=True, sort=True).size()
    selected = frame[frame.rfu.isin(set().union(*members))]
    by = selected.groupby([*keys, "rfu"], observed=True).size().unstack("rfu", fill_value=0)
    if all(s == [n] for n, s in zip(names, members, strict=True)):
        return counts, by.reindex(index=counts.index, columns=names, fill_value=0)
    by = by.reindex(index=counts.index, fill_value=0)
    hits = pd.DataFrame(
        {
            n: by[by.columns.intersection(s)].sum(axis=1).astype(int)
            for n, s in zip(names, members, strict=True)
        }
    )
    return counts, hits


def _randomize(matched, names, members, donors, minimum):
    """Condition on donor, exact observed tissue set and local target counts."""
    key = ["donor", *_ID]
    identities = matched.drop_duplicates([*key, "focal", "tissue"])
    ambiguous = identities.groupby(key, observed=True, sort=False).focal.transform("nunique") > 1
    n_removed = identities[ambiguous].drop_duplicates(key).shape[0]
    unique = identities[~ambiguous].copy()
    # Tissue sets remain exact, including multi-site identities. Bits encode
    # presence once per sampled tissue. Avoid a limit on integer bit width.
    codes, sites = pd.factorize(unique.tissue, sort=True)
    bits = np.array([1 << j for j in range(len(sites))], dtype=object)
    unique["pattern"] = bits[codes]
    unique["pattern"] = unique.groupby(key, observed=True, sort=False).pattern.transform("sum")
    unique = unique.drop_duplicates(key)
    group = ["donor", "pattern"]
    n, k = _hits(unique, group, names, members)
    focal = unique.groupby(group, observed=True).focal.sum().reindex(n.index)
    probs = np.zeros((len(donors), len(names)))
    misses = np.ones_like(probs)
    variable = np.zeros_like(probs, dtype=bool)
    forced = np.zeros_like(probs, dtype=bool)
    donor_ix = pd.Index(donors).get_indexer(n.index.get_level_values("donor"))
    # Across strata within each donor use the probability of at least one
    # focal observation. Each donor can add at most one to the test statistic.
    target_counts = k.to_numpy()
    totals, focal_counts = n.to_numpy(), focal.to_numpy()
    for row, col in zip(*np.nonzero(target_counts), strict=True):
        i = donor_ix[row]
        size, f, h = int(totals[row]), int(focal_counts[row]), int(target_counts[row, col])
        hit, miss = _hit_and_miss(size, f, h)
        probs[i, col] += misses[i, col] * hit
        misses[i, col] *= miss
        # Test support follows the integral margins, independently of rounding.
        variable[i, col] |= f > 0
        forced[i, col] |= h > size - f
    np.minimum(probs, 1.0, out=probs)
    _, focal_hits = _hits(unique[unique.focal], ["donor"], names, members)
    seen = focal_hits.reindex(donors, fill_value=0).gt(0).sum()
    eligible = k.groupby(level="donor", observed=True).sum().gt(0).sum()
    informative = (variable & ~forced).sum(axis=0)
    p = pd.Series(
        [
            _occupancy_p(probs[:, j], int(seen[n]), misses[:, j])
            if informative[j] >= minimum
            else np.nan
            for j, n in enumerate(names)
        ],
        index=names,
        dtype=float,
    )
    return pd.DataFrame(
        {
            "occupancy_status": np.where(
                informative >= minimum, "tested", "insufficient_variable_donors"
            ),
            "dual_phenotype_identities_excluded": n_removed,
            "identities_randomized": len(unique),
            "focal_identities_randomized": int(unique.focal.sum()),
            "target_identities_randomized": k.sum(),
            "focal_target_identities_randomized": focal_hits.sum(),
            "donors_with_target": eligible,
            "donors_variable_under_null": informative,
            "observed_focal_donors": seen,
            "expected_focal_donors": probs.sum(axis=0),
            "p_occupancy": p,
            "p_occupancy_holm": _holm(p),
        }
    )


def phenotype_associations(
    cells: pd.DataFrame,
    targets: pd.DataFrame,
    *,
    reference_id: str,
    focal: str,
    comparator: str,
    min_units: int = 1,
    min_donors: int = 6,
    pools: dict[str, Sequence[str]] | None = None,
    return_donors: bool = False,
) -> pd.DataFrame | tuple[pd.DataFrame, pd.DataFrame]:
    """Pair phenotype groups within donor and tissue for distinct TRB identities.

    Supply the complete two-phenotype qualified population. See docs/tissue.md
    for exchangeability assumptions. If pools is supplied, return only those
    groups, as a distinct exploratory family.
    """
    if type(min_units) is not int or min_units < 1 or type(min_donors) is not int or min_donors < 2:
        raise ValueError("Invalid coverage limits.")
    _columns(cells, ["cell_id", "donor", "tissue", "phenotype", "rfu", "reference_id", *_ID])
    _columns(targets, ["rfu", "reference_id"])
    _refs(cells, reference_id)
    _refs(targets, reference_id)
    if not targets.rfu.is_unique or not cells.cell_id.is_unique:
        raise ValueError("Use unique targets and one primary TRB per cell.")
    _require_qualified(cells)
    if focal == comparator or set(cells.phenotype) != {focal, comparator}:
        raise ValueError("Supply exactly the two named phenotypes.")
    if (cells.groupby(_ID, observed=True).rfu.nunique() > 1).any():
        raise ValueError("The same identity has conflicting labels.")
    names = list(targets.rfu) if pools is None else list(pools)
    members = [[n] for n in names] if pools is None else list(pools.values())
    allowed = set(targets.rfu)
    if not names or any(
        not isinstance(n, str) or not n.strip() or n != n.strip() or n in allowed
        for n in (pools or {})
    ):
        raise ValueError("Use distinct names for pools.")
    if any(not s or len(s) != len(set(s)) or not set(s).issubset(allowed) for s in members):
        raise ValueError("Use nonempty sets of distinct local target RFUs.")
    site = ["donor", "tissue"]
    x = cells[["donor", "tissue", "rfu", *_ID]].copy()
    x["focal"] = cells.phenotype.eq(focal)
    x = x.drop_duplicates([*site, "focal", *_ID])
    support = x.groupby([*site, "focal"], observed=True).size().unstack("focal", fill_value=0)
    ok = support.ge(min_units).all(axis=1)
    if not ok.any():
        raise ValueError("No paired donor-tissues meet both coverage thresholds.")
    matched = x.loc[pd.MultiIndex.from_frame(x[site]).isin(ok[ok].index)]
    # Collapse expansions or repeated tissues within donor × phenotype.
    distinct = matched.drop_duplicates(["donor", "focal", *_ID])
    den, num = _hits(distinct, ["donor", "focal"], names, members)
    donors = list(den.unstack().index)
    sizes = ok.groupby(level="donor", observed=True).sum().reindex(donors)
    contrast = f"{focal}_minus_{comparator}"
    site_label = "all paired tissues"
    rates = []
    details = {}
    for fg, side in ((True, "left"), (False, "right")):
        n = den.xs(fg, level="focal").reindex(donors).to_numpy()
        k = num.xs(fg, level="focal").reindex(donors).to_numpy()
        rates.append(k / n[:, None] * 1e4)
        details[side + "_total"] = n[:, None]
        details[side + "_target"] = k
    out = _adjust(
        _summary(
            names,
            contrast,
            site_label,
            np.ones(len(donors), dtype=bool),
            *rates,
            min_donors,
            reference_id,
            "donor_identity",
            min_units,
        )
    ).set_index("rfu")
    out = out.rename(columns={"status": "sign_status", "p_holm": "p_sign_holm"})
    out["donors_excluded"] = cells.donor.nunique() - len(donors)
    out["paired_donor_tissues"] = int(ok.sum())
    out["local_labels"] = [",".join(sorted(s)) for s in members]
    for col, arr in details.items():
        out[col] = np.broadcast_to(arr.sum(axis=0), (len(names),))
    randomization = _randomize(matched, names, members, donors, min_donors)
    out = out.join(randomization, validate="one_to_one").reset_index()
    if return_donors:
        table = pd.DataFrame(
            {
                "reference_id": reference_id,
                "minimum_units": min_units,
                "donor": np.repeat(np.asarray(donors, dtype=object), len(names)),
                "rfu": np.tile(names, len(donors)),
                "eligible": True,
                "contrast": contrast,
                "tissue": site_label,
                "paired_tissues_used": np.repeat(sizes.to_numpy(), len(names)),
            }
        )
        for side, rate in zip(("left", "right"), rates, strict=True):
            for suffix in ("_total", "_target"):
                name = side + suffix
                table[name] = np.broadcast_to(details[name], rate.shape).ravel()
            table[side + "_per_10000"] = rate.ravel()
        table["delta_per_10000"] = table.left_per_10000 - table.right_per_10000
        return out, table
    return out
