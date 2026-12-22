"""Descriptive ALFU prototype for paired B-cell lineage profiles.

Lineages are external calls scoped to one donor. ALFUs are exact metadata
profiles shared by independently observed lineages. Neither class implies
common ancestry across people, binding specificity, nor antibody function.
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from numbers import Integral
from typing import Any

import numpy as np
import pandas as pd

__all__ = [
    "ALFUReference",
    "ALFUSummary",
    "prepare_alfu_cells",
    "alfu_from_bcr",
    "fit_alfu_reference",
    "apply_alfu_reference",
    "evaluate_alfu_reference",
    "summarize_alfu",
    "annotate_alfu",
]

_VERSION = "scrfu.alfu.paired.v1"
_VISIT = ["donor", "visit"]
_CELL = [*_VISIT, "cell_id"]
_LINEAGE = ["donor", "lineage_id"]
_SIG = ["heavy_v", "heavy_j", "heavy_length", "light_locus", "light_v", "light_j", "light_length"]
_SUPPORT = ["training_donors", "training_lineages", "training_cells"]
_COUNTS = [
    "source_cells",
    "eligible_cells",
    "assigned_cells",
    "eligible_lineages",
    "assigned_lineages",
]


def _text(x: Any) -> bool:
    return (
        isinstance(x, str)
        and x.strip() == x
        and x.lower() not in {"", "null", "none", "unknown", "na", "nan", "unassigned", "<na>"}
    )


def _frame(df: Any, fields: list[str], keys: list[str]) -> pd.DataFrame:
    if not isinstance(df, pd.DataFrame) or not df.columns.is_unique:
        raise TypeError("Provide a pandas DataFrame with distinct column names")
    missing = set(fields).difference(df.columns)
    if missing:
        raise ValueError("Missing columns: " + ", ".join(sorted(missing)))
    if any(not all(map(_text, df[col])) for col in keys):
        raise ValueError("Use nonempty unpadded string identifiers")
    if df.duplicated(keys).any():
        raise ValueError("Duplicate observation key: " + ", ".join(keys))
    return df.reset_index(drop=True).copy()


def _boolean(x: Any) -> bool:
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, str) and x.lower() in {"t", "true", "f", "false"}:
        return x.lower() in {"t", "true"}
    raise ValueError("Use explicit true/false or T/F flags")


def _gene(value: Any, prefix: str) -> bool:
    return bool(_text(value) and re.fullmatch(prefix + r"[A-Za-z0-9*./_-]+", value))


def _length(value: Any) -> int | None:
    if isinstance(value, (bool, np.bool_)):
        return None
    try:
        length = float(value)
    except (ValueError, TypeError):
        return None
    return int(length) if length.is_integer() and length > 0 else None


def _valid(key: tuple[Any, ...]) -> bool:
    hv, hj, hl, locus, lv, lj, ll = key
    return bool(
        _gene(hv, "IGHV")
        and _gene(hj, "IGHJ")
        and _length(hl)
        and _text(locus)
        and locus in ("IGK", "IGL")
        and _gene(lv, locus + "V")
        and _gene(lj, locus + "J")
        and _length(ll)
    )


def _key(values: tuple[Any, ...]) -> tuple[Any, ...]:
    hv, hj, hl, locus, lv, lj, ll = values
    return hv, hj, _length(hl), locus, lv, lj, _length(ll)


def _fingerprint(value: Any) -> str:
    payload = json.dumps(value, separators=(",", ":"), sort_keys=True, allow_nan=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def prepare_alfu_cells(
    chains: pd.DataFrame,
    cells: Any,
    *,
    namespace: str,
) -> pd.DataFrame:
    """Resolve one row per registered B cell from IGH/IGK/IGL chain metadata.

    Supply a roster (DataFrame or object with .obs) keyed by donor, visit,
    cell_id. Only productive chains count. A lineage identifier on the heavy
    chain is required. V and J calls retain allele resolution. Supply heavy
    SHM as a fraction in [0, 1]. Cells lacking eligible partners remain in the
    denominator. The input is never modified and sequences are not copied.
    """
    if not _text(namespace):
        raise ValueError("Declare a nonempty namespace for species, annotation and lineage rules")
    source = _frame(getattr(cells, "obs", cells), _CELL, _CELL)
    roster = source[_CELL].copy()
    roster["cell_state"] = source.get("cell_state", None)
    if roster.empty:
        raise ValueError("The cell roster is empty")
    key = [*_CELL, "sequence_id"]
    required = [*key, "locus", "productive", "v_call", "j_call", "junction_aa_length", "lineage_id"]
    chain = _frame(chains, required, key)
    fields = required + [k for k in ("shm", "c_call") if k in chain]
    chain = chain[fields].merge(
        roster[_CELL].assign(_registered=True), on=_CELL, how="left", validate="many_to_one"
    )
    if chain["_registered"].isna().any():
        raise ValueError("Chain key missing from the B-cell roster")
    if not chain.locus.isin(["IGH", "IGK", "IGL"]).all():
        raise ValueError("Only IGH, IGK and IGL records belong in this assay")
    chain = chain.loc[chain.productive.map(_boolean).astype(bool)].copy()
    records = roster.assign(namespace=namespace)
    for kind, heavy in (("heavy", True), ("light", False)):
        selected = chain.loc[chain.locus.eq("IGH") == heavy]
        counts = selected.groupby(_CELL, observed=True, sort=False).size().rename("n_" + kind)
        records = records.merge(counts.reset_index(), on=_CELL, how="left", validate="one_to_one")
        records["n_" + kind] = records["n_" + kind].fillna(0).astype(int)
        unique = selected.loc[~selected.duplicated(_CELL, keep=False)]
        names = {
            "v_call": kind + "_v",
            "j_call": kind + "_j",
            "junction_aa_length": kind + "_length",
        }
        if heavy:
            names.update(lineage_id="lineage_id", c_call="isotype", shm="shm")
        else:
            names.update(locus="light_locus", lineage_id="light_lineage")
        projection = unique.reindex(columns=[*_CELL, *names]).rename(columns=names)
        records = records.merge(projection, how="left", on=_CELL, validate="one_to_one")
    for name in ("heavy_length", "light_length"):
        records[name] = pd.array(records[name].map(_length), dtype="Int64")

    def _isotype(x: Any) -> str | None:
        if _text(x):
            found = re.fullmatch(r"IG(?:H)?(M|D|G[1-4]?|A[12]?|E)(?:\*[A-Za-z0-9]+)?", x.upper())
            if found:
                return "Ig" + found.group(1)
        return None

    records["isotype"] = records.isotype.map(_isotype)
    if any(isinstance(x, (bool, np.bool_)) for x in records.shm):
        raise ValueError("SHM must be a numeric fraction, not a flag")
    records["shm"] = pd.to_numeric(records.shm, errors="raise").astype(float)
    if not records.shm.dropna().between(0, 1).all():
        raise ValueError("SHM must be missing or a fraction from zero to one")
    same = records.lineage_id.eq(records.light_lineage).fillna(False)
    conflict = records.light_lineage.map(_text) & ~same
    valid = [_valid(x) for x in records[_SIG].itertuples(index=False, name=None)]
    records["pair_status"] = np.select(
        [
            records.n_heavy.eq(0),
            records.n_heavy.gt(1),
            records.n_light.eq(0),
            records.n_light.gt(1),
            ~records.lineage_id.map(_text),
            conflict,
            np.logical_not(valid),
        ],
        [
            "missing_heavy",
            "ambiguous_heavy",
            "missing_light",
            "ambiguous_light",
            "missing_lineage",
            "discordant_lineage",
            "unresolved_profile",
        ],
        default="eligible",
    )
    eligible = records.pair_status.eq("eligible")
    # Different profiles within one externally defined lineage are not silently
    # split into separate families. Pool only within the supplied analysis panel.
    distinct = records.loc[eligible, _LINEAGE + _SIG].drop_duplicates()
    bad = distinct.loc[distinct.duplicated(_LINEAGE, keep=False), _LINEAGE]
    if not bad.empty:
        conflicts = pd.MultiIndex.from_frame(records[_LINEAGE]).isin(pd.MultiIndex.from_frame(bad))
        records.loc[eligible & conflicts, "pair_status"] = "inconsistent_lineage"
    return records.drop(columns="light_lineage")


@dataclass(frozen=True)
class ALFUReference:
    """Immutable, aggregate-only reference of exact paired profiles."""

    namespace: str
    min_donors: int
    fit_donors: int
    rows: tuple[tuple[Any, ...], ...]

    def __post_init__(self) -> None:
        if not _text(self.namespace):
            raise ValueError("Invalid annotation namespace")
        for value in (self.min_donors, self.fit_donors):
            if type(value) is not int or value < 1:
                raise ValueError("Use positive integer donor counts")
        if not isinstance(self.rows, tuple):
            raise TypeError("Expected a tuple of frozen profile records")
        previous = None
        for row in self.rows:
            if not isinstance(row, tuple) or len(row) != len(_SIG) + len(_SUPPORT):
                raise ValueError("Invalid profile record")
            key = row[:-3]
            if not _valid(key) or type(key[2]) is not int or type(key[6]) is not int:
                raise ValueError("Invalid paired profile")
            if previous is not None and previous >= key:
                raise ValueError("Duplicate or unsorted paired profile")
            previous = key
            d, n, c = row[-3:]
            if not all(type(v) is int for v in (d, n, c)) or not (
                self.min_donors <= d <= self.fit_donors and d <= n <= c
            ):
                raise ValueError("Inconsistent donor, lineage or cell support")

    def _payload(self) -> dict[str, Any]:
        return dict(
            schema=_VERSION,
            namespace=self.namespace,
            min_donors=self.min_donors,
            fit_donors=self.fit_donors,
            rows=self.rows,
        )

    @property
    def reference_id(self) -> str:
        """Content digest. It identifies the reference, not its study provenance."""
        return _fingerprint(self._payload())

    @property
    def profiles(self) -> pd.DataFrame:
        """Aggregate metadata only. Active donor identifiers are omitted."""
        table = pd.DataFrame(self.rows, columns=_SIG + _SUPPORT)
        table["alfu_id"] = [
            "ALFU_" + _fingerprint([_VERSION, self.namespace, row[:-3]]) for row in self.rows
        ]
        return table

    def to_json(self) -> str:
        return json.dumps(dict(**self._payload(), reference_id=self.reference_id), sort_keys=True)

    @classmethod
    def from_json(cls, data: str) -> ALFUReference:
        payload = json.loads(data)
        if not isinstance(payload, dict) or payload.pop("schema", None) != _VERSION:
            raise ValueError("Incompatible ALFU schema")
        digest = payload.pop("reference_id", None)
        if set(payload) != {"namespace", "min_donors", "fit_donors", "rows"}:
            raise ValueError("Unexpected or missing ALFU fields")
        payload["rows"] = tuple(tuple(row) for row in payload["rows"])
        ref = cls(**payload)
        if ref.reference_id != digest:
            raise ValueError("Reference content digest mismatch")
        return ref


def _prepared(cells: pd.DataFrame) -> pd.DataFrame:
    required = [*_CELL, *_SIG, "namespace", "lineage_id", "pair_status", "shm", "isotype"]
    table = _frame(cells, required, _CELL)
    if (
        table.empty
        or table.namespace.nunique(dropna=False) != 1
        or not _text(table.namespace.iloc[0])
    ):
        raise ValueError("Expected one nonempty annotation namespace")
    eligible = table.loc[table.pair_status.eq("eligible")]
    if "cell_state" not in table:
        table["cell_state"] = None
    if not table.shm.dropna().between(0, 1).all():
        raise ValueError("SHM must be missing or a fraction from zero to one")
    if not all(map(_text, eligible.lineage_id)) or not all(
        _valid(k) for k in eligible[_SIG].itertuples(index=False, name=None)
    ):
        raise ValueError("Incomplete eligible lineage or profile")
    if eligible[_LINEAGE + _SIG].drop_duplicates().duplicated(_LINEAGE).any():
        raise ValueError("Multiple eligible profiles per donor lineage")
    return table


def fit_alfu_reference(cells: pd.DataFrame, *, min_donors: int = 2) -> ALFUReference:
    """Build a catalog of observed paired profiles supported by distinct donors."""
    table = _prepared(cells)
    if isinstance(min_donors, bool) or not isinstance(min_donors, Integral) or min_donors < 1:
        raise ValueError("min_donors must be a positive integer")
    retained = table.loc[table.pair_status.eq("eligible")]
    lineages = retained.drop_duplicates(_LINEAGE)
    by_profile = lineages.groupby(_SIG, observed=True, sort=True)
    stats = by_profile.donor.agg(["nunique", "size"])
    stats["cells"] = retained.groupby(_SIG, observed=True).size()
    rows = tuple(
        sorted(
            _key(key) + tuple(int(v) for v in values)
            for key, values in stats.iterrows()
            if values["nunique"] >= min_donors
        )
    )
    return ALFUReference(
        str(table.namespace.iloc[0]), int(min_donors), int(table.donor.nunique()), rows
    )


def apply_alfu_reference(cells: pd.DataFrame, reference: ALFUReference) -> pd.DataFrame:
    """Annotate prepared cells and retain unresolved and unseen observations."""
    if not isinstance(reference, ALFUReference):
        raise TypeError("An ALFUReference is required")
    table = _prepared(cells)
    if table.namespace.iloc[0] != reference.namespace:
        raise ValueError("ALFU annotation namespace mismatch")
    if {"reference_id", "alfu_id", "alfu_status"}.intersection(table.columns):
        raise ValueError("Apply a reference only to unannotated prepared cells")
    lookup = {
        row[:-3]: name for row, name in zip(reference.rows, reference.profiles.alfu_id, strict=True)
    }
    table["alfu_id"] = [
        lookup.get(_key(key)) if ok else None
        for key, ok in zip(
            table[_SIG].itertuples(index=False, name=None),
            table.pair_status.eq("eligible"),
            strict=True,
        )
    ]
    table["reference_id"] = reference.reference_id
    status = table.pair_status
    if isinstance(status.dtype, pd.CategoricalDtype):
        # A stored categorical can lack the two new assignment labels.
        status = status.astype(object)
    table["alfu_status"] = status.where(~status.eq("eligible"), "unrepresented")
    table.loc[table.alfu_id.notna(), "alfu_status"] = "assigned"
    return table


def alfu_from_bcr(
    bcr: Any,
    cells: Any,
    *,
    namespace: str,
    lineage_key: str = "clonal_family_id",
) -> pd.DataFrame:
    """Adapt scrfu.bcr.prepare_bcr_table output using all productive candidates.

    The BCR workflow uses a global cell key. Its roster must therefore have
    globally unique cell_id values. Explicitly opt in to externally assigned
    clonotype IDs if no lineage calls exist and describe their scope.
    """
    if lineage_key not in {"clonal_family_id", "clonotype_id"}:
        raise ValueError("Use clonal_family_id or explicitly opt into clonotype_id")
    roster = _frame(getattr(cells, "obs", cells), _CELL, ["cell_id"])
    selected = getattr(bcr, "receptors", bcr)
    required = [
        "cell_id",
        "sequence_id",
        "chain",
        "productive",
        "v_call",
        "j_call",
        "cdr3aa",
        "mutation_frequency",
        "isotype",
        lineage_key,
    ]
    if not isinstance(selected, pd.DataFrame) or set(required).difference(selected.columns):
        raise ValueError("Expected a canonical scRFU BCR receptor table")
    table = selected[required].merge(
        roster[_CELL], on="cell_id", how="left", validate="many_to_one"
    )
    table["junction_aa_length"] = table["cdr3aa"].astype("string").str.len()
    table = table.rename(
        columns={
            "chain": "locus",
            lineage_key: "lineage_id",
            "mutation_frequency": "shm",
            "isotype": "c_call",
        }
    )
    return prepare_alfu_cells(table, roster, namespace=namespace)


def _count(frame: pd.DataFrame) -> dict[str, int]:
    ok = frame.loc[frame.pair_status.eq("eligible")]
    hit = frame.loc[frame.alfu_id.notna()]
    return {
        "source_cells": len(frame),
        "eligible_cells": len(ok),
        "assigned_cells": len(hit),
        "eligible_lineages": int(ok.lineage_id.nunique()),
        "assigned_lineages": int(hit.lineage_id.nunique()),
    }


def _fraction(x: int, y: int) -> float:
    return x / y if y else float("nan")


def evaluate_alfu_reference(cells: pd.DataFrame, *, min_donors: int = 2) -> pd.DataFrame:
    """Leave one donor and all their visits out. Measure descriptive coverage."""
    table = _prepared(cells)
    if table.donor.nunique() < 2:
        raise ValueError("At least two donors are needed for held-out evaluation")
    if isinstance(min_donors, bool) or not isinstance(min_donors, Integral) or min_donors < 1:
        raise ValueError("min_donors must be a positive integer")
    if {"reference_id", "alfu_id", "alfu_status"}.intersection(table.columns):
        raise ValueError("Apply a reference only to unannotated prepared cells")

    # Each eligible donor-lineage has exactly one profile across all visits.
    # Its cell and lineage counts are additive, so subtract the held donor once
    # per profile and reconstruct the same catalog (including its exact digest).
    source = table.groupby("donor", observed=True).size().to_dict()
    support = {donor: {} for donor in source}
    eligible = table.loc[table.pair_status.eq("eligible")]
    counts = eligible.groupby(["donor", *_SIG], observed=True, sort=False).agg(
        lineages=("lineage_id", "nunique"), cells=("cell_id", "size")
    )
    totals = {}
    for (donor, *profile), n, cells_in_profile in counts.itertuples(name=None):
        key = tuple(profile)
        support[donor][key] = (n, cells_in_profile)
        donors, lineages, size = totals.get(key, (0, 0, 0))
        totals[key] = (donors + 1, lineages + n, size + cells_in_profile)
    candidates = [(key, stats) for key, stats in totals.items() if stats[0] >= min_donors]
    rows = []
    for donor in sorted(source):
        held = support[donor]
        training = []
        for key, (donors, lineages, size) in candidates:
            n, m = held.get(key, (0, 0))
            remaining = donors - int(m > 0)
            if remaining >= min_donors:
                training.append((*_key(key), remaining, lineages - n, size - m))
        ref = ALFUReference(
            str(table.namespace.iloc[0]), int(min_donors), len(source) - 1, tuple(sorted(training))
        )
        represented = {row[:-3] for row in ref.rows}
        assigned = [amounts for key, amounts in held.items() if _key(key) in represented]
        values = dict(
            source_cells=source[donor],
            eligible_cells=sum(m for _, m in held.values()),
            assigned_cells=sum(m for _, m in assigned),
            eligible_lineages=sum(n for n, _ in held.values()),
            assigned_lineages=sum(n for n, _ in assigned),
        )
        rows.append(
            dict(
                donor=donor,
                fit_donors=ref.fit_donors,
                reference_id=ref.reference_id,
                profiles=len(ref.rows),
                **values,
                cell_coverage=_fraction(values["assigned_cells"], values["eligible_cells"]),
                lineage_coverage=_fraction(
                    values["assigned_lineages"], values["eligible_lineages"]
                ),
            )
        )
    return pd.DataFrame(rows)


@dataclass(frozen=True)
class ALFUSummary:
    """Cells are counted once. Composition tables are sparse, visit status is explicit."""

    reference_id: str
    visits: pd.DataFrame
    lineages: pd.DataFrame
    families: pd.DataFrame
    composition: pd.DataFrame
    prevalence: pd.DataFrame
    turnover: pd.DataFrame
    lineage_changes: pd.DataFrame


def _assigned(cells: pd.DataFrame, reference: ALFUReference) -> pd.DataFrame:
    if not {"reference_id", "alfu_id", "alfu_status"}.issubset(cells.columns):
        raise ValueError("Expected cells labeled by apply_alfu_reference")
    if not cells.reference_id.fillna("").eq(reference.reference_id).all():
        raise ValueError("Mixed or unexpected reference digest")
    raw = cells.drop(columns=["reference_id", "alfu_id", "alfu_status"])
    projected = apply_alfu_reference(raw, reference)
    for field in ("alfu_id", "alfu_status"):
        expected = projected[field].fillna("").tolist()
        if expected != cells[field].astype(object).fillna("").tolist():
            raise ValueError("Inconsistent reference assignment")
    return projected


def _turnover(
    donor: str, before: str, after: str, left: pd.DataFrame | None, right: pd.DataFrame | None
) -> dict[str, Any]:
    row = dict(donor=donor, before=before, after=after)
    if left is None or right is None:
        return dict(**row, status="unavailable_visit")
    if left.empty or right.empty:
        return dict(**row, status="no_assigned_cells")
    l1, l2 = set(left.lineage_id), set(right.lineage_id)
    a1, a2 = set(left.alfu_id), set(right.alfu_id)
    shared = l1.intersection(l2)
    both = a1.intersection(a2)
    unchanged = set(left.loc[left.lineage_id.isin(shared), "alfu_id"])

    def overlap(column: str) -> float:
        counts = pd.concat(
            [frame[column].value_counts(normalize=True) for frame in (left, right)], axis=1
        )
        return float(counts.fillna(0).min(axis=1).sum())

    fine, coarse = overlap("lineage_id"), overlap("alfu_id")
    if fine > coarse + 1e-12:
        raise ArithmeticError("Nonconserving lineage to family map")
    return dict(
        **row,
        status="observed",
        shared_lineages=len(shared),
        lineage_union=len(l1 | l2),
        shared_families=len(both),
        family_union=len(a1 | a2),
        families_without_shared_lineage=len(both - unchanged),
        lineage_overlap=fine,
        family_overlap=coarse,
        lineage_tv=1 - fine,
        family_tv=1 - coarse,
    )


def _changes(lineages: pd.DataFrame, states: pd.DataFrame, turnover: pd.DataFrame) -> pd.DataFrame:
    """Changes for shared donor lineages. No inferred direction of class switching."""
    keys = [*_VISIT, "lineage_id", "alfu_id"]
    names = [*keys, "cells", "shm_known", "shm_mean", "isotype_known"]
    repeated = ["donor", "lineage_id", "alfu_id"]
    cols = [
        *repeated,
        "before",
        "after",
        "cells_before",
        "cells_after",
        "shm_known_before",
        "shm_known_after",
        "shm_change",
        "isotype_known_before",
        "isotype_known_after",
        "isotypes_before",
        "isotypes_after",
        "isotype_set_changed",
    ]
    if lineages.empty or turnover.empty:
        return pd.DataFrame(columns=cols)
    # Count sets of observed annotations, including whether either visit lacks labels.
    isotypes = (
        states.groupby(keys, observed=True)
        .isotype.agg(lambda x: ",".join(sorted(set(x.dropna()))) or None)
        .rename("isotypes")
        .reset_index()
    )
    available = lineages[names].merge(isotypes, on=keys, validate="one_to_one")
    links = turnover.loc[turnover.status.eq("observed"), ["donor", "before", "after"]]
    joined = links.merge(
        available.rename(columns={"visit": "before"}), on=["donor", "before"]
    ).merge(
        available.rename(columns={"visit": "after"}),
        on=[*repeated, "after"],
        suffixes=("_before", "_after"),
        validate="many_to_one",
    )
    joined["shm_change"] = joined.shm_mean_after - joined.shm_mean_before
    available_calls = joined.isotype_known_before.gt(0) & joined.isotype_known_after.gt(0)
    changed = joined.isotypes_before.ne(joined.isotypes_after).astype("boolean")
    joined["isotype_set_changed"] = changed.where(available_calls)
    return joined[cols]


def _visit_registry(obs: pd.DataFrame, visits: pd.DataFrame) -> pd.DataFrame:
    """Validate the independent visit roster against the observed donor-visit keys."""
    registry = _frame(visits, [*_VISIT, "order", "observed"], _VISIT)
    registry = registry[[*_VISIT, "order", "observed"]].copy()
    registry["observed"] = registry.observed.map(_boolean)
    registry["order"] = pd.to_numeric(registry.order, errors="raise")
    if (
        not np.isfinite(registry.order.to_numpy(dtype=float)).all()
        or registry.duplicated(["donor", "order"]).any()
    ):
        raise ValueError("Supply finite, distinct visit orders for each donor")
    registry = registry.sort_values(["donor", "order"])
    observed = obs[_VISIT].drop_duplicates().itertuples(index=False, name=None)
    if set(observed) != set(
        registry.loc[registry.observed, _VISIT].itertuples(index=False, name=None)
    ):
        raise ValueError("Observed roster and source cells do not agree")
    return registry


def summarize_alfu(
    cells: pd.DataFrame, visits: pd.DataFrame, reference: ALFUReference
) -> ALFUSummary:
    """Summarize one panel with an independent donor × visit roster.

    A sample marked observed requires at least one source cell. Missing
    samples remain unknown. Adjacent intervals and the first-to-last interval
    reuse donors. Overlap conditions on reference-assigned B cells only.
    """
    obs = _assigned(cells, reference)
    registry = _visit_registry(obs, visits)
    groups = obs.groupby(_VISIT, sort=False, observed=True)
    totals, visited, intervals = [], {}, []
    for (d, v), part in groups:
        counts = _count(part)
        totals.append(
            dict(donor=d, visit=v, **counts, cell_coverage=counts["assigned_cells"] / len(part))
        )
        visited[d, v] = part.loc[part.alfu_id.notna()]
    metrics = registry.merge(pd.DataFrame(totals), on=_VISIT, how="left", validate="one_to_one")
    metrics[_COUNTS] = metrics[_COUNTS].astype("Int64")
    for d, part in registry.groupby("donor", observed=True):
        timeline = part.visit.tolist()
        pairs = list(zip(timeline[:-1], timeline[1:], strict=True))
        if len(timeline) > 2:
            pairs.append((timeline[0], timeline[-1]))
        for start, end in pairs:
            intervals.append(
                _turnover(d, start, end, visited.get((d, start)), visited.get((d, end)))
            )
    hit = obs.loc[obs.alfu_id.notna()]
    by = [*_VISIT, "alfu_id"]

    def counts(keys: list[str]) -> pd.DataFrame:
        grouped = hit.groupby(keys, observed=True, sort=True)
        scalars = grouped.agg(
            cells=("cell_id", "size"),
            distinct_lineages=("lineage_id", "nunique"),
            shm_known=("shm", "count"),
            shm_mean=("shm", "mean"),
            isotype_known=("isotype", "count"),
        ).reset_index()
        df = scalars.merge(
            metrics[[*_VISIT, "source_cells", "assigned_cells"]], on=_VISIT, validate="many_to_one"
        )
        df["source_fraction"] = df.cells / df.source_cells
        df["assigned_fraction"] = df.cells / df.assigned_cells
        return df

    lineages = counts([*by, "lineage_id"])
    families = counts(by)
    states = hit[[*by, "lineage_id", "isotype", "cell_state"]].copy()
    states[["isotype", "cell_state"]] = states[["isotype", "cell_state"]].astype("string")
    composition = (
        states.groupby([*by, "lineage_id", "isotype", "cell_state"], observed=True, dropna=False)
        .size()
        .reset_index(name="cells")
    )
    prevalence = reference.profiles[["alfu_id"]].copy()
    positives = hit.groupby("alfu_id", observed=True).donor.nunique()
    prevalence["detected_donors"] = prevalence.alfu_id.map(positives).fillna(0).astype(int)
    prevalence["source_donors"] = int(obs.donor.nunique())
    prevalence["eligible_donors"] = int(obs.loc[obs.pair_status.eq("eligible"), "donor"].nunique())
    prevalence["prevalence"] = prevalence.detected_donors / prevalence.eligible_donors.replace(
        0, np.nan
    )
    turn_cols = [
        "donor",
        "before",
        "after",
        "status",
        "shared_lineages",
        "lineage_union",
        "shared_families",
        "family_union",
        "families_without_shared_lineage",
        "lineage_overlap",
        "family_overlap",
        "lineage_tv",
        "family_tv",
    ]
    turnover = pd.DataFrame(intervals, columns=turn_cols)
    return ALFUSummary(
        reference.reference_id,
        metrics,
        lineages,
        families,
        composition,
        prevalence,
        turnover,
        _changes(lineages, composition, turnover),
    )


def annotate_alfu(adata: Any, cells: pd.DataFrame, reference: ALFUReference) -> Any:
    """Copy and annotate an AnnData-compatible B-cell object with exact key alignment."""
    obs = _frame(adata.obs, _CELL, _CELL)
    if not adata.obs.index.is_unique or adata.obs.index.hasnans:
        raise ValueError("AnnData observation names must be unique and present")
    names = ["alfu_id", "alfu_status"]
    if set(names).intersection(obs.columns) or "alfu" in adata.uns:
        raise ValueError("Existing ALFU data would be overwritten")
    registered = _assigned(cells, reference)
    if len(registered) != len(obs):
        raise ValueError("B-cell roster length mismatch")
    aligned = obs[_CELL].merge(
        registered[_CELL + names], on=_CELL, how="left", validate="one_to_one"
    )
    if aligned.alfu_status.isna().any():
        raise ValueError("Observation keys and B-cell assignments do not align")
    result = adata.copy()
    for name in names:
        result.obs[name] = pd.Categorical(aligned[name])
    result.uns["alfu"] = dict(
        schema=_VERSION,
        reference_id=reference.reference_id,
        namespace=reference.namespace,
        unit="cell",
        functional_validation=False,
    )
    return result
