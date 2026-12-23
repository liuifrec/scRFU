"""Compare two CD8 states in pooled RFUs and within the same person and tissue.

Run with an installed development build. All assignments and sequences are
invented. This example needs only the core dependencies.
"""

from __future__ import annotations

from itertools import product

import anndata as ad
import pandas as pd

import scrfu

STATES = ("Naive CD8", "Memory CD8")
UNIT = ["donor", "rfu", "tissue"]
IDENTITY = ["junction_nt", "TRBV", "TRBJ"]


def example() -> ad.AnnData:
    """Each entry gives counts per identity in one person, group, tissue and state."""
    naive, memory = STATES
    design = [
        ("D1", "RFU1", "gut", naive, (2, 2, 2)),
        ("D1", "RFU1", "gut", memory, (4, 1, 1)),
        ("D1", "RFU1", "blood", naive, (1,)),
        ("D1", "RFU1", "blood", memory, (1,)),
        ("D1", "RFU2", "gut", naive, (3,)),
        ("D1", "RFU2", "gut", memory, (1, 1)),
        ("D2", "RFU1", "gut", naive, (1, 1)),
        ("D2", "RFU1", "gut", memory, (2,)),
        ("D2", "RFU1", "blood", "Other", (1,)),
        # Shared people and shared tissue labels, but no shared (person, tissue).
        ("D1", "RFU3", "gut", naive, (1,)),
        ("D2", "RFU3", "blood", naive, (1,)),
        ("D1", "RFU3", "blood", memory, (1,)),
        ("D3", "RFU3", "gut", memory, (1,)),
        ("D3", "RFU4", "gut", naive, (2,)),
    ]
    rows = []
    keys = product("ACG", repeat=6)
    for person, rfu, tissue, state, sizes in design:
        library = f"{person}-{tissue}"
        for size in sizes:
            # Use unique synthetic keys so no identity maps to conflicting RFUs.
            nt = "TGT" + "".join(next(keys)) + "TTT"
            for _ in range(size):
                rows.append((person, rfu, tissue, state, nt, library))
    obs = pd.DataFrame(rows, columns=[*UNIT, "state", "junction_nt", "library"])
    obs.index = obs.library + ":cell-" + obs.groupby("library").cumcount().astype(str)
    return ad.AnnData(obs=obs.assign(TRBV="V1", TRBJ="J1", reference_id="toy", pass_thr=True))


def compare(adata: ad.AnnData):
    """Calculate pooled and matched summaries on this example's qualified records."""
    if adata.obs.tissue.isna().any() or adata.obs.tissue.eq("").any():
        raise ValueError("Every observation needs a tissue label.")
    # Validate the complete observation table before selecting either state.
    pooled = scrfu.tl.rfu_state_comparison(
        adata, states=STATES, identity_cols=IDENTITY, min_donors=1, inplace=False
    ).pairs
    cells = adata.obs.loc[adata.obs.state.isin(STATES)].copy()
    # AnnData slicing may drop unused tissue categories. Normalize only our copy.
    if isinstance(cells.tissue.dtype, pd.CategoricalDtype):
        cells["tissue"] = cells.tissue.cat.remove_unused_categories()
    keys = [*UNIT, "state"]
    sizes = cells.groupby([*keys, *IDENTITY], observed=True).size()
    stats = sizes.groupby(level=keys, observed=True).agg(["sum", "size", "max"])
    stats.columns = ["cells", "identities", "largest"]
    stats["share"] = stats.largest / stats.cells
    # The union of observed combinations is the coverage denominator.
    units = stats.unstack("state").sort_index().sort_index(axis=1)
    units.columns = [f"{state}_{field}" for field, state in units.columns]
    units["delta"] = units["Memory CD8_share"] - units["Naive CD8_share"]
    units["comparable"] = units.delta.notna()
    units["one_cell_each"] = units["Memory CD8_cells"].eq(1) & units["Naive CD8_cells"].eq(1)
    # Average over observed tissues, then RFUs, then people. Missing pairs
    # contribute to coverage only. Keep people with no contrasts visible.
    by_rfu = units.delta.groupby(level=["donor", "rfu"], observed=True).mean()
    donors = by_rfu.groupby(level="donor", observed=True).mean()
    donors = donors.reindex(pd.Index(adata.obs.donor.unique()).sort_values())
    return pooled, units, donors


if __name__ == "__main__":
    pooled, units, donors = compare(example())
    print(pooled[["rfu", "second_cell_fraction", "second_top_share", "shared_donors"]])
    print(f"Comparable combinations with both states: {units.comparable.sum()}/{len(units)}")
    print(units[["delta", "one_cell_each"]])
    print(f"Contributing donors: {donors.count()}/{len(donors)}")
    print(f"Mean memory minus naive leading share: {donors.mean() * 100:+.2f} percentage points")
