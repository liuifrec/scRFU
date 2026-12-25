"""Measure one two-state comparison with invented identities and no external model.

Run the same script in each installed environment, once per fresh process:
    python benchmarks/state_comparison.py --states 100
    python benchmarks/state_comparison.py --states 2
The timer excludes data generation, hashing and the small warm-up. Peak RSS
includes imports and the warm-up. Repeat at least three times per workload.
"""

from __future__ import annotations

import argparse
import gc
import hashlib
import json
import sys
import time

import numpy as np
import pandas as pd

import scrfu


def observations(n_states: int, categorical: bool) -> pd.DataFrame:
    """Make 50,000 observations spread across 200 RFUs and 40 donors."""
    rng = np.random.default_rng(1729)
    keys = rng.integers(0, 5_000, 50_000)
    data = pd.DataFrame(
        {
            "key": keys,
            "donor": rng.integers(0, 40, len(keys)),
            "state": rng.choice([f"s{i}" for i in range(n_states)], len(keys)),
            "reference_id": "synthetic",
        }
    )
    data["rfu"] = "RFU" + (data.key % 200 + 1).astype(str)
    if categorical:
        data = data.astype({"state": "category", "rfu": "category", "donor": "category"})
    return data


def compare(data: pd.DataFrame):
    return scrfu.tl.rfu_state_comparison(
        data, states=("s0", "s1"), identity_cols=["key"], inplace=False
    )


def digest(table: pd.DataFrame) -> str:
    h = hashlib.sha256(str(list(table.dtypes.items())).encode())
    h.update(pd.util.hash_pandas_object(table, index=True).to_numpy().tobytes())
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--states", type=int, choices=(2, 10, 100), default=100)
    parser.add_argument("--categorical", action="store_true")
    args = parser.parse_args()
    data = observations(args.states, args.categorical)
    compare(observations(2, args.categorical).iloc[:500])
    gc.collect()
    start = time.perf_counter()
    result = compare(data)
    seconds = time.perf_counter() - start
    peak_mib = None
    if sys.platform in {"linux", "darwin"}:
        import resource

        peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
            1024**2 if sys.platform == "darwin" else 1024
        )
    print(
        json.dumps(
            dict(
                version=scrfu.__version__,
                pandas=pd.__version__,
                numpy=np.__version__,
                rows=len(data),
                states=args.states,
                categorical=args.categorical,
                donor_rfu_pairs=len(data[["rfu", "donor"]].drop_duplicates()),
                seconds=seconds,
                peak_mib=peak_mib,
                input_digest=digest(data),
                pairs_digest=digest(result.pairs),
                counts_digest=digest(result.counts),
                params=result.params,
            ),
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
