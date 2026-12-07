"""Deterministic, invented regulatory workloads; run with an installed scRFU.

Generate once, run each measurement in a fresh process, then compare trusted
local result pickles. Never load a pickle received from another party. Timings
exclude input loading/output serialization; Linux ru_maxrss includes imports,
input loading and the result. Nested stage timings are not additive.
"""

from __future__ import annotations

import argparse
import cProfile
import hashlib
import importlib.metadata
import json
import pickle
import platform
import time
from dataclasses import fields
from pathlib import Path

import pandas as pd


def records(layer, n, *, variants=None, offset=0):
    target = {"rfu_qtl": "rfu_label", "eqtl": "gene", "caqtl": "peak", "gwas": "trait"}[layer]
    return [
        {
            "variant_id": f"1:{1000 + offset + i % (variants or n)}:A:G",
            "genome_build": "GRCh38",
            target: f"invented_{layer}_{i % 100}",
            "source": f"synthetic_{layer}",
            "context": f"context_{i % 3}",
            "beta": (i % 5 - 2) / 10,
            "effect_allele": "G" if i % 2 else "A",
            "pip": None if i % 7 == 0 else (0.99 if i % 2 else 0.2),
        }
        for i in range(n)
    ]


def workloads():
    small = {
        "rfu_qtl": records("rfu_qtl", 4),
        "eqtl": records("eqtl", 3),
        "caqtl": records("caqtl", 2, offset=2),
    }
    # 3 eQTL pairs + 2 caQTL pairs; 4 resolved variants and 4 distinct RFUs.
    yield "small", small
    for n in (10_000, 100_000):
        yield (
            f"sparse_{n}",
            {
                "rfu_qtl": records("rfu_qtl", 1000),
                "eqtl": records("eqtl", n, offset=990),
            },
        )
    yield (
        "dense",
        {
            "rfu_qtl": records("rfu_qtl", 1000, variants=200),
            "eqtl": records("eqtl", 5000, variants=200),
            "caqtl": records("caqtl", 2000, variants=200),
        },
    )
    yield (
        "duplicates",
        {
            "rfu_qtl": records("rfu_qtl", 1000, variants=250) * 3,
            "eqtl": records("eqtl", 2000, variants=300) * 5,
        },
    )
    credible = {
        "rfu_qtl": records("rfu_qtl", 600, variants=300),
        "eqtl": records("eqtl", 3000, variants=600),
        "caqtl": records("caqtl", 1200, variants=600, offset=200),
        "gwas": records("gwas", 100, offset=250),
    }
    for rows in credible.values():
        for i, row in enumerate(rows):
            row.update(credible_set_id=f"cs_{i % 2}", locus_id="invented_locus")
    # Also exercise unresolved IDs, reversed alleles, metadata, missing effects.
    credible["rfu_qtl"].append({**credible["rfu_qtl"][0], "variant_id": "rs999"})
    credible["eqtl"].append({**credible["eqtl"][0], "variant_id": "1:1000:G:A"})
    credible["gwas"][0].update(beta=None, odds_ratio=0.5, effect_allele=None)
    yield "credible", credible


def generate(directory):
    directory.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for name, tables in workloads():
        path = directory / f"{name}.json"
        path.write_text(json.dumps(tables, sort_keys=True, allow_nan=False) + "\n")
        manifest[name] = {
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "rows": {layer: len(rows) for layer, rows in tables.items()},
        }
    (directory / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def run(input_path, output, profile=False):
    if platform.system() != "Linux":
        raise RuntimeError("This peak-process-RSS benchmark is defined for Linux")
    import resource

    import scrfu
    import scrfu.regulatory as regulatory

    tables = {k: pd.DataFrame(v) for k, v in json.loads(input_path.read_text()).items()}
    stages = {}

    def instrument(name):
        original = getattr(regulatory, name)

        def timed(*args, **kwargs):
            start = time.perf_counter()
            try:
                return original(*args, **kwargs)
            finally:
                stages[name] = stages.get(name, 0.0) + time.perf_counter() - start

        setattr(regulatory, name, timed)

    for name in (
        "normalize_regulatory_variants",
        "_deduplicate",
        "_summarize",
        "_set_overlap",
        "_ordered",
    ):
        instrument(name)
    profiler = cProfile.Profile() if profile else None
    if profiler:
        profiler.enable()
    start = time.perf_counter()
    result = regulatory.regulatory_triangulation(**tables)
    seconds = time.perf_counter() - start
    if profiler:
        profiler.disable()
    peak_kib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if input_path.stem == "small":
        assert len(result.matched_evidence) == 5
        assert len(result.variant_summary) == len(result.rfu_summary) == 4
        assert result.matched_evidence.groupby("evidence_layer").size().to_dict() == {
            "eqtl": 3,
            "caqtl": 2,
        }
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.with_suffix(".pickle").open("wb") as handle:
        pickle.dump(result, handle)
    if profiler:
        profiler.dump_stats(str(output.with_suffix(".prof")))
    report = {
        "input": str(input_path),
        "input_sha256": hashlib.sha256(input_path.read_bytes()).hexdigest(),
        "synthetic": True,
        "software_version": scrfu.__version__,
        "module": regulatory.__file__,
        "source_sha256": hashlib.sha256(Path(regulatory.__file__).read_bytes()).hexdigest(),
        "dependencies": {k: importlib.metadata.version(k) for k in ("pandas", "numpy", "anndata")},
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": seconds,
        "stages_seconds_inclusive": stages,
        "remaining_matching_qc_provenance_seconds": seconds
        - sum(
            stages.get(k, 0)
            for k in ("normalize_regulatory_variants", "_deduplicate", "_summarize", "_set_overlap")
        ),
        "peak_process_rss_kib": peak_kib,
        "input_rows": {k: len(v) for k, v in tables.items()},
        "output_rows": {
            f.name: len(getattr(result, f.name)) for f in fields(result) if f.name != "provenance"
        },
        "matched_pairs": len(result.matched_evidence),
    }
    output.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(
        json.dumps(
            {k: report[k] for k in ("wall_seconds", "peak_process_rss_kib", "matched_pairs")}
        )
    )


def compare(left, right):
    # Only trusted result files produced by this script in the local review.
    with left.open("rb") as handle:
        a = pickle.load(handle)
    with right.open("rb") as handle:
        b = pickle.load(handle)
    for field in fields(a):
        av, bv = getattr(a, field.name), getattr(b, field.name)
        if isinstance(av, pd.DataFrame):
            pd.testing.assert_frame_equal(av, bv, check_exact=True)
        else:
            assert av == bv, field.name
    print("All seven components equal, including IDs, dtypes, order and provenance")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    gen = commands.add_parser("generate")
    gen.add_argument("directory", type=Path)
    measurement = commands.add_parser("run")
    measurement.add_argument("input", type=Path)
    measurement.add_argument("output", type=Path)
    measurement.add_argument("--profile", action="store_true")
    comp = commands.add_parser("compare")
    comp.add_argument("left", type=Path)
    comp.add_argument("right", type=Path)
    args = parser.parse_args()
    if args.command == "generate":
        generate(args.directory)
    elif args.command == "run":
        run(args.input, args.output, args.profile)
    else:
        compare(args.left, args.right)


if __name__ == "__main__":
    main()
