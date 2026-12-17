"""Synthetic local-file lookup benchmark; identical validation in both modes.

Run each measurement in a fresh Linux process with an installed scRFU. Full
loading (chunksize=None) and batched loading use the same parser, checksum,
canonical validation of ALL accessed rows, candidate keys, QC and outputs.
Wall time includes checksums, loading, normalization and selection. Linux
ru_maxrss includes imports and the result, excludes output serialization.
Trusted local result pickles are for differential verification only.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
import pickle
import platform
import time
from pathlib import Path

import pandas as pd


def synthetic_rows(start, stop):
    return pd.DataFrame(
        {
            "variant_id": [
                "rs999" if i % 2000 == 0 else f"1:{10000 + i}:A:G" for i in range(start, stop)
            ],
            "gene": [f"invented_gene_{i % 5000:05d}" for i in range(start, stop)],
            "beta": [(i % 7 - 3) / 10 for i in range(start, stop)],
            "effect_allele": ["A" if i % 2 else "G" for i in range(start, stop)],
            "pip": [None if i % 11 == 0 else (i % 9) / 10 for i in range(start, stop)],
            "context": [f"invented_context_{i % 3}" for i in range(start, stop)],
            "credible_set_id": [f"invented_set_{i // 100}" for i in range(start, stop)],
        }
    )


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def generate(directory, sizes, parquet=False):
    directory.mkdir(parents=True, exist_ok=True)
    manifest = {"synthetic": True, "files": {}}
    if parquet:
        import pyarrow as pa
        import pyarrow.parquet as pq
    for size in sizes:
        if size < 200:
            raise ValueError("At least 200 rows are needed for the fixed 100 candidate keys")
        tsv = directory / f"evidence_{size}.tsv"
        parq = directory / f"evidence_{size}.parquet"
        if tsv.exists() or (parquet and parq.exists()):
            raise FileExistsError("Do not overwrite benchmark input bytes")
        writer = None
        try:
            for start in range(0, size, 10000):
                rows = synthetic_rows(start, min(start + 10000, size))
                rows.to_csv(
                    tsv, sep="\t", index=False, header=start == 0, mode="w" if start == 0 else "a"
                )
                if parquet:
                    batch = pa.Table.from_pandas(rows, preserve_index=False)
                    if writer is None:
                        writer = pq.ParquetWriter(parq, batch.schema)
                    writer.write_table(batch)
        finally:
            if writer is not None:
                writer.close()
        for path in (tsv, parq) if parquet else (tsv,):
            manifest["files"][path.name] = {
                "sha256": sha256(path),
                "rows": size,
                "bytes": path.stat().st_size,
            }
    (directory / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def measure(path, output, chunksize):
    if platform.system() != "Linux":
        raise RuntimeError("Peak-process RSS measurement is defined for Linux")
    import resource

    import scrfu
    import scrfu.regulatory_lookup as module

    source = scrfu.tl.RegulatoryEvidenceSource(
        path,
        "eqtl",
        path.suffix[1:],
        "GRCh38",
        "synthetic_benchmark",
        "ref-alt",
        release="invented_v1",
    )
    candidates = [f"1:{10100 + i}:A:G" for i in range(100)]
    start = time.perf_counter()
    result = scrfu.tl.lookup_regulatory_evidence(
        [source], candidates, candidate_genome_build="GRCh38", chunksize=chunksize
    )
    elapsed = time.perf_counter() - start
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    assert len(result.tables["eqtl"]) == 100
    assert result.candidates.found_exact.all()
    rows = int(result.coverage.rows_scanned.iloc[0])
    assert result.coverage.unresolved_rows.iloc[0] == (rows + 1999) // 2000
    report = {
        "synthetic": True,
        "input": str(path),
        "sha256": result.coverage.sha256.iloc[0],
        "chunksize": chunksize,
        "records_scanned": rows,
        "records_retained": 100,
        "wall_seconds": elapsed,
        "peak_process_rss_kib": peak,
        "version": scrfu.__version__,
        "module": module.__file__,
        "source_sha256": sha256(Path(module.__file__)),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "dependencies": {
            name: (
                importlib.metadata.version(name)
                if name != "pyarrow" or importlib.util.find_spec("pyarrow")
                else None
            )
            for name in ("pandas", "numpy", "anndata", "pyarrow")
        },
        "timing_scope": "checksum, complete source parse/validation, selection, QC and provenance; excludes output serialization",
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    with output.with_suffix(".pickle").open("wb") as handle:
        pickle.dump(result, handle)
    print(json.dumps(report))


def compare(a_path, b_path):
    with a_path.open("rb") as handle:
        a = pickle.load(handle)
    with b_path.open("rb") as handle:
        b = pickle.load(handle)
    assert a.tables.keys() == b.tables.keys()
    for layer in a.tables:
        pd.testing.assert_frame_equal(a.tables[layer], b.tables[layer], check_exact=True)
        assert a.tables[layer].attrs == b.tables[layer].attrs
    for name in ("coverage", "qc", "candidates"):
        pd.testing.assert_frame_equal(getattr(a, name), getattr(b, name), check_exact=True)
    assert {k: v for k, v in a.provenance.items() if k != "chunksize"} == {
        k: v for k, v in b.provenance.items() if k != "chunksize"
    }
    print(
        "Selected records, dtypes, order, QC, coverage, candidate status and provenance equal (declared chunksize excepted)"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    gen = sub.add_parser("generate")
    gen.add_argument("directory", type=Path)
    gen.add_argument("--sizes", nargs="+", type=int, default=[10000, 100000])
    gen.add_argument("--parquet", action="store_true")
    run = sub.add_parser("run")
    run.add_argument("input", type=Path)
    run.add_argument("output", type=Path)
    run.add_argument("--chunksize", type=int, default=10000, help="0 for full-table control")
    comp = sub.add_parser("compare")
    comp.add_argument("full", type=Path)
    comp.add_argument("batched", type=Path)
    args = parser.parse_args()
    if args.command == "generate":
        generate(args.directory, args.sizes, args.parquet)
    elif args.command == "run":
        measure(args.input, args.output, args.chunksize or None)
    else:
        compare(args.full, args.batched)


if __name__ == "__main__":
    main()
