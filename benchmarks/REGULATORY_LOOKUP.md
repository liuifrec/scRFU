# Local evidence lookup benchmark

`regulatory_lookup.py` uses invented local files and installed scRFU, with no
external model, biological archive or network service. Generate inputs once:

```bash
python benchmarks/regulatory_lookup.py generate /path/to/inputs --sizes 10000 100000 1000000 --parquet
python benchmarks/regulatory_lookup.py run /path/to/inputs/evidence_100000.tsv /path/to/full --chunksize 0
python benchmarks/regulatory_lookup.py run /path/to/inputs/evidence_100000.tsv /path/to/batched --chunksize 10000
python benchmarks/regulatory_lookup.py compare /path/to/full.pickle /path/to/batched.pickle
```

Omit `--parquet` when optional PyArrow is absent. Each measurement runs in a
fresh Linux process. Repeat the practical sizes three times, alternating mode
order; large cases may be single measurements and must be labeled. No absolute
timing/memory threshold is a CI assertion. Result pickles are trusted local
outputs only; never load a pickle from another party.

Both modes use identical source bytes/candidate keys, streaming SHA256, complete
source parsing and canonical validation, selection, ordering, coverage/QC and
provenance. `chunksize=0` on this benchmark command maps to the API's full-table
`chunksize=None`; it loads the complete source before equivalent selection.
The final delimited reader uses the Python parser in both modes, detecting
surplus fields even across chunk boundaries. No validation is removed to
manufacture a performance gain. Selected output remains in memory.

Wall time includes checksum, load, normalization and selection, ending before
output serialization. Linux `resource.getrusage(RUSAGE_SELF).ru_maxrss` is peak
resident process memory (KiB), including interpreter/imports and retained output;
it is not incremental allocation. The script records actual interpreter,
dependency versions, source hash, file hash, scanned/retained counts and platform.
OS caches are not flushed and no cold-cache claim is made. Every source has
100 selected records and a counted unresolved row every 2,000 rows. Full and
batched results are compared exactly across tables, dtypes, order, attrs, QC,
coverage, candidate status and provenance, except the declared chunksize.

The final local results are recorded in the software review handoff. Batching
bounds memory for sparse outputs; runtime can be similar or slower depending on
format and size. No million-row result is inferred from smaller measurements.

Final measurements on Linux / Intel Core Ultra 9 185H, Python 3.10.20,
pandas 2.3.3, NumPy 2.2.6, PyArrow 25.0.1, 10,000-row batches:

| Format | Source rows | Repeats | Full / batched seconds | Full / batched peak MiB |
|---|---:|---:|---:|---:|
| tsv | 10,000 | 3 | 0.368 / 0.366 | 176.2 / 176.4 |
| tsv | 100,000 | 3 | 3.599 / 3.544 | 378.6 / 187.5 |
| tsv | 1,000,000 | 1 | 36.527 / 35.387 | 2420.2 / 189.5 |
| parquet | 10,000 | 3 | 0.370 / 0.389 | 229.8 / 228.3 |
| parquet | 100,000 | 3 | 3.469 / 3.571 | 469.6 / 278.9 |
| parquet | 1,000,000 | 1 | 34.515 / 34.097 | 2579.7 / 298.6 |

Rows with three repeats report medians; the million-row cases are single runs.
All 14 full/batched comparisons matched exactly, including complete accessed-row
counts and 100 retained records per source. At 10,000 rows the batch equals the
file size, so no material memory improvement is expected. Runtime improvements
are modest; the large-table benefit is substantially lower peak RSS. Earlier
C-parser development measurements are excluded from this table.
