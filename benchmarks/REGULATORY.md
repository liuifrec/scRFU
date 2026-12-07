# Regulatory benchmark

`regulatory.py` contains only invented variants, labels and effects. Use an
installed package; no upstream RFU backend, QTL archive or biological analysis
is involved. Generate inputs once and keep their SHA256 manifest. Run each
measurement in a new process with identical dependency versions and hardware:

```bash
python benchmarks/regulatory.py generate /path/to/inputs
/path/to/baseline-env/bin/python benchmarks/regulatory.py run /path/to/inputs/sparse_100000.json /path/to/baseline-run1
/path/to/candidate-env/bin/python benchmarks/regulatory.py run /path/to/inputs/sparse_100000.json /path/to/candidate-run1
python benchmarks/regulatory.py compare /path/to/baseline-run1.pickle /path/to/candidate-run1.pickle
```

Repeat the practical workloads at least three times; report medians and individual
measurements. `--profile` adds cProfile output: keep that single-run timing
separate from unprofiled comparisons. Result pickles are **trusted local outputs
only**; never load third-party pickles. Comparison checks all seven components,
including exact scalar values, dtypes, row/column order, IDs and provenance.
Correctness changes to provenance must be reported separately from optimization.

Wall time covers triangulation, excluding JSON loading and export. Stage hooks
measure normalization, deduplication, summaries and credible-set intersection.
The residual includes matching, QC and provenance construction; `_ordered` is
nested inside other measurements and must not be added again. Linux
`resource.getrusage(RUSAGE_SELF).ru_maxrss` measures peak resident process memory
in KiB, including interpreter/imports, loaded input and results (before export).
This is not incremental allocator memory. No timing threshold is a test gate.

Workloads include sparse distinct keys, dense repeated keys, duplicate-heavy
records, multiple targets/contexts and full credible sets with shared/disjoint
variants. The independently enumerated small fixture has five matched pairs.
Inputs and outputs report actual row counts, not intended nominal uniqueness.
A million-row run is optional; never extrapolate unmeasured performance.

On one Linux Intel Core Ultra 9 185H workstation (Python 3.10.20, pandas 2.3.3,
NumPy 2.2.6), three-repeat median results against public baseline `86bfddb` were:

| Workload | Baseline seconds | Optimized seconds | Baseline / optimized peak MiB |
|---|---:|---:|---:|
| Sparse 10,000 external rows | 2.268 | 0.925 | 223 / 185 |
| Sparse 100,000 external rows | 19.368 | 6.698 | 820 / 444 |
| Dense | 2.066 | 1.022 | 207 / 203 |
| Duplicate-heavy | 1.923 | 0.989 | 183 / 182 |
| Credible sets | 1.327 | 0.823 | 173 / 167 |

These measurements isolate the performance change before the reference-policy
addition. All 18 unprofiled result comparisons were exact. The profile identified
row-Series allocation, scalar coordinate writes and per-key DataFrame creation;
the optimized path batches coordinate writes and uses lightweight records for
matching. It still validates all input rows, exports full unmatched QC and uses
full credible-set membership. A million-row case was not measured.
