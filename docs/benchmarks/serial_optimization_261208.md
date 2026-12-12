# UniDex serial assay optimization

Date: 2026-12-08

Assay: sciMET_ultima_UG100
Input: Ultima wafer 451697, PCR Z0018
Benchmark population: 100,000 physical reads

## Cumulative performance

| Implementation | Assay seconds | Reads/s overall |
|---|---:|---:|
| Scalar reference | 27.0926 | 3498.92 |
| Bit-parallel adapters | 6.5741 | 12451.33 |
| Precomputed masks and exact internal search | 5.4069 | 14881.98 |
| Distal adapter seed filter | 4.2876 | 17929.78 |
| Exact architecture fast path | 3.3170 | 21147.48 |

Cumulative assay acceleration: 8.17x
Cumulative inspection throughput acceleration: 6.04x

Assay-only final throughput: 30,148 physical reads/s

Cumulative comparisons include run-to-run variability.
Each optimization was also evaluated in paired benchmarks.

## Individual optimization benchmarks

| Optimization | Paired assay speedup | Paired overall speedup |
|---|---:|---:|
| Bit-parallel adapters | 4.121 | 3.559 |
| Precomputation and exact internal search | 1.282 | 1.254 |
| Distal seed filtering | 1.333 | 1.288 |
| Exact architecture fast path | 1.393 | 1.293 |

## Exact architecture fast path

Reads using fast path: 38,602
Fast-path utilization: 38.602%

Mean candidate extensions:
  Before: 156.1331
  After: 85.25562

Mean maximum active states:
  Before: 13.66202
  After: 8.25774

## Correctness

Assigned reads: 82,352
Assigned fraction: 82.352%

Individual read comparisons: 100,000 per iteration
Individual read mismatches: 0

All aggregate biological outcome comparisons passed.

Every optimization reproduced the independently
validated 10,000-read CRAM output fingerprint:

1933435c8fcb91f641c0abf22e5ccf989580a363dbe5824efe1426cd4220a2f8

Computational diagnostics changed intentionally
during the exact architecture optimization.

## Limitations

Benchmarks were conducted on one Ultima PCR group.
The inspection utility does not include production
output compression or output partition management.

Biological accuracy is not independently established
by implementation equivalence.

The exact fast path conservatively falls back on
local ambiguity. Complexity-limit equivalence for
arbitrarily large architectures remains to be addressed.

No barcode correction thresholds, adapter tolerances
or trimming policies changed during optimization.

Parallel processing performance has not yet been measured.

## Final one-million-read benchmark

Physical records: 1,000,000
Attempted records: 1,000,000
Assigned records: 824,944
Assigned fraction: 82.4944%
Retained genomic bases: 112,627,455

Invalid architecture: 74,634
Ambiguous barcode: 13,269
Ambiguous boundary: 17,962
Trimming failed: 69,191

Exact architecture fast path: 390,343 (39.0343%)

Mean candidate extensions: 84.592896
Maximum candidate extensions: 250
Mean maximum active states: 8.215076
Maximum active states: 15

Assay seconds: 30.396082
Reading seconds: 6.426155
Aggregation seconds: 2.588130
Total processing seconds: 39.912478

Assay-only throughput: 32,898.98 reads/s
Overall inspection throughput: 25,054.82 reads/s

## Final application-level profiling

Benchmark population: 100,000 reads

Original instrumented assay seconds: 30.1805
Final instrumented assay seconds: 3.4051
Acceleration: 8.86x

Final stage breakdown:

- Candidate generation: 1.1551 s
- Other parser overhead: 1.0667 s
- Distal adapter recognition: 0.8612 s
- Residual trimming: 0.1267 s
- Internal adapter cleanup: 0.1163 s

Adapter matching calls per physical read:
  Original: 624.78
  Final: 21.90

Barcode matching calls per physical read:
  Original: 65.96
  Final: 42.42

All profiling equivalence checks passed.

## Development decision

Primary serial optimization is concluded.

Further optimization of dynamic programming state
management and terminal partial adapter matching
is deferred until production pipeline profiling.

The development priority now shifts to generic
output assembly, output partition management,
bounded parallel execution and production validation.
