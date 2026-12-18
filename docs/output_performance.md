# Output format selection and performance

For routine demultiplexing followed by alignment, **BGZF FASTQ is the
recommended performance-oriented output**. UniDex retains the configured
barcode-derived naming, sequences, qualities, counters and partition routing.
Use downstream alignment to produce aligned CRAM, then remove intermediate
FASTQ after successful alignment and verification. Arbitrary typed BAM/CRAM
auxiliary metadata are not implicitly represented by FASTQ; select a mode and
header encoding that preserve required downstream metadata.

Example output fragment (retain the other required run settings):

```json
{"output":{"format":"fastq","fastq":{"compression":"bgzf","compression_level":1}}}
```

Conventional gzip and uncompressed FASTQ remain supported. Existing defaults
are unchanged. CRAM remains a storage-efficient secondary option; BAM remains
available for compatibility, without a separate performance optimization path.
CRAM compression level 2 remains the balanced default for the tested settings;
level 1 remains selectable, with workload-dependent effects.

## Evidence: matched P10E02 benchmarks

These are means of two sustained runs with a 64-thread budget. Illumina:
1 million input sets; Ultima: 2 million input sets across eight input groups.
Rates are physical *output records* per second, including application startup
and reporting. CPU includes the full UniDex command. Sizes exclude report files.

| Workload | Output | Records/s | CPU-s/million output records | Storage vs FASTQ |
|---|---|---:|---:|---:|
| Illumina | BGZF FASTQ L1 | 182096 | 20.1 | 100% |
| Illumina | CRAM L2, E01 | 122580 | 46.9 | 59.5% |
| Illumina | BAM L2, reference | 91032 | 108.3 | 106.1% |
| Ultima | BGZF FASTQ L1 | 124424 | 63.3 | 100% |
| Ultima | CRAM L2, M4K | 50108 | 164.8 | 64.6% |
| Ultima | BAM L2, reference | 48061 | 199.2 | 108.9% |

The matched tests do not measure downstream alignment time, arbitrary custom
metadata/header extensions or every possible mode. They do not establish a
full-wafer sustained throughput guarantee. No further standalone output
performance experiments are planned.

## Output resource policy and integration handoff

- FASTQ: retain qualified direct compact serialization, native libdeflate
  BGZF/gzip, conventional BGZF support, terminal EOF and physical validation.
- CRAM: shared codec queue depth 16; quarter-budget allocation capped at 16
  for a single-input, unpartitioned, single-mode CRAM run and at 8 otherwise.
  Independent direct CRAM closes use up to 8 workers within the available
  post-processing budget, with coordinator-owned accounting. Serial/ordered
  and buffered-spool paths keep their existing safeguards.
- CRAM M4K: the 4096-bundle processing-slice policy is restricted to relaxed,
  partitioned CRAM with multiple inputs, exactly 64 threads and sufficient
  batch capacity. It reduced CPU cost in the tested Ultima workload by 21.4%,
  with a 23.8% higher peak RSS and only 2.7% higher throughput. This is a
  provisional scoped processing policy, to reconcile with the P09 engine and
  master preflight allocator, not a global change to molecular processing.
- BAM: retain the qualified reference implementation; parallel submission and
  the experimental BAM optimization bundle were slower and are not adopted.
- Remove E01/E02 environment overrides and rejected experimental code.
  Existing development benchmark instrumentation is not enabled in release
  execution and is outside this cleanup.
- Master integration: merge output changes with the accepted processing
  engine, preserve explicit thread budgets and ordering, implement preflight
  calibration/automatic execution, then run release-scale integrated regression
  including new modes, naming templates and metadata features.
