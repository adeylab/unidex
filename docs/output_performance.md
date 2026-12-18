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

## Integrated release behavior

RC3 retains the qualified native BGZF/gzip writer and optimized CRAM codec allocation. BAM remains a compatibility option. Automatic empirical calibration is available for eligible unordered persistent-pipeline FASTQ workloads, not BAM/CRAM output. See [automatic calibration](automatic_calibration.md) and [integrated benchmark evidence](validation.md). The P10 measurements above use physical output records/s and should not be directly compared with P11 input read sets/s.
