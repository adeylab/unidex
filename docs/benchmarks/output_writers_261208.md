# Initial UniDex output writer benchmark

Date: 2026-12-08
Node: ajani
Input: Ultima UG100 CRO-1536, wafer 451697, Z0018 CRAM
Compression level: 2
Input population: first 1,000,000 eligible records
Excluded records: 0

Sequences and qualities were retained without trimming.
Read names and barcode auxiliary tags were synthetic.
Input records were loaded before writer timing.

## Single-thread output

| Format | MB | Bytes/read | Seconds | Reads/sec |
|---|---:|---:|---:|---:|
| FASTQ.gz | 143.648 | 143.65 | 14.442 | 69242 |
| BAM | 134.904 | 134.90 | 8.379 | 119348 |
| CRAM | 85.329 | 85.33 | 10.618 | 94181 |

## Four-thread setting

| Format | MB | Bytes/read | Seconds | Reads/sec |
|---|---:|---:|---:|---:|
| FASTQ.gz | 143.648 | 143.65 | 13.487 | 74146 |
| BAM | 134.904 | 134.90 | 4.009 | 249453 |
| CRAM | 85.329 | 85.33 | 5.698 | 175508 |

FASTQ compression remained single-threaded.

CRAM required 59.4% of the compressed FASTQ storage.
BAM required 93.9% of the compressed FASTQ storage.

BAM observed threading speedup: 2.09-fold.
CRAM observed threading speedup: 1.86-fold.

## Round-trip validation

All six million-record output files contained identical
ordered read names, sequences and base qualities.

SHA-256:

bfdc608fab0c0b7edb40f519b9db3bdb7a5cbaaf8630816768c25db2bfc9b44d

BAM and CRAM passed samtools quickcheck -u.

## Limitations

The benchmark measures physical output encoding and
compression, rather than end-to-end demultiplexing.

Synthetic barcode metadata does not reproduce actual
cell barcode diversity.

Sequences were not trimmed.

Timing excludes writer initialization and input decoding
and does not include explicit filesystem synchronization.

Results should be repeated on production demultiplexed
reads before establishing final format defaults.

