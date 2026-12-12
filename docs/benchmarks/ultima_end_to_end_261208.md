# First end-to-end UniDex C++ demultiplexing validation

Date: 2026-12-08
Assay: sciMET_ultima_UG100
Input: Ultima wafer 451697, PCR group Z0018
Physical records: 10,000

## Adapter tolerance evaluation

| Configuration | Prefix | Internal | Mosaic | Assigned |
|---|---:|---:|---:|---:|
| A | 3 | 3 | 3 | 7694 |
| B | 3 | 5 | 3 | 7848 |
| C | 4 | 5 | 4 | 7862 |
| D | 4 | 7 | 5 | 7902 |

Both sequence-derived barcode roles retained a
maximum edit distance of one.

Relative to configuration A, configuration D:

- Rescued 213 previously rejected reads.
- Rejected five previously assigned reads due to
  newly identified barcode ambiguity.
- Changed one TN5 assignment.
- Changed no retained insert boundaries among
  reads assigned by both configurations.
- Increased net assigned reads by 208.

Configuration D was provisionally selected for
continued development.

## End-to-end CRAM output

Physical reads: 10000
Assigned reads: 7902
Written reads: 7902
Retained bases: 961020
Unique barcode combinations: 3493
Minimum retained length: 25
Maximum retained length: 252
Mean retained length: 121.617312

## Rejection categories

Invalid architecture: 844
Ambiguous barcode: 153
Ambiguous boundary: 229
Trimming failed: 872

## Independent validation

All 7902 emitted records were independently
reconstructed from the original input sequences,
qualities, assigned barcode identities and retained
coordinates.

Read names: PASS
Per-combination counters: PASS
Alignment flags: PASS
Barcode tags: PASS
Genomic sequences: PASS
Base qualities: PASS
Physical record ordering: PASS
Unique output names: PASS

CRAM_PILOT_EQUIVALENCE=PASS
EXPECTED_PILOT_RESULTS=PASS

## Serial performance

Total processing seconds: 3.003840
Reading seconds: 0.066938
Assay processing seconds: 2.826129
Writing seconds: 0.095987
Physical reads per second: 3329.07

Assay processing accounted for 94.1% of total
execution time.

## Limitations

This validates implementation consistency and
physical output correctness for the tested records.

It does not independently establish the biological
accuracy of every barcode assignment.

The pilot uses a single PCR-demultiplexed CRAM,
one assay mode and one processing thread.

Production partition management, generic output
assembly and parallel execution remain incomplete.
