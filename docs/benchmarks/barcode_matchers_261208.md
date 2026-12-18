# Packed barcode correction benchmark

Date: 2026-12-08

## Correctness

All 24 precomputed lookup tables reproduced exact,
corrected and ambiguous observation counts from the
independent Python reference implementation.

The benchmark matrix included 36 configurations:
three whitelist populations, two distance metrics,
two correction radii and three matching backends.

## Radius-one edit matching

Substitution matching throughput, million observations/s:

| Population | Direct | Sparse | Dense |
|---|---:|---:|---:|
| TruLig P1-P4 | 0.038 | 9.784 | 12.258 |
| Scale P1-P3 | 0.052 | 11.489 | 14.815 |
| Mixed Tn5 | 0.042 | 9.695 | 13.324 |

Dense edit-distance correction was comparable to
dense Hamming correction in lookup throughput.

Dense radius-one table construction required 5-27 ms
across the three benchmark populations.

## Simulated assignment accuracy

| Population | Error | Correct % | Incorrect % | Ambiguous % |
|---|---|---:|---:|---:|
| TruLig P1-P4 | Substitution | 100.000 | 0 | 0 |
| TruLig P1-P4 | Indel | 100.000 | 0 | 0 |
| Scale P1-P3 | Substitution | 89.546 | 0 | 10.454 |
| Scale P1-P3 | Indel | 91.754 | 0 | 8.246 |
| Mixed Tn5 | Substitution | 90.772 | 0.304 | 8.924 |
| Mixed Tn5 | Indel | 92.078 | 0 | 7.922 |

## Two sequential edit operations

| Population | Radius | Correct % | Incorrect % | Ambiguous % | Unmatched % |
|---|---:|---:|---:|---:|---:|
| TruLig P1-P4 | 1 | 10.968 | 0.726 | 0 | 88.306 |
| TruLig P1-P4 | 2 | 84.562 | 0.726 | 14.712 | 0 |
| Scale P1-P3 | 1 | 12.316 | 6.272 | 1.342 | 80.070 |
| Scale P1-P3 | 2 | 38.210 | 6.272 | 55.518 | 0 |
| Mixed Tn5 | 1 | 11.608 | 6.208 | 1.284 | 80.900 |
| Mixed Tn5 | 2 | 43.276 | 6.208 | 50.516 | 0 |

Increasing the correction radius to two recovered
additional correct assignments without introducing
additional incorrect assignments in these simulations.

The simulations guarantee that the source barcode
exists in the reference population and use no more
than two edit operations.

These conditions are not guaranteed in sequencing data.

## N-containing observations

The current packed lookup backends use direct distance
matching for observations containing N.

This substantially reduces throughput for that category.

A supplementary N-aware correction table is a potential
future optimization, pending empirical prevalence
measurements.

## Limitations

Synthetic error operations were not weighted using
empirical sequencing error profiles.

Two sequential edit operations can cancel or result
in a realized edit distance less than two.

The mixed-length population is an algorithmic stress
test rather than an approved biological whitelist.

The benchmark measures standalone barcode matching,
not adapter recognition, physical boundary inference,
or end-to-end demultiplexing throughput.

