# P12 qualification

| Stage | Disposition |
|---|---|
| P12B02 | Feature correctness passed |
| P12C02 | 13/13 executions succeeded; no meaningful default performance regression |
| P12D02R03 | Four regression groups passed (204 reported tests) |
| P12D03 | 15/15 executions succeeded; 36/37 checks passed |
| P12D04 | 3/3 semantic comparisons passed; resolves P12D03 outstanding check |

P12C01 was invalid due to benchmark harness errors and was superseded by P12C02. Initial F06 compiler, Catch2 ABI and help integration issues were resolved before successful regression testing.

## Performance screening

Bounded P12 versus P11 throughput: UG32 FASTQ +1.61%, IL4 FASTQ +4.21%, UG8 BAM +0.16%, UG8 CRAM +2.68%. These are short execution measurements, not sustained production throughput estimates. Selective alignment tag retention had negligible measured impact; all-tag retention cost approximately 32% throughput and increased output size 119–130%. PCR-free Ultima processed 5,000,000 read sets across 32 groups, assigning 4,097,580 (81.95%). F06 showed no meaningful throughput penalty.

## Semantic resolution

P12C02 exact fingerprints differed despite matching aggregate counts. Controlled default comparisons in P12D03 passed. Its remaining persistent-engine comparison had differing exact fingerprints despite matching molecular statistics. P12D04 compared P11, P12 reporting disabled and P12 reporting enabled on the same bounded input and explicit allocation: 400,000 input and 344,953 assigned pairs each. All three pairwise comparisons passed barcode-associated paired content, sequence/quality content, mate pairing, unique names, molecular metrics and cell counts. Full counter-associated fingerprints differed, including the P11 reference; nondeterministic numeric counter assignment in unordered execution is accepted and documented.

F06 direct live reporting checks passed, including calibration exclusion, atomic snapshots, monotonic counters, terminal status, disabled behavior and final report agreement.

Final disposition: F01, F02, F03, F05 and F06 accepted; F04 deferred. No outstanding qualification failures; no further performance experiments required.
