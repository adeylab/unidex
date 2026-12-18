# Validation and limitations

## Integrated RC3 development qualification

P11 sustained tests on teferi used a 64-thread ceiling, BGZF FASTQ output and approximately 38–40 million input read sets per scenario. Rates below are input read sets/s, excluding one-time calibration (approximately 17–34 s).

| Workload | Local NVMe output | Network filesystem output |
|---|---:|---:|
| Illumina IL1 | 1,240,159 | 484,788 |
| Illumina IL4 | 1,032,643 | 484,221 |
| Ultima UG8 | 1,191,037 | 912,778 |
| Ultima UG32 | 945,161 | 789,218 |
| Ultima UG32, staged input | 949,611 | — |
| Ultima UG96, synthetic | 830,700 | — |

All six local scenarios exceeded the 750,000 target; three exceeded 1 million. Network storage was limiting in some workloads. P11 qualification included 4/4 CTest tests, 1,114 resource planner assertions, 36/36 integrated correctness comparisons, 58/58 benchmark executions, 11/11 invalid CLI checks and 2/2 calibration-only checks. P12 feature qualification resolved all outstanding checks and bounded P12/P11 throughput changes ranged from +0.16% to +4.21% across four tested workflows. See [P12 qualification](p12_qualification.md). These are development qualification results, not tests of the subsequently rebuilt RC3 binary or universal full-wafer performance guarantees.

Calibration is bounded and limited to eligible unordered persistent-pipeline FASTQ output; production allocation is fixed. Genuine Ultima 96-group input and standalone BAM-input automatic calibration have not been specifically qualified. Numeric read-name counter associations can vary across unordered runs, although barcode-associated molecular content and pairing were equivalent in the P12 comparisons. Additional modes/index sets and dynamic allocation are deferred.

## Historical RC2-era evidence from development

These are historical development results, not guarantees for all library preparations. The reference runs used explicit settings and bounded inputs; revised mode defaults must not be substituted when attempting exact reproduction.

| Metric | Illumina sciMET (s3 plate A) | Ultima sciMET (SCALE plates 1–3) |
|---|---:|---:|
| Input records/bundles tested | 5,000,000 | 5,000,000 |
| Assigned molecules | 4,773,800 | 4,136,927 |
| Assignment rate | 95.476% | 82.73854% |
| Output records | 9,547,600 | 4,136,927 |
| Retained bases | 420,094,400 | 568,733,291 |
| Observed barcode combinations | 30,465 | 30,758 |
| Elapsed time | 114.49 s | 99.96 s |
| Approximate input throughput | 43,671/s | 50,020/s |
| Reference threads | 1 | 4 |

Illumina validation checked paired FASTQ names; Ultima validation checked unaligned CRAM integrity and RG, ba and bb metadata. These runs were capped rather than full-input EOF tests and did not establish downstream alignment or methylation performance. Timing depends on storage, input, output format and thread budget.

## Barcode identity correction

An independent 100,000-read Illumina R2 prefix inspection found 90,998 exact forward matches to 10 bp s3 plate A, and no matches to plate B. SCALE plate 1 had 4,065 eight-base prefix matches, with very few matches to plates 2 and 3. Different-length prefix categories overlap; these counts are not evidence that SCALE was used in that library. The historical Illumina processing therefore used an appropriate barcode family for its dataset. The historical Ultima resolved configuration confirms all three 8 bp SCALE plates in forward orientation, not the reverse-complement duplicate `tn5_ult_plate1`.

The latest intended sciMET defaults use canonical SCALE plates 1–3. Illumina s3 sets can be selected for libraries known to contain them, subject to the installed mode's compatible sets and correct architecture. Do not claim empirical validation of the revised SCALE-based Illumina mode from the s3-based run. Do not treat prior qualification of different compatible populations as qualification of the revised defaults. The obsolete Ultima duplicate has been deleted from the active registry.

## Excel evidence

The v7 Ultima workbook resolved successfully on the cluster. It produced run `451697-20261130_2136`, the expected Globus input and demultiplex output paths, 192 LIG sequences from plates 1–2 and 96 TN5 sequences from SCALE plate 1, forward TN5 and reverse-complemented LIG, FASTQ output and TN5 partitioning. This is 18,432 nominal barcode combinations per PCR identity. The output explicitly reported `resolved_not_validated`; this is configuration-resolution evidence, not a completed sequencing execution. The v8 relocation of Input manifest and Custom partitioning to Advanced Settings was not established by this historical resolution test.

## Reference reproduction

Use the archived production run JSON and exact effective settings (including original mode definition and index sequences) to reproduce previous results. Changing the global partitioning default, barcode population, matching metric, read architecture, trimming or format can change results or output organization. Merely converting a minimal historical JSON with current mode defaults is not sufficient. Use a separate output directory for reference replays. Compare resolved molecular parameters before execution, then compare assigned counts, barcode distributions, retained bases, read-name conventions and file integrity. Output names and compression can differ without molecular changes, but those differences should be intentional.

## Known boundaries

- The standalone s3 mode and revised SCALE-based Illumina mode have not received representative real-data validation as part of this candidate effort; standalone s3 qualification was deferred.
- Full-file production runs and downstream alignment/methylation calls were not validated by the capped tests above.
- Synthetic diagnostics previously found a small number of extra distal-trimming events and ambiguous boundary rejections; these are retained and documented, not grounds for claiming perfect synthetic recovery. Prior diagnostic results should not be generalized to changed mode settings.
- Broad barcode whitelists can increase ambiguity and erroneous correction; restrict plates when library preparation is known. Mixed 8/10 bp whitelist operation is not a routine default.
- Native configuration resolution can succeed even when sequencing files are absent or the library structure is inappropriate. Use validation and physical preflight.
- Workbook sample rule tables have finite capacity; use advanced JSON for large or metadata-dependent rules. Workbook formulas in override cells are not supported. Ordinary workbook errors may currently expose a Python traceback.
- Recommendation application and RC3 versioned module deployment require their applicable release checks; this documentation does not assert deployment has been completed.

## Pre-execution inspection and validation

See the [Pre-execution Inspection and Validation guide](pre_execution.md) for configuration inspection, synthetic molecular testing, physical input preflight, limited execution and recommended validation workflows.

## RC3 release qualification (P13)

The release build passed CTest (4/4), installed regression groups (7/7 for RC3 and 7/7 for P12), and additional feature/progress integration tests (13/13). The cluster package passed relocation and conflicting-environment smoke tests. Bounded physical-data comparisons against qualified P12 showed equivalent molecular multisets, cell counts, sequence/quality content, output partitions, and Illumina mate associations: 400,000 Illumina IL4 and 3,200,000 Ultima UG32 input read sets per executable. Assignment counts were 344,953 and 2,616,562, respectively. Automatic calibration and progress accounting passed on both workloads. Numeric counters can differ between unordered executions.

A follow-up Illumina performance review used three paired runs of eight million read sets each with fixed allocation `2,8,12,4`. Median paired RC3/P12 production throughput was 97.94%; aggregate molecular equivalence passed. This supports comparable throughput, not a claim of improvement. The earlier sustained P11 results remain the evidence for high-throughput capacity. No full-wafer performance guarantee is implied.
