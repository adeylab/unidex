# Automatic execution resource calibration

UniDex treats `processing.threads` (or `--threads`) as an execution resource ceiling. On Linux it also considers CPU affinity and visible cgroup v2 CPU-time quotas. Available memory and the open-file limit are reported as advisory information. Cgroup v1 and limits outside the visible mount hierarchy are not detected by this implementation.

## Command-line controls

```bash
unidex --run-config run.json --execute
unidex --run-config run.json --execute --skip-calibration
unidex --run-config run.json --execute --calibration-only
unidex --run-config run.json --execute --allocation 8,0,24,4
```

- The default evaluates empirical candidates for eligible workloads and immediately executes the complete run with the selected allocation. No second invocation is needed.
- `--skip-calibration` uses a deterministic planner seed on eligible workloads and the existing executor allocation on other pathways.
- `--calibration-only` produces a JSON recommendation on stdout and no published sequencing output. It requires an eligible, reopenable input and execution pathway.
- `--allocation R,C,A,W` specifies reader teams, BGZF input codec workers, application workers, and physical writer threads. Shared CRAM decoding workers, BGZF helper reservations, and the coordinator are counted automatically. The complete allocation must fit the effective resource ceiling.

These three optional controls are mutually exclusive and require `--execute`. Experimental environment allocation overrides cannot be combined with the explicit CLI controls.

## Calibration lifecycle

Normal configuration validation and physical preflight precede empirical calibration. Candidates are generated from the physical stream layout, input group count, encoding and effective budget. At 64 threads, the calibration normally tests a small set of allocations on approximately two million input read sets per candidate. It uses the same deterministic group selection and record limits for each candidate. At high plexity it samples a subset large enough to exercise candidate reader concurrency, rather than spreading the sample across every file. A bounded sample uses at most 32 groups. Development record limits and early EOF may reduce the sample size.

Each candidate runs the production persistent pipeline, including input decoding, molecular recognition, QC/accounting, output serialization, compression, and writing. Candidate output is written in a private temporary tree on the intended output filesystem. The candidate does not publish outputs, independently reread final temporary FASTQ files, produce a production dashboard, or send Slack notifications. Candidate outputs and state are removed before production. Production independently reopens and preflights the original complete manifest, then performs normal validation and atomic no-replace publication. The selected allocation is fixed for the entire production run. The execution summary contains the calibration reason, measured rates, resource ceiling and selected allocation. Calibration-only writes its recommendation to stdout.

The selector prefers the allocation reserving the fewest threads within 95% of the highest measured processing rate. Short samples are affected by cache and storage variability; this policy does not guarantee the globally optimal allocation. Small workloads and samples with too few complete chunks use a deterministic seed. Unsupported execution pathways (including ordered output, BAM/CRAM output, and insufficient persistent-pipeline resources) retain the established execution pathway without empirical calibration. Explicit manual and calibration-only requests on unsupported pathways are rejected. Unreopenable/invalid input is rejected or follows the existing safe executor behavior. An actual calibration execution error fails the run rather than publishing a possibly invalid production result.

Temporary scratch is cleaned on normal completion and handled exceptions. An uncatchable process termination or filesystem failure may require administrator cleanup of the private `.unidex-calibration-*` directory. Normal production output validation is never disabled by these controls.
