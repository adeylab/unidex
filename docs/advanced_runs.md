# Advanced run examples and troubleshooting

## Prepare the run

Load the installed versioned UniDex 2 module (RC3: `module load unidex/2.0.0-rc3` once deployed; development: `module load unidex/2.0.0-rc3`). Check `which unidex` and `unidex --build-info`. Do not assume the unversioned module selects the C++ rewrite.

Use `unidex --list-modes` and `unidex --mode-info MODE` to identify a compatible assay. Check the actual library barcode families rather than relying solely on the assay label. Generate a fresh workbook after changes to a mode or registry.

### Ultima example

```json
{
  "run": "451697-20261130_2136",
  "mode": "sciMET_ultima_UG100",
  "paths": {"input": "/home/groups/ravnica/fastq/Globus/CRO-1536/"},
  "barcodes": {
    "LIG": {"indexes": ["i7_TruLig_plate1", "i7_TruLig_plate2"]},
    "TN5": {"indexes": ["tn5_scale_plate1"]}
  }
}
```

This example reflects the successfully resolved v7 workbook, with 192 LIG and 96 TN5 barcodes. The current mode defaults to FASTQ and TN5 partitioning. The global output parent path is `/home/groups/ravnica/demultiplex/`. PCR identity comes from the Ultima RG tag, not the sequence barcode grids. Automatic discovery recursively searches CRAM input and excludes unmatched/unknown groups according to the configured patterns; the current minimum-read threshold is 1,000,000 for automatic PCR selection. Inspect discovered groups separately when troubleshooting unfamiliar deliveries.

### Illumina example

```json
{
  "run": "261207_VH00711_292_AAJY32TM5",
  "mode": "sciMETv3_Illumina",
  "barcodes": {"index3": {"indexes": ["tn5_s3_plateA"]}}
}
```

This is a barcode-selection illustration, not an exact reproduction configuration. The cited dataset uses 10 bp s3 plate A, not SCALE. Confirm that the installed mode accepts the intended set and that matching and architecture are appropriate. Routine SCALE libraries use the three 8 bp SCALE plates. Illumina discovery expects synchronized R1/I1/I2/R2 streams, with default Undetermined filename patterns.

## Optional inspection and pilot runs

Routine execution is `unidex --run-config run.xlsx --execute`. The individual preparation commands below are optional diagnostics, not prerequisites.

```bash
unidex --run-config run.xlsx --resolve-config > run.resolved.json
unidex --run-config run.xlsx --validate
unidex --run-config run.xlsx --discover-input > run.manifest.review.json
unidex --run-config run.xlsx --preflight-input > run.preflight.json
```

Resolution alone is not execution validation. A review manifest is not automatically used by later commands. Explicit `input.manifest` is an advanced alternative to discovery. `--threads N` sets a total thread ceiling; `--max-reads-per-group N` limits each physical group, whereas `processing.max_reads` is the run-level limit (zero means unlimited). Use a new output directory for pilots. Run compute-intensive jobs on appropriate allocated compute nodes.

## Outputs and reporting

For routine downstream alignment, prefer BGZF FASTQ; see [output performance](output_performance.md). Align the reads, store the aligned results as CRAM, verify alignment success and integrity, then remove intermediate FASTQ if no longer needed. Use a suitable output filesystem: local NVMe can be substantially faster than network storage. If staging output locally, verify and transfer the complete output directory before deleting the staged copy. Do not treat local scratch as durable storage.

Output formats: FASTQ, unaligned BAM and reference-free unaligned CRAM (when configured). Paired FASTQ needs separate R1 and R2 files. Output partitions are configurable by barcode role, mode or sample. Read names and alignment tags retain configured barcode identities; output alignment tags are relevant to BAM/CRAM, not FASTQ.

BAM/CRAM auxiliary tag retention is optional; see [configuration](configuration.md). Unordered output does not guarantee stable numeric read-name counters between runs.

The output directory contains demultiplexed reads, configured QC statistics, barcode counts, logs, and optional PNG/PDF dashboards. Execution archives the run configuration and the resolved configuration (`_unidex_run_config.json`, `_unidex_resolved_config.json`); direct workbook execution also archives the submitted workbook. Keep these together. Successful processing does not establish correct downstream alignment or methylation calls.

Slack integration is optional and uses the installed lab `slack` command. On the Adey cluster, configure environment variables using your authorized bot token and channel ID:

```bash
export SLACK_BOT_TOKEN="$(cat /home/groups/ravnica/config/slack/bot-token)"
export SLACK_CHANNEL="YOUR_CHANNEL_ID"
```

Never put credentials into workbooks, run JSON, logs or Git. Set `slack.enabled` to true if desired. Check the external Slack tool independently. Notifications and dashboard attachment depend on configured settings and working credentials.

## Troubleshooting

| Symptom | Action |
|---|---|
| Required run name error | Enter and save a nonblank run name; check the workbook filename in the command. |
| Empty whitelist | Select a valid index set or regenerate using populated mode defaults. |
| Stale workbook | Regenerate after mode/index changes. Global changes may alter inherited values. |
| Unexpected input directory | Check parent path versus directory override; inspect resolved JSON. |
| Existing output directory | Choose a new directory for the run or pilot; do not delete existing data automatically. |
| Low assignment | Confirm barcode family, orientation, architecture, read quality and actual plate selection before loosening matching. |
| Ambiguous barcode warnings | Restrict to preparation-specific plates if known; inspect barcode-distance qualification. |
| Filename collisions | Ensure template includes partition identity and read identity when required. |
| Python traceback from workbook | Read the final ValueError/RuntimeError; ordinary validation errors can currently propagate as tracebacks. |

## Pre-execution inspection and validation

See the [Pre-execution Inspection and Validation guide](pre_execution.md) for configuration inspection, synthetic molecular testing, physical input preflight, limited execution and recommended validation workflows.
