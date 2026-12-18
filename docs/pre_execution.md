# Pre-execution Inspection and Validation

UniDex provides several levels of inspection and validation
that can be performed before processing a complete sequencing
dataset. These address distinct potential sources of failure:
configuration errors, incompatible barcode populations,
incorrect molecular architecture, physical input problems,
and unexpected performance on real sequencing data.

## Quick reference

| Command or option | Purpose | Uses sequencing data |
|---|---|---|
| --validate | Validate the effective configuration | No |
| --show-config | Inspect merged configuration settings | No |
| --resolve-config | Resolve defaults and barcode populations | No |
| --include-index-sequences | Include complete resolved barcode whitelists | No |
| --show-architecture | Inspect the prescribed read architecture | No |
| --compile-mode | Compile the executable assay | No |
| --synthetic-molecules N | Test synthetic molecular recognition | No |
| --qualify-mode MODE | Evaluate assay and barcode recognition | No |
| --discover-input | Identify physical sequencing input groups | File discovery only |
| --preflight-input | Inspect physical sequencing input | Yes |
| --execute --max-reads-per-group N | Perform limited demultiplexing | Yes |
| --execute | Process the complete sequencing dataset | Yes |

Examples below use an Excel run configuration named
myRun.xlsx. JSON run configurations can also be used.

## 1. Configuration validation

    unidex --run-config myRun.xlsx --validate

Validates the resolved run configuration without performing
demultiplexing.

This includes configuration structure, barcode resolution
and semantic compatibility between settings.

A successful validation indicates that the configuration
passes the implemented validation checks. It does not
establish that the physical sequencing input is valid or
that the assay will perform well on real molecules.

## 2. Configuration inspection

### Merged configuration

    unidex --run-config myRun.xlsx --show-config

Displays the merged configuration, incorporating global
defaults, assay mode settings and run-specific overrides.

This is useful for determining which settings will be
applied and identifying unexpected inherited values.

### Resolved configuration

    unidex --run-config myRun.xlsx --resolve-config

Materializes configuration defaults and resolves selected
barcode populations.

To save the results:

    unidex --run-config myRun.xlsx \
        --resolve-config > resolved_config.json

### Complete barcode sequences

    unidex --run-config myRun.xlsx \
        --resolve-config \
        --include-index-sequences \
        > resolved_config.json

The --include-index-sequences option includes the complete
resolved barcode whitelist entries rather than only
summaries of the barcode populations.

This is useful for assessing:

- Selected barcode populations and identifiers.
- Canonical and matching barcode sequences.
- Reverse-complement handling.
- Combined index sets.
- Barcode deduplication.
- Detailed configuration provenance.

This option requires --resolve-config.

It changes the detail included in the inspection output,
not the molecular recognition algorithm or the barcode
population used for execution.

## 3. Read architecture inspection

    unidex --run-config myRun.xlsx \
        --show-architecture > architecture.json

Displays the prescribed molecular architecture, including
read streams, structural components and output definitions.

To inspect the architecture with resolved barcode information:

    unidex --run-config myRun.xlsx \
        --show-architecture --resolve-config \
        > architecture.json

Architecture inspection describes the expected structure.
It does not demonstrate that the expected structure is
present in the actual sequencing data.

This is particularly useful after building or modifying a
mode using the Excel Mode Designer.

## 4. Native assay compilation

    unidex --run-config myRun.xlsx --compile-mode

Compiles the executable assay without opening the sequencing
input.

This provides a more extensive check than configuration
validation alone by constructing the molecular recognition,
output assembly and partition routing components.

Compilation can identify configurations that are structurally
valid but request functionality that is not supported by
the current execution engine.

Successful compilation does not demonstrate empirical
assay performance.

## 5. Synthetic molecular testing

    unidex --run-config myRun.xlsx \
        --compile-mode \
        --synthetic-molecules 1000 \
        > synthetic_test.json

UniDex constructs synthetic molecules based on the
configured assay and evaluates them using the native
molecular recognition engine.

Synthetic molecular testing evaluates the interaction
between barcode recognition, structural adapter matching
and insert boundary identification.

The value supplied to --synthetic-molecules specifies the
number of synthetic molecules per implemented test scenario,
not the total number of synthetic molecules.

This option requires --compile-mode.

Without --synthetic-molecules, compilation alone does not
perform synthetic molecular testing.

### Suggested testing levels

| Molecules per scenario | Suggested use |
|---:|---|
| 100 | Rapid development checks |
| 256 | Routine assay development |
| 1000 | More extensive molecular testing |
| 10000 | Detailed investigation of recognition behavior |

These are suggested starting points, not formal acceptance
thresholds.

### Interpreting results

Review the molecular_qualification section within each
mode's compilation report.

Consider:

- Correct molecular assignments.
- Incorrect molecular assignments.
- Rejected molecules.
- Insert recovery and boundary accuracy.
- Performance under the implemented error scenarios.

Inspect the molecular qualification results themselves,
including their pass status. Successful command completion
or compilation alone should not be interpreted as evidence
that every synthetic test passed.

Incorrect assignments are generally a more serious concern
than conservative rejection of ambiguous molecules.

Synthetic molecules are generated from the prescribed assay
architecture. They cannot represent every artifact,
unexpected molecule structure or sequencing error present
in an empirical dataset.

## 6. Assay-level qualification

    unidex --qualify-mode myAssay

For a new or modified assay, mode qualification provides
a broader evaluation than synthetic testing of a single
run configuration.

Qualification evaluates barcode populations, sequence
discrimination, matching parameters and native molecular
recognition.

    unidex --qualify-mode myAssay \
        --qualification-samples 20000 \
        --qualification-output myAssay.qualification

Review the qualification report and any recommended
barcode matching settings before proceeding.

Recommendations should be evaluated rather than assumed
to be automatically applied to the assay mode.

### Qualification versus synthetic testing

--qualify-mode evaluates an assay definition and its
compatible barcode populations, including alternative
barcode recognition settings.

--compile-mode --synthetic-molecules evaluates the
specific effective settings and barcode populations
selected in a run configuration.

Both are useful during new assay development.

Neither substitutes for testing actual sequencing data.

## 7. Input discovery

    unidex --run-config myRun.xlsx \
        --discover-input > input_manifest.json

Identifies the sequencing input files and physical input
groups selected by the run configuration.

Review the discovered input manifest to confirm:

- The intended sequencing run directory.
- Expected physical input groups.
- Required read streams.
- Expected PCR input libraries, when applicable.
- Platform-specific input metadata.
- Expected inclusion and exclusion of input files.

Input discovery does not demultiplex sequencing reads.

For Ultima sequencing, confirm that the selected PCR
libraries are consistent with the intended Automatic,
All or Subset input selection policy.

## 8. Physical input preflight

    unidex --run-config myRun.xlsx \
        --preflight-input > preflight.json

Preflight opens and inspects actual sequencing input.

Its purpose is to identify physical input compatibility
problems before full demultiplexing. Depending on the input
platform, this includes checking readability, required read
streams, record compatibility and relevant metadata.

Preflight is not a pilot demultiplexing run and does not
produce final demultiplexed sequencing output.

### Physical input groups and read bundles

For paired-end, dual-index Illumina data, a physical input
group typically consists of synchronized R1, I1, I2 and R2
FASTQ files.

One read bundle consists of the associated records for a
single sequencing molecule across the required streams.

For single-end Ultima CRAM data, a physical input group
typically corresponds to a discovered CRAM input group.
One read bundle contains the sequencing record and its
associated metadata.

A physical input group is not necessarily equivalent to
a biological sample or an individual molecular barcode.

### --preflight-records N

Default: 1000

Maximum number of read bundles inspected per physical
input group.

Increasing this value provides deeper inspection within
each inspected group.

    unidex --run-config myRun.xlsx \
        --preflight-input \
        --preflight-records 10000

This is a bounded inspection, not necessarily a
statistically representative random sample of the entire
input group.

### --preflight-workers N

Default: 4

Number of concurrent physical input group inspection
workers.

Increasing this value can accelerate inspection when many
physical input groups are present.

    unidex --run-config myRun.xlsx \
        --preflight-input \
        --preflight-workers 8

The benefit depends on the available compute resources
and shared filesystem performance.

This option controls preflight concurrency, not the
thread budget for full demultiplexing.

### --preflight-max-groups N

Default: 0 (inspect all groups)

Limits the number of physical input groups inspected.

    unidex --run-config myRun.xlsx \
        --preflight-input \
        --preflight-max-groups 4

This is useful for rapid exploratory checks. A limited
inspection cannot establish compatibility of groups that
were not inspected.

Use zero or omit this option to inspect all discovered
groups.

### Combining preflight options

Rapid initial inspection:

    unidex --run-config myRun.xlsx \
        --preflight-input \
        --preflight-records 1000 \
        --preflight-workers 4 \
        --preflight-max-groups 4

More extensive inspection of all groups:

    unidex --run-config myRun.xlsx \
        --preflight-input \
        --preflight-records 10000 \
        --preflight-workers 8 \
        --preflight-max-groups 0 \
        > preflight.json

The preflight options require --preflight-input.

### Estimating inspection workload

The maximum number of inspected bundles is approximately:

    Number of inspected groups x Records per group

For a run with 85 physical input groups:

| Records per group | Groups inspected | Maximum bundles |
|---:|---:|---:|
| 1000 | 4 | 4000 |
| 1000 | 85 | 85000 |
| 10000 | 85 | 850000 |

Actual inspected counts may be smaller if some groups
contain fewer records.

Increasing the worker count changes concurrency but
does not increase the number of inspected bundles.

## 9. Limited execution (pilot demultiplexing)

    unidex --run-config myPilotRun.xlsx \
        --execute \
        --max-reads-per-group 100000

Limited execution performs actual demultiplexing using
the configured assay and output settings, subject to
a maximum input record count per physical group.

Unlike preflight, limited execution generates sequencing
output and the applicable execution QC and reporting
artifacts.

This is particularly valuable for evaluating:

- Molecular assignment efficiency.
- Invalid and ambiguous barcode assignments.
- Adapter and insert boundary recognition.
- Trimming and retained read lengths.
- Observed barcode combinations.
- Output read names and alignment tags.
- Output partitioning.
- Processing performance.
- QC reports and dashboards, when enabled.

Suggested starting points:

| Maximum records per group | Suggested use |
|---:|---|
| 10000 | Rapid functional check |
| 100000 | Initial empirical assay assessment |
| 1000000 | More extensive pilot evaluation |
| 5000000 | Detailed empirical or performance assessment |

These are suggested development settings, not universal
requirements.

The total amount of data processed depends on the number
of physical input groups.

For example, 85 groups with a limit of 100000 records
per group can process up to 8.5 million input bundles.

### Important precautions

Use a separate output directory for pilot execution.

For example, duplicate the run configuration workbook
and set its output directory to a dedicated pilot directory.
Keep the actual input directory unchanged.

Do not rely on changing only the run name, because the
run name can also determine the input directory.

Pilot outputs must not be mistaken for complete
demultiplexed sequencing data.

The record limit is a per-group processing cap, not
a guarantee of representative random sampling.

Pilot throughput and barcode recovery may not be identical
to full-run performance.

The --max-reads-per-group option requires --execute.

## 10. Recommended workflows

### Established assay: routine sequencing run

For an established, empirically validated assay, execute directly:

```bash
unidex --run-config myRun.xlsx --execute
```

Configuration validation, discovery and preflight are part of normal execution. The individual inspection commands in this guide are optional diagnostics. Eligible workflows calibrate automatically before production.

For unfamiliar sequencing deliveries, perform a limited
execution in a separate output directory before full
execution.

### New or modified assay

Start from an existing assay mode whenever practical.

    unidex --export-mode sciMET_ultima_UG100 \
        --output myAssay.xlsx

Edit the mode designer workbook, including the mode name
and relevant molecular architecture settings.

    unidex --build-mode myAssay.xlsx \
        --output ~/unidex_modes/myAssay.json

Ensure the personal mode directory is included in
UNIDEX_MODE_PATH, or use explicit mode file paths.

Qualify the new mode:

    unidex --qualify-mode myAssay

Generate and populate a run configuration:

    unidex --generate-config myAssay \
        --output myRun.xlsx

Inspect the effective configuration:

    unidex --run-config myRun.xlsx \
        --resolve-config \
        --include-index-sequences \
        > resolved_config.json

Inspect molecular architecture:

    unidex --run-config myRun.xlsx \
        --show-architecture \
        > architecture.json

Perform synthetic molecular testing:

    unidex --run-config myRun.xlsx \
        --compile-mode \
        --synthetic-molecules 1000 \
        > synthetic_test.json

Discover and inspect actual sequencing input:

    unidex --run-config myRun.xlsx \
        --discover-input > input_manifest.json

    unidex --run-config myRun.xlsx \
        --preflight-input > preflight.json

Create a separate pilot run configuration with a distinct
output directory and perform limited execution:

    unidex --run-config myPilotRun.xlsx \
        --execute \
        --max-reads-per-group 100000

Review the empirical demultiplexing outputs and QC reports.

Adjust the assay mode or run configuration if needed and
repeat the relevant validation steps.

Proceed with full execution only after satisfactory
configuration, molecular and empirical assessment:

    unidex --run-config myRun.xlsx --execute

## 11. Troubleshooting

| Observation | Recommended investigation |
|---|---|
| Unexpected inherited settings | --show-config |
| Incorrect barcode population | --resolve-config --include-index-sequences |
| Unexpected molecular structure | --show-architecture |
| Unsupported assay functionality | --compile-mode |
| Synthetic molecular assignment errors | --compile-mode --synthetic-molecules |
| Poor barcode discrimination | --qualify-mode |
| Missing sequencing files | --discover-input |
| Unreadable or incompatible input | --preflight-input |
| Low empirical assignment efficiency | Limited execution and QC review |
| Unexpected insert lengths | Synthetic testing and limited execution |
| Incorrect output names or partitions | Limited execution and output inspection |

## Further documentation

- [User guide](user_guide.md)
- [Configuration](configuration.md)
- [Excel run configuration](excel_configuration.md)
- [Mode Designer](mode_designer.md)
- [Custom mode management](custom_modes.md)
- [Assay development](assay_development.md)
- [Validation](validation.md)

Command-specific help is also available directly:

    unidex --run-config --help
    unidex --qualify-mode --help
    unidex --export-mode --help
    unidex --build-mode --help

## Summary

Configuration validation checks the effective settings.

Synthetic molecular testing checks the designed molecule.

Physical preflight checks the sequencing input.

Limited execution checks actual demultiplexing performance.

These are complementary procedures, not interchangeable
tests. Together, they provide a framework for evaluating
new assays and sequencing runs before full-scale execution.
