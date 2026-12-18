# UniDex 2

Universal, configuration-driven demultiplexing of combinatorially indexed sequencing libraries. Developed in the Adey Lab. The C++ rewrite separates assay architecture, barcode registries and run-specific selections from the execution engine. Excel and JSON use the same resolver and engine.

## Quick start

On Ravnica, select the versioned RC3 module without activating a Conda environment:

```bash
module unload unidex
module load unidex/2.0.0-rc3
unidex --version
```

For other installations, see the [installation guide](docs/installation.md).

```bash
unidex --help
unidex --list-modes
unidex --generate-config sciMET_ultima_UG100 --output run.xlsx
```

Enter the run name in the yellow cell, review the inherited settings and barcode plates, save the workbook, and then:

```bash
unidex --run-config run.xlsx --validate
unidex --run-config run.xlsx --preflight-input
unidex --run-config run.xlsx --execute
```

For command-line users, create a JSON file containing at minimum `{"run":"RUN_NAME","mode":"sciMET_ultima_UG100"}`. Replace `RUN_NAME` with an actual sequencing directory name. Override paths or barcode selections as required. The same commands accept JSON.

## Documentation

- [User guide](docs/user_guide.md): routine processing, examples, output and troubleshooting.
- [Excel configuration](docs/excel_configuration.md): workbook instructions and sample assignments.
- [Configuration reference](docs/configuration.md): hierarchy, paths, barcode selection, partitioning and run overrides.
- [Assay development](docs/assay_development.md): mode definitions, sequence orientation, compilation and qualification.
- [Installation and release](docs/installation.md): dependencies, building, module deployment and acceptance.
- [Validation and limitations](docs/validation.md): real-data evidence, revised defaults and remaining limitations.

## Performance and execution

RC3 introduces parallel physical input, shared BGZF decoding, compact molecular processing, native libdeflate BGZF output, a persistent execution pipeline and automatic empirical resource calibration. For eligible unordered FASTQ workloads, `--execute` automatically calibrates within the configured thread ceiling and then processes the complete input. See [calibration](docs/automatic_calibration.md).

For routine demultiplexing followed by alignment, prefer BGZF FASTQ (compression level 1 is a performance-oriented choice). Unaligned BAM and reference-free unaligned CRAM remain supported. See [output guidance](docs/output_performance.md).

Monitor an active run from another terminal with `unidex --progress /path/to/output --watch`. Progress reporting is enabled by default. See [live progress](docs/live_progress.md).

Sustained P11 benchmarks on a 64-thread node reached 0.831–1.240 million input read sets/s with local NVMe output across six scenarios, including a synthetic 96-group scenario. Network filesystem output was slower and workload-dependent. These are measured rates excluding calibration, not full-wafer guarantees. See [validation](docs/validation.md).

- [RC3 release notes](docs/releases/2.0.0-rc3.md)
- [Custom modes](docs/custom_modes.md) and [Excel mode designer](docs/mode_designer.md)

## Release status

Development release candidate (version 2.0.0-rc3). Historical real-data validation covers 10 bp s3-based sciMET Illumina and 8 bp SCALE-based sciMET Ultima. Revised defaults are not identical to the reference configurations. The standalone s3 mode and SCALE-based Illumina mode require representative data for empirical qualification. The original Perl version remains separate; do not replace its default module during candidate deployment.

## Pre-execution inspection and validation

See the [Pre-execution Inspection and Validation guide](docs/pre_execution.md) for configuration inspection, synthetic molecular testing, physical input preflight, limited execution and recommended validation workflows.
