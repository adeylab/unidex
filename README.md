# UniDex 2

Universal, configuration-driven demultiplexing of combinatorially indexed sequencing libraries. UniDex supports Illumina and Ultima inputs, Excel or JSON run configurations, barcode recognition, trimming, annotation and configurable output. The C++ implementation replaces the legacy Perl implementation.

## Quick start

### 1. Load UniDex

On Ravnica:

```bash
module unload unidex
module load unidex/2.0.0-rc4
```

For other installations, see the [installation guide](docs/installation.md).

### 2. Create a run workbook

```bash
unidex --list-modes
unidex --generate-config sciMETv3_Illumina --output run.xlsx
```

Replace the example mode with the one appropriate for your library (for example, `sciMET_ultima_UG100` for the corresponding Ultima assay). Open the workbook in Excel, enter the run name, review input/output locations and barcode selections, and save it. Blank overrides inherit configured defaults. Select the actual barcode families used in library preparation.

### 3. Execute

```bash
unidex --run-config run.xlsx --execute
```

This is the normal production command. UniDex resolves and validates your configuration, discovers and preflights the sequencing inputs, automatically calibrates resource allocation for eligible workflows, and executes the run. No separate validation, discovery, preflight or calibration command is required. The output directory must not already exist.

### 4. Monitor and review

Optional, from another terminal (replace the path with your configured output directory):

```bash
unidex --progress /path/to/output --watch
```

After completion, review the demultiplexed reads, assignment statistics, barcode counts and QC reports. For demultiplexing followed by alignment, BGZF FASTQ is recommended; unaligned BAM and reference-free unaligned CRAM are also supported.

## Documentation

- [User guide](docs/user_guide.md): routine Illumina and Ultima workflows, output and troubleshooting.
- [Excel workbook guide](docs/excel_configuration.md): selecting inputs, barcodes and samples.
- [Installation](docs/installation.md): installation outside the preconfigured cluster module.
- [Advanced documentation](docs/advanced.md): optional inspection, JSON, custom modes, calibration controls, output details and validation evidence.
- [RC3 release notes](docs/releases/2.0.0-rc3.md).

## Release status

Current release candidate: **v2.0.0-rc3**. The C++ implementation is the primary repository version. The [legacy Perl branch](https://github.com/adeylab/unidex/tree/archive/perl) is retained for historical use; existing cluster Perl installations are unaffected. See [validation and limitations](docs/validation.md) for the scope of release qualification. The unversioned Ravnica module still selects Perl; load the explicit RC3 module as shown above.
