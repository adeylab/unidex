# User guide

## 1. Load UniDex

On Ravnica, use `module unload unidex` followed by `module load unidex/2.0.0-rc3`. Check `unidex --version` if unsure which version is active. On other systems see [installation](installation.md).

## 2. Prepare a workbook

List available modes with `unidex --list-modes`. Choose the mode matching your library, not merely the sequencing platform.

For a compatible Illumina sciMETv3 library:

```bash
unidex --generate-config sciMETv3_Illumina --output run.xlsx
```

For a compatible Ultima sciMET library, generate instead:

```bash
unidex --generate-config sciMET_ultima_UG100 --output run.xlsx
```

Open the generated workbook. Enter the run name in **Run Setup**, review input/output paths and output format, and use **Barcode Selection** to select the actual index plates or wells used in preparation. If needed, define sample names in **Sample Assignment** and assign them to wells. Blank overrides inherit defaults; regenerate the workbook after mode or index changes. Save as `.xlsx`. See the [workbook guide](excel_configuration.md) for details.

Illumina normally discovers synchronized R1/I1/I2/R2 FASTQ streams for this mode. Ultima normally discovers CRAM inputs and uses PCR identities from read-group metadata when PCR handling is enabled. Leave explicit input manifests blank for ordinary discovery.

## 3. Run

```bash
unidex --run-config run.xlsx --execute
```

UniDex handles configuration resolution, validation, input discovery and physical preflight internally. Eligible workflows also use automatic empirical resource calibration before production; calibration outputs are discarded. Other execution pathways use their supported resource allocation. Configure the thread ceiling in the workbook to fit your allocation. Use a fresh output directory and an appropriate compute node. You do not need to run separate preparatory commands.

## 4. Monitor and review

```bash
unidex --progress /path/to/output --watch
```

Monitoring is optional. Progress reporting is enabled by default; completion percentage and ETA depend on reliable input totals.

Review the demultiplexed reads, assignment statistics, barcode counts and configured QC reports. The submitted workbook and run/resolved JSON configurations are archived with successful output. Keep these for provenance. BGZF FASTQ is recommended for routine high-throughput demultiplexing followed by alignment; store aligned results as CRAM if appropriate and remove temporary FASTQ only after verifying downstream results. Unaligned BAM and CRAM output remain supported.

## Common problems

| Problem | First check |
|---|---|
| Input not found | Run name, input parent path and directory overrides |
| Output already exists | Choose a new output directory; do not overwrite prior results |
| Stale workbook | Generate a new workbook using the current mode and indexes |
| Low assignment | Actual barcode family, selected plates, mode and library structure |
| Wrong version | Load the explicit versioned module and check `unidex --version` |

For unfamiliar libraries, custom assays, diagnostic inspection, pilot runs, manual allocation, JSON, detailed output settings or further troubleshooting, see [Advanced documentation](advanced.md).
