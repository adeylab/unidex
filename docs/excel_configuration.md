# Excel run configuration

UniDex supports macro-free `.xlsx` workbooks as a human-friendly alternative to JSON. The workbook is a submission form, not a second execution engine: all inputs are normalized to standard run JSON and go through the existing configuration resolver and molecular engine.

## Generate and hand off a workbook

```bash
unidex --generate-config sciMETv3_Illumina --output run.xlsx
```

Open `run.xlsx` in Excel, enter the required run name in the yellow cell, edit green cells as needed, save it as `.xlsx`, and return it to the analyst. Do not rename worksheets or edit hidden metadata. Sheet protection is an accidental-edit safeguard, not a security boundary. No VBA or macros are required.

## Six worksheets

- **Run Setup:** sequencing run name, sample ID (optional), input and output paths and directories, output format, partitioning, threads, dashboard and Slack options. The mode is fixed when generated. Blank overrides inherit current defaults.
- **Barcode Selection:** compatible sets are read from the mode and registry. Choose `All`, `Subset`, or `Exclude` for each set. For a subset, select `Yes` in the corresponding wells. Plate-shaped IDs use an 8 × 12 grid; other uniquely identified sets use a list. Sets without unique IDs support whole-set selection. If any set is explicitly selected or excluded for a role, the union of explicitly selected sets replaces the inherited selection for that role; blank blocks are not carried forward. If every block is blank, that role inherits its default. For unusual custom index files or inline sequences, use Assay Settings (do not also select a plate for that role). The displayed entry counts and nominal capacity are calculated from explicit or inherited registry entries, not deduplicated molecular capacity; they omit inline/custom overrides and metadata roles. Native resolution independently checks actual selections.
- **Sample Assignment:** optional table of biological sample rules. One row per rule, with a sample ID and selections for one or more roles. Blank roles mean unrestricted within the active run-wide whitelist. Select the complete run-wide barcodes first. Repeated sample IDs are allowed for multiple rules. The template provides 100 editable rule rows; use the advanced JSON rules field for larger tables. Overlapping rules assigning different samples are rejected by native validation. Assigned molecules without a sample match remain `unassigned`.
- **Assay Settings:** schema and mode-derived editable matching, adapter, architecture, insert and trimming settings. Unusual arrays and objects use JSON in a cell. An explicit `@null` clears a nullable value; `@empty` supplies an empty string. Use `@text:` before a literal string beginning with `@`.
- **Advanced Settings:** input manifest, Custom partitioning, remaining run-overridable engine settings and inherited defaults; an additional JSON object can supply uncommon mapping keys not shown as individual rows. Duplicate settings are rejected. Installation-only global fields are not made run-overridable.
- **Index Reference:** actual registered identifiers and canonical sequences. This sheet is read-only.

### Input and output paths and directories

The global configuration is `unidex.json` in the UniDex installation root (currently `/home/groups/ravnica/src/unidex/unidex.json`). It supplies the default parent paths. The run name must be explicitly entered and cannot be inherited.

| Run Setup field | JSON key | Default |
|---|---|---|
| Run name (REQUIRED) | `run` | None; required |
| Input path | `paths.input` | Global input parent path |
| Input directory | `input.directory` | Run name, unless inherited directory or `input.run_name` explicitly configured |
| Output path | `paths.output` | Global output parent path |
| Output directory | `output.directory` | Run name, unless inherited directory explicitly configured |

Relative directory overrides are appended to their respective parent paths. Absolute directory overrides bypass the parent path. The inherited directory cells automatically display the entered run name when no specific inherited directory is configured. These formulas are display-only: blank override cells do not create explicit JSON settings. `input.run_name` is an advanced alternative to `input.directory`; do not specify both.

For an Ultima delivery, enter `451697-20261130_2136` as the run name and `/home/groups/ravnica/fastq/Globus/CRO-1536/` as the input path override. Leave both directory overrides and the output path override blank. With the lab's current global configuration, the resolved input is `/home/groups/ravnica/fastq/Globus/CRO-1536/451697-20261130_2136` and the resolved output is `/home/groups/ravnica/demultiplex/451697-20261130_2136`. Select the appropriate molecular barcode sets. Leave Input manifest (Advanced Settings) blank for ordinary automatic discovery; supply an explicit manifest only when needed.

### Output partitioning

Use the Run Setup dropdown. Automatic inherits the configured partitioning, or selects sample partitioning if the Sample Assignment sheet contains rules. Other choices include By assay, By sample, By assay and sample, and choices derived from the mode's barcode roles. Custom accepts an explicit JSON list in the Custom partitioning cell on Advanced Settings, for example `["mode","sample","index1"]`. Clear that cell when selecting another option. Sample-based partitioning requires valid sample annotations from the worksheet, an annotation file or JSON rules. Molecules without a sample assignment remain `unassigned`.

### Sample selection notation

| Value | Meaning |
|---|---|
| `i7_TruLig_plate1` | Entire index set |
| `i7_TruLig_plate1[A01,A03]` | Two IDs |
| `i7_TruLig_plate1[A01:A12]` | Inclusive same-row range |
| `i7_TruLig_plate1[A01:A12]; i7_TruLig_plate2` | Union of a subset and a complete set |

For the Ultima PCR identity, which is metadata-derived, use the established advanced JSON annotation interface if explicit metadata rules are needed. No molecular barcode grid is generated for metadata roles.

## Validate, convert or execute

```bash
unidex --run-config run.xlsx --validate
unidex --convert-config run.xlsx --output run.json
unidex --run-config run.xlsx --execute
unidex --convert-config run.json --output edited.xlsx
```

To inspect the full effective configuration, including resolved barcode sequences and inherited defaults, without processing sequencing input:

```bash
unidex --run-config run.xlsx --resolve-config --include-index-sequences > run.full.json
```

Omit `--include-index-sequences` for a more compact view. The converted run JSON contains explicit selections and overrides, whereas the resolved JSON records the effective settings.

Conversion refuses to overwrite an existing destination. JSON-to-Excel supports single-mode run configurations. Complex explicit annotation definitions are preserved in advanced override cells, rather than converted into the simple sample table. For very large JSON values exceeding Excel's cell length limit, use JSON directly.

Multiple JSON and XLSX inputs can be used in the same invocation:

```bash
unidex --run-config cortex.xlsx hippocampus.xlsx other_assay.json --execute
```

Existing aggregation restrictions apply: repeated-mode independent run configurations require distinct top-level sample IDs, and cannot also carry explicit annotation rules. Distinct modes can use their own rules. Use absolute paths for external input files or manifests when transferring a workbook between directories or machines.

## Provenance and stale templates

The workbook stores the mode and offered index-file SHA-256 fingerprints. Changes to these inputs require a newly generated workbook. A changed global configuration generates a warning because blank overrides intentionally inherit the current defaults. The archived resolved JSON is authoritative for actual execution settings. Direct XLSX execution archives the original submitted workbook as `_unidex_run_config.xlsx`, or numbered XLSX files for multiple workbooks, inside the staged output directory, alongside both JSON archives. The source path and SHA-256 are retained in the normalized configuration. Do not edit a submitted workbook during an execution. A separately converted JSON can be archived together with its original workbook manually.

## Limitations

Only `.xlsx` and JSON are supported; no CSV, XLSM or Excel formulas in input cells. The display formulas are informational and are never read as configuration values. Excel is not required on the compute node; Python `openpyxl` is required for Excel input/output. Native validation remains authoritative for configuration semantics and overlapping sample rules. Complex metadata rules and arbitrary new molecular architecture overrides remain available through JSON cells. The Ultima v7 workbook has been resolved successfully on the cluster. The v8 layout relocation still requires a smoke check.
