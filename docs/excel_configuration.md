# Excel run configuration

UniDex supports macro-free `.xlsx` workbooks as a human-friendly alternative to JSON. The workbook is a submission form, not a second execution engine: all inputs are normalized to standard run JSON and go through the existing configuration resolver and molecular engine.

## Generate and hand off a workbook

```bash
unidex --generate-config sciMETv3_Illumina --output run.xlsx
```

Open `run.xlsx` in Excel, enter the required run name in the yellow cell, edit green cells as needed, save it as `.xlsx`, and return it to the analyst. Do not rename worksheets or edit hidden metadata. Sheet protection is an accidental-edit safeguard, not a security boundary. No VBA or macros are required.

## Workbook worksheets

- **Run Setup:** sequencing run name, sample ID (optional), input and output paths and directories, output format, partitioning, threads, dashboard and Slack options. The mode is fixed when generated. Blank overrides inherit current defaults.
- **Barcode Selection:** compatible sets are read from the mode and registry. Choose `All`, `Subset`, or `Exclude` for each set. For a subset, select `All` or a tier-specific sample name in the corresponding wells; blank excludes the well. Plate-shaped IDs use an 8 × 12 or 16 × 24 grid; other uniquely identified sets use a list. Sets without unique IDs support whole-set selection. If any set is explicitly selected or excluded for a role, the union of explicitly selected sets replaces the inherited selection for that role; blank blocks are not carried forward. If every block is blank, that role inherits its default. For unusual custom index files or inline sequences, use Assay Settings (do not also select a plate for that role). The displayed entry counts and nominal capacity are calculated from explicit or inherited registry entries, not deduplicated molecular capacity; they omit inline/custom overrides and metadata roles. Native resolution independently checks actual selections.
- **Sample Assignment:** define up to 100 role/name pairs with optional descriptions. The role dropdown follows the selected mode. Each plate's dropdown contains `All` and the names defined for its own role. Names may be reused across different roles, but must be unique (case-insensitively) within a role. Names must contain only letters, digits, underscores, dots or hyphens; `All` and `unassigned` are reserved. Conditional colors and labeled-well counts are informational; the converter reads literal well values.
- **Advanced Sample Rules:** legacy combined sample rules, with editable free-text set/well expressions. Do not mix legacy rules and tier-specific grid annotations.
- **Assay Settings:** schema and mode-derived editable matching, adapter, architecture, insert and trimming settings. Unusual arrays and objects use JSON in a cell. An explicit `@null` clears a nullable value; `@empty` supplies an empty string. Use `@text:` before a literal string beginning with `@`.
- **Advanced Settings:** input manifest, Custom partitioning, remaining run-overridable engine settings and inherited defaults; an additional JSON object can supply uncommon mapping keys not shown as individual rows. Duplicate settings are rejected. Installation-only global fields are not made run-overridable.
- **Index Reference:** actual registered identifiers and canonical sequences. This sheet is read-only.

### Input and output paths and directories

The global configuration is `unidex.json` in the UniDex installation root (for RC3 on Ravnica, `/home/groups/ravnica/src/unidex-2.0.0-rc3/unidex.json`). It supplies the default parent paths. The run name must be explicitly entered and cannot be inherited.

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

Use the Run Setup dropdown. Automatic inherits configured output partitioning for tier annotations; legacy sample rules default to the legacy `sample` dimension. Select By sample.<role> for one independent tier, or Custom for multiple dimensions, e.g. `["sample.index1","sample.index2"]` or `["index1","sample.index3"]`. Clear the Custom partitioning cell when choosing another option. Unlabeled molecules remain `unassigned` at an annotated tier. Annotations never duplicate molecules.

### Sample selection notation

| Value | Meaning |
|---|---|
| `i7_TruLig_plate1` | Entire index set |
| `i7_TruLig_plate1[A01,A03]` | Two IDs |
| `i7_TruLig_plate1[A01:A12]` | Inclusive same-row range |
| `i7_TruLig_plate1[A01:H01]` | Inclusive column range (tier selectors) |
| `i7_TruLig_plate1[A01:D03]` | Rectangular block (tier selectors) |
| `i7_TruLig_plate1[A01:A12]; i7_TruLig_plate2` | Union of a subset and a complete set |

For a plate set to Subset, a blank well is excluded; `All` includes the barcode without a named annotation, and a sample name includes and labels it. With whole-plate All, inherited selection, or automatic Ultima PCR discovery, names label included wells without restricting the underlying selection. Blank wells in these policies retain the existing inclusion behavior. A plate explicitly excluded may not contain assignments. Automatic PCR keeps its minimum-read threshold; use Subset for an explicit well population. For the usual single RG-derived Ultima role, the PCR plate supports the same sample dropdown as sequence roles. Use Advanced Settings for generic metadata `id:` or inline `sequence:` selectors, or modes with multiple RG roles. Existing inherited tier annotations should be edited using native overrides rather than the grid.

## Execute the workbook

```bash
unidex --run-config run.xlsx --execute
```

This is the normal workflow. Validation, discovery and preflight are automatic, and eligible workflows calibrate automatically.

## Optional inspection and conversion

The following are optional advanced operations; conversion to JSON is not required for execution.

```bash
unidex --run-config run.xlsx --validate
unidex --convert-config run.xlsx --output run.json
unidex --convert-config run.json --output edited.xlsx
```

To inspect the full effective configuration, including resolved barcode sequences and inherited defaults, without processing sequencing input:

```bash
unidex --run-config run.xlsx --resolve-config --include-index-sequences > run.full.json
```

Omit `--include-index-sequences` for a more compact view. The converted run JSON contains explicit selections and overrides, whereas the resolved JSON records the effective settings.

Conversion refuses to overwrite an existing destination. JSON-to-Excel supports single-mode run configurations. Physical tier selectors are projected into the plate grid when representable; unchanged selectors round-trip in their original syntax. Other annotation definitions are preserved in advanced override cells. Existing pre-tier Excel workbooks remain importable. For very large JSON values exceeding Excel's cell length limit, use JSON directly.

Multiple JSON and XLSX inputs can be used in the same invocation:

```bash
unidex --run-config cortex.xlsx hippocampus.xlsx other_assay.json --execute
```

Existing aggregation restrictions apply: repeated-mode independent run configurations require distinct top-level sample IDs, and cannot also carry explicit annotation rules. Distinct modes can use their own rules. Use absolute paths for external input files or manifests when transferring a workbook between directories or machines.

## Provenance and stale templates

The workbook stores the mode and offered index-file SHA-256 fingerprints. Changes to these inputs require a newly generated workbook. A changed global configuration generates a warning because blank overrides intentionally inherit the current defaults. The archived resolved JSON is authoritative for actual execution settings. Direct XLSX execution archives the original submitted workbook as `_unidex_run_config.xlsx`, or numbered XLSX files for multiple workbooks, inside the staged output directory, alongside both JSON archives. The source path and SHA-256 are retained in the normalized configuration. Do not edit a submitted workbook during an execution. A separately converted JSON can be archived together with its original workbook manually.

## Limitations

Only `.xlsx` and JSON are supported; no CSV, XLSM or Excel formulas in input cells. The display formulas are informational and are never read as configuration values. Excel is not required on the compute node; Python `openpyxl` is required for Excel input/output. Native validation remains authoritative for configuration semantics and overlapping sample rules. Complex metadata rules and arbitrary new molecular architecture overrides remain available through JSON cells. The Ultima v7 workbook has been resolved successfully on the cluster. RC3 passed installed Excel configuration and tier-annotation regression groups.

## Ultima PCR library selection

For Ultima modes, the Barcode Selection worksheet includes a separate PCR
plate grid (or ID list) for every compatible PCR population defined by the mode.
Legacy modes without a compatible list discover registered `pcr_ultima_*`
sets. Explicit legacy selections can also reference external index files.

PCR identities are obtained from Ultima input metadata rather than
recognized by molecular barcode matching.

| Selection | Behavior |
|---|---|
| Automatic | Discover PCR libraries using the configured minimum-read threshold. |
| All | Explicitly request every well in all displayed compatible sets. |
| Subset (one set) | Explicitly request wells marked All or a sample name in the plate grid. |
| Selected sets (multiple sets) | Choose All or Subset for each desired set; leave other sets blank or Exclude. For Subset, mark included wells All or a sample name. |
| Blank | Inherit the mode's default policy. |

The minimum PCR read threshold inherits the installation default
unless overridden in the workbook. Explicit PCR selections bypass
the automatic minimum-read threshold. Automatic annotation does not exclude
otherwise eligible unknown or ambiguous PCR identities.

The grids and expected identifiers are generated from the compatible sets
and identifier column. Change these in the Mode Designer or native JSON and
regenerate the run workbook; the workbook rejects edits to these grid-defining
settings. Existing workbook fingerprints must match the assay and index files.

Well comments and the Index Reference worksheet provide the
corresponding Ultima PCR identifiers.

PCR input selection is independent of output partitioning. For
example, users may select three PCR libraries while partitioning
demultiplexed output by TN5 identity.

Input manifest and Custom partitioning are available in Advanced
Settings rather than the routine Run Setup worksheet.

## Pre-execution inspection and validation

See the [Pre-execution Inspection and Validation guide](pre_execution.md) for configuration inspection, synthetic molecular testing, physical input preflight, limited execution and recommended validation workflows.

### Read-name annotations and alignment tags

Below output partitioning on **Run Setup**, select **Append annotations**:
Automatic inherits the mode, None explicitly disables suffixes, and Custom
uses the ordered annotation dropdowns. There is one slot per mode-defined
barcode role; use consecutive slots from the first, leaving unused trailing
slots blank. Choose the separator independently (blank inherits, normally
`:`). The read-name example is display-only and uses role placeholders.

The **Alignment Tags** worksheet independently adds optional SAM string tags
for BAM/CRAM. Enter a two-character tag and choose a `sample.<role>` source.
Existing mode tags are listed as reference; molecular tags cannot be replaced
through this table. Use Advanced Settings for non-annotation tag definitions.
A blank row adds no tag. Deleting an explicit override restores inheritance.

Both dedicated controls round-trip through JSON. Previously generated
workbooks remain importable; regenerate or reverse-convert their JSON to get
the new controls. Physical well notes are no longer generated on either
sequence or Ultima PCR grids; registry information remains in Index Reference.
New grid-derived tier annotation selectors use exact rectangular compression
where possible. For example, 32 selected wells in columns 1–4 are represented
as `plate[A01:H04]`. Irregular selections use a disjoint combination of
rectangles and individual well identifiers, never an enclosing rectangle that
includes excluded wells. Unchanged reverse-projected definitions are retained
verbatim for round-trip compatibility.
