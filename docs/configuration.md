# Configuration reference

## Configuration layers

Effective settings are assembled from built-in defaults, installation-wide `unidex.json`, assay mode JSON, run JSON (or converted workbook), per-mode run overrides, and applicable CLI overrides, in increasing precedence. Objects merge recursively; arrays replace rather than append. A blank Excel override inherits. JSON null is explicit and only valid where allowed. Keys beginning `_comment` are descriptive, not execution settings. Consult the installed schemas and native validation for exact accepted keys.

## Paths and directories

| Key | Meaning | Routine default |
|---|---|---|
| `run` | Required sequencing run identifier | None |
| `paths.input` | Parent path containing sequencing directories | Installation setting |
| `input.directory` | Run directory under input path | Run name |
| `paths.output` | Parent path containing demultiplexed directories | Installation setting |
| `output.directory` | Run directory under output path | Run name |

Relative directory overrides join the corresponding parent path. Absolute directory overrides bypass it. `input.run_name` is an advanced alternative to `input.directory`; do not specify both. The Excel inherited directory formula is informational and follows the entered run name when no explicit inherited directory is present.

For run `451697-20261130_2136`, overriding only `paths.input` to `/home/groups/ravnica/fastq/Globus/CRO-1536/` yields input `/home/groups/ravnica/fastq/Globus/CRO-1536/451697-20261130_2136` and output `/home/groups/ravnica/demultiplex/451697-20261130_2136` with the current lab output path. To change just the output directory name, add `"output":{"directory":"my_output"}`. Use absolute paths for external manifests, custom index files and annotation files to avoid ambiguity when relocating configurations.

## Barcode selection

Named sets are registered in `indexes/`. `indexes` is the active selection; `compatible_indexes` advertises compatible choices. They are distinct. Routine defaults activate all appropriate plates of the intended family; the run can restrict them. Example:

```json
{"barcodes":{"TN5":{"indexes":[{"name":"tn5_scale_plate1","ids":["A01","A02"]},"tn5_scale_plate2"]}}}
```

Sequence matching supports exact, Hamming (substitutions only) and edit distance (insertions, deletions and substitutions subject to configured constraints). Reverse complement applies to the whitelist for recognition. Barcode output representation and orientation must be checked against downstream expectations. Broad whitelists increase potential ambiguity; do not compensate by blindly increasing distance thresholds.

The three canonical `tn5_scale_plate1`–`3` sets each contain 96 8 bp sequences. The two `tn5_s3_plateA/B` sets each contain 96 distinct 10 bp sequences. The obsolete `tn5_ult_plate1` was a reverse-complement duplicate of SCALE plate 1 and has been removed. Existing configurations that reference it must be migrated intentionally; preserving recognition would require the SCALE plate and the appropriate orientation, not merely renaming the file. Validated Ultima runs used SCALE in forward orientation. Do not activate mixed-length families together without qualification.

## Output partitioning

| `output.partition_by` | Meaning |
|---|---|
| `[]` | No additional partition dimensions; one output per read type for a single mode |
| `["mode"]` | By assay |
| `["sample"]` | By annotated biological sample |
| `["TN5"]` | By TN5 role, if present |
| `["PCR","TN5"]` | By PCR and TN5 combination, if present |

The intended lab global default is `[]`; the updated Ultima mode overrides it with `["TN5"]`. The latest resolved Ultima workbook confirms that override. Excel Automatic inherits partitioning unless worksheet sample rules cause automatic sample partitioning. Explicit choices take precedence. Custom partitioning is a JSON list in Advanced Settings when Custom is selected.

Filename placeholders include `{run}`, `{mode}`, `{partition}`, `{read}`, `{extension}` and supported active partition roles. The general template is `{run}.{mode}.{partition}.{read}.{extension}`; updated single-read Ultima uses `{run}.{partition}.{extension}`. A paired FASTQ template requires `{read}`, and every template requires `{extension}`. Avoid using a specific role placeholder when allowing partition selection overrides. In multimode runs preserve unique filenames across modes.

## Biological sample annotations

Sample IDs are not synonymous with sequencing run names or molecular barcode combinations. Excel sample rules can specify one or more sequence-derived roles; blank roles are unrestricted within the active whitelist. Multiple rules may target one sample, but conflicting assignments across samples are rejected. Explicit sample annotations are required for sample partitioning. Unmatched assigned molecules remain in the configured unassigned sample category.

JSON example (Ultima, assumes both sets are active):

```json
{"annotations":{"enabled":true,"samples":{"sample_A":{"TN5":{"indexes":[{"name":"tn5_scale_plate1","ids":["A01","A02"]}]}}}},"output":{"partition_by":["sample"]}}
```

Named TSV and legacy two-column annotation files are also supported through `annotations.file`; legacy concatenated identities must match the configured representation. Prefer Excel or structured JSON for new projects. Metadata-derived PCR rules require the advanced annotation interface rather than sequence well grids.

## Other settings

| Group | Typical settings |
|---|---|
| `input` | platform, format, layout, discovery, manifest, validation, alignment settings |
| `processing` | threads, batch size, stage budgets, max reads, queue/memory limits |
| `barcodes`, `adapters` | role definitions, matching, orientation, active selections |
| `read_structure`, `output_reads`, `trimming` | extraction, reconstruction, trimming and minimum insert size |
| `read_names` | barcode order, separator, counter scope, template |
| `output` | format, partitioning, compression, filename, writer settings |
| `qc`, `dashboard`, `logging`, `slack` | statistics and reporting |

## Multiple configurations

`unidex --run-config A.xlsx B.json --execute` aggregates compatible configurations. Same-mode selections are unioned before recognition; repeated-mode independent configurations require distinct sample IDs and cannot also carry explicit annotation rules. Shared settings must be compatible; conflicting explicit values are rejected. Inspect the consolidated configuration before execution. `--combined-run-name` overrides the aggregate run name. JSON-to-Excel reverse conversion is single-mode only.

## CLI reference

| Command/option | Purpose |
|---|---|
| `--list-modes`, `--mode-info MODE` | Inspect assay definitions |
| `--list-indexes`, `--index-info SET` | Inspect index registry |
| `--index-ids ID ...`, `--json` | Filter/format registry inspection |
| `--generate-config MODE --output FILE.xlsx` | Generate workbook |
| `--convert-config FILE --output FILE` | Convert JSON/XLSX |
| `--run-config FILE ... --show-config` | Inspect merged settings |
| `--resolve-config [--include-index-sequences]` | Resolve settings and whitelists |
| `--validate`, `--compile-mode` | Semantic checks or assay compilation |
| `--show-architecture` | Inspect read architecture |
| `--discover-input`, `--preflight-input` | Inspect real input |
| `--execute` | Demultiplex and report |
| `--global-config`, `--modes-dir`, `--index-dir` | Override installation sources |
| `--threads N` | Total thread budget override |
| `--qualify-mode MODE --qualification-output DIR` | Mode qualification |

Execution-stage flags are used with `--run-config`; use one stage per command. See `unidex --help` for installed options and dependencies.
