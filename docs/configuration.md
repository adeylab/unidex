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

## Pre-execution inspection and validation

See the [Pre-execution Inspection and Validation guide](pre_execution.md) for configuration inspection, synthetic molecular testing, physical input preflight, limited execution and recommended validation workflows.


### Ultima compatible PCR populations

`input.ultima.compatible_indexes` is an optional nonempty array of registered
index names or absolute external index file paths. If omitted, automatic PCR
annotation searches registered `pcr_ultima_*` index files as before. If supplied,
only these populations are used for automatic annotation. Otherwise eligible
unknown or ambiguous PCR libraries remain selected under automatic discovery;
observed vendor read counts and the minimum-read threshold still determine
selection. An explicit input manifest remains authoritative for file selection.

`input.ultima.pcr_selection` is null (automatic) or an object with `indexes`,
which can contain whole-set names/paths and `{ "name": "...", "ids": [...] }`
subsets. Explicit sets must belong to the effective compatible list when it
is present; use the same names or paths. Explicit selections bypass the
minimum-read threshold and report expected but missing wells. The optional
`identifier_column` identifies the expected vendor barcode ID metadata field;
observed RG identity remains authoritative. These settings do not introduce
sequence matching for metadata-derived PCR roles.

## Tier-specific sample annotations (RC2 development)

Tier annotations describe independent sample or condition labels for existing
molecular barcode roles. They do **not** modify the selected barcode population,
matching parameters, cell identity, read naming, or molecular assignment policy.
Any role defined by the mode can be annotated; no particular role names or
number of tiers are required. Labels may be reused across different tiers.

```json
{
    "annotations": {
        "enabled": true,
        "tiers": {
            "index1": {
                "Biological_A": ["i7_TruLig_plate1[A01:H01]"],
                "Biological_B": ["i7_TruLig_plate1[A02:H02]"]
            },
            "index2": {
                "Condition_A": ["i5_Nex_plate1[A01:H06]"],
                "Condition_B": ["i5_Nex_plate1[A07:H12]"]
            }
        }
    },
    "output": {
        "partition_by": ["sample.index1", "sample.index2"]
    }
}
```

The appropriate index sets must also be present in the run-wide barcode
population. Selection syntax is `set`, `set[well]`, `set[A01:H01]`,
`set[A01:H02,A05:H06]`, or an absolute external index path followed by the
same optional brackets. Ranges are inclusive rectangles; row and column
coordinates must be ascending. A single non-coordinate registry identifier
can also be used in brackets. For inline barcodes, `sequence:ACGT` refers to the
selected **canonical** sequence (before any configured reverse complementation).
If a corrected sequence has multiple physical origins, a well-based label must
cover all selected origins with the same sample; alternatively explicitly
annotate the canonical sequence. Missing wells and conflicting labels fail
configuration resolution.

Metadata-derived roles support `id:<actual-metadata-identity>` selectors. For
an Ultima RG role (regardless of its role name), physical PCR well selectors
are also supported. Their population comes from `input.ultima.pcr_selection`
when explicit, or the compatible PCR registries when automatic. At execution,
physical well labels are reconciled against the selected manifest and observed
RG, not the expected registry identifier. Missing physical libraries do not
introduce reads; ambiguous discovered well identities cause an error. A direct
metadata ID has no sequence whitelist and is annotated only when it is observed.

Labels consist of letters, digits, underscores, periods or hyphens; `All` and
`unassigned` (case-insensitive) are reserved. An included barcode without a
named label receives `unassigned` for its annotated tier. This does not exclude
it, replicate the molecule, or make it belong to every named sample.

`output.partition_by` accepts `sample.<role>` for any annotated role, in any
combination with other annotated roles, raw barcode roles or `mode`. An empty
partition list retains all molecules together. Partition templates may use
`{partition}` or the corresponding `{sample.<role>}` placeholders when those
roles are included in `partition_by`. The existing output filename collision
checks still apply. Legacy annotations and the legacy `sample` partition
remain supported; do not mix legacy rules and tier definitions in a single
mode. This first native increment does not add tier labels to read names or
alignment tags. It records the label map in resolved configuration and counts
in `_unidex_qc.json` under each mode's `tier_sample_statistics`, with a separate
summary for each tier and pairwise combinations. Each tier and each pair sums
to the emitted molecule count, including `unassigned`.

The redesigned Excel sample interface, tier-specific dashboard plots, and
merging tier definitions across repeated-mode configuration files are subsequent
updates. For this native increment, define tiers directly in JSON and combine
annotations for the same mode in one configuration.

### Independent tier annotation in read names and alignment tags

Tier-specific sample annotations can be emitted without partitioning output by
that tier. For example, partition by a ligation condition, while appending
biological sample labels from a different barcode role:

```json
{
  "read_names": {
    "annotation_order": ["sample.TN5"],
    "annotation_separator": ":"
  },
  "output": {
    "partition_by": ["sample.LIG"],
    "alignment_tags": {
      "bs": {"source": "sample.TN5"},
      "lc": {"source": "sample.LIG"}
    }
  }
}
```

Use the actual role names in the selected mode. The ordered suffix is appended
to the fully rendered original read name (including its counter) for assigned
records, in FASTQ, BAM and CRAM; both mates share the same name. An empty or
absent effective `annotation_order` preserves the previous naming convention.
Each field must refer to an enabled annotated tier and may appear only once.
The default separator is `:`; supported separators are `:`, `_`, `|`, `-` and
`.`. Sample IDs in the appended tiers must not contain the chosen separator.
Unlabeled but included barcodes emit `unassigned`. Suffixes do not modify
molecular identity, barcode correction, counters or partition membership.
Downstream parsers must allow extra trailing read-name fields when enabled;
BAM/CRAM retain their existing 254-character QNAME limit.

Tier alignment tags are SAM `Z` string tags with `source: "sample.<role>"`.
Do not use `RG`, replace an existing molecular tag, or add barcode-specific
fields to a tier annotation tag definition. Lowercase custom tags such as
`bs` and `lc` are recommended. FASTQ has no alignment-tag fields; use the
read-name suffix for FASTQ. The legacy annotation interface is unchanged.

### Ultima input without PCR barcode assignments

Set `"input": {"ultima": {"use_pcr_barcodes": false}}` explicitly for
generic Ultima CRAM filenames (e.g. `001.cram`). The default is true and
retains vendor PCR discovery. With false, UniDex discovers physical CRAM files
using the configured Ultima filename patterns/exclusions but bypasses PCR
filename parsing, vendor metrics thresholds, and required PCR RG validation.
The PCR-derived barcode role is removed from assignment and read-name barcode
order, and PCR-dependent generated barcode tags are omitted. PCR-based
partitioning and PCR tier annotations must be removed from the run configuration.
An explicit manifest uses the generic JSON input-manifest format in this mode.
Distinct input files are NOT assigned artificial PCR identities; coincident
remaining barcode combinations identify the same cell. Use only when that is
the intended biological interpretation.

### Retaining input BAM/CRAM auxiliary tags

For alignment input and alignment output, set
`"output": {"retain_input_tags": "none"}` (the existing default behavior),
`"retain_input_tags": "all"`, or `"retain_input_tags": ["RG", "RX", "NM"]`.
An empty list is equivalent to none. Missing input tags are omitted.
UniDex-generated alignment tags take precedence over inherited tags of the same
name. Input tag values are retained with their native SAM types; inherited
RG identifiers are declared in output headers when no generated RG binding is
defined. The output remains unaligned; mandatory SAM fields and alignment
flags are not controlled by this option. Tags reflect the original record
rather than being recomputed after trimming. FASTQ cannot represent these
SAM auxiliary fields, so nonempty retention is restricted to alignment output.

## RC3 execution and progress settings

`processing.threads` sets the resource ceiling; eligible unordered FASTQ runs calibrate automatically unless explicitly disabled on the command line. See [automatic calibration](automatic_calibration.md) for eligibility and manual allocations.

```json
{"progress":{"enabled":true,"interval_seconds":60}}
```

These are the native progress defaults. Set `enabled` to false to disable reporting. See [live progress](live_progress.md).

```json
{"output":{"format":"fastq","fastq":{"compression":"bgzf","compression_level":1}}}
```

This is the recommended performance-oriented output fragment, not a change to inherited compression defaults. See [output performance](output_performance.md).

The End Adapter class supports complete and terminal partial-prefix recognition subject to configured overlap and error tolerance, independent of supplemental Ultima cleanup. `sciMETv3_Illumina` now trims 20 bases following the relevant barcode instead of requiring mosaic-end recognition. Recheck resolved molecular settings when reproducing historical runs.
