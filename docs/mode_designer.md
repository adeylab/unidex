# Excel Mode Designer

A mode defines the assay once; a run configuration chooses the data and barcode
populations for a particular sequencing run. The Mode Designer generates the
native JSON mode format, using the same molecular engine as other modes.

## Recommended workflow: modify an existing assay

```bash
mkdir -p ~/unidex_modes
export UNIDEX_MODE_PATH="$HOME/unidex_modes"
unidex --export-mode sciMET_ultima_UG100 --output myNewMode.xlsx
```

Edit the workbook in Excel. Change the mode name (B5), adapters, barcode
sources, read architecture and any dependent references on the Component
Options and Alignment Tags sheets. Save as `.xlsx`, not `.xls`.

```bash
unidex --build-mode myNewMode.xlsx
unidex --qualify-mode myNewMode
unidex --generate-config myNewMode --output run.xlsx
```

## Alternative: start from a blank designer

```bash
unidex --export-mode --platform illumina --output assay.xlsx
unidex --build-mode assay.xlsx
```

Use `unidex --export-mode --help` and `unidex --build-mode --help` for
command-specific options. An explicit mode JSON path can also be exported.

Enter the desired mode name in B5; the JSON filename must match it. Fill the
physical read structures in sequencing order, leaving unused slots at the end
of each stream blank. The workbook has ten slots per available physical stream. A blank designer
requires `--platform illumina` or `--platform ultima`. Existing modes supply
their own platform; `--platform` cannot override it. The platform is locked.
Illumina always shows R1, I1, I2 and R2. Leave entire unused sections empty.
Input layout is inferred: populated R2 means paired-end; otherwise single-end.
R1 is required. Current Ultima supports R1 CRAM only, and the other read
sections are hidden and locked. Unhiding them does not enable them. Output
format is independently configurable. There is no `--layout` argument.
Other unspecified options inherit installation defaults. Ultima automatically adds a PCR RG metadata role unless
one is explicitly supplied or Automatic Ultima PCR is set to No.

Barcode source cells accept comma-separated registered names or external TSV
paths. Relative paths are resolved against the designer workbook, and external
paths are made absolute in the generated mode. The registry dropdown is a
convenience: users can type combinations and custom paths. Files are inspected
by the native registry. The generated mode's comment records the workbook and
index file SHA-256 fingerprints; the external files must remain accessible.
The optional Component Options sheet supplies adapter minimum overlap, the
complete compatible index population, barcode representation, read-name style
and template, and selected output flags. Alignment Tags supports barcode,
barcode combination and constant bindings for native BAM/CRAM output.

Barcode and adapter tolerances inherit the global defaults unless supplied.
Use Exact with zero edits when exact matching is intended. Adapter sequences
are entered in sequencing orientation. An adapter length, if supplied, is a
check against the reference lengths, not an observation-length constraint.
Joint group names are retained in the mode specification; the native parser
controls the actual joint recognition behavior. Discard and UMI require fixed
positive lengths. Insert consumes the remaining read. An End adapter is a
non-consuming boundary specification immediately after the insert; matching
is adapter-or-read-end. Each output read requires exactly one insert. Fixed
output trimming is applied after recognition. Residual 5′ and 3′ cleanup share
native metric, distance and rounds settings. Internal cleanup truncates at the
first matched adapter. Optional structural components, fixed-length inserts,
required distal adapters and concatenation of multiple insert components are
not currently executable. UMI extraction does not imply UMI output tagging.

Exported workbooks contain the original mode and its editable projection in a
hidden metadata sheet. Rebuilding an unchanged workbook preserves the original
mode (apart from the designer provenance comment); visible edits change only
represented settings. Native settings such as quality trimming that are not
shown remain preserved. Renaming or removing components can require updating
related read naming, alignment tags, cleanup and other references; native
validation and compilation are required before publishing. Export supports
representable registered sets and absolute external paths; inline barcode
collections, ID-subset index selections and some unusual component structures
must currently be edited as native JSON. Switching platform in an exported
workbook is not supported; start a blank designer instead. Exported index files
that remain selected are checked against their original fingerprints.

The builder rejects formula inputs, malformed component settings, missing
indexes and unsupported combinations. It invokes native validation and compile
on a temporary explicit mode file and publishes a new JSON only after both
succeed. Existing output files are never overwritten. For RG metadata modes a
minimal synthetic compilation supplies the required test read group; this is
not a full molecular qualification. Qualification remains a separate step:

```bash
unidex --qualify-mode ~/unidex_modes/my_assay.json
unidex --generate-config ~/unidex_modes/my_assay.json --output run.xlsx
```

Official installed modes win name conflicts. Use explicit file paths for
experimental versions that share an official name. Promote validated custom
modes to the official registry only after review.

## Pre-execution inspection and validation

See the [Pre-execution Inspection and Validation guide](pre_execution.md) for configuration inspection, synthetic molecular testing, physical input preflight, limited execution and recommended validation workflows.

## Personal mode development and official registry policy

All new and modified modes should initially be developed in
a personal or project-specific mode directory.

The recommended personal directory is:

    ~/unidex_modes/

Configure mode discovery once in your shell startup file:

    export UNIDEX_MODE_PATH="$HOME/unidex_modes"

The installed official modes directory is always searched
automatically and does not need to be included in this variable.

By default, the Mode Designer publishes new mode definitions
to the personal directory:

    unidex --build-mode myNewMode.xlsx

This creates ~/unidex_modes/myNewMode.json, assuming the mode
name entered in the workbook is myNewMode.

An explicit project-specific destination is also supported:

    unidex --build-mode myNewMode.xlsx \
        --output /path/to/project/modes/myNewMode.json

Existing JSON files are never silently overwritten.

The builder rejects output destinations inside the official
mode registry, including destinations reached through symbolic
links.

Official modes take precedence over personal modes with the
same name. Experimental variants should therefore use distinct
names. An explicit JSON file path can be used when an intentional
name conflict exists.

### Promotion to the official registry

Personal modes are experimental until reviewed and approved.

Before requesting promotion:

1. Build and validate the mode.
2. Perform mode qualification.
3. Evaluate synthetic molecular recognition.
4. Test the mode on representative sequencing data.
5. Review molecular assignment, trimming, output integrity
   and QC metrics.
6. Submit the mode JSON and relevant validation results to
   the UniDex maintainer.

The maintainer reviews and adds approved modes to the official
GitHub repository. Approved modes become available to users
when the updated official registry is deployed.

Users should never manually modify the installed official
mode directory.

## Ultima PCR index populations

The **Ultima PCR** sheet defines compatible PCR populations independently of
inline molecular barcodes. Enter comma-separated registered names or external
TSV paths. The dropdown lists registered `pcr_ultima_*` names; other valid
registered sets and external paths may be typed. External paths are resolved
against the workbook and fingerprinted. Files must remain accessible when
using the mode. Registry files need `id` and `sequence` columns; the configured
identifier column (default `ultima_id`) supplies optional expected vendor IDs.
IDs must be unique within a set; duplicate sequences are not allowed within
one set. Non-96-well sets use a list rather than a plate grid in the run workbook.

Blank compatible sets retain legacy automatic registry discovery. A defined
list limits automatic annotation to those sets, not inclusion of observed
libraries. Default policy blank inherits; Automatic explicitly clears an
inherited PCR selection. All explicitly requests every compatible well and
bypasses automatic read-count filtering. Custom is an advanced native
selection object, principally for preserving existing explicit selections.
Usually leave policy blank or Automatic and select plates or wells in the
run workbook. Minimum reads and identifier column are optional assay defaults.
Changing the compatible population in an exported mode requires adjusting any
incompatible explicit selection. An exported mode's unmodified settings are
retained, including inherited PCR policy.

See [Excel run configuration](excel_configuration.md#ultima-pcr-library-selection)
and [Pre-execution Inspection and Validation](pre_execution.md).

### Terminal partial End Adapter recognition

An End adapter (`insert.end.method: adapter_or_read_end`) recognizes both a
complete adapter and an adapter prefix that reaches the 3-prime read end.
Partial recognition uses the configured matching metric, maximum distance and
minimum reference overlap; if the minimum overlap is not met, that partial
observation is not a valid adapter match. The minimum overlap inherits the
adapter defaults unless overridden. A qualifying distal match sets the retained
insert boundary, with sequence and qualities trimmed to the same coordinates.
A partial fragment inside a read does not qualify as a terminal partial match.
Ambiguous boundaries follow the configured ambiguity policy. This behavior
is independent of sequencing platform and of separate residual or internal
adapter cleanup settings.
