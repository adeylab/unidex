# UniDex configuration design

## Configuration layers

From lowest to highest priority:

1. Built-in defaults
2. Global unidex.json
3. Mode JSON
4. Run JSON
5. Explicit CLI overrides

Objects merge recursively. Arrays replace inherited arrays.
Null clears an inherited field where permitted.

Fields beginning with _comment are ignored.

Unknown JSON fields produce validation errors.
Deprecated legacy flags produce warnings.

## Input

Support platform-specific directory discovery, explicit files,
explicit logical streams, and input manifests.

Supported input formats: FASTQ, BAM and CRAM.

Illumina input supports arbitrary numbers of lanes.
Ultima input supports recursive CRAM discovery and manifests.

Input streams must be synchronized and validated.

## Index registry

Standard index sets are maintained in indexes/.

Resolve named sets by their exact registry name without
requiring a file extension.

Custom index files use explicit paths.

New index file formats:

- One column: nucleotide sequence
- Two columns: ID followed by nucleotide sequence

Barcode lengths are inferred from the selected index sets.
Multiple lengths within a set are permitted.

Index sets can be combined.

Missing named sets and conflicting identities produce errors.
Requesting an ID from a sequence-only set produces an error.

Legacy three-column index files may be supported through
the legacy compatibility layer.

## Read architecture

Read structure is an ordered sequence of components.

Component types include:

- barcode
- adapter
- insert
- discard
- umi
- metadata

Sequence coordinates are zero-based.
Search windows use half-open intervals.

Adjacent components may belong to a joint matching group.
This permits simultaneous barcode and boundary resolution.

Barcode sources may include sequence, alignment tags,
read names, filenames, constants, and manifest metadata.

Adapter sequences and alternatives belong to mode definitions.

## Threading

A total thread budget is divided among input, processing
and output stages.

Stage-specific counts may be automatically assigned or
explicitly specified.

Automatic CPU detection considers affinity and resource limits,
independently of OpenMP environment settings.

## Output

Support FASTQ, unaligned BAM and unaligned CRAM.

Read names, barcode tags and output partitioning are
independently configurable.

Support RG, ba and bb tags.

All RG tag values must have corresponding header records.

Write outputs to temporary files and publish them only
after successful completion and validation.

## Annotations

Use exact matching against specified barcode identities.

Wildcard annotation is not supported in the initial release.

## Reporting

Collect QC during processing.

Generate a resolved configuration, text report, QC JSON,
PNG dashboard and PDF dashboard.

Automatically draw read architecture from the resolved mode.

Include run parameters, assignment, barcode correction,
adapter statistics, read lengths, sample representation,
barcode-combination depth and computational performance.

Support optional automatic Slack delivery.

## Legacy compatibility

Import supported legacy modes into the same internal
representation as JSON modes.

ASCII barcode compression and read-count batching
are deprecated and ignored with explicit warnings.

Wildcard annotations are unsupported.

New functionality need not be represented in legacy modes.

## Status

These files constitute a draft feature specification.

Field semantics will be finalized before implementing the
configuration resolver and processing engine.

## Finalized configuration semantics

### Barcode orientation and representation

Index files store sequences in their canonical orientation.

The reverse_complement setting is barcode-role-specific and
controls whether the canonical whitelist is reverse-complemented
for sequence matching.

Barcode output representation is independent of matching
orientation.

Supported representations:

- sequence: corrected sequence in original sequencing orientation
- canonical_sequence: corrected sequence as stored in the index file
- observed_sequence: original uncorrected sequence
- id: identifier associated with the corrected sequence

The default representation is sequence.

If an entire input stream is reverse-complemented before parsing,
retain the orientation information needed to reconstruct the
original sequencing orientation.

### Shared indexes across modes

Different modes may use identical or overlapping index sets at
identical or different extraction positions.

Do not require index sets to be mutually exclusive across modes.

Index deduplication and identity conflict validation occur within
each resolved barcode role.

Mode assignment depends on satisfying the complete set of
requirements for that mode, including required barcode identities,
adapter recognition, and allowed barcode combinations.

A successful match to an individual barcode shared by multiple
modes does not constitute ambiguity.

Identical matching operations may be reused across modes as a
performance optimization, provided assignment semantics are
unchanged.

### Multiple-mode assignment

Supported mode assignment policies:

- all: output to every successfully matched mode
- first: select the first successfully matched mode
- unique: reject input matching multiple complete modes

The default policy is all.

Mode order is explicitly defined by the run configuration.

### Ambiguity

Reject equally optimal conflicting barcode identities.

Reject equally optimal conflicting extraction boundaries.

Record barcode and boundary ambiguity separately from ordinary
matching failures.

Report ambiguity counts by barcode role, adapter, input stream,
and mode where applicable.

An ambiguous or failed match within one mode does not prevent
independent assignment to another mode.

### Thread budget

The total thread budget includes input decoding, processing,
output encoding, compression, and orchestration.

Automatic allocation must respect available CPU resources and
explicit user thread limits.

Preserve read order by default.

### QC accounting

Distinguish unique input read groups from per-mode matches,
selected mode assignments, retained assignments, and physical
output records.

For synchronized Illumina input, one read group corresponds to
one sequencing observation across its associated streams.

For single-end Ultima input, one read group corresponds to one
input sequencing record.

Report the number of inputs matching zero, one, or multiple modes.

Per-mode assignment totals may exceed the total number of
unique input read groups.

Report filtering and assignment losses using explicit denominators.

### Dashboard

Generate dashboard sections dynamically from resolved mode
architectures and available QC statistics.

Index reads support the same component parsing and visualization
as genomic reads.

Include shared-mode assignment and ambiguity statistics when
multiple modes are selected.

### s3 architecture and terminology

Describe s3 as combinatorial indexing with an inline Tn5 barcode.

Do not describe s3 as three-level combinatorial indexing.

Recognize the 19 bp Tn5 mosaic end following the inline barcode
rather than discarding a fixed 20 bp.

After recognizing and removing the mosaic end, trim one additional
base from the 5-prime end of the retained R2 sequence.

Validate the mosaic end sequence and matching tolerance against
historical sequencing datasets.

### Inline barcode definitions

Barcode sequences may be defined directly in mode or run JSON.

The sequences field accepts:

- An array of nucleotide sequences.
- An object mapping identifiers to nucleotide sequences.

Registry index sets, custom index files, and inline sequences
may be combined within a barcode role.

All sources use the same matching and correction engine.

Inline sequences are specified in canonical orientation.
Reverse complement settings apply equally to all sources.

An empty indexes array clears inherited index files.

The sequences field is replaced as a complete unit during
configuration merging, including when it is an object.

An empty array, empty object, or null clears inherited
inline sequences.

Sequence-derived barcode roles must have at least one
valid whitelist entry after configuration resolution.

### Index identity namespaces

Index identifiers are local to their source index set.

Different index sets may contain the same local identifier
associated with different sequences.

This permits multiple 96-well plates with identifiers
A01 through H12 to be combined.

Conflicting identifier mappings within an individual
index set remain errors.

Internally retain the index set, local identifier,
canonical sequence, and sequencing-oriented sequence.

The qualified_id representation combines the index
set name and local identifier.

Requesting unqualified identifier output when local
identifiers are not unique across the combined whitelist
must produce a validation error.

Repeated identical sequences across sources do not
create sequence-level matching ambiguity. Preserve
their source provenance.

If multiple source identifiers are associated with
the same corrected sequence, identifier-based output
requires an unambiguous identity.

Sequence output remains the default.

### Index subset selection

An entry in the indexes array may be either:

- A string identifying an entire index set.
- An object containing set and ids fields.

The set field identifies a named registry index set or an
explicit custom index file.

The ids field contains a nonempty array of exact local
barcode identifiers.

Identifiers are case-sensitive.

All selected IDs must exist in the source index file.

Sequence-only index files do not support ID selection.

Repeated IDs within a selection are rejected.

The same source may be referenced with multiple selections.
Overlapping selections are combined without duplicating
the same physical source entry.

Selection is performed before constructing the matching
whitelist. Excluded barcode sequences do not participate
in matching or ambiguity detection.

Validate the complete source file before applying a subset.

Preserve source identity and report available and selected
barcode counts in the resolved configuration and QC reports.

The indexes array is replaced in its entirety when
overridden by a higher-priority configuration layer.

Wildcard and range-based identifier selection are not
supported in the initial implementation.

### Configuration resolver implementation

Configuration resolution is divided into stages:

1. Strict JSON loading and configuration discovery.
2. Layered configuration merging.
3. Materialization of inherited defaults.
4. Barcode whitelist and dependency resolution.
5. Structural and semantic validation.
6. Construction of the executable run configuration.

Duplicate JSON keys are rejected.

Configuration comments are recursively removed.

A merged configuration is not necessarily executable.

The initial inspection output explicitly reports:

    status: merged_not_validated
    execution_ready: false

For multi-mode configurations, resolve each mode independently.

Shared run overrides apply to every selected mode.
Mode-specific run overrides apply after shared run overrides.
Explicit CLI overrides have highest priority.

Mode selection order is preserved.

The same mode name cannot be selected twice in the initial
implementation.

Mode configuration filenames must match their declared names.

The configuration merge preserves source file provenance.

The --show-config command displays merged settings without
opening sequencing data or running demultiplexing.

Run-wide execution settings and compatible physical input
requirements must be validated before execution.

A shared thread budget is not multiplied by the number of modes.

### Resolved configuration and whitelist materialization

Configuration merging and dependency resolution are
distinct operations.

The --show-config command displays the merged configuration
without requiring physical index files to exist.

The --resolve-config command materializes inherited defaults
and constructs actual mode-specific barcode whitelists.

Sequence-derived barcode roles are resolved using the
index registry, including:

- Named index sets.
- Custom index file paths.
- Selected local barcode identifiers.
- Inline nucleotide sequences.
- Sequence normalization and deduplication.
- Canonical and matching orientations.
- Identifier representation validation.

Metadata-derived barcode roles do not automatically require
a nucleotide whitelist.

An alignment-tag barcode may obtain its identity directly
from an RG tag in an input sequencing record.

Whitelist inspection includes source and selection
statistics, lengths, and identifier availability.

Complete whitelist sequences are excluded from inspection
output by default.

Use --include-index-sequences with --resolve-config to
include canonical sequences, matching sequences, and
source provenance.

Errors during barcode resolution include the mode name
and barcode role.

A resolved configuration is not necessarily executable.

Until full semantic validation is implemented, inspection
reports:

    status: resolved_not_validated
    execution_ready: false

The sciMET Ultima UG100 mode is named:

    sciMET_ultima_UG100


### Configuration validation levels

Structural validation checks JSON syntax, schema versions,
permitted fields, value types and required elements.

The existing Python JSON Schema validator provides
structural validation of global, mode and run documents.

Semantic validation checks consistency within and between
materialized configurations.

The initial C++ semantic validation includes:

- Barcode matching metrics and distance bounds.
- Nonempty sequence-derived barcode whitelists.
- Exact matching for metadata-derived barcodes.
- Alignment tag syntax.
- Adapter sequences and matching overlap constraints.
- Read component identities and output references.
- Trimming bounds and quality-trimming parameters.
- Positive total processing thread budgets.
- Valid mode assignment policies.
- Shared processing, input platform and format compatibility.

Validation reports collect multiple independent errors
and provide the mode name, configuration path and message.

The --validate command performs initial semantic checks
after configuration merging and whitelist resolution.

It returns a nonzero exit status for validation errors.

A passing report does not indicate execution readiness.

Physical sequencing input validation and additional
architecture checks are separate development stages.

Named output_reads objects receive complete inherited
trimming defaults for each output read.


### Per-run architecture reporting

Architecture descriptions are generated dynamically from
the final resolved run configuration, including all
run-specific and command-line overrides.

For every execution with reporting enabled, save the
resolved configuration and architecture description
before processing sequencing data.

Generate the architecture figure at run initialization.

Reuse the saved architecture description when generating
the final QC dashboard. Do not reread potentially modified
mode or global configuration files at run completion.

Architecture figures should use compact layouts suitable
for inclusion in a multi-panel QC dashboard.

Conditional insert-ending adapters should be represented
as optional schematic elements rather than mandatory
read components.

Barcode lengths may be inferred from resolved whitelists
or complete inline sequence definitions. Do not infer
barcode lengths from index filenames.


### sciMETv3 Illumina mode

The sciMETv3_Illumina mode is a primary development
and empirical regression testing mode.

The legacy architecture is:

    R1: genomic insert
    I1: 10 bp PCR index
    I2: 10 bp PCR index
    R2: 8 bp Tn5 index, 20 bp discard, genomic insert

The proposed modern architecture recognizes the Tn5
barcode and mosaic end jointly, followed by an additional
one-base trim of the recovered R2 insert.

The exact mosaic end and index orientations must be
confirmed using the actual sequencing data.

Index sets are selected independently of the mode,
allowing different PCR and Tn5 plates to be used in
different experiments.

Edit distance is the provisional preferred matching
metric for Illumina barcode recognition.

Exact-match fast paths should be used regardless of the
configured approximate matching metric.

Benchmark Hamming and edit-distance correction for
accuracy, ambiguity, assignment rates and throughput.

