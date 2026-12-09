
## Standard run directory resolution

The global configuration establishes the default input
and output base directories.

Laboratory defaults:

    Input:  /home/groups/ravnica/fastq/
    Output: /home/groups/ravnica/demultiplex/

For a standard run, the top-level run name determines
both the input and output subdirectories.

The optional input.run_name field permits a different
input run name, particularly when reprocessing an
existing sequencing run.

Explicit input.directory and output.directory fields
override automatic directory naming.

Relative directory overrides are interpreted relative
to their corresponding global base directories.

Absolute directory overrides are used directly.

input.run_name and input.directory are mutually exclusive.

Resolved configurations contain absolute directory paths.

Configuration inspection does not create directories or
require sequencing files to exist.

Input preflight verifies physical input availability.

Run initialization creates output directories and
enforces the configured overwrite policy.


## Automatic input discovery

The --discover-input command operates on a merged run
configuration without resolving barcode whitelists.

The input manifest contains:

- Resolved absolute input and output paths.
- Platform and physical input format.
- Required logical sequencing streams.
- Deterministically ordered input groups.
- Individual input file sizes.
- Excluded files and exclusion reasons.
- The discovery settings used to construct the manifest.

Illumina FASTQ discovery uses configured stream patterns
and a configurable filename prefix.

Files are grouped by their relative parent directory and
filename identity after replacing the stream identifier.

Lane and chunk numbers are extracted automatically when
present. Lane ordering is numeric.

Missing required streams and duplicate stream files
are fatal discovery errors.

Ultima discovery traverses the input directory recursively
when enabled.

Configured exclusion patterns are applied to filenames
and paths relative to the input directory.

Each included CRAM is represented as an individual input
group. Multiple files may belong to the same PCR barcode.

PCR barcode identity is established from actual alignment
metadata during input preflight and record processing.

Discovery validates physical file availability and
readability but does not decode sequencing records.

Discovery does not create the output directory.

The manifest reports execution_ready=false until further
configuration and physical input checks are completed.


## Physical input preflight

The --preflight-input command discovers and samples
physical sequencing input groups independently of
barcode whitelist resolution.

The default sample is 1,000 bundles per input group.

The worker count controls concurrent group inspection.

Alignment decoding uses one reader thread per worker
during physical preflight.

Results are retained in deterministic manifest order.

Alignment preflight records declared header RG identities,
observed record RG identities, quality availability,
read lengths, alignment flags and empty inputs.

Header and observed RG consistency are evaluated when
required by the configured metadata extraction policy.

Header consistency does not establish that a read group
belongs to the intended biological experiment.

FASTQ preflight checks synchronized read identities and
record validity over the sampled prefix.

Valid empty files are reported separately from decoding
or synchronization failures.

Preflight does not create output directories or modify
sequencing inputs.

Sampled physical input preflight does not establish
whole-file integrity or execution readiness.

The manifest reader iterates through ordered input groups,
opening one group at a time and preserving both global
and group-specific bundle ordinals.


### Empirical Ultima input validation

Physical preflight of wafer 451697 from CRO-1536
identified 1,865 candidate CRAM files totaling 2.463 TB.

Across 1,806,286 sampled records, all observed records
contained RG metadata. No file contained multiple
observed RG identities.

One file, with RG identity TT, contained mapped
alignment records, including supplementary records.

All 1,000 sampled TT records were mapped.
After excluding 235 supplementary records, the remaining
765 eligible records were mapped primary records.

All other files passed sampled alignment validation.

The sciMET_ultima_UG100 mode excludes TT-TT CRAM files
through a mode-specific, overridable discovery pattern.

The strict requirement for eligible unaligned records
is retained.

Among the sampled records, 76 contained empty sequences
and 76 lacked qualities, distributed across 72 files.

Empty sequence records should be accounted for as failed
reads during demultiplexing rather than terminating
an otherwise valid run.

Secondary and supplementary filtering precedes
validation of eligible alignment records.

Raw input statistics and eligible-record statistics
are retained separately.


## Sequencing output writers

OutputRecord is independent of the physical input format
and contains a processed read name, sequence, numeric
Phred qualities, mate identity, optional read group and
configurable string-valued alignment auxiliary tags.

The initial FASTQ writer supports plain and gzip output
with buffered writes and configurable compression.

Missing FASTQ qualities are rejected by default.
Explicit quality substitution is supported by the
writer API but must not occur silently.

The alignment writer supports unaligned BAM and
reference-free CRAM through HTSlib.

All alignment read groups must be declared in the header.

Auxiliary barcode and metadata tags are configurable.
RG is handled separately from general string tags.

Unaligned single-end records use flag 4.

Unaligned paired-end records use flags 77 and 141.

Paired alignment records share a read name.

The writers preserve sequence and quality orientation
as provided by the upstream processing engine.

Successful explicit writer closure is required before
output publication.

Existing output files are rejected.

Production output management will use private staging
paths and atomic publication.

Output writer regression tests verify sequence, name,
quality, RG, auxiliary tags and alignment flags through
BAM and CRAM round trips.

The development output benchmark compares format size
and encoding throughput independently of input decoding.

