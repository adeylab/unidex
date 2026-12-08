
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

