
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

