# UniDex

High-performance universal sequencing demultiplexer developed
by the Adey Lab.

## Development status

UniDex 2.0 is currently under development.

The original Perl implementation remains available in the
`legacy/` directory and through the existing Perl modules.

The new C++ implementation is not yet ready for production
demultiplexing.

## Design objectives

- Configuration-driven sequencing library architectures
- Global, mode-specific, and run-specific JSON configurations
- Backward compatibility with supported legacy mode definitions
- FASTQ, BAM, and CRAM input and output
- Illumina and Ultima sequencing support
- Repository-maintained standard barcode index sets
- Hamming and edit-distance barcode correction
- Variable-length barcode support
- Sequence-anchored adapter and barcode recognition
- Configurable sequence extraction and trimming
- Multithreaded processing and native compression
- Sample annotation and flexible output partitioning
- Detailed QC reports and visual run dashboards
- Slack notifications and dashboard delivery

## Build

Create the development environment from `environment.yml`.

Then run:

    bash scripts/build.sh

## Development module

    module load unidex/cpp-dev

## Current commands

    unidex --help
    unidex --version
    unidex --build-info

## Legacy versions

    module load unidex/perl

or:

    module load unidex/perl-0.2

## Development

The C++ rewrite is maintained in the development/cpp-rewrite
branch.
