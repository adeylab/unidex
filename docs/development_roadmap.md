# UniDex development roadmap

## Phase 1: Repository and build infrastructure

- Independent C++ development checkout
- Dedicated dependency environment
- CMake build system
- Automated tests
- Versioned Environment Modules deployment

## Phase 2: Configuration system

- Global unidex.json
- Individual mode JSON files
- Run-specific JSON files
- Recursive configuration overrides
- Legacy mode configuration importer
- Standard named index registry
- One-column sequence or two-column ID/sequence index files
- Barcode length inference from index sets
- Explicit errors for missing index sets
- Warnings for deprecated legacy flags
- Configuration validation and provenance

## Phase 3: Input and output

- FASTQ, BAM, and CRAM
- Illumina and Ultima discovery
- Explicit file lists and manifests
- Input synchronization and validation
- Native compression
- Atomic file publication

## Phase 4: Barcode recognition

- Exact matching
- Hamming distance
- Edit distance
- Variable barcode lengths
- Reverse complement support
- Deterministic ambiguity rejection
- Metadata-derived barcode identities

## Phase 5: Read architecture

- Fixed-position and sequence-anchored extraction
- Joint adapter/barcode boundary recognition
- Alternative adapter sequences
- UMI and metadata extraction
- Read reconstruction
- Adapter trimming
- Quality and length filtering

## Phase 6: Assignment and outputs

- Multiple-mode assignment
- Exact sample annotations
- Barcode-based output partitioning
- Legacy-compatible and custom read identifiers
- BAM/CRAM RG, ba, and bb tags

## Phase 7: Parallelization and optimization

- Total thread budget
- Input, processing, and output workers
- Bounded record queues
- Memory limits
- Performance benchmarking

## Phase 8: QC and reporting

Collect QC during processing without rereading sequencing data.

Generate:

- Machine-readable QC JSON
- Text report
- Resolved configuration
- High-resolution PNG dashboard
- PDF dashboard

Dashboard contents:

- Automatically generated read architecture schematic
- Run and mode parameters
- Input and retained read counts
- Assignment and filtering statistics
- Barcode correction and ambiguity statistics
- Barcode representation
- Adapter matching and contamination statistics
- Read length distributions
- Sample representation
- Barcode-combination read-depth distributions
- Computational performance and output storage

Support automatic Slack delivery of the completion dashboard.

## Phase 9: Validation

- Synthetic ground-truth datasets
- Legacy Perl output comparisons
- Historical Illumina datasets
- Frozen Ultima pilot benchmarks
- Large-scale Ultima production benchmarking
- Explain differences resulting from corrected legacy bugs

## Phase 10: Release

- User documentation
- Standard mode and index migration
- Stable versioned release
- Laboratory deployment

## Deprecated features

The following features will not be implemented in the initial
C++ release:

- ASCII barcode compression
- Read-count-based output batching
- Wildcard sample annotation

Deprecated legacy configuration flags must generate explicit
warnings rather than silently altering behavior.
