# UniDex executable read architecture

## Design objective

Interpret physical sequencing reads using the resolved
assay configuration.

No assay-specific barcode or adapter sequences should
be hard-coded into the read parsing engine.

The same engine should support genomic reads, index
reads, inline barcodes, UMIs, adapters, fixed-length
discarded components and alignment metadata.

## Coordinates

Observed read coordinates are zero-based and half-open.

Sequence and quality extraction use identical intervals.

Reference component lengths and observed component
lengths are represented separately.

## Barcode recognition

Each barcode role owns an independent resolved matcher.

Only the explicitly selected index sets and well subsets
participate in matching.

Index registry additions do not require recompilation.

## Adapter recognition

Adapter matching supports exact, Hamming and bounded
Levenshtein edit distances.

Anchored matching enumerates candidates beginning at
one specified read coordinate.

Windowed matching enumerates candidates over a range
of possible starting coordinates.

All acceptable candidate endpoints and reference
variants are retained for subsequent architecture
inference.

Minimum overlap refers to reference bases included
in the alignment.

Terminal partial adapter matching is explicit and is
intended primarily for distal adapter trimming.

Partial reference alignment is allowed only when the
observed alignment consumes the remainder of the read.

## Joint architecture inference

Adjacent components in a configured joint group should
be evaluated together.

Locally optimal adapter or barcode matches should not
automatically eliminate alternative physical boundaries.

Candidate architectures must be evaluated for component
compatibility, cumulative alignment error, required
barcode identities and valid insert boundaries.

Different alignment paths producing the same barcode
identities and physical boundaries should not be counted
as distinct assignments.

Equivalent adapter variants alone should not create
biological barcode ambiguity.

Distinct equally optimal barcode assignments or insert
boundaries should be classified as ambiguous according
to the resolved mode policy.

The scoring and ambiguity-resolution implementation
will be established in the next development stage.

