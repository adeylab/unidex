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


## Strict architecture enforcement

The prescribed molecular architecture is a hard
constraint rather than a scoring preference.

Every required component must be present in its
configured order.

Adjacent components are contiguous unless explicitly
permitted otherwise by the resolved configuration.

No required component can be skipped.

No matching threshold can be relaxed to rescue a read.

A valid match to one component cannot compensate for
an invalid match to another.

Joint inference resolves uncertainty in observed
component boundaries caused by sequencing errors.

It does not infer alternative unconfigured molecular
architectures.

## Initial architecture scoring

Each barcode or adapter contributes its configured
matching distance to the total architecture score.

Fixed-length UMIs, discarded components and genomic
inserts do not contribute an alignment error score.

Only complete valid architectures participate in
minimum-score selection.

## Dynamic programming

The parser advances through one prescribed component
at each layer.

Candidate states are keyed by observed sequence
position.

Among prefixes reaching the same position at the same
layer, higher-scoring prefixes are dominated and may
be discarded.

Equal-score prefixes retain meaningful ambiguity
information.

This optimization is valid because subsequent
component matching is independent of previously
assigned barcode identities.

If future assays introduce barcode-pair constraints
or conditional components, the dynamic programming
state must be extended accordingly.

## Biological output equivalence

Different alignment paths do not necessarily imply
different demultiplexed molecules.

Corrected barcode identity is always considered.

By default, UMI sequence and genomic insert interval
are considered.

Equivalent adapter variants and internal discarded
boundaries do not cause rejection when output is
unchanged.

Components can additionally require observed sequence
or observed interval equivalence.

The future configuration compiler must derive these
requirements from configured read names, output
sequences, qualities, auxiliary tags and annotations.

Equally optimal distinct barcode identities produce
barcode ambiguity.

Equally optimal distinct extracted outputs produce
boundary ambiguity.

A locally ambiguous barcode remains eligible for
architecture scoring. It must not be discarded merely
to favor a higher-scoring unique interpretation.

Rejected parses do not expose assigned components.

## Complexity safeguards

No heuristic beam-width truncation is used.

The initial candidate extension limit produces an
explicit complexity-limit rejection.

This limit counts valid component candidate extensions.
It is not a strict bound on all underlying matching work.

## Initial implementation scope

Required anchored structural adapters.

Fixed-length or variable-length barcode observations.

Fixed-length UMI and discard components.

Terminal remaining-read genomic inserts.

Optional complete read consumption enforcement.

Minimum raw insert length enforcement.

Terminal partial adapters, optional components,
configured search windows, metadata extraction and
distal trimming are implemented separately.


## Insert extraction and trimming

The trimming engine operates on zero-based, half-open
intervals in the original physical sequencing read.

Sequence and quality coordinates remain synchronized.

The initial operation order is:

1. Optional distal adapter recognition.
2. Residual 5-prime adapter cleanup.
3. Residual 3-prime adapter cleanup.
4. Internal adapter cleanup.
5. Fixed-base trimming.
6. Optional terminal quality trimming.
7. Final retained length validation.

Absence of an optional distal adapter does not fail
the read.

Distal adapter candidates are evaluated within the
first overlapping candidate region.

Minimum matching distance is preferred, followed by
greater reference overlap.

Distinct equally supported distal adapter start
positions produce an explicit ambiguity rejection.

Residual adapters are evaluated only at the configured
terminus and removed for a bounded number of rounds.

Distinct equally supported residual removal lengths
produce an explicit ambiguity rejection.

Internal adapter cleanup supports the explicit
truncate_at_first_match policy.

Quality trimming moves configured termini inward
until the terminal window reaches the configured
mean numeric Phred threshold.

Missing qualities remain missing when quality trimming
is disabled.

Missing qualities cause rejection when quality trimming
is enabled.

Fixed trimming cannot produce an inverted interval.

The final retained sequence must satisfy minimum and
maximum length requirements.

Maximum length rejection and 3-prime truncation are
supported by the internal trimming interface.

Every effective trimming operation records the before
and after coordinates and, where applicable, matching
distance.

These events will support streaming QC aggregation.

The initial implementation prioritizes correctness.
Adapter scanning and diagnostic allocation overhead
will be evaluated during real-data profiling.

