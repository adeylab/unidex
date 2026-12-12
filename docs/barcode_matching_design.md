# UniDex barcode recognition design

## Matching representation

The barcode matcher consumes resolved matching sequences
from the index registry.

Canonical sequence orientation and source identifiers
remain associated with resolved registry entries.

The matcher preserves registry entry ordering and returns
a numeric index into that population.

The matcher is immutable after construction.

## Packed nucleotide representation

A, C, G and T are encoded as 00, 01, 10 and 11.

A 64-bit integer stores up to 32 nucleotides.

Sequence length is retained as part of the key.

Packed Hamming distance uses XOR, bit collapse and
population count.

Sequences that cannot be packed use a string-based
fallback.

## Matching outcomes

Exact: distance zero, unique reference.

Corrected: uniquely lowest nonzero permitted distance.

Ambiguous: multiple references share the lowest
permitted distance.

Unmatched: no reference satisfies the configured radius.

InvalidObservation: empty sequence or unsupported
nucleotide characters.

Candidate counts describe only candidates at the lowest
observed distance.

Ambiguous matches do not return an assigned barcode ID.

## Baseline matcher

The baseline implementation uses packed hash lookup
for exact matches.

Nonexact observations use direct candidate evaluation.

Hamming matching uses packed bit operations when
possible.

Edit matching uses bounded banded Levenshtein distance.

N is handled as a literal character in this baseline,
not as an automatic match to every nucleotide.

## Planned optimization

Sparse precomputed correction neighborhoods.

Dense direct-address correction tables.

Optional bit-vector edit-distance fallback.

Adaptive matching backend selection.

Explicit ambiguous-base handling policies.

Empirical error recovery and misassignment benchmarking.

Joint adapter and barcode boundary inference.


## Precomputed correction backends

Correction neighborhoods are generated directly using
packed nucleotide representations.

Breadth-first expansion ensures that every distinct
observation appears once per reference barcode at its
minimum distance.

The initial implementation supports radius zero through
two for exact, Hamming and Levenshtein edit matching.

Sparse lookup stores packed observation keys in a hash
table.

Dense lookup stores entries in separate direct-address
arrays for each supported observation length.

Both backends use the same eight-byte lookup value,
containing the barcode index, candidate count and
minimum distance.

A closer candidate replaces a more distant candidate.

Equally close distinct candidates increase the ambiguity
count.

Lookup generation order does not determine assignment.

Empty observations remain invalid.

Nonpackable observations use the direct matcher to
preserve consistent N and invalid-character behavior.

Dense allocations are checked against a configurable
memory limit before allocation.

Precomputed reference sequences must contain only
ACGT and must fit within the packed representation.

Unsupported precomputation configurations are rejected
by the explicit backend constructor. Automatic backend
selection and fallback will be implemented separately.

Correctness validation includes exhaustive short-sequence
comparisons against the direct matcher and comparison of
real registry neighborhood counts against an independent
Python implementation.


## Future feature: optional selected-whitelist assessment

TODO: Implement a user-invoked index assessment command.

The index registry is a live resource. New index sets
can be added without rebuilding UniDex.

The assessment utility should operate on explicitly
selected index sets, well subsets, and orientations,
or on each barcode role in a resolved run configuration.

It should evaluate:

- Pairwise Hamming and Levenshtein distances.
- Correction neighborhood ambiguity.
- Exact barcode shadowing.
- Simulated source recovery and misassignment.
- Candidate maximum correction distances.
- Advisory recommendations for matching policies.

Assessment must be optional and separate from routine
demultiplexing. It must not automatically combine
unrelated barcode families or orientations.

Recommendations must not modify run configuration
without explicit user action.

Reuse the development analysis utilities and validated
matching engine where appropriate.

Defer implementation until core demultiplexing and
production validation are complete.

