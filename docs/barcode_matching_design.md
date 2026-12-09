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

