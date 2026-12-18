# Bit-parallel adapter matching optimization

Assay: sciMET_ultima_UG100
Input: Ultima wafer 451697, PCR Z0018
Physical reads: 100,000

## Performance

| Metric | Scalar | Bit-parallel |
|---|---:|---:|
| Assay seconds | 27.0926 | 6.5741 |
| Processing seconds | 28.5802 | 8.0313 |
| Physical reads/sec | 3498.92 | 12451.33 |

Assay acceleration: 4.121x
Overall acceleration: 3.559x
Assay-only optimized throughput: 15,211 reads/sec

## Correctness

Assigned reads: 82,352

All aggregate statistics were identical.

Individual reads compared: 100,000
Individual read mismatches: 0

Candidate extension counts and active-state distributions
were identical.

The decoded 10,000-read CRAM output fingerprint was
identical to the original validated output:

1933435c8fcb91f641c0abf22e5ccf989580a363dbe5824efe1426cd4220a2f8

## Implementation

Full-reference adapter edit distances are calculated
using an incremental 64-bit Myers-style distance kernel.

All permissible observed endpoints are evaluated.

The scalar reference implementation is retained.

Scalar fallback remains for terminal partial alignments,
long references, Hamming matching and exact matching.

Reference bit masks are currently generated at each
alignment start.

No matching thresholds or assignment policies changed.
