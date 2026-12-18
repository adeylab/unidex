# Generic output assembly benchmark

Assay: sciMET_ultima_UG100
Input: Ultima wafer 451697, PCR group Z0018
Physical reads: 1,000,000

## Output results

Assigned: 824,944
Written: 824,944
Retained bases: 112,627,455
Unique barcode combinations: 22,357
CRAM output size: 56.330 MB

All aggregate comparisons passed.

## Performance

| Metric | Original | Generic |
|---|---:|---:|
| Assay seconds | 30.0548 | 30.1205 |
| Reading seconds | 4.8248 | 4.8579 |
| Writing seconds | 3.1648 | 3.3981 |
| Total seconds | 39.5776 | 42.9768 |
| Physical reads/sec | 25266.79 | 23268.34 |

Generic assembly seconds: 3.9958
Assembly microseconds per assigned read: 4.844
Assembly fraction of total runtime: 9.298%

Generic/original total runtime: 1.0859

The original implementation did not separately
instrument hardcoded output assembly.

## Development decision

The additional overhead is acceptable given the
configuration flexibility of the generic assembler.

Further assembly optimization is deferred until
production parallel-pipeline profiling.

## Remaining work

Physical partition management, annotation-based
output, UMI tags, arbitrary input tags and
general naming collision validation remain pending.
