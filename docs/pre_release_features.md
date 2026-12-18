# P12 pre-release features (historical qualification record)

For routine RC3 usage, see [configuration](configuration.md), [live progress](live_progress.md) and [release notes](releases/2.0.0-rc3.md).

P12 extends the qualified P11 performance integration checkpoint without changing the accepted optimization objectives.

- **F01:** Complete End Adapter and terminal partial-prefix recognition, subject to configured overlap and error tolerance. Platform-independent; qualified during P09 and preserved in P12.
- **F02:** `output.retain_input_tags` accepts `"none"` (default), `"all"`, or a list such as `["RG", "RX", "NM"]`. Empty list means none. Applies to BAM/CRAM input and output; original auxiliary tag types and values are preserved, not recomputed after trimming. Generated tags take precedence. Mandatory alignment fields and FLAG are not controlled by this setting. Selective retention had negligible measured cost; retaining all tags reduced throughput by about 32% and increased output size by 119–130% in the tested data.
- **F03:** `sciMETv3_Illumina` trims 20 bases after the relevant barcode rather than requiring mosaic-end recognition.
- **F04:** Additional index sets and mode variants deferred to a later update.
- **F05:** `input.ultima.use_pcr_barcodes: false` disables vendor PCR barcode discovery and validation, and excludes PCR-derived components from assignments and read names. Default true. Generic CRAM filenames supported. PCR-dependent partitioning and tiers are incompatible. File identity is not substituted for PCR identity; remaining barcode combinations can merge across files.
- **F06:** Native live progress reporting enabled by default at 60-second intervals. Set `progress.enabled` or `progress.interval_seconds` to override. Monitor with `unidex --progress OUTPUT_DIRECTORY`, optionally `--watch --interval 10`. Live sidecar is `OUTPUT_DIRECTORY.progress.json`; completed output also includes `_unidex_progress.json`. Calibration reads are excluded. Percent and ETA are available only where a suitable total is available. Snapshots may pause during blocking operations or remain stale after external termination. See [live_progress.md](live_progress.md).

## Unordered execution semantics

With `preserve_read_order: false`, generated numeric counter associations with individual reads and output order are not guaranteed reproducible across independent executions. P12D04 demonstrated identical barcode-associated paired molecular content, sequences, qualities, cell counts and molecular outcomes, with unique names and matching mates across P11 and P12. Numeric counters are not stable molecular identifiers across unordered runs.
