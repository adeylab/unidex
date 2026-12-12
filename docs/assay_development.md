# Assay development

UniDex's molecular engine is independent of named assay modes. A mode defines the expected molecular organization, how barcodes and adapters are recognized, which components constitute retained reads and how those reads are named. Most new assays should require configuration and registry changes, not new C++ code.

## Registry

Inspect sets with:

```bash
unidex --list-indexes
unidex --index-info tn5_scale_plate1
unidex --index-info tn5_scale_plate1 --index-ids A01 B01 --json
```

Register canonical sequences in a named tab-delimited file in `indexes/`. Use `id` and `sequence` headers; additional metadata columns are retained. Plate well identifiers such as A01–H12 support Excel plate grids. IDs need to be unique within a set; use the set name to disambiguate repeated well identifiers across plates. Identical sequence handling and conflicting identifiers are checked by the registry. Do not create platform-specific duplicate files merely to reverse-complement sequences; set the mode-specific orientation instead. Use the explicit custom-path mechanism for nonstandard sets.

The canonical SCALE sets contain 8 bp sequences; s3 sets contain distinct 10 bp sequences. The old `tn5_ult_plate1` was removed because its 96 sequences were exactly the reverse complements of SCALE plate 1 at corresponding wells. Update historical references carefully when reproducing old runs.

## Define the mode

Copy a relevant mode from `modes/`, change its name and describe the assay and sequencing platform. Read the installed mode and common schemas. A mode generally defines:

1. Logical input streams, format, layout and platform.
2. Barcode roles, sequence or metadata source, active and compatible indexes, orientation and matching tolerances.
3. Adapter sequences in sequencing orientation and matching constraints.
4. Ordered read structures with barcode, adapter, insert, discard and other supported components.
5. Required barcode assignments and ambiguity policy.
6. Output read reconstruction and insert trimming.
7. Read-name format, optional alignment tags, and assay-specific output defaults.

Do not copy matching thresholds blindly. Choose the distance metric appropriate to the physical sequence errors. Specify `reverse_complement` deliberately. Barcode length is inferred from the active sequences, not the set name. Compatible sets are not automatically active unless listed in `indexes`. Include only supported families in active defaults.

### Joint parsing

Adjacent variable-boundary components can share a `joint_group`. The parser can evaluate barcode and adapter recognition together rather than blindly removing a fixed-length sequence. Example fragment for an inline Tn5 barcode followed by a mosaic end:

```json
"R2": [
  {"type":"barcode","id":"index3","joint_group":"Tn5_structure"},
  {"type":"adapter","id":"mosaic_end","required":true,"joint_group":"Tn5_structure"},
  {"type":"insert","id":"insert_R2","length":"remaining"}
]
```

The corresponding `barcodes`, `adapters` and `output_reads` definitions must exist. For Ultima sciMET, proximal recognition covers prefix, LIG, internal adapter, TN5 and mosaic end; the retained insert can end at a recognized distal adapter or read end. PCR identity is derived from RG metadata and checked against the manifest. This is different from extracting a PCR sequence barcode.

### Output design

Choose a read-name representation consistent with downstream cell barcode recovery. In the validated Ultima configuration, names encode PCR–LIG–TN5 and a counter; unaligned alignment outputs carry RG, ba and bb tags. Paired Illumina reads must retain synchronized names. Define output filenames with generic `{partition}` and, for paired FASTQ, `{read}` placeholders so user overrides cannot produce collisions. Do not assume a new barcode family has identical output boundary behavior.

## Compile and inspect

Create a small run JSON for the new mode and populate active barcode selections. These commands do not require full sequencing execution:

```bash
python -m json.tool modes/my_mode.json >/dev/null
unidex --mode-info my_mode
unidex --run-config my_run.json --resolve-config --include-index-sequences > my_run.resolved.json
unidex --run-config my_run.json --compile-mode
unidex --run-config my_run.json --show-architecture > my_run.architecture.json
```

Check effective barcode sequences, lengths, orientations, molecular order, output names, adapter constraints and assignment requirements. Compilation or synthetic testing cannot establish that an actual sequencing library has the specified architecture.

## Qualify the mode

```bash
unidex --qualify-mode my_mode --qualification-output qualification/my_mode
```

Qualification assesses barcode populations, separation, correction ambiguity and simulated error behavior. Use `--qualification-samples N` to control simulation counts. Review the recommended parameters and synthetic diagnostics rather than automatically applying recommendations. Validate mode and registry fingerprints before adopting parameter changes; keep the original configuration and repeat relevant checks. A change to compatible sets warrants updated qualification even if the engine is unchanged.

Inspect representative raw reads to confirm barcode family and orientation, then perform discovery, preflight and a limited real-data pilot with a separate output directory. Compare retained read lengths, read names, exact/corrected barcode counts, rejection categories and output integrity. Include both positive and negative cases when qualifying a new architecture. Full empirical validation requires representative data.

## Documentation and maintenance

Record the intended library preparation, platform, barcode sets and orientations, read architecture, chosen tolerances, qualification evidence and limitations. Preserve the exact run configuration and resolved whitelist used for a reference experiment. Regenerate workbooks after changing mode or index files. Update mode comments to match defaults (rather than stating that a run must supply sets when defaults are populated).

## Pre-execution inspection and validation

See the [Pre-execution Inspection and Validation guide](pre_execution.md) for configuration inspection, synthetic molecular testing, physical input preflight, limited execution and recommended validation workflows.
