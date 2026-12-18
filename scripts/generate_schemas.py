#!/usr/bin/env python3

"""Generate the UniDex configuration schemas.

These schemas validate configuration structure. Cross-field and
filesystem-dependent validation is performed by the configuration resolver.
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "schemas"
OUT.mkdir(exist_ok=True)

DRAFT = "https://json-schema.org/draft/2020-12/schema"
BASE = "https://unidex.local/schemas/"

DEFS = {}


# ============================================================
# Schema construction helpers
# ============================================================

def string():
    return {"type": "string", "minLength": 1}


def boolean():
    return {"type": "boolean"}


def integer(minimum=0, maximum=None):
    s = {"type": "integer", "minimum": minimum}
    if maximum is not None:
        s["maximum"] = maximum
    return s


def number(minimum=0, maximum=None):
    s = {"type": "number", "minimum": minimum}
    if maximum is not None:
        s["maximum"] = maximum
    return s


def enum(*values):
    return {"enum": list(values)}


def nullable(schema):
    return {"anyOf": [schema, {"type": "null"}]}


def array(items, minimum=None, unique=False):
    s = {
        "type": "array",
        "items": items
    }

    if minimum is not None:
        s["minItems"] = minimum

    if unique:
        s["uniqueItems"] = True

    return s


def obj(properties, required=()):
    s = {
        "type": "object",
        "properties": properties,
        "patternProperties": {
            "^_comment": {}
        },
        "additionalProperties": False
    }

    if required:
        s["required"] = list(required)

    return s


def mapping(values, key_pattern=None):
    return {
        "type": "object",
        "patternProperties": {
            "^_comment": {},
            key_pattern or r"^(?!_comment)[A-Za-z0-9_.-]+$": values
        },
        "additionalProperties": False
    }


def ref(name):
    return {
        "$ref": BASE + "common.schema.json#/$defs/" + name
    }


def define(name, schema):
    DEFS[name] = schema
    return ref(name)


S = string()
B = boolean()
I = integer()
P = integer(1)
N = number()
F = number(0, 1)

NS = nullable(S)
NI = nullable(I)
NP = nullable(P)
NN = nullable(N)

STRINGS = array(S)
UNIQUE_STRINGS = array(S, unique=True)

STREAM = enum("R1", "I1", "I2", "R2")
ENDS = array(enum("5prime", "3prime"), minimum=1, unique=True)

NUCLEOTIDE_SEQUENCE = {
    "type": "string",
    "pattern": "^[ACGTNacgtn]+$"
}

SEQUENCES = array(
    NUCLEOTIDE_SEQUENCE,
    minimum=1,
    unique=True
)

REPRESENTATION = enum(
    "sequence",
    "canonical_sequence",
    "observed_sequence",
    "id",
    "qualified_id"
)


# ============================================================
# Installation paths
# ============================================================

define("paths", obj({
    "input": S,
    "output": S,
    "modes": S,
    "indexes": S,
    "reporting": S,
    "temporary": NS,
    "legacy_modes": NS
}))


# ============================================================
# Input and discovery
# ============================================================

define("illumina_discovery", obj({
    "recursive": B,
    "file_prefix": S,
    "patterns": obj({
        "R1": S,
        "I1": S,
        "I2": S,
        "R2": S
    }),
    "lane_detection": enum("auto"),
    "lane_order": enum("ascending", "descending")
}))

define("generic_discovery", obj({
    "recursive": B,
    "patterns": STRINGS,
    "exclude_patterns": STRINGS
}))

define("discovery", obj({
    "illumina": ref("illumina_discovery"),
    "ultima": ref("generic_discovery"),
    "generic": ref("generic_discovery")
}))

define("input_validation", obj({
    "check_read_names": B,
    "check_sequence_quality_lengths": B,
    "check_stream_synchronization": B,
    "on_invalid_record": enum("error", "skip"),
    "on_unsynchronized_reads": enum("error")
}))

define("wait_for_input", obj({
    "enabled": B,
    "poll_interval_seconds": P,
    "stable_interval_seconds": P,
    "timeout_hours": number(0),
    "completion_marker": NS
}))

define("alignment_input", obj({
    "reference": NS,
    "require_unaligned": B,
    "include_secondary": B,
    "include_supplementary": B
}))

define("stream_source", obj({
    "source": enum(
        "alignment_sequence",
        "alignment_tag",
        "alignment_read1",
        "alignment_read2",
        "fastq"
    ),
    "tag": S
}))

define("input_streams", obj({
    name: {
        "anyOf": [
            S,
            array(S, minimum=1),
            ref("stream_source")
        ]
    }
    for name in ("R1", "I1", "I2", "R2")
}))

define("ultima_pcr_selection", obj({
    "indexes": array(
        ref("index_selection"),
        minimum=1,
        unique=True
    )
}, required=("indexes",)))

define("ultima_input", obj({
    "use_pcr_barcodes": B,
    "prefix": S,
    "minimum_reads": I,
    "identifier_column": S,
    "compatible_indexes": array(S, minimum=1, unique=True),
    "pcr_selection": nullable(
        ref("ultima_pcr_selection")
    )
}))

define("input", obj({
    "run_name": S,
    "platform": enum("auto", "illumina", "ultima", "generic"),
    "format": enum("auto", "fastq", "bam", "cram"),
    "layout": enum("single_end", "paired_end"),
    "required_streams": array(
        STREAM,
        minimum=1,
        unique=True
    ),
    "reverse_complement_streams": array(
        STREAM,
        unique=True
    ),
    "directory": NS,
    "files": nullable(array(S, minimum=1)),
    "manifest": NS,
    "streams": ref("input_streams"),
    "alignment": ref("alignment_input"),
    "discovery": ref("discovery"),
    "ultima": ref("ultima_input"),
    "manifest": nullable(S),
    "validation": ref("input_validation"),
    "wait_for_input": ref("wait_for_input")
}))


# ============================================================
# Processing and resources
# ============================================================

define("processing", obj({
    "threads": P,
    "input_threads": NP,
    "processing_threads": NP,
    "output_threads": NP,
    "batch_size": P,
    "queue_batches": NP,
    "max_memory_gb": nullable(number(0.001)),
    "max_reads": I,
    "preserve_read_order": B,
    "mode_assignment": enum("all", "first", "unique")
}))


# ============================================================
# Index registry
# ============================================================

define("index_registry", obj({
    "columns": obj({
        "id": S,
        "sequence": S
    }),
    "extensions": array(S, minimum=1, unique=True),
    "allow_custom_paths": B,
    "allow_multiple_sets": B,
    "deduplicate_identical_entries": B,
    "on_conflicting_id": enum("error"),
    "on_missing_set": enum("error")
}))


# ============================================================
# Barcode definitions
# ============================================================

define("barcode_matching", obj({
    "distance_metric": enum("exact", "hamming", "edit"),
    "max_distance": I,
    "max_insertions": NI,
    "max_deletions": NI,
    "max_substitutions": NI,
    "ambiguous_assignment": enum("reject")
}))

define("barcode_defaults", obj({
    "distance_metric": enum("exact", "hamming", "edit"),
    "max_distance": I,
    "max_insertions": NI,
    "max_deletions": NI,
    "max_substitutions": NI,
    "ambiguous_assignment": enum("reject"),
    "reverse_complement": B,
    "output_representation": REPRESENTATION
}))

define("barcode_source", obj({
    "type": enum(
        "sequence",
        "alignment_tag",
        "read_name",
        "filename",
        "constant",
        "manifest"
    ),
    "tag": S,
    "field": S,
    "pattern": S,
    "capture_group": I,
    "value": S,
    "validate_against_manifest": B
}))

define("inline_barcode_sequences", {
    "anyOf": [
        array(NUCLEOTIDE_SEQUENCE, unique=True),
        mapping(NUCLEOTIDE_SEQUENCE),
        {"type": "null"}
    ]
})

define("index_selection", {
    "anyOf": [
        S,
        obj({
            "name": S,
            "ids": array(S, minimum=1, unique=True)
        }, required=("name",))
    ]
})

define("barcode", obj({
    "source": ref("barcode_source"),

    "compatible_indexes": array(
        ref("index_selection"),
        unique=True
    ),

    "indexes": array(
        ref("index_selection"),
        unique=True
    ),
    "sequences": ref("inline_barcode_sequences"),
    "matching": ref("barcode_matching"),
    "reverse_complement": B,
    "output_representation": REPRESENTATION
}))

define("barcodes", mapping(ref("barcode")))


# ============================================================
# Adapter definitions
# ============================================================

define("adapter_matching", obj({
    "distance_metric": enum("exact", "hamming", "edit"),
    "max_distance": I,
    "minimum_overlap": P,
    "max_insertions": NI,
    "max_deletions": NI,
    "max_substitutions": NI,
    "ambiguous_boundary": enum("reject")
}))

define("adapter_defaults", ref("adapter_matching"))

define("adapter", obj({
    "sequences": SEQUENCES,
    "matching": ref("adapter_matching")
}))

define("adapters", mapping(ref("adapter")))


# ============================================================
# Read structure
# ============================================================

define("component_search", obj({
    "method": enum("anchored", "window"),
    "position": {
        "anyOf": [
            I,
            enum("start", "next")
        ]
    },
    "max_offset": I,
    "start": I,
    "end": I,
    "match_selection": enum(
        "best_unique",
        "first_valid"
    )
}))

define("insert_end", obj({
    "method": enum(
        "read_end",
        "adapter_or_read_end",
        "adapter"
    ),
    "adapter": S,
    "match_selection": enum(
        "first_valid",
        "best_unique"
    ),
    "minimum_insert_length": I
}))

POSITION = {
    "anyOf": [
        I,
        enum("start", "next")
    ]
}

COMMON_COMPONENT = {
    "id": S,
    "position": POSITION,
    "search": ref("component_search")
}

COMPONENT_DEFS = {
    "barcode": obj({
        **COMMON_COMPONENT,
        "type": {"const": "barcode"},
        "joint_group": S,
        "length": P,
        "minimum_length": P,
        "maximum_length": P
    }, required=("type", "id")),

    "adapter": obj({
        **COMMON_COMPONENT,
        "type": {"const": "adapter"},
        "required": B,
        "joint_group": S
    }, required=("type", "id")),

    "insert": obj({
        **COMMON_COMPONENT,
        "type": {"const": "insert"},
        "length": {
            "anyOf": [
                P,
                {"const": "remaining"}
            ]
        },
        "end": ref("insert_end")
    }, required=("type", "id")),

    "discard": obj({
        **COMMON_COMPONENT,
        "type": {"const": "discard"},
        "length": P
    }, required=("type", "length")),

    "umi": obj({
        **COMMON_COMPONENT,
        "type": {"const": "umi"},
        "length": P,
        "maximum_ambiguous_bases": I,
        "minimum_base_quality": I
    }, required=("type", "id", "length")),

    "metadata": obj({
        **COMMON_COMPONENT,
        "type": {"const": "metadata"},
        "length": P,
        "maximum_ambiguous_bases": I,
        "minimum_base_quality": I
    }, required=("type", "id", "length"))
}

for name, schema in COMPONENT_DEFS.items():
    define("component_" + name, schema)

define("read_component", {
    "oneOf": [
        ref("component_" + name)
        for name in COMPONENT_DEFS
    ]
})

define("read_structure", obj({
    name: array(
        ref("read_component"),
        minimum=1
    )
    for name in ("R1", "I1", "I2", "R2")
}))


# ============================================================
# Assignment and reconstruction
# ============================================================

define("assignment", obj({
    "required_barcodes": UNIQUE_STRINGS,
    "ambiguous_boundary": enum("reject"),
    "allowed_barcode_combinations": NS
}))

define("output_read", obj({
    "components": array(S, minimum=1),
    "reverse_complement": B
}))

define("output_reads", obj({
    "R1": ref("output_read"),
    "R2": ref("output_read")
}))


# ============================================================
# Trimming and sequence filtering
# ============================================================

define("quality_trimming", obj({
    "enabled": B,
    "method": enum("sliding_window"),
    "minimum_quality": integer(0, 93),
    "window_size": P,
    "ends": ENDS
}))

define("adapter_trimming", obj({
    "enabled": B,
    "adapters": UNIQUE_STRINGS,
    "ends": ENDS,
    "max_rounds": P,
    "trim_partial_matches": B
}))

define("residual_trimming", obj({
    "enabled": B,
    "5prime_sequences": SEQUENCES,
    "3prime_sequences": SEQUENCES,
    "distance_metric": enum("exact", "hamming", "edit"),
    "max_distance": I,
    "minimum_overlap": P,
    "max_rounds": P
}))

define("internal_adapter_cleanup", obj({
    "enabled": B,
    "adapters": UNIQUE_STRINGS,
    "max_distance": I,
    "action": enum("truncate_at_first_match")
}))

define("sequence_filters", obj({
    "maximum_N_fraction": nullable(F),
    "minimum_mean_quality": nullable(number(0, 93)),
    "maximum_homopolymer_length": NP,
    "minimum_entropy": nullable(number(0, 2))
}))

TRIMMING_FIELDS = {
    "trim_5prime": I,
    "trim_3prime": I,
    "minimum_length": I,
    "maximum_length": NP,
    "quality_trimming": ref("quality_trimming"),
    "adapter_trimming": ref("adapter_trimming"),
    "residual_trimming": ref("residual_trimming"),
    "internal_adapter_cleanup": ref("internal_adapter_cleanup"),
    "sequence_filters": ref("sequence_filters")
}

define("trimming_defaults", obj(TRIMMING_FIELDS))
define("read_trimming", obj(TRIMMING_FIELDS))

define("trimming", obj({
    "R1": ref("read_trimming"),
    "R2": ref("read_trimming"),
    "pair_filter": enum(
        "require_both",
        "allow_singletons"
    )
}))


# ============================================================
# Read names and annotations
# ============================================================

define("read_names", obj({
    "style": enum("legacy", "custom"),
    "barcode_order": UNIQUE_STRINGS,
    "barcode_separator": {"type": "string"},
    "metadata_order": UNIQUE_STRINGS,
    "annotation_order": array({"type": "string", "pattern": r"^sample\.[A-Za-z0-9_.-]+$"}, unique=True),
    "annotation_separator": enum(":", "_", "|", "-", "."),
    "metadata_format": S,
    "metadata_separator": {"type": "string"},
    "counter_scope": enum(
        "run",
        "mode",
        "sample",
        "barcode_combination"
    ),
    "preserve_original_name": B,
    "template": S
}))

define("annotation_key", obj({
    "barcode": S,
    "representation": REPRESENTATION
}, required=("barcode",)))

define("annotation_rule", obj({
    "sample_id": S,
    "barcodes": mapping(UNIQUE_STRINGS)
}, required=("sample_id", "barcodes")))

define("annotations", obj({
    "enabled": B,
    "rules": array(ref("annotation_rule")),
    "legacy_assignments": mapping(S),
    "samples": mapping(mapping(ref("barcode"))),
    "tiers": mapping(mapping(array(S, minimum=1, unique=True))),
    "file": NS,
    "match_by": array(
        ref("annotation_key"),
        minimum=1
    ),
    "sample_column": S,
    "on_duplicate_assignment": enum("error"),
    "unassigned_sample_name": S
}))


# ============================================================
# Output files and alignment tags
# ============================================================

define("alignment_tag", obj({
    "source": {"type": "string", "anyOf": [enum(
        "barcode",
        "barcode_combination",
        "sample",
        "annotation",
        "umi",
        "metadata",
        "constant",
        "original_tag"
    ), {"type": "string", "pattern": r"^sample\.[A-Za-z0-9_.-]+$"}]},
    "id": S,
    "barcodes": UNIQUE_STRINGS,
    "representation": REPRESENTATION,
    "separator": {"type": "string"},
    "field": S,
    "tag": S,
    "value": S
}))

define("alignment_tags", mapping(
    ref("alignment_tag"),
    key_pattern=r"^[A-Za-z][A-Za-z0-9]$"
))

define("output", obj({
    "directory": NS,

    "format": enum("fastq", "bam", "cram"),

    "fastq": obj({
        "compression": enum("gzip", "none"),
        "compression_level": integer(0, 12)
    }),

    "bam": obj({
        "compression_level": integer(0, 9)
    }),

    "cram": obj({
        "compression_level": integer(0, 9),
        "reference": NS,
        "reference_free": B
    }),

    "partition_by": UNIQUE_STRINGS,
    "filename_template": S,

    "write_assigned": B,
    "write_unassigned": B,
    "write_failed": B,
    "write_singletons": B,

    "failed_reads": obj({
        "content": enum("original", "processed"),
        "include_index_reads": B,
        "partition_by_failure_reason": B
    }),

    "alignment_tags": ref("alignment_tags"),
    "retain_input_tags": {"anyOf": [
        enum("none", "all"),
        array({"type": "string", "pattern": r"^[A-Za-z][A-Za-z0-9]$"}, unique=True)
    ]},

    "atomic_publish": B,
    "validate_output": B,
    "overwrite_existing": B,
    "max_open_files": P,

    "writer_management": obj({
        "strategy": enum("direct", "buffered_spool"),
        "buffer_memory_mb": integer(1, 65536),
        "partition_buffer_kb": integer(1, 67108864)
    })
}))


# ============================================================
# QC and reporting
# ============================================================

QC_FLAGS = [
    "enabled",
    "text_report",
    "json_report",
    "barcode_counts",
    "combined_barcode_counts",
    "sample_counts",
    "barcode_correction_statistics",
    "barcode_distance_histograms",
    "barcode_ambiguity_statistics",
    "boundary_ambiguity_statistics",
    "mode_ambiguity_statistics",
    "adapter_match_statistics",
    "adapter_distance_histograms",
    "adapter_position_histograms",
    "residual_adapter_statistics",
    "failure_reasons",
    "read_length_histograms",
    "quality_statistics",
    "runtime_statistics",
    "save_resolved_configuration",
    "save_index_fingerprints",
    "umi_statistics",
    "per_combined_barcode_statistics"
]

define("qc", obj({
    name: B for name in QC_FLAGS
}))

DASHBOARD_SECTIONS = [
    "run_summary",
    "read_architecture",
    "parameters",
    "read_outcomes",
    "barcode_correction",
    "barcode_representation",
    "barcode_ambiguity",
    "boundary_ambiguity",
    "mode_ambiguity",
    "mode_overlap",
    "adapter_statistics",
    "read_lengths",
    "sequence_quality",
    "sample_representation",
    "barcode_combination_depth",
    "computational_performance"
]

define("dashboard", obj({
    "enabled": B,
    "formats": array(
        enum("png", "pdf", "html"),
        minimum=1,
        unique=True
    ),
    "theme": enum("light", "dark"),
    "dpi": integer(72, 1200),
    "width_inches": number(1, 30),
    "sections": array(
        enum(*DASHBOARD_SECTIONS),
        unique=True
    ),
    "hide_empty_sections": B,
    "title": S
}))

define("logging", obj({
    "level": enum("debug", "info", "warning", "error"),
    "report_every_reads": I,
    "report_every_seconds": I,
    "write_log_file": B,
    "write_to_stderr": B,
    "timestamps": B
}))

define("slack", obj({
    "enabled": B,
    "command": S,
    "channel_environment_variable": S,
    "token_environment_variable": S,
    "notify_start": B,
    "notify_completion": B,
    "notify_failure": B,
    "notify_progress": B,
    "progress_interval_minutes": P,
    "attach_dashboard": B,
    "dashboard_format": enum("png", "pdf")
}))


# ============================================================
# Legacy compatibility
# ============================================================

define("legacy_compatibility", obj({
    "enabled": B,
    "prefer_json_modes": B,
    "warn_on_deprecated_flags": B,
    "ignore_deprecated_flags": B,
    "deprecated_flags": UNIQUE_STRINGS,
    "wildcard_annotations": enum("unsupported")
}))


# ============================================================
# Top-level configuration field sets
# ============================================================

SCHEMA_VERSION = {"const": 1}

MODE_NAME = {
    "type": "string",
    "pattern": "^[A-Za-z0-9_.-]+$"
}

RUN_NAME = {
    "type": "string",
    "pattern": "^[A-Za-z0-9_.-]+$"
}

SHARED_FIELDS = {
    "input": ref("input"),
    "processing": ref("processing"),
    "output": ref("output"),
    "read_names": ref("read_names"),
    "annotations": ref("annotations"),
    "qc": ref("qc"),
    "dashboard": ref("dashboard"),
    "logging": ref("logging"),
    "slack": ref("slack"),
    "barcode_defaults": ref("barcode_defaults"),
    "adapter_defaults": ref("adapter_defaults"),
    "trimming_defaults": ref("trimming_defaults")
}

ARCHITECTURE_FIELDS = {
    "barcodes": ref("barcodes"),
    "adapters": ref("adapters"),
    "read_structure": ref("read_structure"),
    "assignment": ref("assignment"),
    "output_reads": ref("output_reads"),
    "trimming": ref("trimming")
}

GLOBAL_FIELDS = {
    "schema_version": SCHEMA_VERSION,
    "paths": ref("paths"),
    "index_registry": ref("index_registry"),
    "legacy_compatibility": ref("legacy_compatibility"),
    **SHARED_FIELDS
}

MODE_FIELDS = {
    "schema_version": SCHEMA_VERSION,
    "name": MODE_NAME,
    "description": S,
    **SHARED_FIELDS,
    **ARCHITECTURE_FIELDS
}

define("mode_overrides", obj({
    **SHARED_FIELDS,
    **ARCHITECTURE_FIELDS
}))

define("mode_selection", obj({
    "name": MODE_NAME,
    "mode_file": {"type": "string", "minLength": 1},
    "overrides": ref("mode_overrides")
}, required=("name",)))

RUN_FIELDS = {
    "schema_version": SCHEMA_VERSION,
    "run": RUN_NAME,

    "mode": MODE_NAME,
    "mode_file": {"type": "string", "minLength": 1},

    "modes": array(
        ref("mode_selection"),
        minimum=1
    ),

    **SHARED_FIELDS,
    **ARCHITECTURE_FIELDS
}


# ============================================================
# Generate schemas
# ============================================================

def write_schema(filename, schema):
    document = {
        "$schema": DRAFT,
        "$id": BASE + filename,
        **schema
    }

    path = OUT / filename

    path.write_text(
        json.dumps(document, indent=4) + "\n"
    )

    print(
        f"Generated {path.relative_to(ROOT)} "
        f"({path.stat().st_size:,} bytes)"
    )


write_schema(
    "common.schema.json",
    {"$defs": DEFS}
)

write_schema(
    "global.schema.json",
    obj(
        GLOBAL_FIELDS,
        required=("schema_version",)
    )
)

write_schema(
    "mode.schema.json",
    obj(
        MODE_FIELDS,
        required=(
            "schema_version",
            "name",
            "input",
            "read_structure",
            "output_reads"
        )
    )
)

run_schema = obj(
    RUN_FIELDS,
    required=("run",)
)

# A run must select exactly one of the two mode selection forms.

run_schema["oneOf"] = [
    {"required": ["mode"]},
    {"required": ["modes"], "not": {"required": ["mode_file"]}}
]

write_schema(
    "run.schema.json",
    run_schema
)

# The initial resolved schema describes a single fully resolved mode.
# A multi-mode execution contains multiple independently resolved modes
# plus shared run-level execution settings.

write_schema(
    "resolved.schema.json",
    obj(
        {
            **GLOBAL_FIELDS,
            **MODE_FIELDS,
            "run": RUN_NAME
        },
        required=(
            "schema_version",
            "run",
            "name",
            "paths",
            "input",
            "processing",
            "read_structure",
            "output_reads",
            "output",
            "qc",
            "dashboard"
        )
    )
)

print()
print("SCHEMA_GENERATION=PASS")
