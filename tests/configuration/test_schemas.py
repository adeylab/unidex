"""Structural regression tests for UniDex configurations."""

from copy import deepcopy
from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[2]

sys.path.insert(
    0,
    str(ROOT / "scripts")
)

from validate_config import (
    read_json,
    load_schemas,
    validate_document
)


def load(relative_path):
    return read_json(ROOT / relative_path)


def assert_valid(document, kind):
    errors = validate_document(document, kind)

    assert not errors, "\n".join(
        error.message for error in errors
    )


def assert_invalid(document, kind):
    errors = validate_document(document, kind)

    assert errors, (
        "Invalid configuration was accepted"
    )


# ============================================================
# Schema validity
# ============================================================

def test_all_schemas_are_valid():
    schemas, registry = load_schemas()

    assert len(schemas) == 5


# ============================================================
# Existing configuration examples
# ============================================================

@pytest.mark.parametrize(
    "path,kind",
    [
        ("unidex.json", "global"),
        ("modes/s3.json", "mode"),
        ("modes/sciMET_ultima_UG100.json", "mode"),
        ("examples/modes/example_full.json", "mode"),
        ("examples/runs/s3_run.json", "run"),
        ("examples/runs/ultima_run.json", "run")
    ]
)
def test_examples(path, kind):
    assert_valid(load(path), kind)


# ============================================================
# Configuration restrictions
# ============================================================

def test_unknown_global_field_rejected():
    cfg = load("unidex.json")

    cfg["unknown_setting"] = True

    assert_invalid(cfg, "global")


def test_unknown_nested_field_rejected():
    cfg = load("unidex.json")

    cfg["processing"]["threds"] = 32

    assert_invalid(cfg, "global")


def test_comments_allowed():
    cfg = load("unidex.json")

    cfg["processing"]["_comment_example"] = (
        "This is an explanatory comment."
    )

    assert_valid(cfg, "global")


@pytest.mark.parametrize("threads", [0, -1, 1.5, "32"])
def test_invalid_thread_count(threads):
    cfg = load("unidex.json")

    cfg["processing"]["threads"] = threads

    assert_invalid(cfg, "global")


@pytest.mark.parametrize("threads", [1, 8, 32, 64])
def test_valid_thread_count(threads):
    cfg = load("unidex.json")

    cfg["processing"]["threads"] = threads

    assert_valid(cfg, "global")


def test_invalid_output_format():
    cfg = load("unidex.json")

    cfg["output"]["format"] = "unknown"

    assert_invalid(cfg, "global")


@pytest.mark.parametrize(
    "format",
    ["fastq", "bam", "cram"]
)
def test_valid_output_formats(format):
    cfg = load("unidex.json")

    cfg["output"]["format"] = format

    assert_valid(cfg, "global")


# ============================================================
# Barcode orientation and representation
# ============================================================

@pytest.mark.parametrize(
    "representation",
    [
        "sequence",
        "canonical_sequence",
        "observed_sequence",
        "id"
    ]
)
def test_barcode_representations(representation):
    cfg = load("modes/s3.json")

    cfg["barcodes"]["index1"][
        "output_representation"
    ] = representation

    assert_valid(cfg, "mode")


def test_barcode_reverse_complement():
    cfg = load("modes/s3.json")

    cfg["barcodes"]["index2"][
        "reverse_complement"
    ] = True

    assert_valid(cfg, "mode")


def test_invalid_matching_distance():
    cfg = load("modes/s3.json")

    cfg["barcodes"]["index1"]["matching"] = {
        "max_distance": -1
    }

    assert_invalid(cfg, "mode")


def test_invalid_matching_metric():
    cfg = load("modes/s3.json")

    cfg["barcodes"]["index1"]["matching"] = {
        "distance_metric": "invalid"
    }

    assert_invalid(cfg, "mode")


def test_multiple_index_sets():
    cfg = load("modes/s3.json")

    cfg["barcodes"]["index3"]["indexes"] = [
        "example_plate1",
        "example_plate2"
    ]

    assert_valid(cfg, "mode")


# ============================================================
# Read architecture
# ============================================================

def test_structured_index_read():
    cfg = load("examples/modes/example_full.json")

    assert [
        component["type"]
        for component in cfg["read_structure"]["I1"]
    ] == [
        "barcode",
        "adapter",
        "barcode"
    ]

    assert_valid(cfg, "mode")


def test_s3_mosaic_end():
    cfg = load("modes/s3.json")

    assert cfg["description"] == (
        "Combinatorial indexing with an inline Tn5 barcode."
    )

    assert [
        component["type"]
        for component in cfg["read_structure"]["R2"]
    ] == [
        "barcode",
        "adapter",
        "insert"
    ]

    assert cfg["trimming"]["R2"]["trim_5prime"] == 1

    for sequence in cfg["adapters"]["mosaic_end"]["sequences"]:
        assert len(sequence) == 19

    assert_valid(cfg, "mode")


def test_invalid_component():
    cfg = load("modes/s3.json")

    cfg["read_structure"]["R1"][0]["type"] = (
        "unknown_component"
    )

    assert_invalid(cfg, "mode")


def test_invalid_component_length():
    cfg = load("modes/s3.json")

    cfg["read_structure"]["R1"][0]["length"] = -5

    assert_invalid(cfg, "mode")


def test_missing_barcode_component_id():
    cfg = load("modes/s3.json")

    del cfg["read_structure"]["I1"][0]["id"]

    assert_invalid(cfg, "mode")


# ============================================================
# Run-specific configuration overrides
# ============================================================

def test_minimal_run():
    cfg = {
        "run": "test_run",
        "mode": "s3",
        "input": {
            "directory": "/path/to/input"
        }
    }

    assert_valid(cfg, "run")


def test_partial_barcode_override():
    cfg = {
        "run": "test_run",
        "mode": "s3",
        "barcodes": {
            "index3": {
                "matching": {
                    "max_distance": 1
                }
            }
        }
    }

    assert_valid(cfg, "run")


def test_partial_trimming_override():
    cfg = {
        "run": "test_run",
        "mode": "s3",
        "trimming": {
            "R2": {
                "minimum_length": 25
            }
        }
    }

    assert_valid(cfg, "run")


def test_multimode_run_with_shared_indexes():
    cfg = {
        "run": "shared_index_run",
        "processing": {
            "threads": 32,
            "mode_assignment": "all"
        },
        "modes": [
            {
                "name": "s3",
                "overrides": {
                    "barcodes": {
                        "index1": {
                            "indexes": ["shared"]
                        },
                        "index2": {
                            "indexes": ["mode_A"]
                        }
                    }
                }
            },
            {
                "name": "scMET",
                "overrides": {
                    "barcodes": {
                        "index1": {
                            "indexes": ["shared"]
                        },
                        "index2": {
                            "indexes": ["mode_B"]
                        }
                    }
                }
            }
        ]
    }

    assert_valid(cfg, "run")


@pytest.mark.parametrize(
    "policy",
    ["all", "first", "unique"]
)
def test_mode_assignment_policies(policy):
    cfg = load("unidex.json")

    cfg["processing"]["mode_assignment"] = policy

    assert_valid(cfg, "global")


def test_conflicting_mode_selection():
    cfg = {
        "run": "test_run",
        "mode": "s3",
        "modes": [
            {"name": "s3"}
        ]
    }

    assert_invalid(cfg, "run")


def test_missing_mode_selection():
    cfg = {
        "run": "test_run"
    }

    assert_invalid(cfg, "run")


# ============================================================
# Reporting and deprecated features
# ============================================================

def test_dashboard_ambiguity_sections():
    cfg = load("unidex.json")

    cfg["dashboard"]["sections"] = [
        "read_architecture",
        "barcode_ambiguity",
        "boundary_ambiguity",
        "mode_ambiguity",
        "mode_overlap"
    ]

    assert_valid(cfg, "global")


def test_wildcard_annotations_not_supported():
    cfg = load("unidex.json")

    cfg["annotations"]["wildcard_matching"] = True

    assert_invalid(cfg, "global")


def test_invalid_alignment_tag():
    cfg = load("modes/s3.json")

    cfg["output"]["alignment_tags"]["invalid_tag"] = {
        "source": "barcode",
        "id": "index3"
    }

    assert_invalid(cfg, "mode")


def test_duplicate_json_keys_rejected(tmp_path):
    path = tmp_path / "duplicate.json"

    path.write_text(
        '{"threads": 8, "threads": 32}'
    )

    with pytest.raises(
        ValueError,
        match="Duplicate JSON key"
    ):
        read_json(path)


# ============================================================
# Inline barcode sequences
# ============================================================

@pytest.mark.parametrize(
    "sequences",
    [
        ["ACGTACGT"],
        ["ACGTACGT", "TGCATGCA"],
        {"A01": "ACGTACGT"},
        {"A01": "ACGTACGT", "A02": "TGCATGCA"},
        ["ACGTACGT", "TGCATGCAAA"]
    ]
)
def test_inline_barcode_sequences(sequences):
    cfg = load("modes/s3.json")

    barcode = cfg["barcodes"]["index1"]

    barcode["indexes"] = []
    barcode["sequences"] = sequences

    assert_valid(cfg, "mode")


def test_combined_registry_and_inline_sequences():
    cfg = load("modes/s3.json")

    cfg["barcodes"]["index1"]["sequences"] = [
        "ACGTACGTAA"
    ]

    assert_valid(cfg, "mode")


def test_inline_barcode_run_override():
    cfg = {
        "run": "inline_barcode_run",
        "mode": "s3",
        "barcodes": {
            "index1": {
                "indexes": [],
                "sequences": ["ACGTACGTAA"],
                "reverse_complement": True
            }
        }
    }

    assert_valid(cfg, "run")


@pytest.mark.parametrize(
    "sequences",
    [
        ["ACGTXCGT"],
        ["ACGT ACGT"],
        ["ACGT-CGT"],
        [""],
        ["ACGTACGT", "ACGTACGT"],
        "ACGTACGT",
        {"A01": "ACGTZCGT"},
        {"A01": 1234},
        [1234]
    ]
)
def test_invalid_inline_sequences(sequences):
    cfg = load("modes/s3.json")

    cfg["barcodes"]["index1"]["sequences"] = sequences

    assert_invalid(cfg, "mode")


@pytest.mark.parametrize("sequences", [[], {}, None])
def test_clear_inline_sequences(sequences):
    cfg = {
        "run": "clear_inline_barcodes",
        "mode": "s3",
        "barcodes": {
            "index1": {
                "sequences": sequences
            }
        }
    }

    assert_valid(cfg, "run")


# ============================================================
# Index subset selection
# ============================================================

@pytest.mark.parametrize(
    "indexes",
    [
        [
            {
                "name": "sciMET_Tn5_plate1",
                "ids": ["A01"]
            }
        ],
        [
            {
                "name": "sciMET_Tn5_plate1",
                "ids": ["A01", "A02", "A03"]
            }
        ],
        [
            "sciMET_Tn5_plate1",
            {
                "name": "sciMET_Tn5_plate2",
                "ids": ["A01", "A02"]
            }
        ],
        [
            {
                "name": "sciMET_Tn5_plate1",
                "ids": ["A01"]
            },
            {
                "name": "sciMET_Tn5_plate2",
                "ids": ["A01"]
            }
        ],
        [
            {
                "name": "/path/to/custom_indexes.tsv",
                "ids": ["sample01"]
            }
        ]
    ]
)
def test_index_subset_selection(indexes):
    cfg = {
        "run": "subset_test",
        "mode": "sciMET_ultima_UG100",
        "barcodes": {
            "TN5": {
                "indexes": indexes
            }
        }
    }

    assert_valid(cfg, "run")


@pytest.mark.parametrize(
    "indexes",
    [
        [{"name": "plate1", "ids": []}],
        [{"name": "plate1", "ids": ["A01", "A01"]}],
        [{"name": "plate1", "ids": "A01"}],
        [{"set": "plate1", "ids": ["A01"]}],
        [{"ids": ["A01"]}],
        [{"name": "", "ids": ["A01"]}],
        [{"name": "plate1", "ids": [1]}],
        [{"name": "plate1", "ids": [""]}],
        [
            {
                "name": "plate1",
                "ids": ["A01"],
                "unknown": True
            }
        ]
    ]
)
def test_invalid_index_subset_selection(indexes):
    cfg = {
        "run": "subset_test",
        "mode": "sciMET_ultima_UG100",
        "barcodes": {
            "TN5": {
                "indexes": indexes
            }
        }
    }

    assert_invalid(cfg, "run")


@pytest.mark.parametrize(
    "indexes",
    [
        ["plate1"],
        [{"name": "plate1"}],
        [{"name": "plate1", "ids": ["A01", "A02"]}],
        [
            "plate1",
            {"name": "plate2"},
            {"name": "plate3", "ids": ["B01", "B02"]}
        ]
    ]
)
def test_valid_index_selection_forms(indexes):
    cfg = {
        "run": "selection_test",
        "mode": "sciMET_ultima_UG100",
        "barcodes": {
            "TN5": {
                "indexes": indexes
            }
        }
    }

    assert not validate_document(cfg, "run")


@pytest.mark.parametrize("selection", ["none", "all", [], ["RG", "RX", "a1"]])
def test_p12_retention_selection_schema(selection):
    cfg = load("examples/runs/ultima_run.json")
    cfg.setdefault("output", {})["retain_input_tags"] = selection
    cfg.setdefault("input", {}).setdefault("ultima", {})["use_pcr_barcodes"] = False
    assert_valid(cfg, "run")


@pytest.mark.parametrize("selection", ["some", ["RG", "RG"], ["three"], [1], True])
def test_p12_invalid_retention_selection_schema(selection):
    cfg = load("examples/runs/ultima_run.json")
    cfg.setdefault("output", {})["retain_input_tags"] = selection
    assert_invalid(cfg, "run")
