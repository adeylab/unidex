"""Integration tests for explicit Ultima input manifests."""

import csv
import json
import os
import subprocess

from pathlib import Path

import pytest

from test_ultima_discovery import (
    DiscoveryFixture,
    EXECUTABLE,
    ROOT,
    SEQ1,
    SEQ2,
    MISSING
)


@pytest.fixture
def data(tmp_path):
    return DiscoveryFixture(tmp_path)


def write_tsv(data, rows, fields=None):

    path = data.root / "inputs.tsv"

    if fields is None:
        fields = list(rows[0])

    with path.open("w") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)

    return path


def ingest(
    data,
    manifest,
    expect_failure=False,
    output=None,
    relative_manifest=False
):

    manifest = Path(manifest)

    config = {

        "run": "synthetic_manifest_test",

        "mode": str(data.write_test_mode()),

        "paths": {
            "indexes": str(data.indexes)
        },

        "input": {

            "manifest": (
                manifest.name
                if relative_manifest
                else str(manifest)
            ),

            # Explicit manifests must bypass these filters.
            "ultima": {
                "prefix": "nonmatching_prefix",
                "minimum_reads": 1000000
            }
        },

        "output": {
            "directory": str(output or data.output)
        }
    }

    config_path = data.root / "manifest_run.json"

    config_path.write_text(
        json.dumps(config, indent=2)
    )

    process = subprocess.run(

        [
            str(EXECUTABLE),
            "--run-config", str(config_path),
            "--discover-input"
        ],

        capture_output=True,
        text=True,

        env={
            **os.environ,
            "UNIDEX_ROOT": str(ROOT),
            "UNIDEX_MODE_PATH": str(data.root / "modes")
        }
    )

    if expect_failure:

        assert process.returncode != 0, process.stdout

        return process.stderr

    assert process.returncode == 0, (
        process.stderr + "\n" + process.stdout
    )

    document = json.loads(process.stdout)

    assert document["execution_ready"] is False

    assert (
        document["ultima_discovery"]["input_selection"]
        == "explicit_manifest"
    )

    assert not document[
        "ultima_discovery"
    ]["automatic_threshold_applied"]

    return document


def groups(document):
    return document["input_groups"]


def physical_paths(document):

    return [
        group["streams"]["R1"]["path"]
        for group in groups(document)
    ]


def test_minimal_path_only(data):

    cram = data.library()

    manifest = write_tsv(
        data, [{"path": str(cram)}]
    )

    result = ingest(data, manifest)

    assert result["group_count"] == 1

    assert physical_paths(result) == [
        str(cram.resolve())
    ]

    meta = groups(result)[0]["ultima"]

    assert meta["observed_ultima_id"] == "Z0001"
    assert meta["well"] == "A01"


def test_relative_physical_path(data):

    cram = data.library()

    manifest = write_tsv(data, [{
        "path": str(cram.relative_to(data.root))
    }])

    result = ingest(data, manifest)

    assert physical_paths(result) == [
        str(cram.resolve())
    ]


def test_relative_manifest_path(data):

    cram = data.library()

    manifest = write_tsv(
        data, [{"path": str(cram)}]
    )

    result = ingest(
        data, manifest, relative_manifest=True
    )

    assert result["group_count"] == 1


def test_order_preserved(data):

    first = data.library()

    second = data.library(
        identifier="Z0002",
        sequence=SEQ2,
        number=2
    )

    manifest = write_tsv(data, [
        {"path": str(second)},
        {"path": str(first)}
    ])

    result = ingest(data, manifest)

    assert physical_paths(result) == [
        str(second.resolve()),
        str(first.resolve())
    ]


def test_repeated_pcr_across_files(data):

    first = data.library(prefix="wafer1")
    second = data.library(prefix="wafer2")

    manifest = write_tsv(data, [
        {"path": str(first)},
        {"path": str(second)}
    ])

    result = ingest(data, manifest)

    assert result["group_count"] == 2

    assert (
        result["ultima_discovery"][
            "distinct_observed_pcr_ids"
        ] == 1
    )


def test_low_coverage_included(data):

    cram = data.library(reads=529)

    manifest = write_tsv(
        data, [{"path": str(cram)}]
    )

    result = ingest(data, manifest)

    meta = groups(result)[0]["ultima"]

    assert meta["selected"]
    assert meta["status"] == "low_representation"
    assert meta["vendor_total_reads"] == 529


def test_missing_metrics(data):

    cram = data.library(reads=MISSING)

    manifest = write_tsv(data, [{
        "path": str(cram),
        "vendor_reads": 2000000
    }])

    result = ingest(data, manifest)

    meta = groups(result)[0]["ultima"]

    assert meta["vendor_total_reads"] is None
    assert meta["saved_vendor_reads"] == 2000000
    assert meta["status"] == "unknown_read_count"

    assert result["ultima_discovery"]["warnings"]


def test_duplicate_path(data):

    cram = data.library()

    manifest = write_tsv(data, [
        {"path": str(cram)},
        {"path": str(cram)}
    ])

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert "duplicate" in error.lower()


@pytest.mark.parametrize(
    "link_type",
    ["symbolic", "hard"]
)
def test_duplicate_link(data, link_type):

    cram = data.library()

    alias = data.root / "alias.cram"

    if link_type == "symbolic":
        alias.symlink_to(cram)
    else:
        os.link(cram, alias)

    manifest = write_tsv(data, [
        {"path": str(cram)},
        {"path": str(alias)}
    ])

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert "duplicate" in error.lower()


def test_missing_file(data):

    manifest = write_tsv(data, [{
        "path": str(data.root / "missing.cram")
    }])

    ingest(data, manifest, expect_failure=True)


def test_zero_byte_file(data):

    cram = data.library(zero_byte=True)

    manifest = write_tsv(
        data, [{"path": str(cram)}]
    )

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert "empty input" in error.lower()


@pytest.mark.parametrize(
    "field,value,error_text",
    [
        ("size_bytes", 999999, "size mismatch"),
        ("vendor_reads", 123, "read-count mismatch"),
        ("pcr_id", "Z0099", "identity conflict"),
        ("pcr_sequence", SEQ2, "identity conflict")
    ]
)
def test_saved_metadata_conflict(
    data, field, value, error_text
):

    cram = data.library()

    manifest = write_tsv(data, [{
        "path": str(cram),
        field: value
    }])

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert error_text in error.lower()


def test_wrong_plate_well(data):

    cram = data.library()

    manifest = write_tsv(data, [{
        "path": str(cram),
        "index_set": "pcr_ultima_test1",
        "well": "A02"
    }])

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert "registry sequence" in error.lower()


def test_incomplete_plate_identity(data):

    cram = data.library()

    manifest = write_tsv(data, [{
        "path": str(cram),
        "well": "A01"
    }])

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert "specified together" in error.lower()


def test_conflicting_repeated_identifier(data):

    first = data.library(prefix="wafer1")

    second = data.library(
        prefix="wafer2",
        identifier="Z0001",
        sequence=SEQ2
    )

    manifest = write_tsv(data, [
        {"path": str(first)},
        {"path": str(second)}
    ])

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert "conflicting" in error.lower()


def test_same_sequence_different_identifiers(data):

    first = data.library(prefix="wafer1")

    second = data.library(
        prefix="wafer2",
        identifier="Z0002",
        sequence=SEQ1
    )

    manifest = write_tsv(data, [
        {"path": str(first)},
        {"path": str(second)}
    ])

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert "multiple" in error.lower()


@pytest.mark.parametrize(
    "content",
    [
        "path\n",
        "filename\nsome.cram\n",
        "path\tpath\na.cram\tb.cram\n",
        "path\tpcr_id\nsome.cram\n",
        "path\tpcr_id\n\tZ0001\n",
        'path\n"unterminated.cram\n'
    ]
)
def test_invalid_tsv(data, content):

    manifest = data.root / "invalid.tsv"

    manifest.write_text(content)

    ingest(data, manifest, expect_failure=True)


def test_json_roundtrip(data):

    data.library()

    original = data.discover()

    manifest = data.root / "inputs.json"

    manifest.write_text(json.dumps(original))

    result = ingest(data, manifest)

    assert physical_paths(result) == physical_paths(original)

    assert result["total_bytes"] == original["total_bytes"]


@pytest.mark.parametrize(
    "field,value",
    [
        ("manifest_schema_version", 999),
        ("group_count", 999),
        ("file_count", 999),
        ("total_bytes", 999),
        ("platform", "illumina"),
        ("format", "fastq")
    ]
)
def test_invalid_json_manifest(data, field, value):

    data.library()

    document = data.discover()

    document[field] = value

    manifest = data.root / "invalid.json"

    manifest.write_text(json.dumps(document))

    ingest(data, manifest, expect_failure=True)


def test_output_overlap(data):

    cram = data.library()

    manifest = write_tsv(
        data, [{"path": str(cram)}]
    )

    error = ingest(
        data,
        manifest,
        output=cram.parent,
        expect_failure=True
    )

    assert "overlap" in error.lower()


def test_duplicate_group_id(data):

    first = data.library(prefix="wafer1")
    second = data.library(prefix="wafer2")

    manifest = write_tsv(data, [
        {
            "path": str(first),
            "group_id": "duplicate"
        },
        {
            "path": str(second),
            "group_id": "duplicate"
        }
    ])

    error = ingest(
        data, manifest, expect_failure=True
    )

    assert "duplicate manifest group" in error.lower()
