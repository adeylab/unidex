"""Integration tests for automatic sequencing input discovery."""

import json
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]

BINARY = ROOT / "bin" / "unidex"


def create_file(path):

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    # Discovery checks file identity, readability and
    # nonzero size, not sequencing record validity.

    path.write_bytes(b"discovery fixture\n")

    return path


def illumina_group(
    directory,
    lane=1,
    chunk=1,
    streams=("R1", "I1", "I2", "R2"),
    prefix="Undetermined_S0",
):

    for stream in streams:

        create_file(
            directory
            / (
                f"{prefix}_L{lane:03d}_"
                f"{stream}_{chunk:03d}.fastq.gz"
            )
        )


def discover(
    tmp_path,
    directory,
    mode="s3",
    overrides=None,
    success=True,
):

    cfg = {
        "schema_version": 1,
        "run": "discovery_test",
        "mode": mode,
        "input": {
            "directory": str(directory),
        },
        "output": {
            "directory": str(tmp_path / "output"),
        },
    }

    if overrides:

        for key, value in overrides.items():

            if (
                isinstance(value, dict)
                and isinstance(cfg.get(key), dict)
            ):
                cfg[key].update(value)

            else:
                cfg[key] = value

    if "modes" in cfg:
        cfg.pop("mode", None)

    run_file = tmp_path / "run.json"

    run_file.write_text(
        json.dumps(cfg, indent=2)
    )

    result = subprocess.run(
        [
            str(BINARY),
            "--run-config",
            str(run_file),
            "--discover-input",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )

    if success:

        assert result.returncode == 0, result.stderr

        return json.loads(result.stdout)

    assert result.returncode != 0

    return result.stderr


def test_illumina_four_stream_discovery(tmp_path):

    directory = tmp_path / "input"

    illumina_group(directory)

    manifest = discover(tmp_path, directory)

    assert manifest["platform"] == "illumina"

    assert manifest["group_count"] == 1
    assert manifest["file_count"] == 4

    assert manifest["required_streams"] == [
        "R1", "I1", "I2", "R2"
    ]

    group = manifest["input_groups"][0]

    assert group["lane"] == 1
    assert group["chunk"] == 1

    assert set(group["streams"]) == {
        "R1", "I1", "I2", "R2"
    }

    assert not (tmp_path / "output").exists()


def test_numeric_lane_and_chunk_order(tmp_path):

    directory = tmp_path / "input"

    for lane, chunk in [
        (10, 1),
        (2, 10),
        (2, 2),
        (1, 1),
    ]:

        illumina_group(
            directory,
            lane=lane,
            chunk=chunk,
        )

    manifest = discover(tmp_path, directory)

    order = [
        (group["lane"], group["chunk"])
        for group in manifest["input_groups"]
    ]

    assert order == [
        (1, 1),
        (2, 2),
        (2, 10),
        (10, 1),
    ]


def test_missing_stream_is_fatal(tmp_path):

    directory = tmp_path / "input"

    illumina_group(
        directory,
        streams=("R1", "I1", "R2"),
    )

    error = discover(
        tmp_path,
        directory,
        success=False,
    )

    assert "Missing required stream I2" in error


def test_duplicate_stream_is_fatal(tmp_path):

    directory = tmp_path / "input"

    illumina_group(directory)

    create_file(
        directory
        / "Undetermined_S0_L001_R1_001.fastq"
    )

    error = discover(
        tmp_path,
        directory,
        success=False,
    )

    assert "Duplicate stream R1" in error


def test_prefix_exclusion(tmp_path):

    directory = tmp_path / "input"

    illumina_group(directory)

    illumina_group(
        directory,
        prefix="OtherSample_S1",
    )

    manifest = discover(tmp_path, directory)

    assert manifest["file_count"] == 4

    assert manifest["excluded_file_count"] == 4

    assert all(
        item["reason"] == "file_prefix_mismatch"
        for item in manifest["excluded_files"]
    )


def test_ultima_recursive_discovery(tmp_path):

    directory = tmp_path / "input"

    create_file(
        directory / "wafer1" / "sample-Z0018.cram"
    )

    create_file(
        directory / "wafer2" / "sample-Z0018.cram"
    )

    create_file(
        directory
        / "wafer1"
        / "sample-Z0018_unmatched.cram"
    )

    create_file(
        directory / "UNKN" / "unknown.cram"
    )

    create_file(
        directory / "metrics.json"
    )

    manifest = discover(
        tmp_path,
        directory,
        mode="sciMET_ultima_UG100",
    )

    assert manifest["platform"] == "ultima"

    assert manifest["group_count"] == 2

    assert manifest["file_count"] == 2

    assert manifest["excluded_file_count"] == 2

    assert manifest["required_streams"] == ["R1"]

    # Repeated filenames/PCR barcodes are permitted
    # when the physical files are distinct.

    assert len({
        group["id"]
        for group in manifest["input_groups"]
    }) == 2


def test_no_matching_inputs(tmp_path):

    directory = tmp_path / "input"

    create_file(directory / "metrics.json")

    error = discover(
        tmp_path,
        directory,
        success=False,
    )

    assert "No compatible sequencing files" in error


def test_empty_input_file(tmp_path):

    directory = tmp_path / "input"

    illumina_group(directory)

    path = (
        directory
        / "Undetermined_S0_L001_R1_001.fastq.gz"
    )

    path.write_bytes(b"")

    error = discover(
        tmp_path,
        directory,
        success=False,
    )

    assert "Empty input file" in error


def test_output_cannot_be_input_directory(tmp_path):

    directory = tmp_path / "input"

    illumina_group(directory)

    error = discover(
        tmp_path,
        directory,
        overrides={
            "output": {
                "directory": str(directory),
            },
        },
        success=False,
    )

    assert "Input and output directories" in error


def test_output_cannot_be_inside_input(tmp_path):

    directory = tmp_path / "input"

    illumina_group(directory)

    error = discover(
        tmp_path,
        directory,
        overrides={
            "output": {
                "directory": str(directory / "output"),
            },
        },
        success=False,
    )

    assert "Output directory cannot be inside" in error


def test_discovery_does_not_require_indexes(tmp_path):

    directory = tmp_path / "input"

    illumina_group(directory)

    manifest = discover(
        tmp_path,
        directory,
        overrides={
            "barcodes": {
                "index1": {
                    "indexes": [
                        "intentionally_nonexistent_index_set"
                    ],
                },
            },
        },
    )

    assert manifest["group_count"] == 1

    assert manifest["execution_ready"] is False


def test_multimode_shared_input_discovery(tmp_path):

    directory = tmp_path / "input"

    illumina_group(directory)

    manifest = discover(
        tmp_path,
        directory,
        overrides={
            "mode": None,
            "modes": [
                {"name": "s3"},
                {"name": "sciMETv3_Illumina"},
            ],
        },
    )

    assert manifest["group_count"] == 1

    assert manifest["file_count"] == 4
