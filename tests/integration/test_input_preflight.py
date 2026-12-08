"""Physical input preflight integration tests."""

import gzip
import json
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]
BINARY = ROOT / "bin" / "unidex"


def write_group(directory, lane, mismatch=False, empty=False):

    directory.mkdir(parents=True, exist_ok=True)

    for stream in ("R1", "I1", "I2", "R2"):

        path = directory / (
            f"Undetermined_S0_L{lane:03d}_"
            f"{stream}_001.fastq.gz"
        )

        with gzip.open(path, "wt") as handle:

            if empty:
                continue

            for i in range(1, 11):

                name = f"cluster{i}"

                if mismatch and stream == "R2" and i == 3:
                    name = "mismatched_cluster"

                handle.write(
                    f"@{name}\nACGT\n+\nIIII\n"
                )


def preflight(tmp_path, workers=2, limit=20, extra=()):

    config = {
        "schema_version": 1,
        "run": "test_preflight",
        "mode": "s3",
        "input": {
            "directory": str(tmp_path / "input"),
        },
        "output": {
            "directory": str(tmp_path / "output"),
        },
    }

    run_file = tmp_path / "run.json"

    run_file.write_text(json.dumps(config))

    result = subprocess.run(
        [
            str(BINARY),
            "--run-config", str(run_file),
            "--preflight-input",
            "--preflight-workers", str(workers),
            "--preflight-records", str(limit),
            *extra,
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )

    assert result.stdout, result.stderr

    return result.returncode, json.loads(result.stdout)


def test_valid_preflight(tmp_path):

    write_group(tmp_path / "input", 1)
    write_group(tmp_path / "input", 2)

    code, data = preflight(tmp_path)

    assert code == 0
    assert data["passed"]
    assert data["sampled_bundles"] == 20
    assert data["inspected_group_count"] == 2
    assert data["all_groups_inspected"]
    assert data["failed_groups"] == 0

    assert not (tmp_path / "output").exists()


def test_preflight_detects_mismatch(tmp_path):

    write_group(
        tmp_path / "input",
        1,
        mismatch=True,
    )

    code, data = preflight(tmp_path)

    assert code == 1
    assert not data["passed"]
    assert data["failed_groups"] == 1

    assert "bundle 3" in data["groups"][0]["errors"][0]


def test_empty_compressed_inputs_are_reported(tmp_path):

    write_group(
        tmp_path / "input",
        1,
        empty=True,
    )

    code, data = preflight(tmp_path)

    assert code == 0
    assert data["empty_groups"] == 1
    assert data["warning_count"] >= 1
    assert data["sampled_bundles"] == 0


def test_prefix_sample_limit(tmp_path):

    write_group(tmp_path / "input", 1)

    code, data = preflight(tmp_path, limit=3)

    assert code == 0
    assert data["sampled_bundles"] == 3

    assert not data["groups"][0]["reached_eof"]


def test_worker_independent_results(tmp_path):

    write_group(tmp_path / "input", 1)
    write_group(tmp_path / "input", 2)

    a_code, a = preflight(tmp_path, workers=1)
    b_code, b = preflight(tmp_path, workers=2)

    assert a_code == b_code == 0
    assert a["groups"] == b["groups"]


def test_partial_group_preflight(tmp_path):

    write_group(tmp_path / "input", 1)
    write_group(tmp_path / "input", 2)

    code, data = preflight(
        tmp_path,
        extra=("--preflight-max-groups", "1"),
    )

    assert code == 0
    assert data["manifest_group_count"] == 2
    assert data["inspected_group_count"] == 1
    assert not data["all_groups_inspected"]
    assert not data["execution_ready"]
