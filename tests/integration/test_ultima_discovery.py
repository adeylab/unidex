#!/usr/bin/env python3

"""Native UniDex Ultima discovery integration tests.

Synthetic CRAM placeholders are deliberately not valid
sequencing files. Discovery must not decode their contents.

Physical CRAM validation is covered separately by preflight
and the real-data regression suite.
"""

import csv
import json
import os
import subprocess

from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]

EXECUTABLE = Path(
    os.environ.get(
        "UNIDEX_TEST_EXECUTABLE",
        str(ROOT / "bin/unidex")
    )
)

MISSING = object()

SEQ1 = "CAGCTCGAATGCGAT"

SEQ2 = "CATGTGCAGCCATCGAT"

SEQ3 = "CATCACACATGAATGAT"

UNKNOWN = "ACGTACGTACGTACG"


class DiscoveryFixture:

    def __init__(self, root):

        self.root = root

        self.input = root / "input"

        self.indexes = root / "indexes"

        self.output = root / "output"

        self.input.mkdir()

        self.indexes.mkdir()

        self.write_plate(
            "pcr_ultima_test1",
            [
                ("A01", SEQ1, "Z0001"),
                ("A02", SEQ2, "Z0002"),
                ("A03", SEQ3, "Z0003")
            ]
        )

    def write_plate(self, name, rows):

        path = self.indexes / f"{name}.tsv"

        with path.open("w") as handle:

            writer = csv.writer(
                handle,
                delimiter="\t",
                lineterminator="\n"
            )

            writer.writerow([
                "id",
                "sequence",
                "ultima_id"
            ])

            writer.writerows(rows)

        return path

    def write_test_mode(self):
        """Create an Ultima mode compatible with the synthetic registry.

        Preserve the official mode architecture while isolating PCR
        compatibility from production index sets. Regenerate on every
        invocation because individual tests may add synthetic plates.
        """
        mode = json.loads(
            (ROOT / "modes" / "sciMET_ultima_UG100.json").read_text()
        )

        compatible = sorted(
            path.stem
            for path in self.indexes.glob("pcr_ultima_test*.tsv")
        )

        assert compatible, "No synthetic PCR index sets available"

        settings = mode["input"].setdefault("ultima", {})
        settings["compatible_indexes"] = compatible

        mode_dir = self.root / "modes"
        mode_dir.mkdir(exist_ok=True)

        mode["name"] = "synthetic_ultima_mode"

        mode_path = mode_dir / "synthetic_ultima_mode.json"
        mode_path.write_text(json.dumps(mode, indent=2))

        return mode_path.stem

    def library(
        self,
        identifier="Z0001",
        sequence=SEQ1,
        reads=2000000,
        pf_reads=MISSING,
        metrics_id=None,
        prefix="test_collection",
        number=1,
        unmatched=False,
        zero_byte=False,
        malformed=False
    ):

        stem = (
            f"{prefix}_{number}-"
            f"{identifier}-{sequence}"
        )

        directory = self.input / stem

        directory.mkdir(exist_ok=True)

        basename = stem

        if unmatched:

            basename += "_unmatched"

        cram = directory / f"{basename}.cram"

        cram.write_bytes(
            b"" if zero_byte
            else b"synthetic discovery placeholder"
        )

        metrics = cram.with_suffix(".json")

        if malformed:

            metrics.write_text("{invalid JSON")

        elif reads is not MISSING:

            document = {

                "total_reads": reads,

                "pf_reads": (
                    reads
                    if pf_reads is MISSING
                    else pf_reads
                ),

                "extra_information": {

                    "barcode": (
                        metrics_id
                        if metrics_id is not None
                        else identifier
                    ),

                    "sample":
                        f"{prefix}_{number}"
                }
            }

            metrics.write_text(
                json.dumps(document)
            )

        return cram

    def discover(
        self,
        overrides=None,
        expect_failure=False
    ):

        settings = {

            "prefix": "test_collection",

            "minimum_reads": 1000000
        }

        if overrides:

            settings.update(overrides)

        config = {

            "run": "synthetic_ultima_discovery",

            "mode": str(self.write_test_mode()),

            "paths": {

                "indexes": str(self.indexes)
            },

            "input": {

                "directory": str(self.input),

                "ultima": settings
            },

            "output": {

                "directory": str(self.output)
            }
        }

        path = self.root / "run.json"

        path.write_text(
            json.dumps(config, indent=2)
        )

        process = subprocess.run(

            [
                str(EXECUTABLE),

                "--run-config",
                str(path),

                "--discover-input"
            ],

            capture_output=True,

            text=True,

            env={
                **os.environ,
                "UNIDEX_ROOT": str(ROOT),
                "UNIDEX_MODE_PATH": str(self.root / "modes")
            }
        )

        if expect_failure:

            assert process.returncode != 0, (
                process.stdout
            )

            return process.stderr

        assert process.returncode == 0, (
            process.stderr
            + "\n"
            + process.stdout
        )

        document = json.loads(process.stdout)

        assert document["execution_ready"] is False

        return document

    @staticmethod
    def selection(*wells):

        return {

            "pcr_selection": {

                "indexes": [

                    {
                        "name": "pcr_ultima_test1",
                        "ids": list(wells)
                    }
                ]
            }
        }


@pytest.fixture
def data(tmp_path):

    return DiscoveryFixture(tmp_path)


def representation(document):

    return document[
        "ultima_discovery"
    ]["pcr_representation"]


def selected_ids(document):

    return {

        group["ultima"]["observed_ultima_id"]

        for group in document["input_groups"]
    }


def test_threshold_boundary(data):

    data.library(reads=1000000)

    data.library(
        identifier="Z0002",
        sequence=SEQ2,
        number=2,
        reads=999999
    )

    result = data.discover()

    assert result["group_count"] == 1

    assert selected_ids(result) == {"Z0001"}

    rows = {

        row["observed_ultima_id"]: row

        for row in representation(result)
    }

    assert rows["Z0001"]["status"] == "represented"

    assert (
        rows["Z0002"]["status"]
        == "low_representation"
    )

    assert not rows["Z0002"]["selected"]

    assert (
        rows["Z0002"]["exclusion_reason"]
        == "below_ultima_minimum_reads"
    )


def test_explicit_selection_overrides_threshold(data):

    data.library(reads=529)

    result = data.discover(
        data.selection("A01")
    )

    assert result["group_count"] == 1

    row = representation(result)[0]

    assert row["selected"]

    assert row["expected"]

    assert row["status"] == "low_representation"

    assert row["vendor_total_reads"] == 529


def test_disable_threshold(data):

    data.library(reads=1)

    result = data.discover({

        "minimum_reads": 0
    })

    assert result["group_count"] == 1


@pytest.mark.parametrize(
    "case",
    [
        "missing",
        "malformed",
        "negative",
        "pf_exceeds_total",
        "noninteger"
    ]
)
def test_unreliable_vendor_metrics(data, case):

    kwargs = {

        "missing": {
            "reads": MISSING
        },

        "malformed": {
            "malformed": True
        },

        "negative": {
            "reads": -1
        },

        "pf_exceeds_total": {
            "reads": 100,
            "pf_reads": 200
        },

        "noninteger": {
            "reads": 12.5
        }
    }

    data.library(**kwargs[case])

    result = data.discover()

    assert result["group_count"] == 1

    report = result["ultima_discovery"]

    assert report["unknown_read_count_crams"] == 1

    assert report["candidate_known_read_counts"] == 0

    assert report["warnings"]

    row = representation(result)[0]

    assert row["vendor_total_reads"] is None

    assert row["status"] == "unknown_read_count"

    assert row["selected"]


def test_vendor_zero_reads(data):

    data.library(reads=0)

    result = data.discover()

    assert result["group_count"] == 1

    row = representation(result)[0]

    assert row["status"] == "vendor_zero_reads"

    assert row["vendor_total_reads"] == 0

    assert row["selected"]

    assert result["ultima_discovery"]["warnings"]


def test_missing_expected_well(data):

    data.library()

    result = data.discover(
        data.selection("A01", "A02")
    )

    report = result["ultima_discovery"]

    assert report["expected_pcr_wells"] == 2

    assert report["missing_expected_wells"] == 1

    rows = {

        row["well"]: row

        for row in representation(result)
    }

    assert rows["A01"]["selected"]

    assert rows["A02"]["status"] == "missing"

    assert not rows["A02"]["selected"]

    assert rows["A02"]["cram_path"] is None


def test_unknown_pcr_sequence(data):

    data.library(
        identifier="Z0099",
        sequence=UNKNOWN
    )

    result = data.discover()

    assert result["group_count"] == 1

    row = representation(result)[0]

    assert row["annotation_status"] == "unknown"

    assert row["well"] is None

    assert row["selected"]


def test_ambiguous_plate_annotation(data):

    data.write_plate(

        "pcr_ultima_test2",

        [
            ("B01", SEQ1, "Z0099")
        ]
    )

    data.library()

    result = data.discover()

    assert result["group_count"] == 1

    row = representation(result)[0]

    assert row["annotation_status"] == "ambiguous"

    assert len(row["annotation_candidates"]) == 2

    assert row["well"] is None

    assert row["selected"]


def test_explicit_plate_resolves_annotation(data):

    data.write_plate(

        "pcr_ultima_test2",

        [
            ("B01", SEQ1, "Z0099")
        ]
    )

    data.library()

    result = data.discover(
        data.selection("A01")
    )

    row = representation(result)[0]

    assert row["annotation_status"] == "explicit_match"

    assert row["well"] == "A01"

    assert row["index_set"] == "pcr_ultima_test1"


def test_run_specific_vendor_identifier(data):

    data.library(identifier="Z0099")

    result = data.discover()

    row = representation(result)[0]

    assert row["well"] == "A01"

    assert row["expected_ultima_id"] == "Z0001"

    assert row["observed_ultima_id"] == "Z0099"

    assert result["ultima_discovery"]["warnings"]


def test_metrics_identifier_conflict(data):

    data.library(metrics_id="Z0099")

    error = data.discover(
        expect_failure=True
    )

    assert "conflict" in error.lower()


def test_observed_identifier_conflict(data):

    data.library()

    data.library(
        identifier="Z0001",
        sequence=SEQ2,
        number=2
    )

    error = data.discover(
        expect_failure=True
    )

    assert "conflict" in error.lower()


def test_sequence_with_multiple_identifiers(data):

    data.library()

    data.library(
        identifier="Z0002",
        sequence=SEQ1,
        number=2
    )

    error = data.discover(
        expect_failure=True
    )

    assert "multiple" in error.lower()


def test_incorrect_prefix(data):

    data.library()

    error = data.discover(

        {"prefix": "does_not_exist"},

        expect_failure=True
    )

    assert "no compatible" in error.lower()


def test_prefix_boundary(data):

    data.library()

    data.library(

        identifier="Z0002",

        sequence=SEQ2,

        prefix="test_collection_extra2",

        number=2
    )

    # The underscore is a recognized collection boundary.
    # Use a directly appended suffix to test a true
    # nonmatching prefix.

    data.library(

        identifier="Z0003",

        sequence=SEQ3,

        prefix="test_collection2",

        number=3
    )

    result = data.discover()

    assert "Z0003" not in selected_ids(result)

    assert "Z0001" in selected_ids(result)


def test_unmatched_cram_excluded(data):

    data.library()

    data.library(unmatched=True)

    result = data.discover()

    assert result["group_count"] == 1

    assert any(

        row["path"].endswith("_unmatched.cram")

        for row in result["excluded_files"]
    )


def test_zero_byte_cram_rejected(data):

    data.library(zero_byte=True)

    error = data.discover(
        expect_failure=True
    )

    assert "empty input file" in error.lower()


def test_explicit_subset_excludes_other_wells(data):

    data.library()

    data.library(

        identifier="Z0002",

        sequence=SEQ2,

        number=2
    )

    result = data.discover(
        data.selection("A01")
    )

    assert selected_ids(result) == {"Z0001"}

    assert any(

        row["reason"] == "pcr_not_selected"

        for row in result["excluded_files"]
    )


def test_all_libraries_below_threshold(data):

    data.library(reads=100)

    error = data.discover(
        expect_failure=True
    )

    assert "no compatible" in error.lower()
