"""Unit tests for UniDex discovery reporting."""

import importlib.util

from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]

spec = importlib.util.spec_from_file_location(
    "discovery_dashboard",
    ROOT / "reporting/discovery_dashboard.py"
)

dashboard = importlib.util.module_from_spec(spec)

spec.loader.exec_module(dashboard)


def row(
    reads,
    selected=True,
    path="input.cram",
    well="B06"
):

    return {
        "index_set": "pcr_ultima_plate1",
        "well": well,
        "observed_ultima_id": "Z0018",
        "vendor_total_reads": reads,
        "selected": selected,
        "cram_path": path
    }


def test_multi_file_well_aggregation():

    rows = [
        row(100, path="wafer1.cram"),
        row(200, path="wafer2.cram"),
        row(300, path="wafer3.cram")
    ]

    result = dashboard.aggregate_wells(rows)

    well = result[
        ("pcr_ultima_plate1", "B06")
    ]

    assert well["reads"] == 600
    assert well["selected_reads"] == 600
    assert well["physical"] == 3
    assert well["selected"] == 3


def test_selected_and_excluded_counts():

    rows = [
        row(100),
        row(200, selected=False)
    ]

    result = dashboard.aggregate_wells(rows)

    well = result[
        ("pcr_ultima_plate1", "B06")
    ]

    assert well["reads"] == 300
    assert well["selected_reads"] == 100
    assert well["physical"] == 2
    assert well["selected"] == 1


def test_unknown_counts_not_zero():

    rows = [
        row(100),
        row(None)
    ]

    result = dashboard.aggregate_wells(rows)

    well = result[
        ("pcr_ultima_plate1", "B06")
    ]

    assert well["reads"] == 100
    assert well["known"] == 1
    assert well["unknown"] == 1


def test_missing_well_not_physical_file():

    missing = row(
        None,
        selected=False,
        path=None
    )

    missing["status"] = "missing"

    result = dashboard.aggregate_wells(
        [missing]
    )

    well = result[
        ("pcr_ultima_plate1", "B06")
    ]

    assert well["missing"]
    assert well["physical"] == 0


def test_known_zero_count():

    result = dashboard.aggregate_wells(
        [row(0)]
    )

    well = result[
        ("pcr_ultima_plate1", "B06")
    ]

    assert well["reads"] == 0
    assert well["known"] == 1
    assert well["unknown"] == 0


def test_pcr_aggregation_selected_only():

    rows = [
        row(100),
        row(200),
        row(300, selected=False)
    ]

    result = dashboard.aggregate_pcr(rows)

    assert result["Z0018"]["reads"] == 300
    assert result["Z0018"]["files"] == 2


def test_wafer_metadata_preserved():

    entry = row(100)

    entry["source_metadata"] = {
        "wafer": "wafer1"
    }

    assert (
        dashboard.wafer_label(entry)
        == "wafer1"
    )


def test_missing_wafer_not_inferred():

    assert dashboard.wafer_label(
        row(100)
    ) is None


def test_unannotated_well_not_invented():

    entry = row(100)

    entry["well"] = None

    assert dashboard.aggregate_wells(
        [entry]
    ) == {}
