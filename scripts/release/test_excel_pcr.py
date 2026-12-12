"""Acceptance tests for Ultima Excel PCR discovery controls."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

from openpyxl import load_workbook

p = argparse.ArgumentParser()
p.add_argument("--output-dir", type=Path, required=True)
a = p.parse_args()

a.output_dir.mkdir(parents=True, exist_ok=True)

root = Path(tempfile.mkdtemp(
    prefix="pcr_acceptance_", dir=a.output_dir
))

def run(*args, expect_failure=False):
    proc = subprocess.run(
        ["unidex", *map(str, args)],
        capture_output=True, text=True
    )

    if expect_failure:
        assert proc.returncode != 0, "Unexpected success"
        return proc.stderr + proc.stdout

    if proc.returncode:
        raise RuntimeError(proc.stderr + proc.stdout)

    return proc.stdout

def metadata(wb):
    return json.loads("".join(
        row[0]
        for row in wb["_UniDex"].iter_rows(values_only=True)
        if row[0]
    ))

template = root / "ultima_template.xlsx"

run(
    "--generate-config", "sciMET_ultima_UG100",
    "--output", template
)

cases = {
    "Automatic": None,
    "All": {"indexes": ["pcr_ultima_plate1"]},
    "Subset": {
        "indexes": [{
            "name": "pcr_ultima_plate1",
            "ids": ["B06", "D06", "D07"]
        }]
    }
}

for choice, expected in cases.items():

    wb = load_workbook(template)
    meta = metadata(wb)
    settings = meta["pcr_selection"]

    assert len(settings["cells"]) == 96
    assert "pcr_ultima_plate1" in meta["indices"]
    assert "PCR" not in meta["roles"]

    for sheet, row, path, kind in meta["fields"]:
        if path == ["run"]:
            wb[sheet].cell(row, 2, "excel_pcr_test")

        if path == ["input", "manifest"]:
            assert sheet == "Advanced Settings"

    assert (
        meta["partition_dropdown"]["custom_sheet"]
        == "Advanced Settings"
    )

    ws = wb["Barcode Selection"]
    ws[settings["choice"]] = choice
    ws[settings["threshold"]] = 2000000

    if choice == "Subset":
        for well, coord in settings["cells"]:
            if well in ("B06", "D06", "D07"):
                ws[coord] = "All"

    book = root / (choice + ".xlsx")
    wb.save(book)
    wb.close()

    run("--run-config", book, "--validate")

    config = root / (choice + ".json")
    run("--convert-config", book, "--output", config)

    data = json.loads(config.read_text())
    ultima = data["input"]["ultima"]

    assert ultima.get("pcr_selection") == expected, ultima
    assert ultima["minimum_reads"] == 2000000

    reverse = root / (choice + ".reverse.xlsx")
    back = root / (choice + ".reverse.json")

    run("--convert-config", config, "--output", reverse)
    run("--convert-config", reverse, "--output", back)

    actual = json.loads(back.read_text())
    data.pop("_comment_excel", None)
    actual.pop("_comment_excel", None)

    assert actual == data, (actual, data)

    print(choice + ": VALIDATION / CONVERSION / ROUND TRIP PASS")

# Invalid empty subset.
wb = load_workbook(template)
meta = metadata(wb)

for sheet, row, path, kind in meta["fields"]:
    if path == ["run"]:
        wb[sheet].cell(row, 2, "invalid_pcr_test")

settings = meta["pcr_selection"]
ws = wb["Barcode Selection"]
ws[settings["choice"]] = "Subset"

invalid = root / "empty_subset.xlsx"
wb.save(invalid)
wb.close()

message = run(
    "--run-config", invalid, "--validate",
    expect_failure=True
)

assert "select at least one well" in message
print("EMPTY_SUBSET_REJECTION=PASS")

# Ensure Illumina does not receive an Ultima PCR grid.
illumina = root / "illumina.xlsx"

run(
    "--generate-config", "sciMETv3_Illumina",
    "--output", illumina
)

wb = load_workbook(illumina)
assert "pcr_selection" not in metadata(wb)
wb.close()

print("ILLUMINA_COMPATIBILITY=PASS")
print("EXCEL_PCR_ACCEPTANCE=PASS")
print("Artifacts:", root)
