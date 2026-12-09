#!/usr/bin/env python3

import json
import sys
from collections import Counter
from pathlib import Path

root = Path(sys.argv[1])
decoder = json.JSONDecoder()

for path in sorted(root.glob("*.reads.jsonl")):

    print("\n=== Repairing", path.name, "===")

    text = path.read_text()
    rows = []
    position = 0
    separators = Counter()

    while position < len(text):

        if text[position].isspace():
            position += 1
            continue

        if text[position] != "{":

            start = position

            while (
                position < len(text)
                and text[position] != "{"
            ):
                position += 1

            separators[text[start:position]] += 1
            continue

        row, end = decoder.raw_decode(
            text, position
        )

        rows.append(row)
        position = end

    # Validate against the completed pilot.

    name = path.name.removesuffix(".reads.jsonl")

    summary = json.loads(
        (root / f"{name}.pilot.json").read_text()
    )

    ordinals = [row["ordinal"] for row in rows]

    assert len(rows) == summary["attempted"], (
        name,
        len(rows),
        summary["attempted"]
    )

    assert len(set(ordinals)) == len(ordinals)

    assert ordinals == sorted(ordinals)

    assert all(
        1 <= n <= summary["physical_records"]
        for n in ordinals
    )

    observed = Counter(
        row["status"] for row in rows
    )

    assert observed == Counter(
        summary["assay_status"]
    ), (name, observed, summary["assay_status"])

    for row in rows:

        if row["status"] == "assigned":

            assert set(row["barcodes"]) == {
                "PCR", "LIG", "TN5"
            }

            assert "R1" in row["retained"]

    assert observed["assigned"] == summary["assigned"]

    backup = path.with_name(
        path.name + ".original"
    )

    if not backup.exists():
        backup.write_bytes(path.read_bytes())

    temporary = path.with_name(
        path.name + ".repaired.tmp"
    )

    with temporary.open("w") as handle:

        for row in rows:

            handle.write(
                json.dumps(row, separators=(",", ":"))
                + "\n"
            )

    temporary.replace(path)

    print("Recovered records:", len(rows))
    print("Assignment counts:", dict(observed))
    print("Unexpected separators:", dict(separators))
    print("Original preserved:", backup.name)
    print("PASS")

print("\nPILOT_TRACE_REPAIR=PASS")
