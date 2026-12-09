#!/usr/bin/env python3

import json
import subprocess
import sys

from collections import Counter
from pathlib import Path


source_path = Path(sys.argv[1])
output_path = Path(sys.argv[2])
trace_path = Path(sys.argv[3])
summary_path = Path(sys.argv[4])

summary = json.loads(summary_path.read_text())

trace = {}

with trace_path.open() as handle:

    for line in handle:

        row = json.loads(line)

        ordinal = row["ordinal"]

        assert ordinal not in trace

        trace[ordinal] = row


def sam_records(path):

    process = subprocess.Popen(
        ["samtools", "view", str(path)],
        stdout=subprocess.PIPE,
        text=True,
    )

    return process


source = sam_records(source_path)

output = sam_records(output_path)

counts = Counter()

names = set()

lengths = []

validated = 0

try:

    for ordinal in range(
        1, summary["physical_records"] + 1
    ):

        source_line = source.stdout.readline()

        assert source_line, (
            "Source ended prematurely", ordinal
        )

        expected = trace.get(ordinal)

        if (
            expected is None
            or expected["status"] != "assigned"
        ):
            continue

        output_line = output.stdout.readline()

        assert output_line, (
            "Output ended prematurely", ordinal
        )

        raw = source_line.rstrip("\n").split("\t")

        observed = output_line.rstrip("\n").split("\t")

        barcodes = expected["barcodes"]

        combination = "-".join(
            barcodes[role]
            for role in ["PCR", "LIG", "TN5"]
        )

        counts[combination] += 1

        expected_name = (
            f"{combination}:{counts[combination]}"
        )

        assert observed[0] == expected_name, (
            ordinal, observed[0], expected_name
        )

        assert observed[0] not in names

        names.add(observed[0])

        assert int(observed[1]) == 4, (
            ordinal, observed[1]
        )

        interval = expected["retained"]["R1"]

        begin = interval["begin"]

        end = interval["end"]

        expected_sequence = raw[9][begin:end]

        expected_quality = raw[10][begin:end]

        assert observed[9] == expected_sequence, (
            "Sequence mismatch", ordinal
        )

        assert observed[10] == expected_quality, (
            "Quality mismatch", ordinal
        )

        assert len(observed[9]) == len(observed[10])

        tags = {}

        for field in observed[11:]:

            tag, kind, value = field.split(":", 2)

            tags[tag] = (kind, value)

        assert tags["RG"] == ("Z", barcodes["PCR"])

        assert tags["ba"] == ("Z", barcodes["LIG"])

        assert tags["bb"] == ("Z", barcodes["TN5"])

        lengths.append(len(observed[9]))

        validated += 1

    assert output.stdout.readline() == "", (
        "Unexpected additional output records"
    )

    assert output.wait() == 0

finally:

    # Only the initial source records are needed.
    # Stop reading the much larger source CRAM.

    source.stdout.close()

    if source.poll() is None:
        source.terminate()

    source.wait()

    output.stdout.close()

    if output.poll() is None:
        output.terminate()

    output.wait()


assert validated == summary["assigned"]

assert validated == summary["written"]

assert sum(lengths) == summary["retained_bases"]

assert len(counts) == summary["unique_barcode_combinations"]

assert dict(counts) == summary["cell_read_counts"]

print("=== Independent CRAM output validation ===")

print("Records validated:", validated)

print("Unique output names:", len(names))

print("Unique barcode combinations:", len(counts))

print("Retained bases:", sum(lengths))

print("Minimum length:", min(lengths))

print("Maximum length:", max(lengths))

print("Mean length:", sum(lengths) / len(lengths))

print("Read names: PASS")

print("Per-combination counters: PASS")

print("Alignment flags: PASS")

print("Barcode tags: PASS")

print("Genomic sequences: PASS")

print("Base qualities: PASS")

print("Physical record ordering: PASS")

print("CRAM_PILOT_EQUIVALENCE=PASS")
