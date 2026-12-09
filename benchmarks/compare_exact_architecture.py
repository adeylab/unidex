#!/usr/bin/env python3

import json
import sys

from itertools import zip_longest
from pathlib import Path

root = Path(sys.argv[1])

scalar = json.loads(
    (root / "scalar.pilot.json").read_text()
)

optimized = json.loads(
    (root / "optimized.pilot.json").read_text()
)

print("=== Aggregate equivalence ===")

keys = [

    "physical_records",
    "attempted",
    "assigned",
    "retained_bases",
    "input_status",
    "assay_status",
    "failure_locations",
    "trim_status",
    "trim_event_counts",
    "trim_bases_removed",
    "read_groups",
    "barcodes",
    "component_lengths",
    "component_distances",
    "retained_lengths",
    "architecture_scores",
    "observed_barcode_combinations",
    "barcode_observations_with_N",
    "examples",
]

for key in keys:

    assert scalar.get(key) == optimized.get(key), key

    print(key, "PASS")

assert scalar["physical_records"] == 100000

assert scalar["assigned"] == 82352

print("\n=== Individual read equivalence ===")

compared = 0
mismatches = 0

with (
    (root / "scalar.reads.jsonl").open() as a,
    (root / "optimized.reads.jsonl").open() as b,
    (root / "trace_mismatches.jsonl").open("w") as out,
):

    for x, y in zip_longest(a, b):

        assert x is not None and y is not None, (
            "Trace record count mismatch"
        )

        x = json.loads(x)
        y = json.loads(y)

        assert x["ordinal"] == y["ordinal"]

        compared += 1

        if x != y:

            mismatches += 1

            out.write(
                json.dumps({
                    "scalar": x,
                    "optimized": y
                }) + "\n"
            )

print("Compared:", compared)
print("Mismatches:", mismatches)

assert compared == scalar["attempted"]

assert mismatches == 0

print("PER_READ_EQUIVALENCE=PASS")


print("\n=== Exact fast-path utilization ===")

fast_counts = optimized.get(
    "exact_fast_path_streams", {}
)

for stream, count in fast_counts.items():

    print(
        stream,
        count,
        f"({100 * count / optimized['physical_records']:.2f}%)"
    )

print("\n=== Computational diagnostics ===")

for key in ["candidate_extensions", "active_states"]:

    print("\n", key)

    print(
        "Reference:",
        scalar[key]
    )

    print(
        "Optimized:",
        optimized[key]
    )

print("\n=== Performance comparison ===")

print(
    f"{'Metric':35s}"
    f"{'Scalar':>14s}"
    f"{'Optimized':>14s}"
    f"{'Speedup':>12s}"
)

for key in [

    "assay_seconds",

    "processing_seconds",

    "physical_records_per_second",

    "reading_seconds",

    "aggregation_seconds",

    "initialization_seconds",

]:

    a = scalar["timing"][key]

    b = optimized["timing"][key]

    if key.endswith("_per_second"):

        speedup = b / a if a else float("nan")

    else:

        speedup = a / b if b else float("nan")

    print(
        f"{key:35s}"
        f"{a:14.4f}"
        f"{b:14.4f}"
        f"{speedup:11.3f}x"
    )

print("\nAssigned reads:", optimized["assigned"])

print(
    "Assay-only physical reads/s:",
    round(
        optimized["physical_records"]
        / optimized["timing"]["assay_seconds"]
    )
)

print("\nEXACT_ARCHITECTURE_EQUIVALENCE=PASS")
