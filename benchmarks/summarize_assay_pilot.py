#!/usr/bin/env python3

import json
import sys
from pathlib import Path


data = json.loads(
    Path(sys.argv[1]).read_text()
)


print("=== Compiled assay ===")

compiled = data["compiled_assay"]

print("Mode:", compiled["name"])

for stream in compiled["streams"]:

    print("\nStream:", stream["name"])

    for component in stream["components"]:

        print(
            component["id"],
            component["type"],
            {
                key: value
                for key, value in component.items()
                if key not in ("id", "type", "lookup")
            }
        )


print("\n=== Assignment summary ===")

for key in [
    "physical_records",
    "attempted",
    "assigned",
    "assigned_fraction_physical",
    "assigned_fraction_attempted",
    "retained_bases",
    "observed_barcode_combinations"
]:

    print(f"{key}: {data[key]}")


for section in [
    "input_status",
    "assay_status",
    "failure_locations",
    "read_groups",
    "trim_status",
    "trim_event_counts",
    "trim_bases_removed",
    "barcode_observations_with_N"
]:

    print(f"\n=== {section} ===")

    for key, value in sorted(
        data.get(section, {}).items(),
        key=lambda item: -item[1]
    ):

        print(f"{key:45s} {value:12,d}")


print("\n=== Barcode assignments ===")

for role, stats in data.get("barcodes", {}).items():

    print("\n", role)

    print(
        "Unique observed:",
        stats["observed_unique_barcodes"]
    )

    print("Distances:", stats["distances"])

    print(
        "Observed lengths:",
        stats["observed_lengths"]
    )

    print("Top ten barcodes:")

    for barcode, count in sorted(
        stats["counts"].items(),
        key=lambda item: -item[1]
    )[:10]:

        print(f"  {barcode:16s} {count:10,d}")


print("\n=== Component lengths ===")

for component, counts in data.get(
    "component_lengths", {}
).items():

    if "insert" not in component:

        print(component, counts)


print("\n=== Component matching distances ===")

for component, counts in data.get(
    "component_distances", {}
).items():

    print(component, counts)


for section in [
    "raw_lengths",
    "retained_lengths",
    "architecture_scores",
    "candidate_extensions",
    "active_states",
    "timing"
]:

    print(f"\n=== {section} ===")

    print(
        json.dumps(
            data[section],
            indent=2
        )
    )


print("\nASSAY_PILOT_SUMMARY=COMPLETE")
