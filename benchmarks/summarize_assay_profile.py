#!/usr/bin/env python3

import json
import sys
from pathlib import Path


root = Path(sys.argv[1])

release = json.loads(
    (root / "release_100k.json").read_text()
)

profile = json.loads(
    (root / "profile_100k.json").read_text()
)


print("=== Profiling result equivalence ===")

for key in [

    "physical_records",

    "attempted",

    "assigned",

    "retained_bases",

    "assay_status",

    "failure_locations",

    "trim_status",

    "trim_event_counts",

    "trim_bases_removed",

    "barcodes",

    "component_lengths",

    "component_distances",

    "retained_lengths",

    "architecture_scores",

    "candidate_extensions",

    "active_states",

    "observed_barcode_combinations",

]:

    assert release[key] == profile[key], key

    print(key, "PASS")


print("\nPROFILE_RESULT_EQUIVALENCE=PASS")


print("\n=== Overall performance ===")

for name, data in [

    ("Release", release),

    ("Profile", profile)

]:

    timing = data["timing"]

    print("\n", name)

    print("Physical reads:", data["physical_records"])

    print("Assigned:", data["assigned"])

    print(
        "Assigned fraction:",
        data["assigned_fraction_physical"]
    )

    for key, value in timing.items():

        print(f"{key:35s} {value:12.4f}")


print(
    "\nAssay instrumentation overhead:",
    round(
        profile["timing"]["assay_seconds"]
        / release["timing"]["assay_seconds"],
        3
    ),
    "x"
)


p = profile["profiling"]

total = p["assay_total"]["seconds"]


print("\n=== Inclusive profiling times ===")

print(
    f"{'Region':28s}"
    f"{'Calls':>14s}"
    f"{'Seconds':>12s}"
    f"{'% assay':>12s}"
    f"{'ns/call':>14s}"
)

for key, values in sorted(
    p.items(),
    key=lambda item: -item[1]["seconds"]
):

    if not values["calls"]:
        continue

    print(
        f"{key:28s}"
        f"{values['calls']:14,d}"
        f"{values['seconds']:12.4f}"
        f"{100 * values['seconds'] / total:12.2f}"
        f"{values['mean_nanoseconds']:14.2f}"
    )


def seconds(name):

    return p[name]["seconds"]


major = {

    "Joint architecture parser":
        seconds("joint_parser"),

    "Trimming":
        seconds("trimming_total"),

    "Record extraction":
        seconds("record_extraction"),

    "Other assay overhead":
        total
        - seconds("joint_parser")
        - seconds("trimming_total")
        - seconds("record_extraction"),

}


print("\n=== Major assay cost breakdown ===")

for label, value in major.items():

    print(
        f"{label:35s}"
        f"{value:12.4f} s"
        f"{100 * value / total:10.2f}%"
    )


print("\n=== Joint parser cost breakdown ===")

parser = seconds("joint_parser")

candidate = seconds("candidate_generation")

for label, value in [

    ("Candidate generation", candidate),

    ("State management and path selection",
        parser - candidate),

]:

    print(
        f"{label:40s}"
        f"{value:12.4f} s"
        f"{100 * value / parser:10.2f}%"
    )


print("\n=== Trimming cost breakdown ===")

trimming = seconds("trimming_total")

components = {

    "Distal adapter search":
        seconds("distal_trimming"),

    "Residual adapter cleanup":
        seconds("residual_trimming"),

    "Internal adapter cleanup":
        seconds("internal_trimming"),

    "Quality trimming":
        seconds("quality_trimming"),

}

components["Other trimming overhead"] = (
    trimming - sum(components.values())
)

for label, value in components.items():

    print(
        f"{label:35s}"
        f"{value:12.4f} s"
        f"{100 * value / trimming:10.2f}%"
    )


print("\n=== Matching calls per physical read ===")

for key in [

    "barcode_matching",

    "adapter_matching",

    "candidate_generation",

]:

    print(
        f"{key:30s}",
        round(
            p[key]["calls"]
            / profile["physical_records"],
            2
        )
    )


print("\nASSAY_PROFILE_SUMMARY=COMPLETE")
