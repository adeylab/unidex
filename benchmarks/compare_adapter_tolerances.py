#!/usr/bin/env python3

import json
import sys
from pathlib import Path

root = Path(sys.argv[1])

names = [
    "A_baseline",
    "B_internal5",
    "C_relaxed",
    "D_permissive",
]

data = {
    name: json.loads(
        (root / f"{name}.pilot.json").read_text()
    )
    for name in names
}

assert all(
    row["physical_records"] == 10000
    for row in data.values()
)

print("=== Assignment comparison ===")

print(
    f"{'Metric':34s}"
    + "".join(f"{name:>18s}" for name in names)
)

metrics = {
    "Assigned": lambda d: d["assigned"],
    "Assigned %": lambda d:
        round(100 * d["assigned_fraction_physical"], 2),
    "Invalid architecture": lambda d:
        d["assay_status"].get("invalid_architecture", 0),
    "Ambiguous barcode": lambda d:
        d["assay_status"].get("ambiguous_barcode", 0),
    "Ambiguous proximal boundary": lambda d:
        d["assay_status"].get("ambiguous_boundary", 0),
    "Ambiguous trimming boundary": lambda d:
        d["trim_status"].get(
            "R1.ambiguous_adapter_boundary", 0
        ),
    "Too short": lambda d:
        d["trim_status"].get("R1.too_short", 0),
    "Unique barcode combinations": lambda d:
        d["observed_barcode_combinations"],
    "Retained bases": lambda d:
        d["retained_bases"],
    "Mean retained length": lambda d:
        round(
            d["retained_lengths"]["R1"]["mean"], 2
        ),
    "Median retained length": lambda d:
        d["retained_lengths"]["R1"]["median"],
    "Physical reads/s": lambda d:
        round(
            d["timing"]["physical_records_per_second"]
        ),
    "Assay seconds": lambda d:
        round(d["timing"]["assay_seconds"], 3),
    "Mean candidate extensions": lambda d:
        round(d["candidate_extensions"]["mean"], 2),
    "Mean active states": lambda d:
        round(d["active_states"]["mean"], 2),
}

for label, fn in metrics.items():

    print(
        f"{label:34s}"
        + "".join(
            f"{fn(data[name]):>18}"
            for name in names
        )
    )

print("\n=== Architecture failures by component ===")

for component in [
    "prefix", "LIG", "internal", "TN5", "mosaic_end"
]:

    print(
        f"{component:34s}"
        + "".join(
            f"{data[name]['failure_locations'].get(
                'invalid_architecture:R1:' + component, 0
            ):>18}"
            for name in names
        )
    )

print("\n=== Observed component distances ===")

for name in names:

    print("\n", name)

    for component in [
        "prefix", "LIG", "internal", "TN5", "mosaic_end"
    ]:

        counts = data[name]["component_distances"].get(
            "R1." + component, {}
        )

        print(component, counts)

print("\nADAPTER_TOLERANCE_SUMMARY=COMPLETE")
