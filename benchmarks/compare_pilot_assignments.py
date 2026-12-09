#!/usr/bin/env python3

import json
import sys
from collections import Counter
from pathlib import Path

root = Path(sys.argv[1])


def load_trace(name):

    path = root / f"{name}.reads.jsonl"

    records = {}

    with path.open() as handle:

        for line in handle:

            row = json.loads(line)

            ordinal = row["ordinal"]

            assert ordinal not in records

            records[ordinal] = row

    return records


baseline = load_trace("A_baseline")

for name in [
    "B_internal5",
    "C_relaxed",
    "D_permissive",
]:

    current = load_trace(name)

    assert baseline.keys() == current.keys()

    counts = Counter()

    rescued_from = Counter()

    lost_to = Counter()

    changed_roles = Counter()

    examples = []

    for ordinal, a in baseline.items():

        b = current[ordinal]

        assigned_a = a["status"] == "assigned"

        assigned_b = b["status"] == "assigned"

        if assigned_a and assigned_b:

            barcode_changed = (
                a["barcodes"] != b["barcodes"]
            )

            boundary_changed = (
                a["retained"] != b["retained"]
            )

            if barcode_changed:

                counts["barcode_changed"] += 1

                for role in a["barcodes"]:

                    if (
                        a["barcodes"][role]
                        != b["barcodes"].get(role)
                    ):

                        changed_roles[role] += 1

                if boundary_changed:

                    counts[
                        "barcode_and_boundary_changed"
                    ] += 1

                if len(examples) < 5:

                    examples.append({
                        "ordinal": ordinal,
                        "baseline_barcodes": a["barcodes"],
                        "new_barcodes": b["barcodes"],
                        "baseline_score":
                            a["architecture_score"],
                        "new_score":
                            b["architecture_score"],
                        "baseline_retained": a["retained"],
                        "new_retained": b["retained"],
                    })

            elif boundary_changed:

                counts["boundary_only_changed"] += 1

            else:

                counts["unchanged_assignment"] += 1

        elif not assigned_a and assigned_b:

            counts["rescued"] += 1

            rescued_from[
                a["status"]
                + ":" + a["failed_component"]
            ] += 1

        elif assigned_a and not assigned_b:

            counts["lost"] += 1

            lost_to[
                b["status"]
                + ":" + b["failed_component"]
            ] += 1

        else:

            counts["both_rejected"] += 1

    print("\n=== A_baseline vs", name, "===")

    for key in [
        "unchanged_assignment",
        "boundary_only_changed",
        "barcode_changed",
        "barcode_and_boundary_changed",
        "rescued",
        "lost",
        "both_rejected",
    ]:

        print(f"{key:34s} {counts[key]:10,d}")

    print("\nNet assigned gain:",
          counts["rescued"] - counts["lost"])

    print("Rescued from:", dict(rescued_from))

    print("Lost to:", dict(lost_to))

    print("Changed barcode roles:", dict(changed_roles))

    if examples:

        print("\nExamples of changed barcode assignments:")

        print(json.dumps(examples, indent=2))

    else:

        print("\nNo previously assigned barcode changes.")

print("\nPAIRED_READ_COMPARISON=COMPLETE")
