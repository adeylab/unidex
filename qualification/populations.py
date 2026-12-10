"""Automatic barcode population generation."""

from itertools import combinations
import json
import math


def selection_key(selection):

    return json.dumps(
        selection,
        sort_keys=True,
        separators=(",", ":")
    )


def populations(definition, exhaustive_limit=4):

    compatible = definition.get(
        "compatible_indexes", []
    )

    selected = definition.get(
        "indexes", []
    )

    inline = definition.get("sequences")

    candidates = []

    if selected or inline:

        candidates.append((
            "default_selection",
            selected
        ))

    if not compatible:

        return [
            {
                "name": name,
                "indexes": indexes,
                "aliases": []
            }
            for name, indexes in candidates
        ]

    n = len(compatible)

    if n <= exhaustive_limit:

        sizes = range(1, n + 1)

    else:

        sizes = sorted({1, 2, n})

    for size in sizes:

        for indices in combinations(range(n), size):

            indexes = [
                compatible[i]
                for i in indices
            ]

            name = (
                "compatible_union"
                if size == n
                else "sets_" + "_".join(
                    str(i+1) for i in indices
                )
            )

            candidates.append((name, indexes))

    unique = {}

    for name, indexes in candidates:

        key = selection_key(indexes)

        if key in unique:

            unique[key]["aliases"].append(name)

        else:

            unique[key] = {
                "name": name,
                "indexes": indexes,
                "aliases": []
            }

    return list(unique.values())


def molecular_capacity(resolved_mode):

    counts = {}

    metadata_roles = []

    for role, barcode in resolved_mode[
        "barcodes"
    ].items():

        whitelist = barcode.get("whitelist")

        if whitelist is None:

            metadata_roles.append(role)

            continue

        entries = whitelist["entries"]

        counts[role] = len({
            entry["matching_sequence"]
            for entry in entries
        })

    return {
        "sequence_barcode_counts": counts,
        "sequence_barcode_combinations": math.prod(
            counts.values()
        ),
        "metadata_roles": metadata_roles,
        "full_capacity_requires_metadata_counts": bool(
            metadata_roles
        )
    }
