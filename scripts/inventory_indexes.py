#!/usr/bin/env python3

"""Inventory header-based UniDex index registries."""

import argparse
import csv
import json
import re

from collections import Counter, defaultdict
from pathlib import Path


DNA = re.compile(r"^[ACGTN]+$", re.IGNORECASE)

IDENTIFIER = re.compile(r"^[A-Za-z0-9_.-]+$")


def inventory(path, id_column, sequence_column):

    headers = None

    sequences = Counter()

    lengths = Counter()

    ids = defaultdict(set)

    metadata_values = defaultdict(set)

    identifier_metadata = {}

    errors = []

    entries = 0

    for number, raw in enumerate(

        path.read_text(
            encoding="utf-8-sig"
        ).splitlines(),

        1
    ):

        if (

            not raw.strip()

            or raw.lstrip().startswith("#")
        ):

            continue

        fields = [

            value.strip()

            for value in raw.split("\t")
        ]

        if headers is None:

            headers = fields

            if len(headers) != len(set(headers)):

                errors.append(
                    (number, "Duplicate column names")
                )

            if not all(
                IDENTIFIER.fullmatch(h)
                for h in headers
            ):

                errors.append(
                    (number, "Invalid column names")
                )

            if sequence_column not in headers:

                errors.append(
                    (number, "Missing sequence column")
                )

            if errors:
                break

            continue

        if len(fields) != len(headers):

            errors.append(
                (number, "Incorrect number of columns")
            )

            continue

        row = dict(zip(headers, fields))

        sequence = row[sequence_column].upper()

        if not DNA.fullmatch(sequence):

            errors.append(
                (number, "Invalid nucleotide sequence")
            )

            continue

        identifier = row.get(id_column)

        if (
            identifier is not None
            and not IDENTIFIER.fullmatch(identifier)
        ):

            errors.append(
                (number, "Invalid barcode ID")
            )

            continue

        metadata = {

            key: value

            for key, value in row.items()

            if key not in {
                id_column,
                sequence_column
            }
        }

        if identifier is not None:

            ids[identifier].add(sequence)

            previous = identifier_metadata.setdefault(
                identifier,
                metadata
            )

            if previous != metadata:

                errors.append(

                    (
                        number,
                        f"Conflicting metadata: {identifier}"
                    )
                )

        for key, value in metadata.items():

            if value:

                metadata_values[key].add(value)

        entries += 1

        sequences[sequence] += 1

        lengths[len(sequence)] += 1

    if not entries:

        errors.append(
            (0, "No valid index entries")
        )

    conflicts = sum(

        len(values) > 1

        for values in ids.values()
    )

    return {

        "file": path.name,

        "entries": entries,

        "unique_sequences": len(sequences),

        "unique_ids": len(ids),

        "sequence_lengths": dict(
            sorted(lengths.items())
        ),

        "duplicate_sequence_rows":
            entries - len(sequences),

        "conflicting_ids": conflicts,

        "columns": headers or [],

        "metadata_columns": [

            name

            for name in (headers or [])

            if name not in {
                id_column,
                sequence_column
            }
        ],

        "metadata_unique_values": {

            key: len(values)

            for key, values
            in metadata_values.items()
        },

        "invalid_rows": len(errors),

        "errors": errors[:20]
    }


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--indexes",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--output",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--config",
        type=Path,
        default=(
            Path(__file__).resolve().parent.parent
            / "unidex.json"
        )
    )

    args = parser.parse_args()

    config = json.loads(
        args.config.read_text()
    )

    registry = config.get("index_registry", {})

    columns = registry.get("columns", {})

    id_column = columns.get("id", "id")

    sequence_column = columns.get(
        "sequence", "sequence"
    )

    extensions = registry.get(
        "extensions",
        [".tsv", ".txt"]
    )

    extensions = {

        value if value.startswith(".")
        else "." + value

        for value in extensions
    }

    files = sorted(

        path

        for path in args.indexes.iterdir()

        if path.is_file()

        and path.suffix in extensions
    )

    if not files:

        parser.error("No index files found")

    results = [

        inventory(
            path,
            id_column,
            sequence_column
        )

        for path in files
    ]

    args.output.parent.mkdir(

        parents=True,

        exist_ok=True
    )

    fields = list(results[0])

    with args.output.open("w") as handle:

        writer = csv.DictWriter(

            handle,

            fieldnames=fields,

            delimiter="\t"
        )

        writer.writeheader()

        for result in results:

            writer.writerow({

                key: (
                    json.dumps(value)
                    if isinstance(value, (dict, list))
                    else value
                )

                for key, value in result.items()
            })

    print("=== Header-based index inventory ===")

    for result in results:

        print(

            f"{result['file']:40s}",

            f"{result['entries']:6,d}",

            f"lengths={result['sequence_lengths']}",

            f"metadata={result['metadata_columns']}",

            f"invalid={result['invalid_rows']}"
        )

    print("\nIndex files:", len(results))

    print(

        "Total entries:",

        sum(r["entries"] for r in results)
    )

    invalid = [

        result

        for result in results

        if result["invalid_rows"]

        or result["conflicting_ids"]
    ]

    if invalid:

        for result in invalid:

            print(json.dumps(result, indent=2))

        raise SystemExit("INDEX_INVENTORY=FAIL")

    print("INDEX_INVENTORY=PASS")


if __name__ == "__main__":

    main()
