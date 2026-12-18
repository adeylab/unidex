#!/usr/bin/env python3

"""Read-only inventory of existing UniDex index files."""

import argparse
import csv
import re

from collections import Counter, defaultdict
from pathlib import Path


DNA = re.compile(r"^[ACGTN]+$", re.IGNORECASE)


def is_dna(value):
    return bool(DNA.fullmatch(value))


def is_integer(value):
    return bool(re.fullmatch(r"[0-9]+", value))


def inventory(path):
    rows = []
    widths = Counter()
    sequence_lengths = Counter()
    layouts = Counter()

    sequences = Counter()
    ids = defaultdict(set)
    sequence_ids = defaultdict(set)

    invalid_rows = []
    header_rows = 0

    for line_no, line in enumerate(
        path.read_text(
            encoding="utf-8-sig"
        ).splitlines(),
        1
    ):
        line = line.strip()

        if not line or line.startswith("#"):
            continue

        fields = line.split()
        widths[len(fields)] += 1

        # Recognize conventional header labels.
        lowered = [field.lower() for field in fields]

        if (
            lowered[-1] in {
                "sequence",
                "seq",
                "barcode",
                "index_sequence"
            }
            and not is_dna(fields[-1])
            and not rows
        ):
            header_rows += 1
            continue

        identifier = None
        sequence = None
        layout = None

        if len(fields) == 1:
            if is_dna(fields[0]):
                sequence = fields[0]
                layout = "sequence"

        elif len(fields) == 2:
            if is_dna(fields[1]):
                identifier = fields[0]
                sequence = fields[1]
                layout = "id_sequence"

            elif is_dna(fields[0]):
                sequence = fields[0]
                identifier = fields[1]
                layout = "sequence_id"

        elif len(fields) == 3:
            if (
                is_integer(fields[1])
                and is_dna(fields[2])
            ):
                identifier = fields[0]
                sequence = fields[2]
                layout = "id_number_sequence"

        if sequence is None:
            invalid_rows.append(
                (line_no, line[:200])
            )
            continue

        sequence = sequence.upper()

        rows.append((
            identifier,
            sequence
        ))

        layouts[layout] += 1
        sequence_lengths[len(sequence)] += 1
        sequences[sequence] += 1

        if identifier is not None:
            ids[identifier].add(sequence)
            sequence_ids[sequence].add(identifier)

    return {
        "file": path.name,
        "entries": len(rows),
        "unique_sequences": len(sequences),
        "sequence_lengths": ",".join(
            f"{length}:{count}"
            for length, count
            in sorted(sequence_lengths.items())
        ),
        "layouts": ",".join(
            f"{layout}:{count}"
            for layout, count
            in sorted(layouts.items())
        ),
        "column_widths": ",".join(
            f"{width}:{count}"
            for width, count
            in sorted(widths.items())
        ),
        "unique_ids": len(ids),
        "duplicate_sequence_rows": (
            len(rows) - len(sequences)
        ),
        "conflicting_ids": sum(
            len(values) > 1
            for values in ids.values()
        ),
        "sequences_with_multiple_ids": sum(
            len(values) > 1
            for values in sequence_ids.values()
        ),
        "header_rows": header_rows,
        "invalid_rows": len(invalid_rows),
        "invalid_examples": invalid_rows[:5]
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

    args = parser.parse_args()

    files = sorted(
        path
        for path in args.indexes.iterdir()
        if path.is_file()
        and path.suffix.lower() in {
            ".txt", ".tsv", ".csv"
        }
    )

    if not files:
        parser.error("No index files found")

    results = [
        inventory(path)
        for path in files
    ]

    args.output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    fields = [
        key
        for key in results[0]
        if key != "invalid_examples"
    ]

    with args.output.open("w") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore"
        )

        writer.writeheader()
        writer.writerows(results)

    print("=== Index registry inventory ===")
    print()

    print(
        f"{'FILE':45s} "
        f"{'ENTRIES':>9s} "
        f"{'LENGTHS':>16s} "
        f"{'DUP':>6s} "
        f"{'CONFL':>6s} "
        f"{'INVALID':>7s}"
    )

    for result in results:
        print(
            f"{result['file']:45s} "
            f"{result['entries']:9,d} "
            f"{result['sequence_lengths']:>16s} "
            f"{result['duplicate_sequence_rows']:6,d} "
            f"{result['conflicting_ids']:6,d} "
            f"{result['invalid_rows']:7,d}"
        )

    print()
    print("=== Summary ===")

    print("Index files:", len(results))

    print(
        "Total entries:",
        f"{sum(r['entries'] for r in results):,}"
    )

    print(
        "Files with variable barcode lengths:",
        sum(
            "," in r["sequence_lengths"]
            for r in results
        )
    )

    print(
        "Files with duplicate sequences:",
        sum(
            r["duplicate_sequence_rows"] > 0
            for r in results
        )
    )

    print(
        "Files with conflicting identifiers:",
        sum(
            r["conflicting_ids"] > 0
            for r in results
        )
    )

    print(
        "Files with multiple IDs per sequence:",
        sum(
            r["sequences_with_multiple_ids"] > 0
            for r in results
        )
    )

    print(
        "Files with unrecognized rows:",
        sum(
            r["invalid_rows"] > 0
            for r in results
        )
    )

    print()
    print("=== Detected layouts ===")

    layout_counts = Counter()

    for result in results:
        for item in result["layouts"].split(","):
            if item:
                layout, count = item.split(":")
                layout_counts[layout] += int(count)

    for layout, count in layout_counts.most_common():
        print(f"{layout:30s} {count:12,d}")

    print()
    print("=== Unrecognized row examples ===")

    for result in results:
        if result["invalid_examples"]:
            print()
            print(result["file"])

            for line_no, text in result["invalid_examples"]:
                print(f"  Line {line_no}: {text}")

    print()
    print("Inventory written to:", args.output)
    print("INDEX_INVENTORY=PASS")


if __name__ == "__main__":
    main()
