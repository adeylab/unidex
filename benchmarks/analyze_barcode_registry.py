#!/usr/bin/env python3

"""Analyze UniDex barcode sets and correction neighborhoods."""

import argparse
import csv
import itertools
import json
import re
import time

from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path


BASES = "ACGT"


COMBINATIONS = {
    "i5_TruPCR_P1_P2": [
        "i5_TruPCR_plate1",
        "i5_TruPCR_plate2",
    ],
    "i5_TruPCR_extended": [
        "i5_TruPCR_plate1",
        "i5_TruPCR_plate2",
        "i5_TruPCR_8plex",
    ],
    "i7_TruLig_P1_P2": [
        "i7_TruLig_plate1",
        "i7_TruLig_plate2",
    ],
    "i7_TruLig_P1_P4": [
        f"i7_TruLig_plate{i}"
        for i in range(1, 5)
    ],
    "tn5_s3_AB": [
        "tn5_s3_plateA",
        "tn5_s3_plateB",
    ],
    "tn5_scale_P1_P2": [
        "tn5_scale_plate1",
        "tn5_scale_plate2",
    ],
    "tn5_scale_P1_P3": [
        f"tn5_scale_plate{i}"
        for i in range(1, 4)
    ],
    "tn5_all_8bp": [
        "tn5_scale_plate1",
        "tn5_scale_plate2",
        "tn5_scale_plate3",
    ],
    "tn5_mixed_lengths": [
        "tn5_s3_plateA",
        "tn5_s3_plateB",
        "tn5_scale_plate1",
        "tn5_scale_plate2",
        "tn5_scale_plate3",
    ],
}


def load_registry(directory):

    registry = {}

    for path in sorted(directory.glob("*.tsv")):

        entries = []

        seen_ids = set()

        for lineno, line in enumerate(
            path.read_text().splitlines(), 1
        ):

            line = line.strip()

            if not line or line.startswith("#"):
                continue

            fields = line.split()

            if (
                len(fields) >= 2
                and fields[0].lower() == "id"
                and fields[1].lower() == "sequence"
            ):
                continue

            if len(fields) < 2:
                raise ValueError(
                    f"{path}:{lineno}: expected ID and sequence"
                )

            identifier, sequence = fields[:2]

            if identifier in seen_ids:
                raise ValueError(
                    f"{path}:{lineno}: duplicate ID {identifier}"
                )

            if not re.fullmatch("[ACGT]+", sequence):
                raise ValueError(
                    f"{path}:{lineno}: invalid sequence {sequence}"
                )

            seen_ids.add(identifier)

            entries.append({
                "set": path.stem,
                "id": identifier,
                "qualified_id": f"{path.stem}:{identifier}",
                "sequence": sequence,
            })

        if not entries:
            raise ValueError(f"Empty index set: {path}")

        registry[path.stem] = entries

    if not registry:
        raise ValueError("No barcode sets found")

    return registry


def reverse_complement(sequence):

    return sequence.translate(
        str.maketrans("ACGT", "TGCA")
    )[::-1]


def hamming(a, b):

    if len(a) != len(b):
        return None

    return sum(x != y for x, y in zip(a, b))


@lru_cache(maxsize=500_000)
def edit_distance(a, b):

    previous = list(range(len(b) + 1))

    for i, x in enumerate(a, 1):

        current = [i]

        for j, y in enumerate(b, 1):

            current.append(
                min(
                    previous[j] + 1,
                    current[j - 1] + 1,
                    previous[j - 1] + (x != y),
                )
            )

        previous = current

    return previous[-1]


def edit(a, b):

    # Exploit symmetry for cached distance calculations.

    if a > b:
        a, b = b, a

    return edit_distance(a, b)


def substitutions(sequence):

    for i, original in enumerate(sequence):

        for base in BASES:

            if base != original:

                yield (
                    sequence[:i]
                    + base
                    + sequence[i + 1:]
                )


def one_edit(sequence):

    yield from substitutions(sequence)

    for i in range(len(sequence)):

        yield (
            sequence[:i]
            + sequence[i + 1:]
        )

    for i in range(len(sequence) + 1):

        for base in BASES:

            yield (
                sequence[:i]
                + base
                + sequence[i:]
            )


def neighborhood_layers(sequence, metric, radius):

    """Yield unique observations at their minimum distance."""

    generator = (
        substitutions
        if metric == "hamming"
        else one_edit
    )

    visited = {sequence}

    frontier = {sequence}

    yield 0, frontier

    for distance in range(1, radius + 1):

        next_frontier = set()

        for observation in frontier:

            next_frontier.update(
                generator(observation)
            )

        next_frontier.difference_update(visited)

        visited.update(next_frontier)

        yield distance, next_frontier

        frontier = next_frontier


def unique_sequence_origins(entries):

    origins = defaultdict(list)

    for entry in entries:

        origins[entry["sequence"]].append(
            entry["qualified_id"]
        )

    return origins


def analyze_distances(name, entries, close_pairs):

    origins = unique_sequence_origins(entries)

    sequences = sorted(origins)

    hamming_counts = Counter()

    edit_counts = Counter()

    nearest_hamming = {}

    nearest_edit = {}

    for a, b in itertools.combinations(sequences, 2):

        hd = hamming(a, b)

        ed = edit(a, b)

        if hd is not None:

            hamming_counts[hd] += 1

            for sequence in (a, b):

                nearest_hamming[sequence] = min(
                    nearest_hamming.get(sequence, hd),
                    hd,
                )

        edit_counts[ed] += 1

        for sequence in (a, b):

            nearest_edit[sequence] = min(
                nearest_edit.get(sequence, ed),
                ed,
            )

        if ed <= 2 or (
            hd is not None and hd <= 2
        ):

            close_pairs.append({
                "population": name,
                "sequence_a": a,
                "sequence_b": b,
                "ids_a": ";".join(origins[a]),
                "ids_b": ";".join(origins[b]),
                "hamming": hd,
                "edit": ed,
            })

    return {
        "entries": len(entries),
        "unique_sequences": len(sequences),
        "duplicate_sequence_entries":
            len(entries) - len(sequences),
        "length_counts": dict(
            sorted(Counter(map(len, sequences)).items())
        ),
        "minimum_hamming":
            min(hamming_counts, default=None),
        "minimum_edit":
            min(edit_counts, default=None),
        "hamming_pair_distribution":
            dict(sorted(hamming_counts.items())),
        "edit_pair_distribution":
            dict(sorted(edit_counts.items())),
        "nearest_hamming_distribution":
            dict(sorted(Counter(
                nearest_hamming.values()
            ).items())),
        "nearest_edit_distribution":
            dict(sorted(Counter(
                nearest_edit.values()
            ).items())),
        "barcodes_with_edit_neighbor_le_2":
            sum(d <= 2 for d in nearest_edit.values()),
    }


def analyze_neighborhood(
    name,
    entries,
    metric,
    radius,
    ambiguity_examples,
    max_examples,
):

    start = time.perf_counter()

    origins = unique_sequence_origins(entries)

    sequences = sorted(origins)

    # observation -> (minimum distance, best barcode)
    #
    # A best barcode of None indicates a tie between
    # distinct reference sequences.
    #
    # Exact matches take precedence over all
    # approximate candidates.

    lookup = {
        sequence: (0, sequence)
        for sequence in sequences
    }

    exact_shadowed = set()

    generated_candidates = 0

    for sequence in sequences:

        for distance, observations in neighborhood_layers(
            sequence, metric, radius
        ):

            if distance == 0:
                continue

            generated_candidates += len(observations)

            for observation in observations:

                current = lookup.get(observation)

                if current is None:

                    lookup[observation] = (
                        distance, sequence
                    )

                    continue

                best_distance, best_sequence = current

                if distance < best_distance:

                    lookup[observation] = (
                        distance, sequence
                    )

                elif distance == best_distance:

                    if best_sequence != sequence:

                        lookup[observation] = (
                            distance, None
                        )

                elif best_distance == 0:

                    exact_shadowed.add(observation)

    categories = Counter()

    by_length = defaultdict(Counter)

    by_distance = defaultdict(Counter)

    whitelist_lengths = set(map(len, sequences))

    ambiguous_examples = 0

    for observation, (distance, sequence) in lookup.items():

        if distance == 0:

            category = "exact"

        elif sequence is None:

            category = "ambiguous"

        else:

            category = "unique_corrected"

        categories[category] += 1

        by_length[len(observation)][category] += 1

        by_distance[distance][category] += 1

        if (
            category == "ambiguous"
            and ambiguous_examples < max_examples
        ):

            # Recover the complete tied candidate list
            # for a bounded number of diagnostic examples.

            candidates = []

            for reference in sequences:

                d = (
                    hamming(observation, reference)
                    if metric == "hamming"
                    else edit(observation, reference)
                )

                if d == distance:

                    candidates.extend(origins[reference])

            ambiguity_examples.append({
                "population": name,
                "metric": metric,
                "radius": radius,
                "observation": observation,
                "observation_length": len(observation),
                "best_distance": distance,
                "candidate_ids": ";".join(candidates),
            })

            ambiguous_examples += 1

    same_length = Counter()

    for length in whitelist_lengths:

        same_length.update(by_length[length])

    corrected = categories["unique_corrected"]

    ambiguous = categories["ambiguous"]

    total_nonexact = corrected + ambiguous

    fixed_total = (
        same_length["unique_corrected"]
        + same_length["ambiguous"]
    )

    return {
        "metric": metric,
        "radius": radius,
        "generated_candidates": generated_candidates,
        "lookup_entries": len(lookup),
        "exact": categories["exact"],
        "unique_corrected": corrected,
        "ambiguous": ambiguous,
        "exact_shadowed": len(exact_shadowed),
        "ambiguous_fraction_nonexact":
            ambiguous / total_nonexact
            if total_nonexact else 0.0,
        "same_whitelist_length_entries":
            sum(same_length.values()),
        "same_whitelist_length_ambiguous":
            same_length["ambiguous"],
        "same_whitelist_length_ambiguous_fraction":
            same_length["ambiguous"] / fixed_total
            if fixed_total else 0.0,
        "by_observation_length": {
            length: dict(counts)
            for length, counts in sorted(by_length.items())
        },
        "by_best_distance": {
            distance: dict(counts)
            for distance, counts in sorted(by_distance.items())
        },
        "elapsed_seconds": time.perf_counter() - start,
    }


def cross_registry_overlap(registry):

    entries = [
        entry
        for population in registry.values()
        for entry in population
    ]

    origins = unique_sequence_origins(entries)

    exact = []

    reverse = []

    for sequence, identifiers in sorted(origins.items()):

        if len(identifiers) > 1:

            exact.append({
                "sequence": sequence,
                "ids": ";".join(identifiers),
            })

        rc = reverse_complement(sequence)

        if rc in origins and sequence <= rc:

            reverse.append({
                "sequence": sequence,
                "reverse_complement": rc,
                "ids": ";".join(identifiers),
                "rc_ids": ";".join(origins[rc]),
                "self_reverse_complement": sequence == rc,
            })

    return exact, reverse


def write_tsv(path, rows, fields):

    with path.open("w") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )

        writer.writeheader()

        writer.writerows(rows)


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--index-dir",
        type=Path,
        default=Path("indexes"),
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--radius",
        type=int,
        choices=[1, 2],
        default=1,
    )

    parser.add_argument(
        "--population",
        action="append",
        help="Restrict analysis to named populations",
    )

    parser.add_argument(
        "--max-examples",
        type=int,
        default=5,
    )

    args = parser.parse_args()

    start = time.perf_counter()

    args.output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    registry = load_registry(args.index_dir)

    populations = dict(registry)

    for name, sets in COMBINATIONS.items():

        if all(s in registry for s in sets):

            populations[name] = [
                entry
                for index_set in sets
                for entry in registry[index_set]
            ]

    if args.population:

        populations = {
            name: populations[name]
            for name in args.population
        }

    exact_overlap, rc_overlap = cross_registry_overlap(
        registry
    )

    write_tsv(
        args.output_dir / "exact_sequence_overlaps.tsv",
        exact_overlap,
        ["sequence", "ids"],
    )

    write_tsv(
        args.output_dir / "reverse_complement_overlaps.tsv",
        rc_overlap,
        [
            "sequence",
            "reverse_complement",
            "ids",
            "rc_ids",
            "self_reverse_complement",
        ],
    )

    close_pairs = []

    ambiguity_examples = []

    distance_rows = []

    neighborhood_rows = []

    results = {}

    print(
        f"Loaded {len(registry)} index sets; "
        f"{sum(map(len, registry.values())):,} entries",
        flush=True,
    )

    print(
        f"Analyzing {len(populations)} populations",
        flush=True,
    )

    for name, entries in populations.items():

        print(
            f"\n=== {name}: {len(entries)} entries ===",
            flush=True,
        )

        distances = analyze_distances(
            name, entries, close_pairs
        )

        print(
            "Minimum Hamming:",
            distances["minimum_hamming"],
            "| Minimum edit:",
            distances["minimum_edit"],
            flush=True,
        )

        result = {
            "distances": distances,
            "neighborhoods": [],
        }

        distance_rows.append({
            "population": name,
            "entries": distances["entries"],
            "unique_sequences":
                distances["unique_sequences"],
            "lengths": ",".join(
                map(str, distances["length_counts"])
            ),
            "minimum_hamming":
                distances["minimum_hamming"],
            "minimum_edit":
                distances["minimum_edit"],
            "barcodes_with_edit_neighbor_le_2":
                distances["barcodes_with_edit_neighbor_le_2"],
        })

        for metric in ("hamming", "edit"):

            stats = analyze_neighborhood(
                name,
                entries,
                metric,
                args.radius,
                ambiguity_examples,
                args.max_examples,
            )

            result["neighborhoods"].append(stats)

            row = {
                "population": name,
                **{
                    key: val
                    for key, val in stats.items()
                    if not isinstance(val, dict)
                },
            }

            neighborhood_rows.append(row)

            print(
                f"{metric:8s} "
                f"lookup={stats['lookup_entries']:9,d} "
                f"unique={stats['unique_corrected']:9,d} "
                f"ambiguous={stats['ambiguous']:7,d} "
                f"shadowed={stats['exact_shadowed']:5,d} "
                f"time={stats['elapsed_seconds']:.2f}s",
                flush=True,
            )

        results[name] = result

    write_tsv(
        args.output_dir / "distance_summary.tsv",
        distance_rows,
        list(distance_rows[0]),
    )

    write_tsv(
        args.output_dir / "neighborhood_summary.tsv",
        neighborhood_rows,
        list(neighborhood_rows[0]),
    )

    write_tsv(
        args.output_dir / "close_barcode_pairs.tsv",
        close_pairs,
        [
            "population",
            "sequence_a",
            "sequence_b",
            "ids_a",
            "ids_b",
            "hamming",
            "edit",
        ],
    )

    write_tsv(
        args.output_dir / "ambiguity_examples.tsv",
        ambiguity_examples,
        [
            "population",
            "metric",
            "radius",
            "observation",
            "observation_length",
            "best_distance",
            "candidate_ids",
        ],
    )

    summary = {
        "index_sets": len(registry),
        "registry_entries":
            sum(map(len, registry.values())),
        "population_count": len(populations),
        "radius": args.radius,
        "exact_sequence_overlaps": len(exact_overlap),
        "reverse_complement_pairs": len(rc_overlap),
        "reverse_complement_nonself_pairs": sum(
            not row["self_reverse_complement"]
            for row in rc_overlap
        ),
        "populations": results,
        "elapsed_seconds": time.perf_counter() - start,
    }

    path = args.output_dir / "summary.json"

    path.write_text(
        json.dumps(summary, indent=4) + "\n"
    )

    print("\n=== Registry-wide findings ===")
    print("Exact overlap groups:", len(exact_overlap))
    print("RC pairs:", len(rc_overlap))

    print(
        "Nonself RC pairs:",
        summary["reverse_complement_nonself_pairs"],
    )

    print(
        f"Elapsed: {summary['elapsed_seconds']:.2f}s"
    )

    print("Saved:", path)
    print("BARCODE_REGISTRY_ANALYSIS=PASS")


if __name__ == "__main__":
    main()
