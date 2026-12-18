"""Negative-control assessment for barcode qualification."""

from collections import Counter

import numpy as np

from barcode_analysis import (
    decode,
    normalize,
    wilson_upper
)


def assess_negative_controls(
    sequences,
    *,
    samples=20000,
    max_distance=3,
    seed=20261211
):

    sequences = normalize(sequences)

    known = set(sequences)

    lengths = sorted({
        len(sequence)
        for sequence in sequences
    })

    rng = np.random.default_rng(seed)

    population = Counter()

    for _ in range(samples):

        length = int(rng.choice(lengths))

        observed = "".join(
            rng.choice(
                list("ACGT"),
                size=length
            )
        )

        if observed in known:

            continue

        population[(-1, observed)] += 1

    observations = {
        "unrelated_sequence": population
    }

    total = sum(population.values())

    if not total:

        raise RuntimeError(
            "No negative-control observations"
        )

    output = {}

    for metric in ["hamming", "edit"]:

        decoded = decode(
            sequences,
            observations,
            metric
        )

        rows = []

        for threshold in range(max_distance + 1):

            accepted = 0
            ambiguous = 0
            rejected = 0

            for (_, observed), count in population.items():

                distance, _, tied = decoded[observed]

                if distance > threshold:

                    rejected += count

                elif tied:

                    ambiguous += count

                else:

                    accepted += count

            rows.append({
                "max_distance": threshold,
                "observations": total,
                "accepted": accepted,
                "ambiguous": ambiguous,
                "rejected": rejected,
                "false_accept_fraction": accepted / total,
                "false_accept_upper95": wilson_upper(
                    accepted, total
                )
            })

        output[metric] = rows

    return output
