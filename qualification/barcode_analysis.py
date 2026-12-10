"""Barcode population assessment for UniDex.

Isolated-barcode decoding is evaluated independently
of molecular boundary recognition.
"""

from collections import Counter
from itertools import combinations
import hashlib
import math

import numpy as np

from rapidfuzz import process
from rapidfuzz.distance import Hamming, Levenshtein


DNA = np.array(list("ACGT"))

ERROR_MODELS = {
    "low_substitution": (0.001, 0.0, 0.0),
    "standard_substitution": (0.01, 0.0, 0.0),
    "high_substitution": (0.03, 0.0, 0.0),
    "mixed_error": (0.01, 0.005, 0.005)
}


def normalize(sequences):

    values = sorted(set(sequences))

    if not values:

        raise ValueError("Empty barcode population")

    for sequence in values:

        if not sequence or set(sequence) - set("ACGT"):

            raise ValueError(
                "Non-ACGT barcode: " + sequence
            )

    return values


def fingerprint(sequences):

    return hashlib.sha256(
        "\n".join(normalize(sequences)).encode()
    ).hexdigest()


def wilson_upper(errors, total, z=1.96):

    if total <= 0:

        raise ValueError("Empty observation population")

    p = errors / total

    denominator = 1 + z*z/total

    center = p + z*z/(2*total)

    radius = z * math.sqrt(
        p*(1-p)/total + z*z/(4*total*total)
    )

    return min(
        1.0,
        (center + radius) / denominator
    )


def pairwise_summary(sequences, metric):

    sequences = normalize(sequences)

    n = len(sequences)

    scorer = (
        Hamming.distance
        if metric == "hamming"
        else Levenshtein.distance
    )

    histogram = Counter()
    nearest = np.full(n, np.inf)

    incomparable = 0

    block_size = 256

    lengths = np.array([
        len(sequence)
        for sequence in sequences
    ])

    for start in range(0, n, block_size):

        stop = min(n, start + block_size)

        distances = process.cdist(
            sequences[start:stop],
            sequences,
            scorer=scorer,
            dtype=np.int32,
            workers=1
        )

        for local, i in enumerate(range(start, stop)):

            row = distances[local]

            valid = np.arange(n) != i

            if metric == "hamming":

                valid &= lengths == lengths[i]

                incomparable += int(
                    np.count_nonzero(
                        lengths[i+1:] != lengths[i]
                    )
                )

            if valid.any():

                nearest[i] = row[valid].min()

            pairs = valid & (np.arange(n) > i)

            if pairs.any():

                values, counts = np.unique(
                    row[pairs],
                    return_counts=True
                )

                for value, count in zip(values, counts):

                    histogram[int(value)] += int(count)

    minimum = min(histogram, default=None)

    return {
        "metric": metric,
        "barcode_count": n,
        "pairs_evaluated": sum(histogram.values()),
        "incomparable_pairs": incomparable,
        "minimum_distance": minimum,
        "distance_histogram": dict(
            sorted(histogram.items())
        ),
        "nearest_neighbor_histogram": dict(
            sorted(Counter(
                int(value)
                for value in nearest
                if np.isfinite(value)
            ).items())
        ),
        "guaranteed_unique_correction_radius": (
            max(0, (minimum - 1)//2)
            if minimum is not None
            else None
        )
    }


def mutate(sequence, rng, model):

    substitution, insertion, deletion = model

    observed = []

    for base in sequence:

        if rng.random() < insertion:

            observed.append(str(rng.choice(DNA)))

        if rng.random() < deletion:

            continue

        if rng.random() < substitution:

            base = str(rng.choice(
                DNA[DNA != base]
            ))

        observed.append(base)

    return "".join(observed)


def conditional_substitutions(sequence, rng, count):

    if len(sequence) < count:

        raise ValueError(
            "Barcode too short for conditional error model"
        )

    observed = list(sequence)

    for position in rng.choice(
        len(sequence),
        size=count,
        replace=False
    ):

        observed[position] = str(
            rng.choice(
                DNA[DNA != observed[position]]
            )
        )

    return "".join(observed)


def simulate(sequences, samples, seed):

    rng = np.random.default_rng(seed)

    models = {
        **ERROR_MODELS,
        "exactly_one_substitution": 1,
        "exactly_two_substitutions": 2
    }

    observations = {}

    for name, model in models.items():

        if (
            isinstance(model, int)
            and min(map(len, sequences)) < model
        ):

            continue

        population = Counter()

        # Approximately balanced barcode representation.
        # Randomize the remaining observations.

        truths = np.resize(
            rng.permutation(len(sequences)),
            samples
        )

        rng.shuffle(truths)

        for truth in truths:

            truth = int(truth)

            sequence = sequences[truth]

            if isinstance(model, int):

                observed = conditional_substitutions(
                    sequence, rng, model
                )

            else:

                observed = mutate(
                    sequence, rng, model
                )

            population[(truth, observed)] += 1

        observations[name] = population

    return observations


def decode(sequences, observations, metric):

    scorer = (
        Hamming.distance
        if metric == "hamming"
        else Levenshtein.distance
    )

    queries = sorted({
        observed
        for population in observations.values()
        for _, observed in population
    })

    lengths = np.array([
        len(sequence)
        for sequence in sequences
    ])

    results = {}

    block_size = 512

    for start in range(0, len(queries), block_size):

        block = queries[start:start + block_size]

        distances = process.cdist(
            block,
            sequences,
            scorer=scorer,
            dtype=np.int32,
            workers=1
        )

        for observed, row in zip(block, distances):

            if metric == "hamming":

                valid = lengths == len(observed)

                if not valid.any():

                    results[observed] = (
                        math.inf, None, False
                    )

                    continue

                row[~valid] = np.iinfo(np.int32).max

            distance = int(row.min())

            winners = np.flatnonzero(
                row == distance
            )

            results[observed] = (
                distance,
                int(winners[0]),
                len(winners) > 1
            )

    return results


def evaluate(decoded, observations, thresholds):

    output = {}

    for name, population in observations.items():

        total = sum(population.values())

        rows = []

        for threshold in thresholds:

            counts = Counter({
                "correct": 0,
                "incorrect": 0,
                "ambiguous": 0,
                "no_match": 0
            })

            for (truth, observed), count in population.items():

                distance, candidate, ambiguous = (
                    decoded[observed]
                )

                if distance > threshold:

                    status = "no_match"

                elif ambiguous:

                    status = "ambiguous"

                elif truth == candidate:

                    status = "correct"

                else:

                    status = "incorrect"

                counts[status] += count

            accepted = (
                counts["correct"]
                + counts["incorrect"]
            )

            rows.append({
                "max_distance": threshold,
                "observations": total,
                "counts": dict(counts),
                **{
                    key + "_fraction": value / total
                    for key, value in counts.items()
                },
                "incorrect_fraction_upper95": (
                    wilson_upper(
                        counts["incorrect"], total
                    )
                ),
                "incorrect_among_assigned": (
                    counts["incorrect"] / accepted
                    if accepted else None
                )
            })

        output[name] = rows

    return output


def recommend(
    metrics,
    primary_model,
    incorrect_tolerance,
    require_confidence=True
):

    candidates = []

    for metric, detail in metrics.items():

        for row in detail["simulations"][primary_model]:

            risk = row[
                "incorrect_fraction_upper95"
                if require_confidence
                else "incorrect_fraction"
            ]

            if risk <= incorrect_tolerance:

                candidates.append({
                    "distance_metric": metric,
                    **row
                })

    candidates.sort(key=lambda row: (
        -row["correct_fraction"],
        row["incorrect_fraction"],
        row["distance_metric"] != "hamming",
        row["max_distance"]
    ))

    return candidates[0] if candidates else None


def qualify_sequences(
    sequences,
    *,
    samples=20000,
    seed=20261210,
    max_distance=3,
    incorrect_tolerance=0.001,
    primary_model="standard_substitution"
):

    sequences = normalize(sequences)

    if samples <= 0 or max_distance < 0:

        raise ValueError("Invalid simulation settings")

    if not 0 <= incorrect_tolerance <= 1:

        raise ValueError("Invalid incorrect-assignment tolerance")

    observations = simulate(
        sequences, samples, seed
    )

    metrics = {}

    for metric in ("hamming", "edit"):

        decoded = decode(
            sequences,
            observations,
            metric
        )

        metrics[metric] = {
            "pairwise": pairwise_summary(
                sequences, metric
            ),
            "simulations": evaluate(
                decoded,
                observations,
                range(max_distance + 1)
            )
        }

    return {
        "barcode_count": len(sequences),
        "sequence_lengths": sorted({
            len(sequence)
            for sequence in sequences
        }),
        "fingerprint_sha256": fingerprint(
            sequences
        ),
        "simulation_seed": seed,
        "samples_per_error_model": samples,
        "primary_model": primary_model,
        "error_models": ERROR_MODELS,
        "incorrect_assignment_tolerance": (
            incorrect_tolerance
        ),
        "metrics": metrics,
        "recommendation": recommend(
            metrics,
            primary_model,
            incorrect_tolerance,
            require_confidence=True
        ),
        "empirical_recommendation": recommend(
            metrics,
            primary_model,
            incorrect_tolerance,
            require_confidence=False
        )
    }
