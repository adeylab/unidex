import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

sys.path.insert(0, str(ROOT / "benchmarks"))

from analyze_barcode_registry import (
    hamming,
    edit,
    neighborhood_layers,
    analyze_neighborhood,
    reverse_complement,
)


def entries(*sequences):

    return [
        {
            "sequence": sequence,
            "qualified_id": f"test:{i}",
        }
        for i, sequence in enumerate(sequences)
    ]


def test_distances():

    assert hamming("ACGT", "ACGA") == 1

    assert hamming("ACGT", "AGT") is None

    assert edit("ACGT", "AGT") == 1

    assert edit("ACGT", "AACGT") == 1

    assert edit("ACGT", "CGTA") == 2

    assert hamming("ACGT", "CGTA") == 4


def test_reverse_complement():

    assert reverse_complement("AGTC") == "GACT"


def test_single_substitution_neighborhood():

    layers = dict(
        neighborhood_layers("ACGT", "hamming", 1)
    )

    assert len(layers[0]) == 1

    assert len(layers[1]) == 12

    assert all(
        hamming("ACGT", observation) == 1
        for observation in layers[1]
    )


def test_edit_neighborhood_deduplication():

    layers = dict(
        neighborhood_layers("AAAA", "edit", 2)
    )

    seen = set()

    for distance, observations in layers.items():

        assert not (seen & observations)

        assert all(
            edit("AAAA", observation) == distance
            for observation in observations
        )

        seen.update(observations)


def test_hamming_ambiguity():

    examples = []

    result = analyze_neighborhood(
        "test",
        entries("AAAA", "AACC"),
        "hamming",
        1,
        examples,
        10,
    )

    assert result["exact"] == 2

    assert result["ambiguous"] == 2

    assert result["unique_corrected"] == 20

    assert {
        row["observation"]
        for row in examples
    } == {"AAAC", "AACA"}


def test_exact_match_precedence():

    result = analyze_neighborhood(
        "test",
        entries("AAAA", "AAAC"),
        "hamming",
        1,
        [],
        0,
    )

    assert result["exact"] == 2

    assert result["exact_shadowed"] == 2

    assert result["ambiguous"] == 2


def test_mixed_length_exact_precedence():

    result = analyze_neighborhood(
        "test",
        entries("ACGT", "ACG"),
        "edit",
        1,
        [],
        0,
    )

    assert result["exact"] == 2

    assert result["exact_shadowed"] == 2


def test_radius_two_matches_brute_force():

    reference = "ACGT"

    layers = dict(
        neighborhood_layers(reference, "edit", 2)
    )

    # Exhaustively test all possible observations
    # in the small four-base test case.

    import itertools

    expected = set()

    for length in range(2, 7):

        for bases in itertools.product(
            "ACGT", repeat=length
        ):

            sequence = "".join(bases)

            if edit(sequence, reference) <= 2:

                expected.add(sequence)

    actual = set().union(*layers.values())

    assert actual == expected
