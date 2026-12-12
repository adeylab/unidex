from pathlib import Path

path = Path("qualification/qualify_mode.py")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, old

    text = text.replace(old, new, 1)


replace(
    "from populations import (",
    """from negative_controls import assess_negative_controls

from populations import ("""
)

replace(
    """    primary_model,
    tolerance
):""",
    """    primary_model,
    tolerance,
    negative_tolerance,
    one_error_tolerance
):"""
)

replace(
    """                candidates.setdefault(
                    key, []
                ).append(row)""",
    """                negatives = scenario[
                    "negative_controls"
                ][metric]

                negative = next(
                    item for item in negatives
                    if item["max_distance"]
                    == row["max_distance"]
                )

                conditional = detail[
                    "simulations"
                ].get(
                    "exactly_one_substitution", []
                )

                one_error = next(
                    (
                        item for item in conditional
                        if item["max_distance"]
                        == row["max_distance"]
                    ),
                    None
                )

                candidates.setdefault(
                    key, []
                ).append({
                    **row,
                    "negative_upper95": negative[
                        "false_accept_upper95"
                    ],
                    "one_error_incorrect_fraction": (
                        one_error["incorrect_fraction"]
                        if one_error is not None
                        else 0.0
                    )
                })"""
)

replace(
    """        if worst_risk > tolerance:

            continue""",
    """        worst_negative = max(
            row["negative_upper95"]
            for row in rows
        )

        worst_one_error = max(
            row["one_error_incorrect_fraction"]
            for row in rows
        )

        if (
            worst_risk > tolerance
            or worst_negative > negative_tolerance
            or worst_one_error > one_error_tolerance
        ):

            continue"""
)

replace(
    '''            "maximum_incorrect_fraction_upper95": worst_risk''',
    '''            "maximum_incorrect_fraction_upper95": worst_risk,
            "maximum_negative_acceptance_upper95": worst_negative,
            "maximum_one_error_incorrect_fraction": worst_one_error'''
)

replace(
    """    args = parser.parse_args()""",
    """    parser.add_argument(
        "--negative-tolerance",
        type=float,
        default=0.05
    )

    parser.add_argument(
        "--one-error-tolerance",
        type=float,
        default=0.005
    )

    args = parser.parse_args()

    for value in [
        args.negative_tolerance,
        args.one_error_tolerance
    ]:

        if not 0 <= value <= 1:

            parser.error(
                "Error tolerances must be between zero and one"
            )"""
)

replace(
    """                details.append({
                    **scenario,
                    **cache[key]
                })""",
    """                if "negative_controls" not in cache[key]:

                    cache[key]["negative_controls"] = (
                        assess_negative_controls(
                            sequences,
                            samples=args.samples,
                            max_distance=args.max_distance
                        )
                    )

                details.append({
                    **scenario,
                    **cache[key]
                })"""
)

replace(
    """                args.primary_model,
                args.incorrect_tolerance
            )""",
    """                args.primary_model,
                args.incorrect_tolerance,
                args.negative_tolerance,
                args.one_error_tolerance
            )"""
)

path.write_text(text)

print("QUALIFICATION_NEGATIVE_CONTROLS=PASS")
