"""Lightweight assessment of resolved run-wide barcode populations."""

import argparse
import json
import sys

from pathlib import Path

from barcode_analysis import pairwise_summary


def assess(resolved):

    modes = {}

    warnings = []

    for mode in resolved["modes"]:

        roles = {}

        for role, barcode in mode["barcodes"].items():

            whitelist = barcode["whitelist"]

            if whitelist is None:

                roles[role] = {
                    "source": "metadata",
                    "matching": "exact"
                }

                continue

            sequences = sorted({
                entry["matching_sequence"]
                for entry in whitelist["entries"]
            })

            matching = barcode[
                "configuration"
            ]["matching"]

            metric = matching["distance_metric"]

            threshold = matching["max_distance"]

            if metric == "exact":

                distance = pairwise_summary(
                    sequences, "hamming"
                )

                distance["configured_metric"] = "exact"

            else:

                distance = pairwise_summary(
                    sequences, metric
                )

            minimum = distance["minimum_distance"]

            radius = distance[
                "guaranteed_unique_correction_radius"
            ]

            risk = (
                threshold > radius
                if radius is not None
                else False
            )

            detail = {
                "barcode_count": len(sequences),
                "source": "sequence",
                "configured_matching": matching,
                "pairwise_assessment": distance,
                "correction_beyond_guaranteed_radius": risk
            }

            roles[role] = detail

            if risk:

                warnings.append(
                    f'{mode["name"]}/{role}: '
                    f'{len(sequences)} barcodes, '
                    f'minimum distance {minimum}, '
                    f'configured correction {threshold}, '
                    f'guaranteed radius {radius}. '
                    'Ambiguous correction is possible.'
                )

        modes[mode["name"]] = roles

    return {
        "scope": "resolved_run_wide_barcode_populations",
        "modes": modes,
        "warnings": warnings
    }


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "resolved_config",
        type=Path
    )

    parser.add_argument(
        "--output",
        type=Path
    )

    args = parser.parse_args()

    resolved = json.loads(
        args.resolved_config.read_text()
    )

    report = assess(resolved)

    output = json.dumps(
        report, indent=2
    ) + "\n"

    if args.output:

        args.output.write_text(output)

    else:

        print(output, end="")

    for warning in report["warnings"]:

        print(
            "UniDex WARNING: " + warning,
            file=sys.stderr
        )


if __name__ == "__main__":
    main()
