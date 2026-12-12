"""Qualify one authoritative UniDex mode definition."""

import argparse
import hashlib
import copy
import json
import os
import subprocess
import tempfile

from pathlib import Path

from barcode_analysis import (
    ERROR_MODELS,
    qualify_sequences
)

from negative_controls import assess_negative_controls

from populations import (
    populations,
    molecular_capacity
)


def load(path):

    return json.loads(Path(path).read_text())


def save(path, document):

    Path(path).write_text(
        json.dumps(document, indent=2) + "\n"
    )


def invoke(command):

    result = subprocess.run(
        command,
        capture_output=True,
        text=True
    )

    if result.returncode:

        raise RuntimeError(
            result.stderr.strip()
            or result.stdout.strip()
        )

    return json.loads(result.stdout)


def sequence_role(definition):

    return definition.get(
        "source", {}
    ).get("type", "sequence") == "sequence"


def shared_recommendation(
    scenarios,
    primary_model,
    tolerance,
    negative_tolerance,
    one_error_tolerance
):

    candidates = {}

    for scenario in scenarios:

        for metric, detail in scenario[
            "metrics"
        ].items():

            for row in detail[
                "simulations"
            ][primary_model]:

                key = (
                    metric,
                    row["max_distance"]
                )

                negatives = scenario[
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
                })

    passed = []

    for (metric, distance), rows in candidates.items():

        if len(rows) != len(scenarios):

            continue

        worst_risk = max(
            row["incorrect_fraction_upper95"]
            for row in rows
        )

        worst_negative = max(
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

            continue

        passed.append({
            "distance_metric": metric,
            "max_distance": distance,
            "minimum_correct_fraction": min(
                row["correct_fraction"]
                for row in rows
            ),
            "mean_correct_fraction": sum(
                row["correct_fraction"]
                for row in rows
            ) / len(rows),
            "maximum_incorrect_fraction": max(
                row["incorrect_fraction"]
                for row in rows
            ),
            "maximum_incorrect_fraction_upper95": worst_risk,
            "maximum_negative_acceptance_upper95": worst_negative,
            "maximum_one_error_incorrect_fraction": worst_one_error
        })

    passed.sort(key=lambda row: (
        -row["minimum_correct_fraction"],
        -row["mean_correct_fraction"],
        row["maximum_incorrect_fraction"],
        row["distance_metric"] != "hamming",
        row["max_distance"]
    ))

    return passed[0] if passed else None


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument("mode")

    parser.add_argument(
        "--unidex",
        default="unidex"
    )

    parser.add_argument(
        "--modes-dir",
        type=Path,
        default=Path(
            os.environ.get(
                "UNIDEX_ROOT",
                Path(__file__).resolve().parent.parent
            )
        ) / "modes"
    )

    parser.add_argument(
        "--global-config",
        type=Path
    )

    parser.add_argument(
        "--output",
        type=Path
    )

    parser.add_argument(
        "--samples",
        type=int,
        default=20000
    )

    parser.add_argument(
        "--max-distance",
        type=int,
        default=3
    )

    parser.add_argument(
        "--incorrect-tolerance",
        type=float,
        default=0.001
    )

    parser.add_argument(
        "--primary-model",
        choices=list(ERROR_MODELS),
        default="standard_substitution"
    )

    parser.add_argument(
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
            )

    supplied = Path(args.mode)

    if supplied.is_file():

        mode_path = supplied.resolve()

    else:

        if supplied.suffix == ".json":
            raise ValueError("Mode file not found: " + str(supplied))
        command = [args.unidex, "--modes-dir", str(args.modes_dir)]
        if args.global_config:
            command += ["--global-config", str(args.global_config.resolve())]
        with tempfile.TemporaryDirectory(prefix="unidex_mode_lookup_") as td:
            probe = Path(td) / "run.json"
            save(probe, {"run": "mode_lookup", "mode": args.mode})
            resolved = invoke(command + ["--run-config", str(probe), "--show-config"])
            mode_path = Path(resolved["modes"][0]["mode_source"])

    mode = load(mode_path)

    mode_fingerprint = hashlib.sha256(
        mode_path.read_bytes()
    ).hexdigest()

    name = mode["name"]

    if mode_path.stem != name:

        raise ValueError(
            "Mode filename must agree with mode.name"
        )

    root = (
        args.output
        or Path.cwd() / (name + ".qualification")
    ).resolve()

    root.mkdir(parents=True, exist_ok=True)

    command = [
        args.unidex,
        "--modes-dir", str(mode_path.parent)
    ]

    if args.global_config:

        command.extend([
            "--global-config",
            str(args.global_config.resolve())
        ])

    defaults = {}

    role_populations = {}

    for role, definition in mode[
        "barcodes"
    ].items():

        if not sequence_role(definition):

            continue

        candidates = populations(definition)

        if not candidates:

            raise RuntimeError(
                "No selected, inline or compatible indexes "
                "for " + role
            )

        role_populations[role] = candidates

        full_selection = definition.get(
            "compatible_indexes"
        ) or definition.get("indexes", [])

        defaults[role] = {
            "indexes": full_selection
        }

    report = {
        "qualification_schema_version": 1,
        "mode": name,
        "mode_source": str(mode_path),

        "mode_source_sha256": mode_fingerprint,
        "status": "running",
        "scope": "configuration_and_isolated_barcode_decoding",
        "roles": {},
        "recommendations": {},
        "warnings": []
    }

    with tempfile.TemporaryDirectory(
        prefix="unidex_qualify_"
    ) as temporary:

        run_path = (
            Path(temporary) / "qualification.json"
        )

        def write_run(overrides):

            save(run_path, {
                "run": "mode_qualification",
                "mode": name,
                "mode_file": str(mode_path),
                "barcodes": overrides
            })

        def resolve(overrides):

            write_run(overrides)

            return invoke(
                command + [
                    "--run-config", str(run_path),
                    "--resolve-config",
                    "--include-index-sequences"
                ]
            )

        baseline = resolve(defaults)

        save(
            root / "resolved_configuration.json",
            baseline
        )

        report["molecular_capacity"] = (
            molecular_capacity(
                baseline["modes"][0]
            )
        )

        validation = invoke(
            command + [
                "--run-config", str(run_path),
                "--validate"
            ]
        )

        save(
            root / "configuration_validation.json",
            validation
        )

        compiled = invoke(
            command + [
                "--run-config", str(run_path),
                "--compile-mode",
                "--synthetic-molecules", "256"
            ]
        )

        save(
            root / "compiled_assay.json",
            compiled
        )

        architecture = invoke(
            command + [
                "--run-config", str(run_path),
                "--show-architecture"
            ]
        )

        save(
            root / "architecture.json",
            architecture
        )

        cache = {}

        for role, candidates in role_populations.items():

            print(
                f"=== {role} ===",
                flush=True
            )

            details = []

            for scenario in candidates:

                overrides = copy.deepcopy(defaults)

                overrides[role] = {
                    "indexes": scenario["indexes"]
                }

                resolved = resolve(overrides)

                entries = resolved["modes"][0][
                    "barcodes"
                ][role]["whitelist"]["entries"]

                sequences = sorted({
                    entry["matching_sequence"]
                    for entry in entries
                })

                key = tuple(sequences)

                print(
                    scenario["name"],
                    len(sequences),
                    "barcodes",
                    flush=True
                )

                if key not in cache:

                    cache[key] = qualify_sequences(
                        sequences,
                        samples=args.samples,
                        max_distance=args.max_distance,
                        incorrect_tolerance=(
                            args.incorrect_tolerance
                        ),
                        primary_model=args.primary_model
                    )

                if "negative_controls" not in cache[key]:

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
                })

            recommendation = shared_recommendation(
                details,
                args.primary_model,
                args.incorrect_tolerance,
                args.negative_tolerance,
                args.one_error_tolerance
            )

            report["roles"][role] = {
                "scenarios": details,
                "shared_recommendation": recommendation
            }

            if recommendation:

                report["recommendations"][role] = {
                    "matching": {
                        "distance_metric": recommendation[
                            "distance_metric"
                        ],
                        "max_distance": recommendation[
                            "max_distance"
                        ]
                    }
                }

            else:

                report["warnings"].append(
                    "No common threshold meeting tolerance "
                    "for " + role
                )

            save(
                root / "qualification.json",
                report
            )

        # Qualify the recommended parameters using the
        # complete compatible molecular population.

        recommended = copy.deepcopy(defaults)

        for role, settings in report["recommendations"].items():

            recommended.setdefault(role, {}).update(
                settings
            )

        write_run(recommended)

        tested = invoke(
            command + [
                "--run-config", str(run_path),
                "--compile-mode",
                "--synthetic-molecules", "256"
            ]
        )

        save(
            root / "recommended_compiled_assay.json",
            tested
        )

        configured_results = [
            detail["molecular_qualification"]
            for detail in compiled["modes"]
        ]

        recommended_results = [
            detail["molecular_qualification"]
            for detail in tested["modes"]
        ]

        report["molecular_qualification"] = {
            "configured": configured_results,
            "recommended": recommended_results,
            "passed": all(
                detail["passed"]
                for detail in recommended_results
            )
        }

    complete = (
        report["molecular_qualification"]["passed"]
        and len(report["recommendations"])
            == len(role_populations)
    )

    report["status"] = (
        "qualification_complete"
        if complete
        else "qualification_requires_review"
    )

    report["scope"] = (
        "configuration_isolated_barcode_decoding_"
        "and_native_synthetic_molecules"
    )

    save(root / "qualification.json", report)

    save(
        root / "recommended_barcode_settings.json",
        report["recommendations"]
    )

    lines = [
        "UniDex mode qualification",
        "Mode: " + name,
        "Source: " + str(mode_path),
        "",
        "Molecular capacity:",
        json.dumps(
            report["molecular_capacity"],
            indent=2
        ),
        ""
    ]

    for role, detail in report["roles"].items():

        lines.append("Barcode role: " + role)

        for scenario in detail["scenarios"]:

            hd = scenario["metrics"]["hamming"][
                "pairwise"
            ]["minimum_distance"]

            ed = scenario["metrics"]["edit"][
                "pairwise"
            ]["minimum_distance"]

            lines.append(
                f'  {scenario["name"]}: '
                f'{scenario["barcode_count"]} barcodes; '
                f'min HD={hd}; min ED={ed}'
            )

        lines.append(
            "  Shared recommendation: "
            + json.dumps(
                detail["shared_recommendation"]
            )
        )

        lines.append("")

    lines.extend([
        "Native molecular qualification:",
        json.dumps(
            report["molecular_qualification"],
            indent=2
        ),
        "",
        "Qualification status: " + report["status"],
        ""
    ])

    lines.extend(report["warnings"])

    (root / "qualification.txt").write_text(
        "\n".join(lines) + "\n"
    )

    print(
        "\nBARCODE_QUALIFICATION=" + ("PASS" if complete else "REQUIRES_REVIEW") + "",
        flush=True
    )

    print(
        "Qualification directory:", root,
        flush=True
    )


if __name__ == "__main__":
    main()
