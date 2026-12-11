"""Compile sample selections to corrected molecular identities."""

import copy

from pathlib import Path

from common import (
    merge,
    resolve,
    union_barcode_definitions
)


def validate_sample_id(sample):

    if (
        not sample
        or sample in {".", "..", "unassigned"}
        or any(
            ord(c) <= 32
            or ord(c) >= 127
            or c in "/\\"
            for c in sample
        )
    ):

        raise ValueError(
            "Invalid sample ID: " + sample
        )


def legacy_assignments(path):

    result = {}

    with Path(path).open() as handle:

        for number, line in enumerate(handle, 1):

            line = line.rstrip("\r\n")

            if not line:

                continue

            fields = line.split("\t")

            if len(fields) != 2:

                raise ValueError(
                    f"{path}:{number}: "
                    "Expected two annotation columns"
                )

            barcode, sample = fields

            validate_sample_id(sample)

            if not barcode:

                raise ValueError(
                    "Empty annotation barcode"
                )

            if (
                barcode in result
                and result[barcode] != sample
            ):

                raise ValueError(
                    "Conflicting annotation barcode: "
                    + barcode
                )

            result[barcode] = sample

    return result


def named_assignments(path):

    import csv

    rules = []

    with Path(path).open(newline="") as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t"
        )

        fields = reader.fieldnames

        if not fields or "sample_id" not in fields:

            raise ValueError(
                "Named annotation requires sample_id column"
            )

        if len(fields) != len(set(fields)):

            raise ValueError(
                "Duplicate named annotation columns"
            )

        roles = [
            field for field in fields
            if field != "sample_id"
        ]

        if not roles:

            raise ValueError(
                "No barcode roles in named annotation"
            )

        for number, row in enumerate(reader, 2):

            if (
                None in row
                or any(value is None for value in row.values())
            ):

                raise ValueError(
                    f"{path}:{number}: malformed annotation row"
                )

            sample = row["sample_id"]

            validate_sample_id(sample)

            if any(not row[role] for role in roles):

                raise ValueError(
                    f"{path}:{number}: empty barcode identity"
                )

            rules.append({
                "sample_id": sample,
                "barcodes": {
                    role: [row[role]]
                    for role in roles
                }
            })

    if not rules:

        raise ValueError(
            "No named annotation rows"
        )

    return rules


def sequences_for_role(resolved, role):

    definition = resolved[
        "modes"
    ][0]["barcodes"][role]

    whitelist = definition["whitelist"]

    if whitelist is None:

        raise ValueError(
            "Sequence subset requested for metadata "
            "barcode role " + role
        )

    return {
        entry["canonical_sequence"]
        for entry in whitelist["entries"]
    }


def compile_samples(config, command):

    result = copy.deepcopy(config)

    annotations = result.get(
        "annotations", {}
    )

    if not annotations.get("enabled", False):

        return result

    samples = annotations.get("samples", {})

    if not samples:

        if annotations.get("file"):

            path = Path(annotations["file"])

            with path.open() as handle:

                first = handle.readline().rstrip(
                    "\r\n"
                ).split("\t")

            if "sample_id" in first:

                annotations["rules"] = named_assignments(
                    path
                )

                annotations.pop("file", None)

            else:

                annotations["legacy_assignments"] = (
                    legacy_assignments(path)
                )

        return result

    if (
        annotations.get("file")
        or annotations.get("legacy_assignments")
    ):

        raise ValueError(
            "Cannot combine legacy annotation file "
            "and sample subset definitions"
        )

    # Resolve the proposed run-wide population.
    # If a role has no explicit run selection,
    # derive it from the union of sample selections.

    barcodes = result.setdefault("barcodes", {})

    roles = {
        role
        for definitions in samples.values()
        for role in definitions
    }

    for role in roles:

        if (
            barcodes.get(role, {}).get("indexes")
            or barcodes.get(role, {}).get("sequences")
        ):

            continue

        if any(role not in sample for sample in samples.values()):
            # An unrestricted role cannot be inferred from other samples' subsets.
            # Leave mode defaults intact; native resolution will reject missing selections.
            continue

        definitions = [
            sample[role]
            for sample in samples.values()
            if role in sample
        ]

        selected = union_barcode_definitions(
            definitions
        )

        barcodes[role] = merge(
            barcodes.get(role, {}),
            selected
        )

    baseline_config = copy.deepcopy(result)

    baseline_config["annotations"] = {
        "enabled": False
    }

    baseline = resolve(
        baseline_config,
        command
    )

    rules = []

    for sample, selections in samples.items():

        validate_sample_id(sample)

        rule = {
            "sample_id": sample,
            "barcodes": {}
        }

        for role, selection in selections.items():

            allowed_keys = {
                "indexes",
                "sequences"
            }

            if set(selection) - allowed_keys:

                raise ValueError(
                    "Sample subsets cannot alter molecular "
                    "recognition settings: " + role
                )

            subset_config = copy.deepcopy(
                baseline_config
            )

            definition = subset_config[
                "barcodes"
            ].setdefault(role, {})

            definition["indexes"] = (
                selection.get("indexes", [])
            )

            definition["sequences"] = (
                selection.get("sequences")
            )

            resolved_subset = resolve(
                subset_config,
                command
            )

            selected = sequences_for_role(
                resolved_subset, role
            )

            expected = sequences_for_role(
                baseline, role
            )

            if not selected <= expected:

                raise ValueError(
                    "Sample subset outside run-wide "
                    "whitelist: "
                    + sample + "/" + role
                )

            rule["barcodes"][role] = (
                sorted(selected)
            )

        rules.append(rule)

    annotations.pop("samples", None)

    annotations["rules"] = rules

    annotations["unassigned_sample_name"] = (
        "unassigned"
    )

    result["annotations"] = annotations

    return result
