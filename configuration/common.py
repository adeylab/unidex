"""Shared configuration preparation utilities."""

import copy
import json
import subprocess
import tempfile

from pathlib import Path


def reject_duplicate_keys(pairs):

    result = {}

    for key, value in pairs:

        if key in result:

            raise ValueError(
                "Duplicate JSON key: " + key
            )

        result[key] = value

    return result


def load(path):

    return json.loads(
        Path(path).read_text(),
        object_pairs_hook=reject_duplicate_keys
    )


def save(path, document):

    Path(path).write_text(
        json.dumps(document, indent=2) + "\n"
    )


def merge(base, overrides, path=()):

    if (
        path[-3:-2] == ("barcodes",)
        and path[-1:] == ("sequences",)
    ):

        return copy.deepcopy(overrides)

    if (
        not isinstance(base, dict)
        or not isinstance(overrides, dict)
    ):

        return copy.deepcopy(overrides)

    result = copy.deepcopy(base)

    for key, value in overrides.items():

        if key.startswith("_comment"):
            continue

        result[key] = (
            merge(
                result[key],
                value,
                path + (key,)
            )
            if key in result
            else copy.deepcopy(value)
        )

    return result


def resolve(config, command, sequences=True):

    with tempfile.TemporaryDirectory(
        prefix="unidex_config_"
    ) as directory:

        path = Path(directory) / "run.json"

        save(path, config)

        args = command + [
            "--run-config", str(path),
            "--resolve-config"
        ]

        if sequences:

            args.append(
                "--include-index-sequences"
            )

        process = subprocess.run(
            args,
            capture_output=True,
            text=True
        )

        if process.returncode:

            raise RuntimeError(
                process.stderr.strip()
                or process.stdout.strip()
            )

        return json.loads(process.stdout)


def union_indexes(*selections):

    sets = {}

    for selection in selections:

        for item in selection or []:

            if isinstance(item, str):

                sets[item] = None
                continue

            name = item["name"]

            ids = item.get("ids")

            if ids is None:

                sets[name] = None

            elif name not in sets:

                sets[name] = set(ids)

            elif sets[name] is not None:

                sets[name].update(ids)

    return [
        name
        if ids is None
        else {
            "name": name,
            "ids": sorted(ids)
        }
        for name, ids in sets.items()
    ]


def union_sequences(*collections):

    present = [
        x for x in collections
        if x is not None
    ]

    if not present:

        return None

    if all(isinstance(x, list) for x in present):

        return sorted({
            sequence
            for collection in present
            for sequence in collection
        })

    if all(isinstance(x, dict) for x in present):

        result = {}

        for collection in present:

            for identifier, sequence in collection.items():

                if (
                    identifier in result
                    and result[identifier] != sequence
                ):

                    raise ValueError(
                        "Conflicting inline barcode ID: "
                        + identifier
                    )

                result[identifier] = sequence

        return result

    raise ValueError(
        "Cannot merge named and unnamed inline "
        "barcode collections"
    )


def union_barcode_definitions(definitions):

    shared = None

    indexes = []

    sequences = []

    for definition in definitions:

        definition = copy.deepcopy(definition)

        indexes.append(
            definition.pop("indexes", [])
        )

        sequences.append(
            definition.pop("sequences", None)
        )

        if shared is None:

            shared = definition

        elif shared != definition:

            raise ValueError(
                "Conflicting same-mode barcode settings"
            )

    output = shared or {}

    selected = union_indexes(*indexes)

    inline = union_sequences(*sequences)

    if selected:

        output["indexes"] = selected

    if inline is not None:

        output["sequences"] = inline

    return output
