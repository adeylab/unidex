#!/usr/bin/env python3

"""Validate a UniDex JSON configuration against its structural schema."""

import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys

from jsonschema import Draft202012Validator
from referencing import Registry, Resource


ROOT = Path(__file__).resolve().parent.parent
SCHEMA_DIR = ROOT / "schemas"

SCHEMA_TYPES = (
    "global",
    "mode",
    "run",
    "resolved"
)


def read_json(path):
    """Read JSON and reject duplicate object keys."""

    def reject_duplicates(pairs):
        result = {}

        for key, value in pairs:
            if key in result:
                raise ValueError(
                    f"Duplicate JSON key: {key}"
                )

            result[key] = value

        return result

    def reject_nonfinite(value):
        raise ValueError(
            f"Non-standard JSON numeric value: {value}"
        )

    with Path(path).open() as f:
        return json.load(
            f,
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_nonfinite
        )


@lru_cache(maxsize=1)
def load_schemas():
    schemas = {}
    resources = []

    for path in sorted(
        SCHEMA_DIR.glob("*.schema.json")
    ):
        schema = read_json(path)

        Draft202012Validator.check_schema(schema)

        name = path.name.removesuffix(".schema.json")
        schemas[name] = schema

        resources.append((
            schema["$id"],
            Resource.from_contents(schema)
        ))

    registry = Registry().with_resources(resources)

    return schemas, registry


@lru_cache(maxsize=None)
def get_validator(schema_type):
    schemas, registry = load_schemas()

    return Draft202012Validator(
        schemas[schema_type],
        registry=registry
    )


def validate_document(document, schema_type):
    validator = get_validator(schema_type)

    return sorted(
        validator.iter_errors(document),
        key=lambda err: (
            "/".join(map(str, err.absolute_path)),
            err.message
        )
    )


def format_location(error):
    parts = list(error.absolute_path)

    if not parts:
        return "$"

    return "$" + "".join(
        f"[{part}]" if isinstance(part, int)
        else f".{part}"
        for part in parts
    )


def print_error(error, indent=0):
    prefix = " " * indent

    print(
        f"{prefix}{format_location(error)}: "
        f"{error.message}",
        file=sys.stderr
    )

    if error.context:
        for child in error.context:
            print_error(child, indent + 2)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Validate UniDex configuration structure. "
            "Does not resolve index files or merge configurations."
        )
    )

    parser.add_argument(
        "--type",
        choices=SCHEMA_TYPES,
        required=True
    )

    parser.add_argument(
        "config",
        type=Path
    )

    args = parser.parse_args()

    try:
        document = read_json(args.config)

        errors = validate_document(
            document,
            args.type
        )

    except Exception as error:
        print(
            f"ERROR: {error}",
            file=sys.stderr
        )

        return 1

    if errors:
        print(
            f"FAIL: {args.config}",
            file=sys.stderr
        )

        for error in errors:
            print_error(error, indent=2)

        return 1

    print(
        f"PASS: {args.config} "
        f"[{args.type}]"
    )

    return 0


if __name__ == "__main__":
    sys.exit(main())
