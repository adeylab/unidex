"""Consolidate independent UniDex run configurations."""

import argparse
import copy
import json
import sys
import subprocess
import tempfile

from collections import defaultdict
from pathlib import Path

from common import (
    load,
    save,
    merge,
    resolve,
    union_indexes,
    union_sequences
)

from annotations import compile_samples


def warn(message):

    print(
        "UniDex WARNING: " + message,
        file=sys.stderr
    )


def explicit_shared(documents, field):

    combined = {}

    def add(target, incoming, location):

        for key, value in incoming.items():

            path = location + "." + key

            if key not in target:

                target[key] = copy.deepcopy(value)

            elif (
                isinstance(value, dict)
                and isinstance(target[key], dict)
            ):

                add(target[key], value, path)

            elif target[key] != value:

                raise ValueError(
                    "Conflicting shared setting: " + path
                )

    for document in documents:

        if field in document:

            add(
                combined,
                document[field],
                field
            )

    return combined


def absolute_paths(document, source):

    result = copy.deepcopy(document)

    if "mode_file" in result:
        path = Path(result["mode_file"])
        result["mode_file"] = str((source.parent / path).resolve())

    for mode in result.get("modes", []):
        if "mode_file" in mode:
            mode["mode_file"] = str((source.parent / Path(mode["mode_file"])).resolve())

    annotations = result.get("annotations", {})

    if annotations.get("file"):

        path = Path(annotations["file"])

        if not path.is_absolute():

            path = source.parent / path

        annotations["file"] = str(path.resolve())

    return result


def pin_mode(document, command):
    """Resolve only the selector, without requiring full barcode populations."""
    if "mode" not in document:
        raise ValueError("Aggregation inputs must select one mode")
    probe = {"run": document["run"], "mode": document["mode"]}
    if "mode_file" in document:
        probe["mode_file"] = document["mode_file"]
    with tempfile.TemporaryDirectory() as temporary:
        path = Path(temporary) / "selector.json"
        path.write_text(json.dumps(probe))
        proc = subprocess.run(
            [*command, "--run-config", str(path), "--show-config"],
            capture_output=True, text=True
        )
        if proc.returncode:
            raise ValueError(proc.stderr.strip() or proc.stdout.strip())
        document["mode_file"] = json.loads(proc.stdout)["modes"][0]["mode_source"]
    return document


def merge_same_mode(documents, command):
    if len({d.get("mode_file") for d in documents}) != 1:
        raise ValueError("Conflicting source files for mode " + documents[0]["mode"])


    if len(documents) == 1:

        document = copy.deepcopy(
            documents[0]
        )

        sample = document.pop(
            "sample_id", None
        )

        if sample:

            document["annotations"] = {
                "enabled": True,
                "samples": {
                    sample: {
                        role: {
                            k: copy.deepcopy(v)
                            for k, v in barcode.items()
                            if k in {"indexes", "sequences"}
                        }
                        for role, barcode
                        in document.get("barcodes", {}).items()
                        if (
                            barcode.get("indexes")
                            or barcode.get("sequences")
                        )
                    }
                }
            }

            document.setdefault(
                "output", {}
            ).setdefault(
                "partition_by", ["sample"]
            )

        return compile_samples(
            document, command
        )

    first = copy.deepcopy(documents[0])

    samples = {}

    resolved_documents = []

    # The first configuration supplies shared defaults.
    # Each subsequent document inherits only from it.

    for document in documents:

        current = merge(first, document)

        sample = document.get("sample_id")

        if not sample:

            raise ValueError(
                "Repeated-mode run configurations "
                "require explicit sample_id"
            )

        if sample in samples:

            raise ValueError(
                "Repeated sample ID: " + sample
            )

        if current.get(
            "annotations", {}
        ).get("enabled", False):

            raise ValueError(
                "Use either sample_id aggregation or "
                "explicit annotations for a repeated mode"
            )

        current.pop("sample_id", None)

        resolved = resolve(
            current, command
        )["modes"][0]

        resolved_documents.append(resolved)

        # Use the actual selected identities, not
        # a plate name or display representation.

        sample_rules = {}

        for role, barcode in resolved["barcodes"].items():

            whitelist = barcode["whitelist"]

            if whitelist is None:
                continue

            sample_rules[role] = sorted({
                entry["canonical_sequence"]
                for entry in whitelist["entries"]
            })

        samples[sample] = sample_rules

    # Verify that all non-selection molecular
    # settings agree after inheritance.

    def nonselection(resolved):

        config = copy.deepcopy(
            resolved["configuration"]
        )

        config.pop("run", None)

        for barcode in config["barcodes"].values():

            barcode.pop("indexes", None)
            barcode.pop("sequences", None)

        return config

    baseline = nonselection(
        resolved_documents[0]
    )

    for resolved in resolved_documents[1:]:

        if nonselection(resolved) != baseline:

            raise ValueError(
                "Incompatible molecular or output settings "
                "in repeated mode " + first["mode"]
            )

    result = copy.deepcopy(first)

    result.pop("sample_id", None)

    result.setdefault("barcodes", {})

    roles = resolved_documents[0]["barcodes"]

    for role, barcode in roles.items():

        if barcode["whitelist"] is None:
            continue

        definitions = [
            item["barcodes"][role]["configuration"]
            for item in resolved_documents
        ]

        combined = result["barcodes"].setdefault(
            role, {}
        )

        combined["indexes"] = union_indexes(*[
            definition.get("indexes", [])
            for definition in definitions
        ])

        combined["sequences"] = union_sequences(*[
            definition.get("sequences")
            for definition in definitions
        ])

    result["annotations"] = {
        "enabled": True,
        "rules": [
            {
                "sample_id": sample,
                "barcodes": rules
            }
            for sample, rules in samples.items()
        ],
        "unassigned_sample_name": "unassigned"
    }

    result.setdefault(
        "output", {}
    ).setdefault(
        "partition_by", ["sample"]
    )

    return result


def aggregate(paths, command, combined_name=None):

    from excel_config import import_workbook
    originals = [
        import_workbook(path, command) if path.suffix.lower() == ".xlsx" else load(path)
        for path in paths
    ]
    documents = [
        pin_mode(absolute_paths(document, path), command)
        for document, path in zip(originals, paths)
    ]

    names = [
        item["run"]
        for item in documents
    ]

    run_name = combined_name or names[0]

    if len(set(names)) > 1:

        warn(
            "Different run names supplied: "
            + ", ".join(names)
            + "; using " + run_name
        )

    # Explicitly supplied shared fields are propagated
    # to all modes before configuration resolution.

    shared = {}

    for field in [
        "processing",
        "paths",
        "dashboard",
        "slack",
        "logging"
    ]:

        value = explicit_shared(
            documents, field
        )

        if value:

            shared[field] = value

    input_documents = []

    for document in documents:

        settings = copy.deepcopy(
            document.get("input", {})
        )

        settings.pop("required_streams", None)

        input_documents.append({
            "input": settings
        })

    physical_input = explicit_shared(
        input_documents, "input"
    )

    if physical_input:

        shared["input"] = physical_input

    output_documents = []

    for document in documents:

        settings = document.get("output", {})

        output_documents.append({
            "output": {
                key: value
                for key, value in settings.items()
                if key in {
                    "directory",
                    "max_open_files",
                    "writer_management",
                    "atomic_publish",
                    "validate_output",
                    "overwrite_existing"
                }
            }
        })

    shared_output = explicit_shared(
        output_documents, "output"
    )

    if shared_output:

        shared["output"] = shared_output

    by_mode = defaultdict(list)

    for document in documents:

        if "mode" not in document:

            raise ValueError(
                "Aggregation inputs must select one mode"
            )

        document["run"] = run_name

        document = merge(
            document, shared
        )

        by_mode[document["mode"]].append(
            document
        )

    modes = []

    for mode, group in by_mode.items():

        merged = merge_same_mode(
            group, command
        )

        overrides = copy.deepcopy(merged)

        overrides.pop("run", None)
        overrides.pop("mode", None)
        overrides.pop("schema_version", None)

        modes.append({
            "name": mode,
            "mode_file": overrides.pop("mode_file"),
            "overrides": overrides
        })

    if len(modes) == 1:

        result = {
            "run": run_name,
            "mode": modes[0]["name"],
            "mode_file": modes[0]["mode_file"],
            **modes[0]["overrides"]
        }

    else:

        result = {
            "run": run_name,
            "modes": modes
        }

    # Comments are retained in the user-level archive,
    # but ignored by the existing configuration resolver.

    result["_comment_aggregation"] = {
        "source_files": [
            str(path.resolve())
            for path in paths
        ],
        "source_run_names": names,
        "combined_mode_count": len(modes)
    }

    # Preserve the original user-level configuration
    # documents independently of compiled annotations.

    result["_comment_aggregation"]["source_configurations"] = [
        copy.deepcopy(document) for document in originals
    ]

    if len(paths) == 1:

        result["_comment_user_run_config"] = copy.deepcopy(originals[0])

    resolved = resolve(
        result, command
    )

    baseline = None

    for mode in resolved["modes"]:

        cfg = mode["configuration"]

        inputs = copy.deepcopy(
            cfg["input"]
        )

        inputs.pop("required_streams", None)

        if baseline is None:

            baseline = inputs

        elif inputs != baseline:

            raise ValueError(
                "Resolved physical input conflict "
                "between modes"
            )

    return result


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "configs",
        nargs="+",
        type=Path
    )

    parser.add_argument(
        "--output",
        type=Path,
        required=True
    )

    parser.add_argument(
        "--run-name"
    )

    parser.add_argument(
        "--unidex",
        default="unidex"
    )

    parser.add_argument(
        "--modes-dir",
        type=Path
    )

    parser.add_argument(
        "--global-config",
        type=Path
    )

    parser.add_argument("--index-dir", type=Path)
    args = parser.parse_args()

    command = [args.unidex]

    if args.modes_dir:

        command += [
            "--modes-dir",
            str(args.modes_dir.resolve())
        ]

    if args.global_config:

        command += [
            "--global-config",
            str(args.global_config.resolve())
        ]

    if args.index_dir:
        command += ["--index-dir", str(args.index_dir.resolve())]

    paths = [
        path.resolve()
        for path in args.configs
    ]

    document = aggregate(
        paths,
        command,
        args.run_name
    )

    # Never silently overwrite a generated configuration.

    with args.output.open("x") as handle:

        json.dump(
            document,
            handle,
            indent=2
        )

        handle.write("\n")

    print(
        "UniDex: Aggregated "
        + str(len(paths))
        + " run configurations",
        file=sys.stderr
    )

    print(
        "UniDex: Generated configuration: "
        + str(args.output.resolve()),
        file=sys.stderr
    )


if __name__ == "__main__":
    main()
