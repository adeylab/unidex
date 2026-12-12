#!/usr/bin/env python3

"""Export native UniDex discovery results.

The native JSON manifest remains authoritative.
No sequencing inputs are opened by this utility.
"""

import argparse
import csv
import json

from pathlib import Path


def write_json(path, document):

    path.write_text(
        json.dumps(document, indent=4) + "\n"
    )


def write_tsv(path, rows, fields):

    with path.open("w") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore"
        )

        writer.writeheader()

        for row in rows:

            normalized = {}

            for key, value in row.items():

                if isinstance(value, (dict, list)):

                    value = json.dumps(
                        value,
                        separators=(",", ":")
                    )

                normalized[key] = value

            writer.writerow(normalized)


def export_discovery(document, output):

    if document.get("manifest_schema_version") != 1:

        raise ValueError(
            "Unsupported input manifest schema"
        )

    groups = document["input_groups"]

    if document["group_count"] != len(groups):

        raise ValueError(
            "Manifest group count is inconsistent"
        )

    rows = []

    seen_paths = set()

    for ordinal, group in enumerate(groups, 1):

        metadata = group.get("ultima") or {}

        for stream, physical in group["streams"].items():

            path = physical["path"]

            if path in seen_paths:

                raise ValueError(
                    f"Duplicate physical path: {path}"
                )

            seen_paths.add(path)

            row = {

                "group_order": ordinal,

                "group_id": group["id"],

                "stream": stream,

                "path": path,

                "size_bytes":
                    physical["size_bytes"],

                "lane": group.get("lane"),

                "chunk": group.get("chunk"),

                "pcr_id":
                    metadata.get("observed_ultima_id"),

                "pcr_sequence":
                    metadata.get("sequence"),

                "index_set":
                    metadata.get("index_set"),

                "well":
                    metadata.get("well"),

                "expected_ultima_id":
                    metadata.get("expected_ultima_id"),

                "vendor_sample":
                    metadata.get("vendor_sample"),

                "vendor_reads":
                    metadata.get("vendor_total_reads"),

                "vendor_pf_reads":
                    metadata.get("vendor_pf_reads"),

                "metrics_status":
                    metadata.get("metrics_status"),

                "annotation_status":
                    metadata.get("annotation_status"),

                "status":
                    metadata.get("status")
            }

            rows.append(row)

    if len(rows) != document["file_count"]:

        raise ValueError(
            "Manifest file count is inconsistent"
        )

    total_bytes = sum(
        row["size_bytes"] for row in rows
    )

    if total_bytes != document["total_bytes"]:

        raise ValueError(
            "Manifest byte count is inconsistent"
        )

    output.mkdir(
        parents=True, exist_ok=True
    )

    # Preserve the complete native manifest.

    write_json(

        output / "input_manifest.json",

        document
    )

    # Export one physical file per TSV row.

    fields = [

        "path",

        "group_order",

        "group_id",

        "stream",

        "size_bytes",

        "lane",

        "chunk",

        "pcr_id",

        "pcr_sequence",

        "index_set",

        "well",

        "expected_ultima_id",

        "vendor_sample",

        "vendor_reads",

        "vendor_pf_reads",

        "metrics_status",

        "annotation_status",

        "status"
    ]

    write_tsv(

        output / "input_manifest.tsv",

        rows,

        fields
    )

    exclusions = document.get(
        "excluded_files", []
    )

    write_tsv(

        output / "excluded_inputs.tsv",

        exclusions,

        ["path", "reason"]
    )

    ultima = document.get(
        "ultima_discovery"
    )

    if ultima:

        representation = ultima.get(
            "pcr_representation", []
        )

        fields = [

            "index_set",

            "well",

            "sequence",

            "expected_ultima_id",

            "observed_ultima_id",

            "vendor_sample",

            "expected",

            "selected",

            "status",

            "annotation_status",

            "vendor_total_reads",

            "vendor_pf_reads",

            "cram_bytes",

            "metrics_status",

            "metrics_path",

            "exclusion_reason",

            "cram_path",

            "index_metadata",

            "annotation_candidates"
        ]

        write_tsv(

            output / "pcr_representation.tsv",

            representation,

            fields
        )

    # Produce a compact discovery summary without
    # duplicating the full physical file inventory.

    summary = {

        key: value

        for key, value in document.items()

        if key not in {

            "input_groups",

            "excluded_files",

            "ultima_discovery"
        }
    }

    if ultima:

        summary["ultima_discovery"] = {

            key: value

            for key, value in ultima.items()

            if key != "pcr_representation"
        }

    write_json(

        output / "input_discovery_summary.json",

        summary
    )

    print("Run:", document["run"])

    print("Platform:", document["platform"])

    print("Selected groups:", len(groups))

    print("Selected physical files:", len(rows))

    print("Selected bytes:", f"{total_bytes:,}")

    print("Excluded files:", len(exclusions))

    if ultima:

        print(

            "Selected vendor reads:",

            f'{ultima["selected_vendor_reads_known_sum"]:,}'
        )

        print(

            "PCR representation rows:",

            len(representation)
        )

    print("Output:", output)

    print("DISCOVERY_EXPORT=PASS")


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(

        "manifest",

        type=Path
    )

    parser.add_argument(

        "--output",

        required=True,

        type=Path
    )

    args = parser.parse_args()

    document = json.loads(
        args.manifest.read_text()
    )

    export_discovery(

        document,

        args.output
    )


if __name__ == "__main__":

    main()
