#!/usr/bin/env python3

"""Independent reference for Ultima PCR discovery."""

import argparse
import csv
import json
import re
import statistics

from pathlib import Path
from collections import Counter
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from matplotlib.colors import LogNorm


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--wafer", required=True, type=Path
    )

    parser.add_argument(
        "--prefix", required=True
    )

    parser.add_argument(
        "--indexes", required=True, type=Path
    )

    parser.add_argument(
        "--output", required=True, type=Path
    )

    parser.add_argument(
        "--minimum-reads", type=int,
        default=1000000
    )

    args = parser.parse_args()

    if args.minimum_reads < 0:
        parser.error("--minimum-reads must be nonnegative")

    args.output.mkdir(
        parents=True, exist_ok=True
    )

    # ========================================================
    # Load canonical PCR registry
    # ========================================================

    with args.indexes.open() as handle:

        registry = list(csv.DictReader(
            handle, delimiter="\t"
        ))

    by_sequence = {}
    by_id = {}
    by_well = {}

    for row in registry:

        sequence = row["sequence"].upper()
        identifier = row["ultima_id"]
        well = row["id"]

        if sequence in by_sequence:
            raise ValueError(
                f"Duplicate sequence: {sequence}"
            )

        if identifier in by_id:
            raise ValueError(
                f"Duplicate Ultima ID: {identifier}"
            )

        if well in by_well:
            raise ValueError(
                f"Duplicate well: {well}"
            )

        by_sequence[sequence] = row
        by_id[identifier] = row
        by_well[well] = row

    # ========================================================
    # Load vendor sample XML, when available
    # ========================================================

    xml_lookup = {}

    for path in sorted(
        args.wafer.glob("*_LibraryInfo.xml")
    ):

        root = ET.parse(path).getroot()

        for sample in root.iter("Sample"):

            identifier = sample.get("Index_Label")
            sequence = sample.get("Index_Sequence")
            sample_id = sample.get("Id")

            if not all([
                identifier, sequence, sample_id
            ]):
                continue

            xml_lookup.setdefault(
                (identifier, sequence.upper()), []
            ).append(sample_id)

    # ========================================================
    # Discover the selected physical collection
    # ========================================================

    pattern = re.compile(
        r"-(Z\d+)-([ACGT]+)\.cram$"
    )

    discovered = {}
    unexpected = []
    warnings = []
    errors = []

    observed_ids = {}

    for path in sorted(
        args.wafer.rglob("*.cram")
    ):

        if path.name.endswith("_unmatched.cram"):
            continue

        if not path.name.startswith(
            args.prefix + "_"
        ):
            continue

        match = pattern.search(path.name)

        if not match:

            unexpected.append({
                "path": str(path),
                "reason": "unrecognized_filename"
            })

            continue

        observed_id, sequence = match.groups()

        if (
            observed_id in observed_ids
            and observed_ids[observed_id] != sequence
        ):

            errors.append(
                f"Conflicting sequences for {observed_id}"
            )

        observed_ids[observed_id] = sequence

        if sequence not in by_sequence:

            unexpected.append({
                "path": str(path),
                "reason": "unknown_pcr_sequence",
                "sequence": sequence,
                "ultima_id": observed_id
            })

            continue

        if sequence in discovered:

            errors.append(
                f"Multiple primary CRAMs for {sequence}"
            )

            continue

        # ====================================================
        # Read the matching vendor JSON
        # ====================================================

        metrics_path = path.with_suffix(".json")

        total_reads = None
        pf_reads = None
        metrics_status = "missing"
        sample = None

        if metrics_path.is_file():

            try:

                metrics = json.loads(
                    metrics_path.read_text()
                )

                for field in ["total_reads", "pf_reads"]:

                    value = metrics.get(field)

                    if value is not None and (
                        type(value) is not int
                        or value < 0
                    ):

                        raise ValueError(
                            f"Invalid {field}: {value}"
                        )

                total_reads = metrics.get(
                    "total_reads"
                )

                pf_reads = metrics.get("pf_reads")

                extra = metrics.get(
                    "extra_information", {}
                )

                metrics_id = extra.get("barcode")

                sample = extra.get("sample")

                if (
                    metrics_id is not None
                    and metrics_id != observed_id
                ):

                    errors.append(
                        f"{path.name}: JSON barcode "
                        f"{metrics_id} != {observed_id}"
                    )

                if (
                    total_reads is not None
                    and pf_reads is not None
                    and pf_reads > total_reads
                ):

                    errors.append(
                        f"{path.name}: PF reads exceed "
                        "total reads"
                    )

                metrics_status = (
                    "available"
                    if total_reads is not None
                    else "count_missing"
                )

            except Exception as error:

                total_reads = None
                pf_reads = None

                metrics_status = "invalid"

                warnings.append(
                    f"{metrics_path.name}: {error}"
                )

        expected_id = by_sequence[
            sequence
        ]["ultima_id"]

        if expected_id != observed_id:

            warnings.append(
                f"{path.name}: registry ID "
                f"{expected_id} != observed {observed_id}"
            )

        xml_samples = xml_lookup.get(
            (observed_id, sequence), []
        )

        xml_status = (
            "matched"
            if xml_samples
            else (
                "not_found"
                if xml_lookup
                else "unavailable"
            )
        )

        if sample and xml_samples:

            xml_names = {
                value.split("@")[0]
                for value in xml_samples
            }

            if sample not in xml_names:

                errors.append(
                    f"{path.name}: JSON sample {sample} "
                    f"not among XML samples {xml_names}"
                )

        size = path.stat().st_size

        if size == 0:

            errors.append(
                f"Zero-byte CRAM: {path}"
            )

        discovered[sequence] = {

            "observed_ultima_id": observed_id,

            "cram_path": str(path),

            "cram_bytes": size,

            "vendor_total_reads": total_reads,

            "vendor_pf_reads": pf_reads,

            "metrics_status": metrics_status,

            "metrics_path": str(metrics_path),

            "xml_status": xml_status,

            "vendor_sample": sample
        }

    # ========================================================
    # Reconcile every PCR well
    # ========================================================

    results = []

    for entry in registry:

        sequence = entry["sequence"].upper()

        row = {

            "index_set": args.indexes.stem,

            "well": entry["id"],

            "sequence": sequence,

            "expected_ultima_id":
                entry["ultima_id"]
        }

        physical = discovered.get(sequence)

        if physical is None:

            row.update({

                "status": "missing",

                "auto_selected": False,

                "explicit_selected": False
            })

        else:

            row.update(physical)

            reads = row["vendor_total_reads"]

            if reads is None:

                status = "unknown_read_count"

                auto = True

            elif reads == 0:

                status = "vendor_zero_reads"

                # Pending physical empty-file verification.
                auto = True

            elif reads < args.minimum_reads:

                status = "low_representation"

                auto = False

            else:

                status = "represented"

                auto = True

            row.update({

                "status": status,

                "auto_selected": auto,

                "explicit_selected": True
            })

        results.append(row)

    # ========================================================
    # Report statistics
    # ========================================================

    fields = [

        "index_set",
        "well",
        "sequence",
        "expected_ultima_id",
        "observed_ultima_id",
        "vendor_sample",
        "status",
        "auto_selected",
        "explicit_selected",
        "vendor_total_reads",
        "vendor_pf_reads",
        "cram_bytes",
        "metrics_status",
        "metrics_path",
        "xml_status",
        "cram_path"
    ]

    with (
        args.output / "pcr_representation.tsv"
    ).open("w") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(results)

    counts = [
        row["vendor_total_reads"]
        for row in results
        if row.get("vendor_total_reads") is not None
    ]

    thresholds = [
        0, 1000, 10000, 100000,
        1000000, 10000000,
        50000000, 100000000
    ]

    threshold_results = []

    for threshold in thresholds:

        retained = [
            count for count in counts
            if count >= threshold
        ]

        threshold_results.append({

            "threshold": threshold,

            "libraries_retained": len(retained),

            "reads_retained": sum(retained),

            "fraction_reads_retained": (
                sum(retained) / sum(counts)
                if sum(counts)
                else None
            )
        })

    summary = {

        "wafer": str(args.wafer),

        "prefix": args.prefix,

        "registry_wells": len(registry),

        "matched_crams": len(discovered),

        "total_cram_bytes": sum(
            row.get("cram_bytes", 0)
            for row in results
        ),

        "known_read_counts": len(counts),

        "vendor_total_reads_known_sum": sum(counts),

        "minimum_reads": args.minimum_reads,

        "status_counts": dict(Counter(
            row["status"] for row in results
        )),

        "xml_status_counts": dict(Counter(
            row.get("xml_status", "missing")
            for row in results
        )),

        "auto_selected": sum(
            row["auto_selected"]
            for row in results
        ),

        "explicit_selected": sum(
            row["explicit_selected"]
            for row in results
        ),

        "median_reads": (
            statistics.median(counts)
            if counts else None
        ),

        "threshold_sensitivity":
            threshold_results,

        "unexpected": unexpected,

        "warnings": warnings,

        "errors": errors
    }

    (
        args.output / "discovery_summary.json"
    ).write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    if errors:

        print(json.dumps(summary, indent=2))

        raise SystemExit(
            "ULTIMA_DISCOVERY_REFERENCE=FAIL"
        )

    # ========================================================
    # Discovery reference dashboard
    # ========================================================

    plate = np.full((8, 12), np.nan)

    statuses = {}

    for row in results:

        well = row["well"]

        match = re.fullmatch(
            r"([A-H])(\d{2})", well
        )

        if not match:
            continue

        i = ord(match.group(1)) - ord("A")
        j = int(match.group(2)) - 1

        if not 0 <= j < 12:
            continue

        value = row.get("vendor_total_reads")

        if value is not None:

            plate[i, j] = max(value, 1)

        statuses[(i, j)] = row["status"]

    fig, axes = plt.subplots(
        2, 1,
        figsize=(12, 10),
        gridspec_kw={"height_ratios": [3, 2]},
        layout="constrained"
    )

    fig.suptitle(
        f"Ultima PCR discovery | {args.prefix}",
        fontsize=17,
        fontweight="bold"
    )

    ax = axes[0]

    image = ax.imshow(
        np.ma.masked_invalid(plate),
        norm=LogNorm(
            vmin=1,
            vmax=max(max(counts, default=1), 10)
        ),
        cmap="viridis",
        aspect="equal"
    )

    ax.set_xticks(range(12))
    ax.set_xticklabels(range(1, 13))

    ax.set_yticks(range(8))
    ax.set_yticklabels(list("ABCDEFGH"))

    ax.xaxis.tick_top()

    ax.set_title(
        "PCR representation by physical well",
        pad=15
    )

    for (i, j), status in statuses.items():

        value = plate[i, j]

        if np.isnan(value):

            label = (
                "Missing" if status == "missing"
                else "Unknown"
            )

        elif status == "vendor_zero_reads":

            label = "0"

        elif value >= 1e6:

            label = f"{value/1e6:.0f}M"

        elif value >= 1e3:

            label = f"{value/1e3:.0f}k"

        else:

            label = str(int(value))

        color = (
            "black"
            if np.isnan(value) or value >= 1e7
            else "white"
        )

        ax.text(
            j, i, label,
            ha="center", va="center",
            fontsize=8,
            color=color
        )

        if status == "low_representation":

            from matplotlib.patches import Rectangle

            ax.add_patch(Rectangle(
                (j-0.48, i-0.48),
                0.96, 0.96,
                fill=False,
                edgecolor="orange",
                linewidth=2
            ))

    fig.colorbar(
        image, ax=ax,
        label="Vendor-reported reads (log scale)"
    )

    ax = axes[1]

    ordered = sorted(
        [
            (row["well"], row["vendor_total_reads"])
            for row in results
            if row.get("vendor_total_reads") is not None
        ],
        key=lambda item: item[1],
        reverse=True
    )

    values = [max(v, 1) for _, v in ordered]

    colors = [

        "#168b80"
        if v >= args.minimum_reads
        else "#d97706"

        for _, v in ordered
    ]

    ax.bar(
        range(len(values)),
        values,
        color=colors,
        width=0.9
    )

    ax.set_yscale("log")

    if args.minimum_reads > 0:

        ax.axhline(
            args.minimum_reads,
            color="black",
            linestyle="--",
            linewidth=1,
            label="Automatic selection threshold"
        )

        ax.legend()

    ax.set_xlabel(
        "PCR wells ranked by representation"
    )

    ax.set_ylabel("Vendor-reported reads")

    ax.set_title(
        f"{len(discovered)} matched wells | "
        f"{sum(counts):,} known reads"
    )

    for extension in ["png", "pdf"]:

        fig.savefig(
            args.output /
            f"discovery_reference.{extension}",
            dpi=180
        )

    plt.close(fig)

    print(json.dumps(summary, indent=2))

    print("\n=== Threshold sensitivity ===")

    for row in threshold_results:

        fraction = row["fraction_reads_retained"]

        fraction_label = (
            f"{fraction:.8%}"
            if fraction is not None
            else "unknown"
        )

        print(
            f'{row["threshold"]:>12,d}',
            f'{row["libraries_retained"]:>5d}',
            f'{row["reads_retained"]:>18,d}',
            fraction_label,
            sep="\t"
        )

    print("\nULTIMA_DISCOVERY_REFERENCE=PASS")


if __name__ == "__main__":

    main()
