#!/usr/bin/env python3

"""UniDex input discovery and physical preflight reporting."""

import argparse
import json
import math
import re
import textwrap

from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle


# ============================================================
# Shared reporting style
# ============================================================

COLORS = {
    "ink": "#183247",
    "muted": "#64748b",
    "selected": "#168b80",
    "excluded": "#aeb9c6",
    "warning": "#d97706",
    "error": "#b91c1c",
    "blue": "#3579b1",
    "grid": "#e2e8f0",
    "missing": "#f1f5f9"
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 13,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": COLORS["grid"],
    "text.color": COLORS["ink"],
    "axes.labelcolor": COLORS["ink"],
    "xtick.color": COLORS["muted"],
    "ytick.color": COLORS["muted"],
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42
})


def compact(value):

    if value is None:
        return "Unknown"

    for scale, suffix in [
        (1e12, "T"),
        (1e9, "B"),
        (1e6, "M"),
        (1e3, "k")
    ]:

        if abs(value) >= scale:
            return f"{value / scale:.4g}{suffix}"

    return f"{value:,}"


def storage(value):

    if value >= 1e12:
        return f"{value / 1e12:.2f} TB"

    if value >= 1e9:
        return f"{value / 1e9:.1f} GB"

    if value >= 1e6:
        return f"{value / 1e6:.1f} MB"

    return f"{value:,} bytes"


def section(ax, title):

    ax.set_title(
        title,
        loc="left",
        pad=14,
        color=COLORS["ink"]
    )


def blank(ax):

    ax.set_axis_off()


def known_sum(rows, field):

    values = [
        row[field]
        for row in rows
        if row.get(field) is not None
    ]

    return sum(values), len(values)


def read_json(path):

    return json.loads(Path(path).read_text())


def validate_manifest(document):

    if document.get("manifest_schema_version") != 1:

        raise ValueError(
            "Unsupported discovery manifest version"
        )

    groups = document["input_groups"]

    ids = [group["id"] for group in groups]

    if len(ids) != len(set(ids)):

        raise ValueError("Duplicate manifest group IDs")

    if document["group_count"] != len(groups):

        raise ValueError("Inconsistent manifest group count")

    files = [
        item
        for group in groups
        for item in group["streams"].values()
    ]

    if len(files) != document["file_count"]:

        raise ValueError("Inconsistent manifest file count")

    if sum(
        item["size_bytes"] for item in files
    ) != document["total_bytes"]:

        raise ValueError("Inconsistent manifest storage total")


def validate_preflight(document, preflight):

    if preflight is None:
        return

    if preflight["run"] != document["run"]:

        raise ValueError(
            "Preflight run does not match manifest"
        )

    if (
        preflight["manifest_group_count"]
        != document["group_count"]
    ):

        raise ValueError(
            "Preflight manifest group count mismatch"
        )

    available = {
        group["id"]
        for group in document["input_groups"]
    }

    inspected = [
        group["id"]
        for group in preflight["groups"]
    ]

    if (
        len(inspected) != len(set(inspected))
        or not set(inspected).issubset(available)
    ):

        raise ValueError(
            "Preflight group identities do not match manifest"
        )

    if len(inspected) != preflight["inspected_group_count"]:

        raise ValueError(
            "Inconsistent preflight group count"
        )


# ============================================================
# Run overview
# ============================================================

def draw_overview(ax, document, preflight, mode):

    blank(ax)

    ultima = document.get("ultima_discovery") or {}

    settings = document.get("discovery_settings") or {}

    selection = ultima.get("input_selection")

    if not selection:

        if ultima.get("explicit_pcr_selection"):
            selection = "Explicit PCR selection"
        elif ultima:
            selection = "Automatic discovery"
        else:
            selection = settings.get(
                "method", "Automatic discovery"
            )

    selection = selection.replace("_", " ")

    ax.text(
        0.0, 0.97,
        "UniDex",
        fontsize=28,
        fontweight="bold",
        transform=ax.transAxes,
        va="top"
    )

    ax.text(
        0.0, 0.80,
        "Input discovery and validation",
        fontsize=17,
        transform=ax.transAxes,
        va="top"
    )

    run = document["run"]

    subtitle = (
        f"{run}\n"
        f"{document['platform'].upper()} | "
        f"{document['format'].upper()} | "
        f"{selection}"
    )

    if mode:
        subtitle += f"\nAssay: {mode}"

    ax.text(
        0.0, 0.66,
        subtitle,
        fontsize=11,
        color=COLORS["muted"],
        transform=ax.transAxes,
        va="top"
    )

    cards = [
        (
            "Physical input files",
            f"{document['file_count']:,}"
        ),
        (
            "Input storage",
            storage(document["total_bytes"])
        )
    ]

    if ultima:

        selected_rows = [
            group.get("ultima") or {}
            for group in document["input_groups"]
        ]

        pcr_ids = {
            row["observed_ultima_id"]
            for row in selected_rows
            if row.get("observed_ultima_id")
        }

        cards.extend([
            (
                "Observed PCR IDs",
                str(len(pcr_ids))
            ),
            (
                "Known selected reads",
                compact(
                    ultima.get(
                        "selected_vendor_reads_known_sum"
                    )
                    if ultima.get(
                        "selected_known_read_counts", 0
                    )
                    else None
                )
            )
        ])

    else:

        lanes = {
            group["lane"]
            for group in document["input_groups"]
            if group.get("lane") is not None
        }

        cards.extend([
            ("Input groups", str(document["group_count"])),
            ("Observed lanes", str(len(lanes)))
        ])

    for i, (label, value) in enumerate(cards):

        x = i * 0.25

        ax.text(
            x, 0.30,
            label,
            fontsize=9,
            color=COLORS["muted"],
            transform=ax.transAxes
        )

        ax.text(
            x, 0.16,
            value,
            fontsize=min(23, 155 / max(len(value), 1)),
            fontweight="bold",
            transform=ax.transAxes
        )

    if preflight is None:

        validation = "Physical preflight not supplied"
        color = COLORS["muted"]

    elif not preflight["passed"]:

        validation = "Physical preflight FAILED"
        color = COLORS["error"]

    elif not preflight["all_groups_inspected"]:

        validation = "Physical preflight passed for a subset"
        color = COLORS["warning"]

    else:

        validation = "Sampled physical preflight passed"
        color = COLORS["selected"]

    ax.text(
        0.0, 0.01,
        validation,
        fontsize=10,
        color=color,
        transform=ax.transAxes
    )


# ============================================================
# PCR representation aggregation
# ============================================================

def aggregate_wells(rows):

    wells = {}

    for row in rows:

        plate = row.get("index_set")
        well = row.get("well")

        if not plate or not well:
            continue

        key = (plate, well)

        entry = wells.setdefault(key, {
            "reads": 0,
            "known": 0,
            "unknown": 0,
            "physical": 0,
            "selected": 0,
            "selected_reads": 0,
            "missing": False
        })

        if not row.get("cram_path"):

            if row.get("status") == "missing":
                entry["missing"] = True

            continue

        entry["physical"] += 1

        reads = row.get("vendor_total_reads")

        if reads is None:

            entry["unknown"] += 1

        else:

            entry["known"] += 1
            entry["reads"] += reads

        if row.get("selected"):

            entry["selected"] += 1

            if reads is not None:
                entry["selected_reads"] += reads

    return wells


def draw_plate(ax, plate, wells):

    section(ax, f"PCR plate representation | {plate}")

    matrix = np.full((8, 12), np.nan)

    plotted = {}

    for (name, well), entry in wells.items():

        if name != plate:
            continue

        match = re.fullmatch(
            r"([A-H])([0-9]{1,2})",
            well
        )

        if not match:
            continue

        i = ord(match.group(1)) - ord("A")
        j = int(match.group(2)) - 1

        if not 0 <= j < 12:
            continue

        if (i, j) in plotted:

            raise ValueError(
                f"Duplicate physical plate coordinate: "
                f"{plate}:{well}"
            )

        plotted[(i, j)] = entry

        if entry["known"]:

            matrix[i, j] = max(entry["reads"], 1)

    finite = matrix[np.isfinite(matrix)]

    maximum = max(
        float(finite.max()) if finite.size else 1,
        10
    )

    cmap = plt.get_cmap("viridis").copy()

    cmap.set_bad(COLORS["missing"])

    image = ax.imshow(
        np.ma.masked_invalid(matrix),
        norm=LogNorm(vmin=1, vmax=maximum),
        cmap=cmap,
        aspect="equal"
    )

    ax.set_anchor("C")

    ax.set_xticks(range(12))
    ax.set_xticklabels(range(1, 13))

    ax.set_yticks(range(8))
    ax.set_yticklabels(list("ABCDEFGH"))

    ax.xaxis.tick_top()

    ax.tick_params(length=0)

    for i in range(8):

        for j in range(12):

            entry = plotted.get((i, j))

            if entry is None:

                ax.text(
                    j, i, "—",
                    ha="center", va="center",
                    fontsize=8,
                    color=COLORS["muted"]
                )

                continue

            if entry["physical"] == 0:

                label = "Missing"

            elif not entry["known"]:

                label = "Unknown"

            else:

                label = compact(entry["reads"])

                if entry["unknown"]:
                    label += "*"

            value = matrix[i, j]

            color = (
                "white"
                if np.isfinite(value)
                and image.norm(value) < 0.65
                else COLORS["ink"]
            )

            ax.text(
                j, i, label,
                ha="center", va="center",
                fontsize=8,
                color=color
            )

            if entry["physical"]:

                if entry["selected"] == 0:

                    edge = COLORS["excluded"]

                elif (
                    entry["selected"]
                    < entry["physical"]
                ):

                    edge = COLORS["warning"]

                else:

                    edge = COLORS["selected"]

                ax.add_patch(Rectangle(
                    (j - 0.47, i - 0.47),
                    0.94, 0.94,
                    fill=False,
                    linewidth=2.3,
                    edgecolor=edge
                ))

    ax.figure.colorbar(
        image,
        ax=ax,
        fraction=0.025,
        pad=0.03,
        label="Known vendor reads (log scale)"
    )

    ax.set_xlabel(
        "Teal border: all files selected | "
        "Orange: partial selection | Gray: excluded\n"
        "* partial read-count information | "
        "— no reported observation"
    )


# ============================================================
# Selection and representation plots
# ============================================================

def draw_selection(ax, rows, ultima):

    section(ax, "PCR library selection")

    blank(ax)

    observed = [
        row for row in rows
        if row.get("cram_path")
    ]

    selected = [
        row for row in observed
        if row.get("selected")
    ]

    n_total = len(observed)

    n_selected = len(selected)

    n_excluded = n_total - n_selected

    fraction = (
        n_selected / n_total
        if n_total else 0
    )

    ax.add_patch(Rectangle(
        (0, 0.48),
        fraction,
        0.23,
        transform=ax.transAxes,
        color=COLORS["selected"]
    ))

    ax.add_patch(Rectangle(
        (fraction, 0.48),
        1 - fraction,
        0.23,
        transform=ax.transAxes,
        color=COLORS["excluded"]
    ))

    ax.text(
        0, 0.83,
        f"{n_selected:,} selected",
        fontsize=13,
        fontweight="bold",
        color=COLORS["selected"],
        transform=ax.transAxes
    )

    ax.text(
        1, 0.83,
        f"{n_excluded:,} excluded",
        fontsize=13,
        fontweight="bold",
        ha="right",
        transform=ax.transAxes
    )

    candidate_reads, known = known_sum(
        observed,
        "vendor_total_reads"
    )

    selected_reads, _ = known_sum(
        selected,
        "vendor_total_reads"
    )

    if candidate_reads:

        retention = (
            selected_reads / candidate_reads * 100
        )

        message = (
            f"{retention:.6f}% of known reads retained | "
            f"{known}/{n_total} counts available"
        )

    else:

        message = (
            "Read retention unavailable"
        )

    ax.text(
        0, 0.24,
        message,
        fontsize=10,
        transform=ax.transAxes
    )

    if ultima.get("input_selection") == "explicit_manifest":

        ax.text(
            0, 0.03,
            "Scope: supplied manifest only",
            fontsize=9,
            color=COLORS["muted"],
            transform=ax.transAxes
        )


def draw_ranked_reads(ax, rows, ultima):

    section(ax, "Physical CRAM read-count distribution")

    known = sorted(
        [
            row for row in rows
            if row.get("cram_path")
            and row.get("vendor_total_reads") is not None
        ],
        key=lambda row: row["vendor_total_reads"],
        reverse=True
    )

    if not known:

        blank(ax)

        ax.text(
            0.0, 0.5,
            "No vendor read counts available",
            transform=ax.transAxes
        )

        return

    counts = [
        max(row["vendor_total_reads"], 1)
        for row in known
    ]

    colors = [
        COLORS["selected"]
        if row.get("selected")
        else COLORS["excluded"]
        for row in known
    ]

    ax.bar(
        range(len(counts)),
        counts,
        color=colors,
        width=0.9
    )

    ax.set_yscale("log")

    threshold = ultima.get("minimum_reads", 0)

    explicit = (
        ultima.get("explicit_pcr_selection", False)
        or ultima.get("input_selection") == "explicit_manifest"
    )

    if threshold and threshold > 0:

        ax.axhline(
            threshold,
            color=COLORS["warning"],
            linestyle="--",
            linewidth=1.3,
            label=(
                "Reference threshold (not applied)"
                if explicit
                else "Automatic selection threshold"
            )
        )

        ax.legend(
            frameon=False,
            fontsize=9
        )

    ax.set_xlabel(
        "Physical CRAMs ranked by known read count"
    )

    ax.set_ylabel("Vendor-reported reads")

    ax.grid(
        axis="y",
        color=COLORS["grid"],
        which="major"
    )

    ax.set_axisbelow(True)

    unknown = sum(
        row.get("cram_path") is not None
        and row.get("vendor_total_reads") is None
        for row in rows
    )

    zeros = sum(
        row.get("vendor_total_reads") == 0
        for row in known
    )

    ax.text(
        0, -0.22,
        f"Unknown counts omitted: {unknown} | "
        f"Zero-count libraries plotted at 1: {zeros}",
        transform=ax.transAxes,
        fontsize=9,
        color=COLORS["muted"]
    )


# ============================================================
# Multi-file PCR and wafer representation
# ============================================================

def wafer_label(row):

    if row.get("wafer"):
        return str(row["wafer"])

    source = row.get("source_metadata") or {}

    if source.get("wafer"):
        return str(source["wafer"])

    return None


def aggregate_pcr(rows):

    result = defaultdict(
        lambda: {
            "files": 0,
            "known": 0,
            "unknown": 0,
            "reads": 0
        }
    )

    for row in rows:

        if not row.get("selected"):
            continue

        identifier = row.get("observed_ultima_id")

        if not identifier:
            continue

        entry = result[identifier]

        entry["files"] += 1

        count = row.get("vendor_total_reads")

        if count is None:

            entry["unknown"] += 1

        else:

            entry["known"] += 1
            entry["reads"] += count

    return dict(result)


def draw_aggregated_pcr(ax, rows):

    section(ax, "Selected reads aggregated by PCR identity")

    aggregate = aggregate_pcr(rows)

    ordered = sorted(
        aggregate,
        key=lambda key: aggregate[key]["reads"],
        reverse=True
    )

    values = [
        aggregate[key]["reads"] / 1e6
        for key in ordered
    ]

    ax.bar(
        range(len(ordered)),
        values,
        color=COLORS["blue"]
    )

    ax.set_xticks(range(len(ordered)))

    ax.set_xticklabels(
        [
            f"{key}\n({aggregate[key]['files']} files)"
            for key in ordered
        ],
        rotation=(
            90 if len(ordered) > 12 else 0
        ),
        fontsize=(
            7 if len(ordered) > 12 else 9
        )
    )

    ax.set_ylabel("Known reads (millions)")

    ax.grid(
        axis="y",
        color=COLORS["grid"]
    )

    ax.set_axisbelow(True)

    unknown = sum(
        entry["unknown"]
        for entry in aggregate.values()
    )

    ax.text(
        0, -0.22,
        f"{len(aggregate)} observed PCR identities | "
        f"{unknown} selected files with unknown counts",
        transform=ax.transAxes,
        fontsize=9,
        color=COLORS["muted"]
    )


def draw_wafer_balance(ax, rows):

    section(ax, "Known read contribution by wafer")

    selected = [
        row for row in rows
        if row.get("selected")
    ]

    wafers = sorted({
        wafer_label(row)
        for row in selected
        if wafer_label(row)
    })

    identifiers = sorted({
        row["observed_ultima_id"]
        for row in selected
        if row.get("observed_ultima_id")
    })

    data = defaultdict(int)

    for row in selected:

        wafer = wafer_label(row)
        identifier = row.get("observed_ultima_id")
        reads = row.get("vendor_total_reads")

        if (
            wafer
            and identifier
            and reads is not None
        ):

            data[(wafer, identifier)] += reads

    bottom = np.zeros(len(wafers))

    palette = plt.get_cmap("tab20")

    for i, identifier in enumerate(identifiers):

        values = np.array([
            data[(wafer, identifier)] / 1e6
            for wafer in wafers
        ])

        ax.bar(
            range(len(wafers)),
            values,
            bottom=bottom,
            label=identifier,
            color=palette(i % 20)
        )

        bottom += values

    ax.set_xticks(range(len(wafers)))

    short_labels = [
        wafer.split("-")[0]
        for wafer in wafers
    ]

    if len(set(short_labels)) != len(wafers):
        short_labels = wafers

    ax.set_xticklabels(
        short_labels,
        rotation=0 if len(set(short_labels)) == len(wafers)
            and all(len(label) <= 12 for label in short_labels)
            else 30,
        fontsize=9
    )

    ax.set_xlabel("Wafer run ID")

    ax.set_ylabel("Known reads (millions)")

    if len(identifiers) <= 12:

        ax.legend(
            frameon=False,
            ncol=min(len(identifiers), 4)
        )

    omitted = sum(
        wafer_label(row) is None
        or not row.get("observed_ultima_id")
        or row.get("vendor_total_reads") is None
        for row in selected
    )

    ax.text(
        0, -0.30,
        f"Selected files lacking required metadata: {omitted}",
        transform=ax.transAxes,
        fontsize=9,
        color=COLORS["muted"]
    )


# ============================================================
# Illumina representation
# ============================================================

def draw_wafer_log_balance(ax, rows):

    section(ax, "Read representation across wafers")

    selected = [
        row for row in rows
        if row.get("selected")
    ]

    data = defaultdict(int)

    for row in selected:

        wafer = wafer_label(row)

        identifier = row.get("observed_ultima_id")

        reads = row.get("vendor_total_reads")

        if wafer and identifier and reads is not None:

            data[(wafer, identifier)] += reads

    wafers = sorted({
        wafer for wafer, identifier in data
    })

    identifiers = sorted({
        identifier for wafer, identifier in data
    })

    if not wafers or not identifiers:

        blank(ax)

        ax.text(
            0, 0.5,
            "No known wafer-level read counts",
            transform=ax.transAxes
        )

        return

    palette = plt.get_cmap("tab20")

    x = np.arange(len(wafers))

    width = 0.8 / len(identifiers)

    for i, identifier in enumerate(identifiers):

        values = [
            data.get((wafer, identifier), 0)
            for wafer in wafers
        ]

        positions = (
            x + (i - (len(identifiers) - 1) / 2) * width
        )

        positive = np.array(values) > 0

        ax.bar(
            positions[positive],
            np.array(values)[positive],
            width=width,
            label=identifier,
            color=palette(i % 20)
        )

    ax.set_yscale("log")

    labels = [
        wafer.split("-")[0]
        for wafer in wafers
    ]

    if len(set(labels)) != len(labels):
        labels = wafers

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)

    ax.set_xlabel("Wafer run ID")
    ax.set_ylabel("Known vendor reads")

    ax.grid(
        axis="y",
        color=COLORS["grid"]
    )

    ax.set_axisbelow(True)

    if len(identifiers) <= 12:

        ax.legend(
            frameon=False,
            ncol=min(len(identifiers), 4)
        )

    ax.text(
        0, -0.22,
        "Zero and unavailable counts are omitted from the log scale.",
        transform=ax.transAxes,
        fontsize=9,
        color=COLORS["muted"]
    )


def draw_illumina(ax, document):

    section(ax, "Physical input storage by lane and stream")

    data = defaultdict(int)

    for group in document["input_groups"]:

        lane = (
            str(group["lane"])
            if group.get("lane") is not None
            else "Unknown"
        )

        for stream, file in group["streams"].items():

            data[(lane, stream)] += file["size_bytes"]

    lanes = sorted(
        {lane for lane, stream in data},
        key=lambda lane: (
            lane == "Unknown",
            int(lane) if lane.isdigit() else 0
        )
    )

    streams = document["required_streams"]

    bottom = np.zeros(len(lanes))

    for stream in streams:

        values = np.array([
            data[(lane, stream)] / 1e9
            for lane in lanes
        ])

        ax.bar(
            range(len(lanes)),
            values,
            bottom=bottom,
            label=stream
        )

        bottom += values

    ax.set_xticks(range(len(lanes)))
    ax.set_xticklabels(lanes)

    ax.set_xlabel("Lane")
    ax.set_ylabel("Input storage (GB)")

    ax.legend(frameon=False)

    ax.text(
        0, -0.22,
        "File size is not a direct measurement of read count.",
        transform=ax.transAxes,
        fontsize=9,
        color=COLORS["muted"]
    )


# ============================================================
# Validation and provenance
# ============================================================

def draw_validation(ax, document, preflight):

    blank(ax)

    section(ax, "Discovery and physical validation")

    ultima = document.get("ultima_discovery") or {}

    warnings = ultima.get("warnings", [])

    lines = [
        (
            "Discovery warnings",
            str(len(warnings)),
            len(warnings) > 0
        )
    ]

    if ultima:

        for label, field in [
            (
                "Unknown vendor read counts",
                "unknown_read_count_crams"
            ),
            (
                "Ambiguous automatic annotations",
                "ambiguous_annotation_crams"
            ),
            (
                "Missing explicitly requested wells",
                "missing_expected_wells"
            )
        ]:

            if field in ultima:

                value = ultima[field]

                lines.append(
                    (label, str(value), value > 0)
                )

    if preflight:

        groups = preflight["groups"]

        counts = Counter(
            group.get(
                "read_count_validation",
                "not_available"
            )
            for group in groups
        )

        lines.extend([
            (
                "Physical groups inspected",
                f"{preflight['inspected_group_count']}"
                f" / {document['group_count']}",
                not preflight["all_groups_inspected"]
            ),
            (
                "Sampled sequencing records",
                f"{preflight['sampled_bundles']:,}",
                False
            ),
            (
                "Complete vendor count matches",
                str(counts["exact_match"]),
                False
            ),
            (
                "Failed physical groups",
                str(preflight["failed_groups"]),
                preflight["failed_groups"] > 0
            ),
            (
                "Preflight warnings",
                str(preflight["warning_count"]),
                preflight["warning_count"] > 0
            ),
            (
                "Physical preflight runtime",
                f"{preflight['elapsed_seconds']:.3f} s",
                False
            )
        ])

    else:

        lines.append((
            "Physical preflight",
            "Not supplied",
            True
        ))

    for i, (label, value, caution) in enumerate(lines):

        y = 0.92 - i * 0.84 / max(len(lines), 1)

        ax.text(
            0, y, label,
            fontsize=10,
            transform=ax.transAxes
        )

        ax.text(
            0.98, y, value,
            ha="right",
            fontsize=10,
            fontweight="bold",
            color=(
                COLORS["warning"]
                if caution
                else COLORS["ink"]
            ),
            transform=ax.transAxes
        )

        ax.plot(
            [0, 0.98],
            [y - 0.025, y - 0.025],
            color=COLORS["grid"],
            linewidth=0.8,
            transform=ax.transAxes
        )

    ax.text(
        0, 0.01,
        "Sampled preflight is not whole-file integrity validation.",
        color=COLORS["muted"],
        fontsize=9,
        transform=ax.transAxes
    )


def draw_exclusions(ax, document):

    blank(ax)

    section(ax, "Input exclusion summary")

    counts = Counter(
        row["reason"]
        for row in document.get("excluded_files", [])
    )

    if not counts:

        ax.text(
            0, 0.7,
            "No exclusions in supplied manifest scope.",
            transform=ax.transAxes
        )

        return

    labels = {
        "ultima_prefix_mismatch":
            "Outside requested collection",
        "below_ultima_minimum_reads":
            "Below minimum read threshold",
        "pcr_not_selected":
            "PCR well not selected",
        "exclude_pattern:*_unmatched.cram":
            "Vendor unmatched CRAM",
        "exclude_pattern:*-TT-TT.cram":
            "TT-TT inputs",
        "exclude_pattern:*UNKN*":
            "Unknown barcode inputs"
    }

    ordered = counts.most_common(10)

    remainder = sum(counts.values()) - sum(
        value for _, value in ordered
    )

    if remainder:
        ordered.append(("Other exclusions", remainder))

    for i, (reason, count) in enumerate(ordered):

        y = 0.90 - i * 0.78 / max(len(ordered), 1)

        ax.text(
            0, y,
            labels.get(reason, reason),
            fontsize=10,
            transform=ax.transAxes
        )

        ax.text(
            0.98, y,
            f"{count:,}",
            fontsize=10,
            ha="right",
            fontweight="bold",
            transform=ax.transAxes
        )

        ax.plot(
            [0, 0.98],
            [y - 0.035, y - 0.035],
            color=COLORS["grid"],
            linewidth=0.8,
            transform=ax.transAxes
        )

    ax.text(
        0, 0.01,
        f"Total excluded physical files: "
        f"{sum(counts.values()):,}",
        fontsize=10,
        fontweight="bold",
        transform=ax.transAxes
    )


def draw_diagnostics(ax, document, preflight):

    blank(ax)

    section(ax, "Diagnostic messages")

    messages = []

    ultima = document.get("ultima_discovery") or {}

    for message in ultima.get("warnings", []):

        messages.append("Discovery: " + str(message))

    if preflight:

        for group in preflight["groups"]:

            for severity in ["errors", "warnings"]:

                for message in group.get(severity, []):

                    messages.append(
                        f"Preflight {severity}: "
                        f"{group['id']}: {message}"
                    )

    if not messages:

        ax.text(
            0, 0.8,
            "No diagnostic messages reported.",
            transform=ax.transAxes
        )

        return

    rendered = []

    for message in messages:

        rendered.extend(
            textwrap.wrap(message, width=115)
        )

    limit = 12

    lines = rendered[:limit]

    if len(rendered) > limit:

        lines.append(
            "... Additional diagnostics available "
            "in the source JSON files."
        )

    ax.text(
        0, 0.95,
        "\n".join(lines),
        fontsize=9,
        va="top",
        transform=ax.transAxes
    )


# ============================================================
# Assemble dynamic report
# ============================================================

def build_sections(document, preflight, mode):

    sections = [
        (
            3.0,
            lambda ax: draw_overview(
                ax, document, preflight, mode
            )
        )
    ]

    ultima = document.get("ultima_discovery")

    if ultima:

        rows = ultima.get("pcr_representation", [])

        wells = aggregate_wells(rows)

        plates = sorted({
            plate
            for plate, well in wells
        })

        sections.append((
            1.5,
            lambda ax: draw_selection(
                ax, rows, ultima
            )
        ))

        for plate in plates:

            sections.append((
                5.4,
                lambda ax, plate=plate: draw_plate(
                    ax, plate, wells
                )
            ))

        sections.append((
            3.5,
            lambda ax: draw_ranked_reads(
                ax, rows, ultima
            )
        ))

        pcr = aggregate_pcr(rows)

        if any(
            entry["files"] > 1
            for entry in pcr.values()
        ):

            sections.append((
                4.0,
                lambda ax: draw_aggregated_pcr(
                    ax, rows
                )
            ))

        wafer_ids = {
            wafer_label(row)
            for row in rows
            if row.get("selected") and wafer_label(row)
        }

        if len(wafer_ids) > 1 and pcr:

            sections.append((
                4.0,
                lambda ax: draw_wafer_balance(
                    ax, rows
                )
            ))

            sections.append((
                3.5,
                lambda ax: draw_wafer_log_balance(
                    ax, rows
                )
            ))

    elif document["platform"] == "illumina":

        sections.append((
            3.5,
            lambda ax: draw_illumina(
                ax, document
            )
        ))

    sections.extend([
        (
            3.5,
            lambda ax: draw_validation(
                ax, document, preflight
            )
        ),
        (
            2.4,
            lambda ax: draw_exclusions(
                ax, document
            )
        )
    ])

    has_messages = bool(
        (ultima or {}).get("warnings")
    )

    if preflight:

        has_messages |= any(
            group.get("errors")
            or group.get("warnings")
            for group in preflight["groups"]
        )

    if has_messages:

        sections.append((
            3.0,
            lambda ax: draw_diagnostics(
                ax, document, preflight
            )
        ))

    return sections


def render_sections(sections, width):

    height = sum(
        height for height, draw in sections
    )

    fig, axes = plt.subplots(
        len(sections),
        1,
        figsize=(width, height),
        gridspec_kw={
            "height_ratios": [
                h for h, draw in sections
            ]
        },
        layout="constrained",
        squeeze=False
    )

    for ax, (_, draw) in zip(
        axes[:, 0], sections
    ):

        draw(ax)

    return fig


def render_dashboard(
    document,
    preflight,
    mode,
    output,
    width,
    dpi
):

    sections = build_sections(
        document, preflight, mode
    )

    output.mkdir(
        parents=True,
        exist_ok=True
    )

    # Slack-oriented vertical PNG.
    # Bound the pixel dimensions for large reports.

    height = sum(h for h, draw in sections)

    png_dpi = min(
        dpi,
        max(1, int(12000 / height)),
        max(1, int(12000 / width))
    )

    figure = render_sections(
        sections,
        width
    )

    figure.savefig(
        output / "discovery_dashboard.png",
        dpi=png_dpi
    )

    plt.close(figure)

    # Paginated vector PDF.

    pages = []

    current = []
    current_height = 0

    for section_item in sections:

        section_height = section_item[0]

        if (
            current
            and current_height + section_height > 11
        ):

            pages.append(current)

            current = []
            current_height = 0

        current.append(section_item)
        current_height += section_height

    if current:

        pages.append(current)

    with PdfPages(
        output / "discovery_dashboard.pdf"
    ) as pdf:

        for page_number, page in enumerate(pages, 1):

            figure = render_sections(
                page,
                width
            )

            figure.suptitle(
                f"UniDex | {document['run']} | "
                f"Page {page_number}/{len(pages)}",
                fontsize=10,
                color=COLORS["muted"]
            )

            pdf.savefig(figure)

            plt.close(figure)

    print("Run:", document["run"])
    print("Report sections:", len(sections))
    print("PDF pages:", len(pages))
    print("PNG DPI:", png_dpi)
    print("Output:", output)
    print("DISCOVERY_DASHBOARD=PASS")


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "manifest",
        type=Path
    )

    parser.add_argument(
        "--preflight",
        type=Path
    )

    parser.add_argument(
        "--mode"
    )

    parser.add_argument(
        "--output",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--width",
        type=float,
        default=12
    )

    parser.add_argument(
        "--dpi",
        type=int,
        default=180
    )

    args = parser.parse_args()

    if not 6 <= args.width <= 24:

        parser.error("--width must be between 6 and 24")

    if not 50 <= args.dpi <= 600:

        parser.error("--dpi must be between 50 and 600")

    document = read_json(args.manifest)

    preflight = (
        read_json(args.preflight)
        if args.preflight
        else None
    )

    validate_manifest(document)

    validate_preflight(document, preflight)

    render_dashboard(
        document,
        preflight,
        args.mode,
        args.output,
        args.width,
        args.dpi
    )


if __name__ == "__main__":

    main()
