"""Additional configuration-driven UniDex QC panels."""

import math
import re

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from architecture import component_length, COLORS


def section_enabled(settings, name):

    sections = settings.get("sections")

    return sections is None or name in sections


def architecture_panel(ax, architecture):

    ax.set_axis_off()

    rows = []

    multimode = len(architecture["modes"]) > 1

    for mode in architecture["modes"]:

        for stream in mode["streams"]:

            label = stream["name"]

            if multimode:
                label = mode["name"] + "/" + label

            rows.append((label, stream, mode))

    ax.set_title(
        "Configured molecular architecture",
        loc="left",
        fontweight="bold"
    )

    if not rows:
        return

    dy = 0.88 / len(rows)

    for i, (name, stream, mode) in enumerate(rows):

        y = 0.91 - i * dy

        ax.text(
            0.01,
            y,
            name,
            transform=ax.transAxes,
            va="center",
            fontsize=8
        )

        components = stream["components"]

        if not components:
            continue

        width = 0.72 / len(components)

        for j, component in enumerate(components):

            kind = component["type"]

            color = COLORS.get(
                kind, COLORS["unknown"]
            )

            x = 0.27 + j * width

            rect = plt.Rectangle(
                (x, y - dy * 0.32),
                width * 0.985,
                dy * 0.64,
                color=color,
                transform=ax.transAxes
            )

            ax.add_patch(rect)

            length = component_length(
                component, mode
            )

            label = component.get("id", kind)

            if length:
                label += "\n" + str(length)

            ax.text(
                x + width * 0.49,
                y,
                label,
                transform=ax.transAxes,
                ha="center",
                va="center",
                fontsize=7,
                color="white"
            )

    ax.text(
        0.27,
        0.01,
        "Component widths are schematic, not to scale.",
        transform=ax.transAxes,
        fontsize=8
    )


def input_group_panel(ax, report):

    groups = report.get("input_groups", [])

    ax.set_title("Assignment by input group")

    rows = []

    for group in groups:

        n = group.get(
            "physical_records",
            group.get("physical_bundles", 0)
        )

        if n <= 0:
            continue

        assigned = group.get("assigned", 0)

        rows.append((
            group["id"],
            n,
            assigned / n
        ))

    if not rows:

        ax.set_axis_off()

        ax.text(
            0.5, 0.5,
            "No input-group statistics available",
            ha="center",
            va="center"
        )

        return

    if len(rows) <= 30:

        ax.barh(
            [r[0] for r in rows],
            [r[2] for r in rows],
            color="#168B80"
        )

        ax.set_xlim(0, 1)

        ax.xaxis.set_major_formatter(
            PercentFormatter(1)
        )

        ax.invert_yaxis()

        ax.tick_params(labelsize=7)

    else:

        ax.scatter(
            [r[1] for r in rows],
            [r[2] for r in rows],
            s=12,
            alpha=0.65,
            color="#168B80"
        )

        ax.set_xscale("log")
        ax.set_ylim(0, 1)

        ax.yaxis.set_major_formatter(
            PercentFormatter(1)
        )

        ax.set_xlabel("Processed molecules")

        ax.set_ylabel("Assignment fraction")

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def multimode_panel(ax, report):

    ax.set_title("Mode matching and emission")

    modes = report.get("modes")

    if not modes:

        ax.set_axis_off()

        ax.text(
            0.02, 0.9,
            "\n".join([
                f'Assigned: {report["assigned_bundles"]:,}',
                f'Emitted: {report["written_bundles"]:,}',
                f'Written records: {report["written_records"]:,}'
            ]),
            transform=ax.transAxes,
            va="top"
        )

        return

    order = report.get(
        "mode_order", list(modes)
    )

    positions = list(range(len(order)))

    ax.barh(
        [p - 0.18 for p in positions],
        [modes[m]["matched_bundles"] for m in order],
        height=0.34,
        color="#64748B",
        label="Matched"
    )

    ax.barh(
        [p + 0.18 for p in positions],
        [modes[m]["emitted_bundles"] for m in order],
        height=0.34,
        color="#168B80",
        label="Emitted"
    )

    ax.set_yticks(positions, order)

    ax.invert_yaxis()

    ax.legend(frameon=False)

    ax.set_xlabel("Molecular bundles")

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def barcode_entries(mode, role):

    detail = mode.get("barcodes", {}).get(role, {})

    whitelist = detail.get("whitelist") or {}

    return whitelist.get("entries", [])


def barcode_representation(
    ax,
    role,
    stats,
    entries
):

    observed = stats.get("representation", {})

    expected = {
        entry["matching_sequence"]
        for entry in entries
        if "matching_sequence" in entry
    }

    sequences = expected | set(observed)

    counts = sorted(
        [observed.get(s, 0) for s in sequences],
        reverse=True
    )

    ax.set_title(role)

    if not counts:

        ax.set_axis_off()

        ax.text(
            0.02, 0.9,
            "No barcode counts collected",
            transform=ax.transAxes
        )

        return

    ax.bar(
        range(1, len(counts) + 1),
        counts,
        color="#168B80",
        width=1
    )

    ax.set_xlabel("Barcode rank")

    ax.set_ylabel("Emitted molecules")

    if expected:

        represented = sum(
            observed.get(s, 0) > 0
            for s in expected
        )

        label = (
            f"Expected: {len(expected):,}\n"
            f"Observed: {represented:,}\n"
            f"Absent: {len(expected)-represented:,}"
        )

    else:

        label = (
            f"Observed: {len(observed):,}\n"
            "Expected whitelist unavailable"
        )

    ax.text(
        0.98, 0.96,
        label,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def barcode_detail_page(mode, detail, settings):

    barcodes = detail[
        "barcode_statistics"
    ]["emitted"]

    roles = sorted(
        set(barcodes)
        | set(mode.get("barcodes", {}))
    )

    if not roles:
        return None

    rows = math.ceil(len(roles) / 2)

    fig, axes = plt.subplots(
        rows, 2,
        figsize=(
            settings.get("width_inches", 12),
            max(4, rows * 3.4)
        ),
        squeeze=False,
        layout="constrained"
    )

    fig.suptitle(
        mode["name"] + " | Barcode representation",
        fontweight="bold"
    )

    for ax, role in zip(axes.ravel(), roles):

        barcode_representation(
            ax,
            role,
            barcodes.get(role, {}),
            barcode_entries(mode, role)
        )

    for ax in axes.ravel()[len(roles):]:
        ax.set_axis_off()

    return fig


def trimming_page(name, detail, settings):

    rows = []

    for read, trim in detail.get(
        "trimming_statistics", {}
    ).items():

        for operation, stats in trim.get(
            "operations", {}
        ).items():

            rows.append((
                f"{read}/{operation}",
                stats["events"],
                stats["bases_removed"]
            ))

    if not rows:
        return None

    fig, axes = plt.subplots(
        1, 2,
        figsize=(
            settings.get("width_inches", 12),
            max(4, len(rows) * 0.38)
        ),
        layout="constrained"
    )

    fig.suptitle(
        name + " | Trimming operations",
        fontweight="bold"
    )

    for ax, column, title in [
        (axes[0], 1, "Trimming events"),
        (axes[1], 2, "Bases removed")
    ]:

        ax.barh(
            [r[0] for r in rows],
            [r[column] for r in rows],
            color="#64748B"
        )

        ax.set_title(title)

        ax.invert_yaxis()

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    return fig


def input_detail_page(report, settings):

    groups = report.get("input_groups", [])

    if not groups:
        return None

    fig, axes = plt.subplots(
        1, 2,
        figsize=(
            settings.get("width_inches", 12),
            max(5, min(12, len(groups) * 0.3))
        ),
        layout="constrained"
    )

    fig.suptitle(
        "Physical input representation",
        fontweight="bold"
    )

    input_group_panel(axes[0], report)

    ax = axes[1]

    ax.set_title("Input-group outcome composition")

    statuses = sorted({
        status
        for group in groups
        for status in group.get("outcomes", {})
    })

    if len(groups) > 50:

        totals = {}

        for group in groups:

            for status, count in group.get(
                "outcomes", {}
            ).items():

                totals[status] = (
                    totals.get(status, 0) + count
                )

        ax.barh(
            list(totals),
            list(totals.values()),
            color="#64748B"
        )

        ax.set_xlabel("Molecules")

        ax.set_title("Aggregate group outcomes")

    else:

        left = [0.0] * len(groups)

        palette = plt.get_cmap("tab20")

        for i, status in enumerate(statuses):

            values = []

            for group in groups:

                outcomes = group.get("outcomes", {})

                total = sum(outcomes.values())

                values.append(
                    outcomes.get(status, 0) / total
                    if total else 0
                )

            ax.barh(
                [g["id"] for g in groups],
                values,
                left=left,
                color=(
                    "#168B80"
                    if status == "assigned"
                    else palette(i % 20)
                ),
                label=status
            )

            left = [
                a + b
                for a, b in zip(left, values)
            ]

        ax.set_xlim(0, 1)

        ax.xaxis.set_major_formatter(
            PercentFormatter(1)
        )

        ax.invert_yaxis()

        ax.legend(
            fontsize=7,
            frameon=False,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.12),
            ncol=2
        )

    return fig
