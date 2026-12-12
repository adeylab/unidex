"""Generate UniDex run reports from archived execution statistics."""

import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter, MaxNLocator

from architecture import draw_mode

from additional_qc import (
    architecture_panel,
    input_group_panel,
    multimode_panel,
    barcode_detail_page,
    trimming_page,
    input_detail_page,
    section_enabled
)


COLORS = {
    "assigned": "#168B80",
    "rejected": "#B8BFC8",
    "exact": "#347FBD",
    "corrected": "#D97706",
    "input": "#64748B",
    "output": "#168B80",
}


def load(root, name):

    return json.loads(
        (root / name).read_text()
    )


def compact(value):

    value = float(value)

    for divisor, suffix in [
        (1e9, "B"),
        (1e6, "M"),
        (1e3, "k"),
    ]:

        if abs(value) >= divisor:

            return f"{value/divisor:.2f}{suffix}"

    return f"{value:,.0f}"


def fraction(n, d):

    return n / d if d else 0


def numeric_histogram(values):

    return sorted(
        (int(k), int(v))
        for k, v in values.items()
    )


def style_axis(ax):

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.tick_params(labelsize=9)


def panel_text(ax, title, lines):

    ax.set_axis_off()

    ax.set_title(
        title,
        loc="left",
        fontweight="bold"
    )

    ax.text(
        0,
        0.94,
        "\n".join(lines),
        transform=ax.transAxes,
        va="top",
        fontsize=10,
        linespacing=1.6
    )


def plot_outcomes(ax, outcomes):

    values = sorted(
        outcomes.items(),
        key=lambda item: item[1]
    )

    labels = [
        label.replace("_", " ")
        for label, _ in values
    ]

    counts = [
        count for _, count in values
    ]

    total = sum(counts)

    ax.barh(
        labels,
        counts,
        color=[
            COLORS["assigned"]
            if label == "assigned"
            else COLORS["rejected"]
            for label, _ in values
        ]
    )

    ax.set_title("Assignment outcomes")

    ax.set_xlabel("Input molecules")

    ax.xaxis.set_major_locator(
        MaxNLocator(nbins=5)
    )

    ax.xaxis.set_major_formatter(
        FuncFormatter(lambda x, _: compact(x))
    )

    for i, count in enumerate(counts):

        ax.text(
            count + total * 0.012,
            i,
            f"{compact(count)} | "
            f"{fraction(count, total):.2%}",
            va="center",
            fontsize=9
        )

    ax.set_xlim(
        0,
        max(1, max(counts, default=1)) * 1.40
    )

    style_axis(ax)


def plot_depth(ax, cells, title):

    depths = sorted(
        (
            c["reads"]
            for c in cells
            if c["reads"] > 0
        ),
        reverse=True
    )

    if not depths:

        panel_text(
            ax,
            title,
            ["No emitted barcode combinations"]
        )

        return

    # Limit plotting complexity for very large runs.
    # The underlying counts remain complete.

    stride = max(1, len(depths) // 20000)

    ranks = range(
        1, len(depths) + 1, stride
    )

    ax.plot(
        ranks,
        depths[::stride],
        color=COLORS["assigned"],
        linewidth=1.5
    )

    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.set_xlabel("Barcode combination rank")
    ax.set_ylabel("Emitted molecules")

    median = (
        depths[len(depths) // 2]
        if len(depths) % 2
        else (
            depths[len(depths) // 2 - 1]
            + depths[len(depths) // 2]
        ) / 2
    )

    ax.set_title(title)

    ax.text(
        0.98,
        0.96,
        f"Combinations: {len(depths):,}\n"
        f"Median depth: {median:,.1f}\n"
        f"≥100 molecules: {sum(d >= 100 for d in depths):,}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=9
    )

    style_axis(ax)


def plot_correction(ax, barcodes):

    rows = [
        (role, detail)
        for role, detail in barcodes.items()
        if detail.get("distance_histogram")
    ]

    if not rows:

        panel_text(
            ax,
            "Barcode correction",
            ["No sequence-barcode distance data"]
        )

        return

    distances = sorted({
        int(d)
        for _, detail in rows
        for d in detail["distance_histogram"]
    })

    distance_colors = {
        0: "#168B80",
        1: "#D9A441",
        2: "#9470B1",
        3: "#347FBD"
    }

    palette = plt.get_cmap("tab20")

    left = [0.0] * len(rows)

    for i, distance in enumerate(distances):

        values = []

        for _, detail in rows:

            hist = detail["distance_histogram"]

            values.append(
                fraction(
                    hist.get(str(distance), 0),
                    sum(hist.values())
                ) * 100
            )

        ax.barh(
            [role for role, _ in rows],
            values,
            left=left,
            color=distance_colors.get(
                distance,
                palette(i % 20)
            ),
            label=f"Distance {distance}"
        )

        left = [
            a + b
            for a, b in zip(left, values)
        ]

    ax.set_xlim(0, 100)

    ax.set_xlabel("% of emitted assignments")

    ax.set_title("Barcode correction")

    ax.legend(
        fontsize=8,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=min(3, len(distances))
    )

    style_axis(ax)


def plot_lengths(ax, inputs, outputs):

    plotted = False

    for population, streams, linestyle in [
        ("Input", inputs, "--"),
        ("Output", outputs, "-")
    ]:

        for stream, detail in streams.items():

            hist = numeric_histogram(
                detail.get("length_histogram", {})
            )

            if not hist:

                continue

            total = sum(v for _, v in hist)

            # Fixed-length stream visualization.

            if len(hist) == 1:

                length, count = hist[0]

                line, = ax.plot(
                    [length],
                    [100.0],
                    marker="o",
                    markersize=5,
                    linestyle="none",
                    label=f"{population} {stream}"
                )

                ax.vlines(
                    length,
                    0,
                    100,
                    color=line.get_color(),
                    linestyle=linestyle,
                    alpha=0.65
                )

                plotted = True

                continue

            ax.plot(
                [k for k, _ in hist],
                [
                    100 * fraction(v, total)
                    for _, v in hist
                ],
                linestyle=linestyle,
                label=f"{population} {stream}"
            )

            plotted = True

    if not plotted:

        panel_text(
            ax,
            "Sequence lengths",
            ["Length statistics unavailable"]
        )

        return

    ax.set_title("Sequence length distributions")

    ax.set_xlabel("Length (bp)")

    ax.set_ylabel("% of stream records")

    ax.set_ylim(bottom=0)

    ax.legend(
        fontsize=8,
        frameon=False
    )

    style_axis(ax)


def plot_quality(ax, inputs, outputs):

    rows = []

    for population, streams in [
        ("Input", inputs),
        ("Output", outputs)
    ]:

        for stream, detail in streams.items():

            if detail.get("q30_fraction") is None:

                continue

            rows.append((
                f"{population} {stream}"
                f" (mean Q{detail['mean_quality']:.1f})",
                detail["q30_fraction"] * 100
            ))

    if not rows:

        panel_text(
            ax,
            "Sequence quality",
            ["Quality statistics unavailable"]
        )

        return

    ax.barh(
        [label for label, _ in rows],
        [value for _, value in rows],
        color=[
            COLORS["input"]
            if label.startswith("Input")
            else COLORS["output"]
            for label, _ in rows
        ]
    )

    ax.set_xlim(0, 100)

    ax.set_xlabel("% of bases with Q ≥ 30")

    ax.set_title("Sequence quality")

    style_axis(ax)


def plot_representation(ax, detail, role):

    counts = sorted(
        detail.get("representation", {}).values(),
        reverse=True
    )

    if not counts:

        panel_text(
            ax,
            role,
            ["No observed barcode representation"]
        )

        return

    ax.bar(
        range(1, len(counts) + 1),
        counts,
        width=1,
        color=COLORS["assigned"]
    )

    ax.set_title(f"{role}: observed barcode representation")

    ax.set_xlabel("Observed barcode rank")

    ax.set_ylabel("Emitted molecules")

    ax.yaxis.set_major_formatter(
        FuncFormatter(lambda x, _: compact(x))
    )

    style_axis(ax)


def plot_mode_overlap(ax, report):

    matching = report.get("mode_matching")

    if not matching:

        panel_text(
            ax,
            "Execution",
            [
                f'Engine: {report["execution_engine"]}',
                f'Threads: {report["threads"]}',
                f'Partitions: {report["partition_count"]:,}',
                f'Output format: {report["output_format"]}',
                f'Input: {report["input_format"]} / '
                f'{report["input_layout"]}',

                f'Emitted molecules: '
                f'{report["written_bundles"]:,}',

                f'Barcode combinations: '
                f'{report["unique_barcode_combinations"]:,}',

                f'Retained bases: '
                f'{compact(report["retained_bases"])}',

                f'Processing time: '
                f'{report["timing"]["processing_seconds"]:.2f} s',

                "Output validation: passed"
            ]
        )

        return

    matrix = matching["pairwise_overlap"]

    order = report["mode_order"]

    image = ax.imshow(
        matrix,
        cmap="Blues",
        vmin=0,
        vmax=max(1, report["physical_bundles"])
    )

    ax.set_xticks(
        range(len(order)),
        order,
        rotation=30,
        ha="right"
    )

    ax.set_yticks(
        range(len(order)),
        order
    )

    for i, row in enumerate(matrix):

        for j, count in enumerate(row):

            ax.text(
                j, i,
                f"{compact(count)}\n"
                f"{fraction(count, report['physical_bundles']):.1%}",
                ha="center",
                va="center",
                fontsize=9,
                color=(
                    "white"
                    if fraction(
                        count,
                        report["physical_bundles"]
                    ) > 0.6
                    else "black"
                )
            )

    ax.set_title("Pre-policy mode overlap")

    ax.figure.colorbar(
        image,
        ax=ax,
        shrink=0.75
    )


def sample_panel(ax, qc):

    rows = []

    for mode, detail in qc["modes"].items():

        stats = detail.get("sample_statistics", {})

        if not stats.get("enabled", False):
            continue

        for sample, count in stats["sample_counts"].items():

            label = (
                f"{mode}/{sample}"
                if len(qc["modes"]) > 1
                else sample
            )

            rows.append((
                label,
                count,
                fraction(count, stats["total"]),
                sample == "unassigned"
            ))

    if not rows:

        panel_text(
            ax,
            "Sample representation",
            ["No emitted sample assignments"]
        )

        return

    rows.sort(
        key=lambda row: row[1],
        reverse=True
    )

    visible = rows[:20]

    ax.barh(
        range(len(visible)),
        [row[2] * 100 for row in visible],
        color=[
            COLORS["rejected"]
            if row[3]
            else COLORS["assigned"]
            for row in visible
        ]
    )

    ax.set_yticks(
        range(len(visible)),
        [row[0] for row in visible]
    )

    ax.invert_yaxis()

    for i, row in enumerate(visible):

        ax.text(
            row[2] * 100 + 1,
            i,
            f"{compact(row[1])} | {row[2]:.1%}",
            va="center",
            fontsize=8
        )

    ax.set_xlim(0, 135)

    ax.set_xticks([0, 25, 50, 75, 100])

    ax.set_xlabel("% of emitted molecules within mode")

    ax.set_title(
        "Biological sample representation"
        + (
            " (top 20)"
            if len(rows) > 20 else ""
        )
    )

    style_axis(ax)


def overview(
    report,
    qc,
    cells,
    settings,
    architecture
):

    width = settings.get("width_inches", 12)

    show_samples = (
        section_enabled(
            settings, "sample_representation"
        )
        and any(
            detail.get("sample_statistics", {})
                .get("enabled", False)
            for detail in qc["modes"].values()
        )
    )

    fig, axes = plt.subplots(
        6 if show_samples else 5,
        2,
        figsize=(width, 19 if show_samples else 16),
        layout="constrained"
    )

    physical = report["physical_bundles"]
    assigned = report["assigned_bundles"]

    scope = (
        " | LIMITED INPUT"
        if report.get("development_record_limit")
        else ""
    )

    fig.suptitle(
        f'UniDex | {report["run"]}{scope}\n'
        f'{compact(physical)} input molecules'
        f'  ·  {fraction(assigned, physical):.2%} assigned'
        f'  ·  {compact(report["timing"]["physical_reads_per_second"])}/s',
        fontsize=17,
        fontweight="bold"
    )

    plot_outcomes(
        axes[0, 0],
        report["outcomes"]
    )

    plot_mode_overlap(
        axes[0, 1],
        report
    )

    inputs = qc["input"]["streams"]

    multimode = len(qc["modes"]) > 1

    outputs = {}

    barcodes = {}

    for mode, detail in qc["modes"].items():

        prefix = f"{mode}/" if multimode else ""

        for name, stats in detail["output_reads"].items():

            outputs[prefix + name] = stats

        for role, stats in detail[
            "barcode_statistics"
        ]["emitted"].items():

            barcodes[prefix + role] = stats

    plot_correction(
        axes[1, 0],
        barcodes
    )

    plot_lengths(
        axes[1, 1],
        inputs,
        outputs
    )

    plot_depth(
        axes[2, 0],
        cells,
        "Combined barcode depth"
    )

    plot_quality(
        axes[2, 1],
        inputs,
        outputs
    )

    architecture_panel(
        axes[3, 0],
        architecture
    )

    multimode_panel(
        axes[3, 1],
        report
    )

    input_group_panel(
        axes[4, 0],
        report
    )

    rows = []

    for mode, detail in qc["modes"].items():

        for role, stats in detail[
            "barcode_statistics"
        ]["emitted"].items():

            rows.append(
                f"{mode}/{role}: "
                f'{len(stats.get("representation", {})):,}'
            )

    panel_text(
        axes[4, 1],
        "Observed individual barcodes",
        rows[:18] + (
            ["Additional roles in PDF report"]
            if len(rows) > 18 else []
        )
    )

    if show_samples:

        sample_panel(axes[5, 0], qc)

        lines = []

        for mode, detail in qc["modes"].items():

            stats = detail.get("sample_statistics", {})

            if not stats.get("enabled", False):
                continue

            lines.extend([
                mode,
                f'  Sample assigned: '
                f'{stats["assigned_to_sample"]:,}',
                f'  Unassigned: {stats["unassigned"]:,}',
                f'  Unassigned fraction: '
                f'{fraction(stats["unassigned"], stats["total"]):.2%}',
                ""
            ])

        panel_text(
            axes[5, 1],
            "Sample assignment summary",
            lines
        )

    return fig


def mode_detail(
    name,
    detail,
    input_streams,
    cells,
    settings
):

    barcodes = detail[
        "barcode_statistics"
    ]["emitted"]

    roles = list(barcodes)

    panels = 4 + len(roles)

    rows = math.ceil(panels / 2)

    fig, axes = plt.subplots(
        rows,
        2,
        figsize=(
            settings.get("width_inches", 12),
            max(5, rows * 3)
        ),
        squeeze=False,
        layout="constrained"
    )

    axes = axes.ravel()

    fig.suptitle(
        name,
        fontsize=17,
        fontweight="bold"
    )

    plot_outcomes(
        axes[0],
        detail["outcomes"]
    )

    plot_correction(
        axes[1],
        barcodes
    )

    plot_lengths(
        axes[2],
        input_streams,
        detail["output_reads"]
    )

    plot_depth(
        axes[3],
        cells,
        "Mode-specific barcode depth"
    )

    for i, role in enumerate(roles):

        plot_representation(
            axes[4 + i],
            barcodes[role],
            role
        )

    for ax in axes[panels:]:

        ax.set_axis_off()

    return fig


def adapter_detail(name, detail, settings):

    components = []

    for stream, adapters in detail[
        "adapter_statistics"
    ].items():

        for component, stats in adapters.items():

            components.append((
                stream, component, stats
            ))

    if not components:

        return None

    fig, axes = plt.subplots(
        len(components),
        2,
        figsize=(
            settings.get("width_inches", 12),
            max(3, len(components) * 2.8)
        ),
        squeeze=False,
        layout="constrained"
    )

    fig.suptitle(
        f"{name} | Adapter recognition",
        fontsize=16,
        fontweight="bold"
    )

    for i, (stream, component, stats) in enumerate(
        components
    ):

        for j, field, label in [
            (0, "distance_histogram", "Distance"),
            (1, "start_position_histogram", "Start position")
        ]:

            ax = axes[i, j]

            hist = numeric_histogram(
                stats.get(field, {})
            )

            if not hist:

                panel_text(
                    ax,
                    f"{stream}: {component}",
                    ["Statistic not collected"]
                )

                continue

            ax.bar(
                [k for k, _ in hist],
                [v for _, v in hist],
                color=COLORS["input"]
            )

            ax.set_title(
                f"{stream}: {component}"
            )

            ax.set_xlabel(label)

            ax.set_ylabel("Recognized components")

            ax.yaxis.set_major_formatter(
                FuncFormatter(
                    lambda x, _: compact(x)
                )
            )

            style_axis(ax)

    return fig


def write_text_report(
    root,
    report,
    qc
):

    physical = report["physical_bundles"]

    lines = [

        f'UniDex run: {report["run"]}',

        "=" * 65,

        f'Input: {report["input_platform"]} / '
        f'{report["input_format"]} / '
        f'{report["input_layout"]}',

        f"Physical input bundles: {physical:,}",

        f'Assigned input bundles: '
        f'{report["assigned_bundles"]:,}',

        f'Assignment rate: '
        f'{fraction(report["assigned_bundles"], physical):.3%}',

        f'Emitted molecular bundles: '
        f'{report["written_bundles"]:,}',

        f'Written sequencing records: '
        f'{report["written_records"]:,}',

        f'Unique barcode combinations: '
        f'{report["unique_barcode_combinations"]:,}',

        f'Retained bases: '
        f'{report["retained_bases"]:,}',

        f'Execution engine: '
        f'{report["execution_engine"]}',

        f'Threads: {report["threads"]}',

        f'Processing seconds: '
        f'{report["timing"]["processing_seconds"]:.3f}',

        f'Bundles/s: '
        f'{report["timing"]["physical_reads_per_second"]:,.1f}',

        f'Development record limit: '
        f'{report["development_record_limit"]}',

        "",

        "Assignment outcomes"
    ]

    for status, count in sorted(
        report["outcomes"].items()
    ):

        lines.append(
            f"  {status}: {count:,} "
            f"({fraction(count, physical):.3%})"
        )

    for mode, detail in qc["modes"].items():

        lines.extend([

            "",

            f"Mode: {mode}",

            f'  Evaluated: {detail["evaluated"]:,}',

            f'  Matched: {detail["matched"]:,}',

            f'  Emitted: {detail["emitted"]:,}',

            "  Emitted barcode statistics:"
        ])

        for role, stats in detail[
            "barcode_statistics"
        ]["emitted"].items():

            lines.append(
                f'    {role}: '
                f'{stats["recognized"]:,} recognized; '
                f'{stats["exact"]:,} exact; '
                f'{stats["corrected"]:,} corrected; '
                f'{stats["metadata"]:,} metadata'
            )

        sample_stats = detail.get(
            "sample_statistics", {}
        )

        if sample_stats.get("enabled", False):

            lines.append(
                "  Biological sample representation:"
            )

            for sample, count in sorted(
                sample_stats["sample_counts"].items()
            ):

                lines.append(
                    f"    {sample}: {count:,} "
                    f"({fraction(count, sample_stats['total']):.3%})"
                )

        for read, stats in detail[
            "output_reads"
        ].items():

            lines.append(
                f'  Output {read}: '
                f'{stats["records"]:,} records; '
                f'{stats["mean_length"]} mean bp; '
                f'Q30 fraction={stats["q30_fraction"]}'
            )

        for read, trim in detail[
            "trimming_statistics"
        ].items():

            lines.append(
                f"  Trimming {read}:"
            )

            for status, count in trim[
                "outcomes"
            ].items():

                lines.append(
                    f"    {status}: {count:,}"
                )

            for operation, stats in trim[
                "operations"
            ].items():

                lines.append(
                    f'    {operation}: '
                    f'{stats["events"]:,} events; '
                    f'{stats["bases_removed"]:,} bases removed'
                )

    (root / "_unidex_report.txt").write_text(
        "\n".join(lines) + "\n"
    )


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "directory",
        type=Path
    )

    args = parser.parse_args()

    root = args.directory

    report = load(
        root,
        "_unidex_execution_summary.json"
    )

    manifest = load(
        root,
        "_unidex_output_manifest.json"
    )

    assert manifest["published"]
    assert manifest["validated"]

    qc = load(
        root,
        "_unidex_qc.json"
    )

    cells = load(
        root,
        "_unidex_cell_counts.json"
    )

    architecture = load(
        root,
        "_unidex_architecture.json"
    )

    resolved = load(
        root,
        "_unidex_resolved_config.json"
    )

    config = resolved["modes"][0]["configuration"]

    settings = config.get("dashboard", {})

    qc_settings = config.get("qc", {})

    if qc_settings.get("text_report", True):

        write_text_report(
            root,
            report,
            qc
        )

    if not settings.get("enabled", True):

        return

    plt.style.use(
        "dark_background"
        if settings.get("theme") == "dark"
        else "default"
    )

    formats = settings.get(
        "formats",
        ["png", "pdf"]
    )

    dpi = settings.get("dpi", 180)

    fig = overview(
        report,
        qc,
        cells,
        settings,
        architecture
    )

    if "png" in formats:

        fig.savefig(
            root / "_unidex_dashboard.png",
            dpi=dpi
        )

    if "pdf" in formats:

        with PdfPages(
            root / "_unidex_dashboard.pdf"
        ) as pdf:

            pdf.savefig(fig)

            if section_enabled(
                settings, "sample_representation"
            ):

                group_fig = input_detail_page(
                    report, settings
                )

                if group_fig is not None:

                    pdf.savefig(group_fig)

                    plt.close(group_fig)

            resolved_modes = {
                m["name"]: m
                for m in resolved["modes"]
            }

            for mode in architecture["modes"]:

                name = mode["name"]

                detail = qc["modes"][name]

                if len(qc["modes"]) > 1:

                    mode_cells = [
                        c for c in cells
                        if c["identity"][0] == name
                    ]

                else:

                    mode_cells = cells

                structure_fig = draw_mode(
                    mode,
                    report["run"]
                )

                pdf.savefig(structure_fig)

                plt.close(structure_fig)

                details_fig = mode_detail(
                    name,
                    detail,
                    qc["input"]["streams"],
                    mode_cells,
                    settings
                )

                pdf.savefig(details_fig)

                plt.close(details_fig)

                if (
                    section_enabled(
                        settings, "sample_representation"
                    )
                    and detail.get("sample_statistics", {})
                        .get("enabled", False)
                ):

                    sample_fig, sample_ax = plt.subplots(
                        figsize=(
                            settings.get("width_inches", 12),
                            7
                        ),
                        layout="constrained"
                    )

                    sample_panel(
                        sample_ax,
                        {"modes": {name: detail}}
                    )

                    pdf.savefig(sample_fig)

                    plt.close(sample_fig)

                adapter_fig = adapter_detail(
                    name,
                    detail,
                    settings
                )

                if adapter_fig is not None:

                    pdf.savefig(adapter_fig)

                    plt.close(adapter_fig)

                if section_enabled(
                    settings, "barcode_representation"
                ):

                    barcode_fig = barcode_detail_page(
                        resolved_modes[name],
                        detail,
                        settings
                    )

                    if barcode_fig is not None:

                        pdf.savefig(barcode_fig)

                        plt.close(barcode_fig)

                if section_enabled(
                    settings, "adapter_statistics"
                ):

                    trim_fig = trimming_page(
                        name,
                        detail,
                        settings
                    )

                    if trim_fig is not None:

                        pdf.savefig(trim_fig)

                        plt.close(trim_fig)

    plt.close(fig)

    print("UNIDEX_DASHBOARD=PASS")


if __name__ == "__main__":

    main()
