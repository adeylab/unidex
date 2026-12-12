"""Render UniDex machine-readable read architecture."""

import argparse
import json
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


COLORS = {
    "barcode": "#168B80",
    "adapter": "#64748B",
    "insert": "#347FBD",
    "discard": "#D97706",
    "umi": "#B65F94",
    "metadata": "#856BB3",
    "unknown": "#999999",
}


def find_definition(component, definitions, category):
    """Find a definition for display, not semantic validation."""

    raw = component.get("definition", {})

    for key in (
        category,
        f"{category}_id",
        f"{category}_role",
        "role",
        "ref",
        "id",
    ):

        value = raw.get(key)

        if isinstance(value, str) and value in definitions:
            return definitions[value]

    identifier = component.get("id")

    if identifier in definitions:
        return definitions[identifier]

    return {}


def component_length(component, mode):

    kind = component["type"]

    raw = component["definition"]

    if kind == "barcode":

        detail = find_definition(
            component,
            mode["barcodes"],
            "barcode",
        )

        whitelist = detail.get("whitelist")

        if whitelist:

            lengths = sorted(
                int(x)
                for x in whitelist["barcode_lengths"]
            )

            if len(lengths) == 1:
                return f"{lengths[0]} bp"

            return f"{min(lengths)}–{max(lengths)} bp"

        # Infer lengths from inline definitions only when
        # no unresolved file-based indexes remain.

        definition = detail.get("definition", {})

        inline = definition.get("sequences")

        if isinstance(inline, dict):
            inline = list(inline.values())

        if (
            isinstance(inline, list)
            and inline
            and not definition.get("indexes")
            and all(isinstance(s, str) for s in inline)
        ):

            lengths = sorted(set(map(len, inline)))

            if len(lengths) == 1:
                return f"{lengths[0]} bp"

            return f"{min(lengths)}–{max(lengths)} bp"

    if kind == "adapter":

        detail = find_definition(
            component,
            mode["adapters"],
            "adapter",
        )

        lengths = detail.get("sequence_lengths", [])

        if len(lengths) == 1:
            return f"{lengths[0]} bp"

        if lengths:
            return f"{min(lengths)}–{max(lengths)} bp"

    length = raw.get("length")

    if isinstance(length, int):
        return f"{length} bp"

    if isinstance(length, dict):

        minimum = length.get("min")
        maximum = length.get("max")

        if minimum is not None and maximum is not None:

            if minimum == maximum:
                return f"{minimum} bp"

            return f"{minimum}–{maximum} bp"

    if kind == "insert":
        return "Variable"

    return ""


def component_matching(component, mode):

    kind = component["type"]

    if kind not in {"barcode", "adapter"}:
        return ""

    definitions = (
        mode["barcodes"]
        if kind == "barcode"
        else mode["adapters"]
    )

    detail = find_definition(
        component,
        definitions,
        kind,
    )

    definition = detail.get("definition", {})

    matching = definition.get("matching", {})

    metric = matching.get("distance_metric")

    distance = matching.get("max_distance")

    parts = []

    if metric is not None:

        if distance is not None:
            parts.append(f"{metric} ≤{distance}")

        else:
            parts.append(str(metric))

    if definition.get("reverse_complement"):
        parts.append("RC")

    return " · ".join(parts)


def component_width(component):

    kind = component["type"]

    base = {
        "barcode": 1.25,
        "adapter": 1.45,
        "insert": 2.50,
        "discard": 0.95,
        "umi": 1.20,
        "metadata": 1.20,
    }.get(kind, 1.20)

    identifier = component.get("id", "")

    return max(
        base,
        min(2.8, len(identifier) * 0.085),
    )


def draw_box(ax, x, y, width, height, color, label):

    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.015,rounding_size=0.06",
            linewidth=0,
            facecolor=color,
        )
    )

    ax.text(
        x + width / 2,
        y + height / 2,
        label,
        ha="center",
        va="center",
        color="white",
        fontsize=11,
        fontweight="normal",
    )


def trimming_lines(mode):

    lines = []

    trimming = mode.get("trimming") or {}

    output_reads = mode.get("output_reads") or {}

    for read in output_reads:

        cfg = trimming.get(read, {})

        if not isinstance(cfg, dict):

            raise ValueError(
                f"Invalid trimming definition for output read {read}"
            )

        parts = []

        residual = cfg.get("residual_trimming") or {}

        if residual.get("enabled"):
            parts.append("Residual adapter cleanup")

        internal = cfg.get("internal_adapter_cleanup") or {}

        if internal.get("enabled"):
            parts.append("Internal adapter cleanup")

        for end in ("5prime", "3prime"):

            bases = cfg.get(f"trim_{end}", 0)

            if bases:

                symbol = "5′" if end == "5prime" else "3′"

                parts.append(f"{symbol} trim {bases} bp")

        quality = cfg.get("quality_trimming") or {}

        if quality.get("enabled"):

            parts.append(
                f"Quality trim "
                f"Q{quality.get('minimum_quality', '?')}"
            )

        minimum = cfg.get("minimum_length", 0)

        if minimum:
            parts.append(f"Minimum {minimum} bp")

        maximum = cfg.get("maximum_length")

        if maximum is not None:
            parts.append(f"Maximum {maximum} bp")

        if parts:
            lines.append(
                f"{read}: " + " | ".join(parts)
            )

    return lines


def display_streams(mode):
    """Add schematic-only components for conditional boundaries."""

    streams = []

    for stream in mode["streams"]:

        components = []

        for component in stream["components"]:

            components.append(component)

            raw = component.get("definition", {})

            end = raw.get("end", {})

            if not isinstance(end, dict):
                continue

            adapter = end.get("adapter")

            if (
                end.get("method") == "adapter_or_read_end"
                and adapter
            ):

                components.append({
                    "id": adapter,
                    "type": "adapter",
                    "conditional": True,
                    "definition": {
                        "id": adapter,
                        "type": "adapter",
                    },
                    "output_membership": [],
                })

        streams.append({
            "name": stream["name"],
            "components": components,
        })

    return streams


def draw_mode(mode, run_name):

    streams = display_streams(mode)

    metadata = mode.get("metadata_roles", [])

    trimming = trimming_lines(mode)

    max_width = max(
        (
            sum(
                component_width(c) + 0.06
                for c in stream["components"]
            )
            for stream in streams
        ),
        default=5.0,
    )

    x_limit = max(6.0, max_width + 1.0)

    header_height = 1.10 + len(metadata) * 0.30

    stream_height = 1.12

    trimming_height = 0.32 * len(trimming)

    figure_height = (
        header_height
        + stream_height * len(streams)
        + trimming_height
        + 0.75
    )

    fig, ax = plt.subplots(
        figsize=(
            max(8, x_limit * 0.85),
            max(2.5, figure_height * 0.82),
        )
    )

    ax.set_xlim(0, x_limit)

    ax.set_ylim(0, figure_height)

    ax.axis("off")

    y = figure_height - 0.12

    ax.text(
        0,
        y,
        mode["name"],
        fontsize=18,
        fontweight="bold",
        va="top",
    )

    y -= 0.32

    resolution = (
        "Resolved index sets"
        if mode.get("indexes_resolved")
        else "Index sets not resolved"
    )

    ax.text(
        0,
        y,
        f"Run: {run_name}  |  {resolution}",
        fontsize=11,
        color="#52525B",
        va="top",
    )

    y -= 0.30

    for metadata_role in metadata:

        source = metadata_role.get("source") or {}

        source_type = source.get("type", "metadata")

        tag = source.get("tag")

        label = f'{metadata_role["role"]}: {source_type}'

        if tag:
            label += f" ({tag})"

        ax.text(
            0.02,
            y,
            label,
            color=COLORS["metadata"],
            fontweight="bold",
            fontsize=11,
            va="top",
        )

        y -= 0.30

    y -= 0.15

    for stream in streams:

        components = stream["components"]

        ax.text(
            0,
            y - 0.20,
            stream["name"],
            fontsize=13,
            fontweight="bold",
            va="center",
        )

        x = 0.75

        groups = {}

        for component in components:

            kind = component["type"]

            width = component_width(component)

            color = COLORS.get(
                kind,
                COLORS["unknown"],
            )

            identifier = (
                component.get("id") or kind
            )

            label = "\n".join(
                textwrap.wrap(
                    identifier,
                    width=17,
                    break_long_words=True,
                )
            )

            if component.get("conditional"):

                ax.add_patch(
                    FancyBboxPatch(
                        (x, y - 0.40),
                        width,
                        0.40,
                        boxstyle="round,pad=0.015,rounding_size=0.06",
                        linewidth=1.2,
                        linestyle="--",
                        edgecolor=color,
                        facecolor=color,
                        alpha=0.23,
                    )
                )

                ax.text(
                    x + width / 2,
                    y - 0.20,
                    label,
                    ha="center",
                    va="center",
                    color="#334155",
                    fontsize=10,
                )

            else:

                draw_box(
                    ax,
                    x,
                    y - 0.40,
                    width,
                    0.40,
                    color,
                    label,
                )

            length = component_length(
                component,
                mode,
            )

            matching = component_matching(
                component,
                mode,
            )

            if component.get("conditional"):
                matching = "Optional · " + matching

            ax.text(
                x + width / 2,
                y - 0.46,
                length,
                fontsize=10,
                ha="center",
                va="top",
            )

            ax.text(
                x + width / 2,
                y - 0.63,
                matching,
                fontsize=10,
                color="#52525B",
                ha="center",
                va="top",
            )

            group = component["definition"].get(
                "joint_group"
            )

            if isinstance(group, str) and group:

                groups.setdefault(
                    group, []
                ).append((x, x + width))

            if component.get("output_membership"):

                ax.plot(
                    [x + 0.04, x + width - 0.04],
                    [y + 0.055, y + 0.055],
                    color="#347FBD",
                    linewidth=2.5,
                )

            x += width + 0.06

        for group, positions in groups.items():

            left = min(p[0] for p in positions)

            right = max(p[1] for p in positions)

            gy = y - 0.84

            ax.plot(
                [left, left, right, right],
                [gy + 0.07, gy, gy, gy + 0.07],
                color="#52525B",
                linewidth=0.9,
            )

            ax.text(
                (left + right) / 2,
                gy - 0.04,
                f"Joint: {group}",
                fontsize=10,
                color="#52525B",
                ha="center",
                va="top",
            )

        y -= stream_height

    for line in trimming:

        ax.text(
            0,
            y,
            line,
            fontsize=11,
            va="top",
        )

        y -= 0.30

    used_types = {
        component["type"]
        for stream in streams
        for component in stream["components"]
    }

    x = 0

    for kind, color in COLORS.items():

        if kind not in used_types:
            continue

        ax.add_patch(
            plt.Rectangle(
                (x, 0.31),
                0.15,
                0.15,
                color=color,
            )
        )

        ax.text(
            x + 0.21,
            0.385,
            kind.capitalize(),
            fontsize=10,
            va="center",
        )

        x += 1.15

    ax.text(
        0,
        0.06,
        "Schematic, not to scale. Blue upper line denotes "
        "a component contributing to an output read.",
        fontsize=10,
        color="#71717A",
    )

    fig.tight_layout()

    return fig


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "architecture",
        type=Path,
    )

    parser.add_argument(
        "--output-prefix",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--formats",
        nargs="+",
        choices=["png", "pdf", "svg"],
        default=["png", "pdf", "svg"],
    )

    parser.add_argument(
        "--dpi",
        type=int,
        default=180,
    )

    args = parser.parse_args()

    data = json.loads(
        args.architecture.read_text()
    )

    if data.get("architecture_schema_version") != 1:

        raise ValueError(
            "Unsupported architecture schema version"
        )

    args.output_prefix.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    multiple = len(data["modes"]) > 1

    for mode in data["modes"]:

        prefix = args.output_prefix

        if multiple:

            prefix = prefix.with_name(
                prefix.name + "." + mode["name"]
            )

        fig = draw_mode(
            mode,
            data["run"],
        )

        for extension in args.formats:

            output = Path(
                f"{prefix}.{extension}"
            )

            fig.savefig(
                output,
                dpi=args.dpi,
                bbox_inches="tight",
                facecolor="white",
            )

            print(output)

        plt.close(fig)


if __name__ == "__main__":
    main()
