from pathlib import Path

path = Path("reporting/run_dashboard.py")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    text = text.replace(old, new, 1)


replace(
    "def overview(",
    '''def sample_panel(ax, qc):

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


def overview('''
)

replace(
    '''    fig, axes = plt.subplots(
        5, 2,
        figsize=(width, 16),
        layout="constrained"
    )''',
    '''    show_samples = (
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
    )'''
)

replace(
    '''    return fig


def mode_detail(''',
    '''    if show_samples:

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


def mode_detail('''
)

replace(
    '''        for read, stats in detail[
            "output_reads"
        ].items():''',
    '''        sample_stats = detail.get(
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
        ].items():'''
)

replace(
    '''                pdf.savefig(details_fig)

                plt.close(details_fig)''',
    '''                pdf.savefig(details_fig)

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

                    plt.close(sample_fig)'''
)

path.write_text(text)

print("SAMPLE_DASHBOARD_INTEGRATION=PASS")
