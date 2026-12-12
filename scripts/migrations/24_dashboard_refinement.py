from pathlib import Path

path = Path("reporting/run_dashboard.py")
text = path.read_text()

marker = "# Fixed-length stream visualization."

if marker in text:
    print("DASHBOARD_REFINEMENT=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):

    global text

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    text = text.replace(old, new, 1)


# Fixed-length streams need visible markers.

replace(
    '''            ax.plot(
                [k for k, _ in hist],''',

    '''            # Fixed-length stream visualization.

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
                [k for k, _ in hist],'''
)

replace(
    '''    ax.set_ylabel("% of stream records")''',

    '''    ax.set_ylabel("% of stream records")

    ax.set_ylim(bottom=0)'''
)


# Keep the correction legend out of the data.

replace(
    '''    palette = plt.get_cmap("viridis")''',

    '''    distance_colors = {
        0: "#168B80",
        1: "#D9A441",
        2: "#9470B1",
        3: "#347FBD"
    }

    palette = plt.get_cmap("tab20")'''
)

replace(
    '''            color=palette(
                i / max(1, len(distances) - 1)
            ),''',

    '''            color=distance_colors.get(
                distance,
                palette(i % 20)
            ),'''
)

replace(
    '''    ax.legend(
        fontsize=8,
        frameon=False
    )

    style_axis(ax)


def plot_lengths''',

    '''    ax.legend(
        fontsize=8,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=min(3, len(distances))
    )

    style_axis(ax)


def plot_lengths'''
)


# Use the full input population to scale mode overlap.

replace(
    '''    image = ax.imshow(
        matrix,
        cmap="Blues"
    )''',

    '''    image = ax.imshow(
        matrix,
        cmap="Blues",
        vmin=0,
        vmax=max(1, report["physical_bundles"])
    )'''
)

replace(
    '''                compact(count),
                ha="center",
                va="center",
                fontsize=9''',

    '''                f"{compact(count)}\\n"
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
                )'''
)


# Add exact counts to assignment outcomes.

replace(
    '''            f"{fraction(count, total):.1%}",''',

    '''            f"{compact(count)} | "
            f"{fraction(count, total):.2%}",'''
)

replace(
    '''        max(counts, default=1) * 1.20''',

    '''        max(1, max(counts, default=1)) * 1.40'''
)


# Make the execution summary more useful.

replace(
    '''                "Output validation: passed"''',

    '''                f'Input: {report["input_format"]} / '
                f'{report["input_layout"]}',

                f'Emitted molecules: '
                f'{report["written_bundles"]:,}',

                f'Barcode combinations: '
                f'{report["unique_barcode_combinations"]:,}',

                f'Retained bases: '
                f'{compact(report["retained_bases"])}',

                f'Processing time: '
                f'{report["timing"]["processing_seconds"]:.2f} s',

                "Output validation: passed"'''
)


# Clearly identify limited-input development runs.

replace(
    '''        f'UniDex | {report["run"]}\\n' ''',

    '''        f'UniDex | {report["run"]}\\n' '''
) if False else None

replace(
    '''    fig.suptitle(
        f'UniDex | {report["run"]}\\n' '''.rstrip(),

    '''    scope = (
        " | LIMITED INPUT"
        if report.get("development_record_limit")
        else ""
    )

    fig.suptitle(
        f'UniDex | {report["run"]}{scope}\\n' '''.rstrip()
)


# Include mean Phred scores in quality labels.

replace(
    '''                f"{population} {stream}",
                detail["q30_fraction"] * 100''',

    '''                f"{population} {stream}"
                f" (mean Q{detail['mean_quality']:.1f})",
                detail["q30_fraction"] * 100'''
)


# Add useful depth summary statistics.

replace(
    '''    ax.set_title(title)

    style_axis(ax)


def plot_correction''',

    '''    median = (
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
        f"Combinations: {len(depths):,}\\n"
        f"Median depth: {median:,.1f}\\n"
        f"≥100 molecules: {sum(d >= 100 for d in depths):,}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=9
    )

    style_axis(ax)


def plot_correction'''
)

path.write_text(text)

print("DASHBOARD_REFINEMENT=PASS")
