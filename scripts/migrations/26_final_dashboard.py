from pathlib import Path

path = Path("reporting/run_dashboard.py")
text = path.read_text()

marker = "from additional_qc import"

if marker in text:
    print("FINAL_DASHBOARD=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):

    global text

    assert text.count(old) == 1, (
        "Unexpected anchor", old
    )

    text = text.replace(old, new, 1)


replace(
    "from architecture import draw_mode",
    """from architecture import draw_mode

from additional_qc import (
    architecture_panel,
    input_group_panel,
    multimode_panel,
    barcode_detail_page,
    trimming_page,
    input_detail_page,
    section_enabled
)"""
)


replace(
    """def overview(
    report,
    qc,
    cells,
    settings
):""",

    """def overview(
    report,
    qc,
    cells,
    settings,
    architecture
):"""
)


replace(
    """        3, 2,
        figsize=(width, 10),""",

    """        5, 2,
        figsize=(width, 16),"""
)


replace(
    """    return fig


def mode_detail""",

    """    architecture_panel(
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

    return fig


def mode_detail"""
)


replace(
    """        cells,
        settings
    )

    if "png" in formats:""",

    """        cells,
        settings,
        architecture
    )

    if "png" in formats:"""
)


replace(
    """            pdf.savefig(fig)

            for mode in architecture["modes"]:""",

    """            pdf.savefig(fig)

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

            for mode in architecture["modes"]:"""
)


replace(
    """                    plt.close(adapter_fig)

    plt.close(fig)""",

    """                    plt.close(adapter_fig)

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

    plt.close(fig)"""
)

# Reduce axis crowding on narrow panels.

replace(
    """from matplotlib.ticker import FuncFormatter""",

    """from matplotlib.ticker import FuncFormatter, MaxNLocator"""
)

replace(
    """    ax.set_xlabel("Input molecules")""",

    """    ax.set_xlabel("Input molecules")

    ax.xaxis.set_major_locator(
        MaxNLocator(nbins=5)
    )"""
)

path.write_text(text)

print("FINAL_DASHBOARD=PASS")
