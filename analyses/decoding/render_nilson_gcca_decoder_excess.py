"""Render the MATLAB accuracy table as a figure with live SVG text."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


def configure_calibri():
    fonts = Path("/Applications/Microsoft Word.app/Contents/Resources/DFonts")
    for name in ("Calibri.ttf", "Calibrib.ttf"):
        if (fonts / name).is_file():
            font_manager.fontManager.addfont(fonts / name)
    font_manager.findfont("Calibri", fallback_to_default=False)
    plt.rcParams.update({"font.family": "Calibri", "svg.fonttype": "none"})


def render(source, trials, monkey, ymin, suffix, prestimulus=False):
    configure_calibri()
    with source.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert all(ymin <= float(row[key]) <= 103 for row in rows
               for key in ("AccuracyPct", "RandomAccuracyLowPct", "RandomAccuracyHighPct"))
    areas = ("V1", "V4", "IT")
    tasks = ("Attention", "Color")
    previous_width = 0.256 * 10.7 / 2
    panel_width = 0.75 * previous_width
    shrink = previous_width - panel_width
    figure_width, figure_height = 5.75 - 3 * shrink, 4.65
    columns = tuple((0.85 + i * (1.65 - shrink)) / figure_width for i in range(3))
    main_bottom = (0.526, 0.145)
    width = panel_width / figure_width
    height = (0.211 * 7.1) / figure_height
    center = (columns[0] + columns[-1] + width) / 2
    ink, gray, band = "#212933", "#5e5e5e", "#e0e0e0"
    task_colors = ("#085da1", "#ba5419")
    fig = plt.figure(figsize=(figure_width, figure_height), facecolor="white")
    title = f"{monkey} | 300-500 ms | {trials} trials | fixed decoders"
    if prestimulus:
        title = f"{monkey} | {trials} trials | fixed decoders"
        fig.text(center, 0.923, "GCCA fit: -200 to 0 ms | Accuracy: 300-500 ms",
                 ha="center", va="center", size=9, color=ink)
    fig.text(
        center, 0.960 if prestimulus else 0.955, title,
        ha="center", va="center", size=12, weight="bold", color=ink,
    )
    for a, (area, left) in enumerate(zip(areas, columns)):
        fig.text(left + width / 2, 0.884, area, ha="center", va="center",
                 size=11, weight="bold", color=ink)
        for d, (task, color) in enumerate(zip(tasks, task_colors)):
            panel = [row for row in rows if row["Area"] == area and row["Decoder"] == task]
            x = [int(row["ComponentsRemoved"]) for row in panel]
            assert x == list(range(31))
            y = lambda key: [float(row[key]) for row in panel]

            ax = fig.add_axes([left, main_bottom[d], width, height])
            ax.fill_between(x, y("RandomAccuracyLowPct"), y("RandomAccuracyHighPct"),
                            color=band, linewidth=0)
            ax.plot(x, y("RandomAccuracyMedianPct"), "--", lw=0.9, color=gray)
            trace(ax, x, y("AccuracyPct"), color)
            for step, row in zip(x, panel):
                if float(row["AcrossComponentsRandomP"]) < 0.05:
                    ax.plot([step - 0.30, step + 0.30], [101.45, 101.45],
                            color=ink, lw=1.55, solid_capstyle="butt",
                            gid=f"significant-{task.lower()}-{area.lower()}-{step}")
            style(ax, (ymin, 103), range(ymin, 101, 10), d == 1)
            if a == 0:
                ax.set_ylabel("Balanced accuracy (%)", labelpad=5, fontsize=9)
                fig.text(0.027, main_bottom[d] + height / 2, task, ha="center", va="center",
                         rotation=90, size=10.5, weight="bold", color=color)

    fig.text(center, 0.082, "Dimensions removed (leading GCCA or random)",
             ha="center", va="center", size=9, color=ink)
    key = [
        Line2D([], [], lw=1.4, color=ink, marker="o", markersize=2.4),
        Patch(facecolor=band, edgecolor="none"),
        Line2D([], [], lw=0.9, ls="--", color=gray),
        Line2D([], [], lw=1.55, color=ink, solid_capstyle="butt"),
    ]
    fig.legend(key, ["GCCA", "Random middle 95%", "Random median", "Adjusted p < 0.05"],
               ncol=4, bbox_to_anchor=(0.093, 0.016, 0.875, 0.035), mode="expand",
               loc="center", fontsize=7.5, handlelength=1.5, handletextpad=0.45,
               frameon=False, labelcolor=ink)
    output = source.with_name(source.stem + suffix)
    fig.savefig(output.with_suffix(".svg"))
    fig.savefig(output.with_suffix(".png"), dpi=210)
    plt.close(fig)


def trace(ax, x, y, color):
    ax.plot(x, y, "-o", color=color, lw=1.35, markersize=2.6, markeredgewidth=0)


def style(ax, limits, ticks, labels):
    ax.set(xlim=(-0.5, 30.5), ylim=limits, xticks=range(0, 31, 10), yticks=ticks)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_linewidth(0.65)
    ax.tick_params(direction="out", labelsize=8, length=3, width=0.6, labelbottom=labels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="MATLAB-exported CSV")
    parser.add_argument("--trials", type=int, default=1563)
    parser.add_argument("--monkey", choices=("Nilson", "Figaro"), default="Nilson")
    parser.add_argument("--y-min", type=int, default=70)
    parser.add_argument("--suffix", default="_narrow")
    parser.add_argument("--prestimulus", action="store_true")
    args = parser.parse_args()
    render(args.source, args.trials, args.monkey, args.y_min, args.suffix, args.prestimulus)
