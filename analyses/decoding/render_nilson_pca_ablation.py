"""Plot cumulative within-area and pooled PCA ablation against saved GCCA."""

import argparse
import csv
import math
from pathlib import Path

from render_nilson_gcca_decoder_excess import configure_calibri, plt, style
from matplotlib.lines import Line2D


AREAS = ("V1", "V4", "IT")
TASKS = ("Attention", "Color")
WINDOWS = ("Late", "Prestimulus")
INK = "#212933"
DESIGNS = (
    ("WithinArea", "#085da1", "-", "Within-area PCA (k per area)"),
    ("Pooled", "#ba5419", (0, (3.2, 1.55)), "Pooled PCA (k total)"),
    ("GCCA", "#535963", (0, (1.0, 1.45)), "Saved GCCA (k per area)"),
)


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def collect(pca, data_root, monkey="Nilson", windows=WINDOWS):
    rows = {}
    for r in read_rows(pca):
        if r["FitWindow"] not in windows:
            continue
        key = (r["FitWindow"], r["PCAType"], r["Area"], r["Decoder"],
               int(r["ComponentsRemoved"]))
        rows[key] = tuple(float(r[name]) for name in ("AccuracyPct", "AccuracyLossPP", "ExcessLossPP"))
    assert len(rows) == 372 * len(windows)
    for window in windows:
        folder = ("capsule_gcca_decoder_excess" if window == "Late"
                  else "capsule_gcca_ablation_K30_random1000_prestimulus")
        source = read_rows(data_root / f"{monkey.lower()}_{folder}" /
                           f"{monkey}_GCCA_decoder_excess.csv")
        baseline = {(r["Area"], r["Decoder"]): float(r["AccuracyPct"])
                    for r in source if r["ComponentsRemoved"] == "0"}
        assert len(source) == 186
        for r in source:
            pair = (r["Area"], r["Decoder"])
            k = int(r["ComponentsRemoved"])
            accuracy = float(r["AccuracyPct"])
            rows[(window, "GCCA", *pair, k)] = (
                accuracy, baseline[pair] - accuracy, float(r["ExcessLossPP"]),
            )
            for method in ("WithinArea", "Pooled"):
                assert math.isclose(rows[(window, method, *pair, 0)][0], baseline[pair], abs_tol=1e-10)
    assert len(rows) == 558 * len(windows)
    return rows


def render(rows, output, excess, windows=WINDOWS, monkey="Nilson", limits_values=None):
    idx = 2 if excess else 1
    single = len(windows) == 1
    values = [v[idx] for key, v in rows.items() if key[0] in windows]
    if limits_values is not None:
        values.extend(limits_values)
    minimum, maximum = min(values), max(values)
    y_ticks = range(5 * math.floor(minimum / 5), 5 * math.ceil(maximum / 5) + 1, 5)
    limits = (y_ticks[0], y_ticks[-1])
    if single:
        limits = (min(-1, math.floor(minimum)), y_ticks[-1])
        y_ticks = [v for v in y_ticks if v >= limits[0]]
    assert limits[0] <= 0 <= limits[1]
    ylabel = "Excess loss over random (pp)" if excess else "Accuracy loss (pp)"
    fig_width, fig_height = (4.7228 if single else 9.3), 4.65
    panel_width, panel_height = 1.0272, 1.4981
    width, height = panel_width / fig_width, panel_height / fig_height
    bottoms = (0.527, 0.145)
    center = (0.85 + 1.3076 + panel_width / 2) / fig_width if single else 0.518
    fig = plt.figure(figsize=(fig_width, fig_height), facecolor="white")
    for d, task in enumerate(TASKS):
        fig.text(0.023, bottoms[d] + height / 2, task, color=INK, ha="center",
                 va="center", rotation=90, weight="bold", size=11)
    for w, window in enumerate(windows):
        first = (0.85, 5.17)[w]
        pitch = 1.3076
        title = ("Late fit (300-500 ms)", "Prestimulus fit (-200 to 0 ms)")[w]
        if single:
            title = f"{monkey} | Late fit (300-500 ms)"
        fig.text((first + pitch + panel_width / 2) / fig_width, 0.956, title,
                 color=INK, ha="center", va="center", size=12, weight="bold")
        for a, area in enumerate(AREAS):
            left = (first + a * pitch) / fig_width
            fig.text(left + width / 2, 0.893, area, color=INK, ha="center",
                     va="center", size=10.5, weight="bold")
            for d, task in enumerate(TASKS):
                ax = fig.add_axes([left, bottoms[d], width, height])
                ax.axhline(0, ls=":", lw=0.65, color="#a0a0a0")
                for method, color, line, _ in reversed(DESIGNS):
                    y = [rows[window, method, area, task, k][idx] for k in range(31)]
                    ax.plot(range(31), y, color=color, ls=line, lw=1.4,
                            gid=f"{window}-{method}-{area}-{task}")
                style(ax, limits, y_ticks, d == 1)
                ax.tick_params(labelleft=a == 0)
                if w == 0 and a == 0:
                    ax.set_ylabel(ylabel, labelpad=4, fontsize=9)
    fig.text(center, 0.081, "Leading components removed (k)", ha="center",
             va="center", size=9.5, color=INK)
    key = [Line2D([], [], color=color, ls=line, lw=1.4) for _, color, line, _ in DESIGNS]
    legend_labels = (["Within-area PCA (per area)", "Pooled PCA (total)", "GCCA (per area)"]
                     if single else [label for _, _, _, label in DESIGNS])
    fig.legend(key, legend_labels, loc="center", ncol=3,
               bbox_to_anchor=(0.51 if single else center, 0.034), frameon=False,
               fontsize=7.3 if single else 8.5, labelcolor=INK)
    fig.savefig(output.with_suffix(".svg"))
    fig.savefig(output.with_suffix(".png"), dpi=210)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="PCA ablation CSV")
    p.add_argument("--results", type=Path, default=Path("tmp"), help="folder with the GCCA results")
    p.add_argument("--late-only", action="store_true")
    p.add_argument("--monkey", choices=("Nilson", "Figaro"), default="Nilson")
    p.add_argument("--match-y", type=Path, help="PCA CSV of the other monkey for a shared y-axis")
    args = p.parse_args()
    late_only = args.late_only or args.monkey == "Figaro"
    windows = ("Late",) if late_only else WINDOWS
    data = collect(args.source, args.results, args.monkey, windows)
    configure_calibri()
    if late_only:
        shared = None
        suffix = ""
        if args.match_y:
            peer = "Figaro" if args.monkey == "Nilson" else "Nilson"
            other = collect(args.match_y, args.results, peer, windows)
            shared = [v[1] for v in other.values()]
            suffix = "_matched"
        render(data, args.source.with_name(f"{args.monkey}_late_PCA_vs_GCCA_loss{suffix}"),
               False, windows, args.monkey, shared)
    else:
        for flag, name in ((False, "loss"), (True, "excess")):
            render(data, args.source.with_name(f"{args.monkey}_PCA_{name}_vs_GCCA"),
                   flag, windows, args.monkey)
