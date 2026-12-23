"""Compare prestimulus and late GCCA excess loss against the same random draws."""

import argparse
import csv
import math
from pathlib import Path

from render_nilson_gcca_decoder_excess import configure_calibri, style, plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


AREAS = ("V1", "V4", "IT")
DECODERS = ("Attention", "Color")
MONKEYS = ("Nilson", "Figaro")
INK, GRAY, BAND = "#212933", "#646464", "#e2e2e2"
PRESTIMULUS, LATE = "#ba5419", "#085da1"


def read_table(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    result = {(r["Area"], r["Decoder"], int(r["ComponentsRemoved"])): r for r in rows}
    assert len(rows) == len(result) == len(AREAS) * len(DECODERS) * 31
    return result


def compare(late_path, prestimulus_path, monkey):
    late = read_table(late_path)
    pre = read_table(prestimulus_path)
    assert late.keys() == pre.keys()
    for decoder in DECODERS:
        for area in AREAS:
            for k in range(31):
                a, b = late[area, decoder, k], pre[area, decoder, k]
                low, median, high = (
                    float(a[f"RandomAccuracy{q}Pct"]) for q in ("Low", "Median", "High")
                )
                assert all(math.isclose(value, float(b[f"RandomAccuracy{q}Pct"]),
                                        rel_tol=0, abs_tol=1e-10)
                           for q, value in zip(("Low", "Median", "High"), (low, median, high)))
                pre_loss = median - float(b["AccuracyPct"])
                late_loss = median - float(a["AccuracyPct"])
                assert math.isclose(pre_loss, float(b["ExcessLossPP"]), abs_tol=1e-10)
                assert math.isclose(late_loss, float(a["ExcessLossPP"]), abs_tol=1e-10)
                if k == 0:
                    assert abs(pre_loss) < 1e-10 and abs(late_loss) < 1e-10
                yield {
                    "Monkey": monkey, "Area": area, "Decoder": decoder, "ComponentsRemoved": k,
                    "PrestimulusExcessLossPP": pre_loss, "LateExcessLossPP": late_loss,
                    "RandomExcessLowPP": median - high, "RandomExcessHighPP": median - low,
                }


def render(rows, output):
    configure_calibri()
    fig_width, fig_height = 9.3, 4.65
    panel_width, panel_height = (0.256 * 10.7 / 2) * 0.75, 0.211 * 7.1
    width, height = panel_width / fig_width, panel_height / fig_height
    row_bottom = (0.527, 0.145)
    limits = (-5, 15)
    assert all(limits[0] <= r[key] <= limits[1] for r in rows for key in (
        "PrestimulusExcessLossPP", "LateExcessLossPP", "RandomExcessLowPP", "RandomExcessHighPP",
    ))

    fig = plt.figure(figsize=(fig_width, fig_height), facecolor="white")
    for d, decoder in enumerate(DECODERS):
        fig.text(0.026, row_bottom[d] + height / 2, decoder, color=INK,
                 ha="center", va="center", rotation=90, weight="bold", size=11)
    for m, monkey in enumerate(MONKEYS):
        left_x = (0.85, 5.17)[m]
        step = panel_width + 0.2804
        center = (left_x + step + panel_width / 2) / fig_width
        fig.text(center, 0.957, monkey, color=INK, ha="center", va="center",
                 size=13, weight="bold")
        for a, area in enumerate(AREAS):
            left = (left_x + a * step) / fig_width
            fig.text(left + width / 2, 0.894, area, color=INK, ha="center",
                     va="center", size=11, weight="bold")
            for d, decoder in enumerate(DECODERS):
                panel = [r for r in rows if (r["Monkey"], r["Area"], r["Decoder"]) ==
                         (monkey, area, decoder)]
                x = [r["ComponentsRemoved"] for r in panel]
                assert x == list(range(31))
                y = lambda key: [r[key] for r in panel]
                ax = fig.add_axes([left, row_bottom[d], width, height])
                ax.fill_between(x, y("RandomExcessLowPP"), y("RandomExcessHighPP"),
                                color=BAND, linewidth=0)
                ax.axhline(0, color=GRAY, lw=0.7, ls=":", zorder=2)
                ax.plot(x, y("LateExcessLossPP"), color=LATE, lw=1.45,
                        gid=f"late-{monkey}-{decoder}-{area}")
                ax.plot(x, y("PrestimulusExcessLossPP"), color=PRESTIMULUS, lw=1.35,
                        ls=(0, (3.1, 1.5)), gid=f"pre-{monkey}-{decoder}-{area}")
                style(ax, limits, range(-5, 16, 5), d == 1)
                ax.tick_params(labelleft=a == 0)
                if m == 0 and a == 0:
                    ax.set_ylabel("Excess accuracy loss (pp)", labelpad=4, fontsize=9)

    fig.text(0.518, 0.084, "Leading GCCA components removed", ha="center",
             va="center", size=9.5, color=INK)
    key = [
        Line2D([], [], lw=1.45, color=LATE),
        Line2D([], [], lw=1.35, ls=(0, (3.1, 1.5)), color=PRESTIMULUS),
        Patch(facecolor=BAND, edgecolor="none"),
    ]
    fig.legend(key, ["Late GCCA (300-500 ms)", "Prestimulus GCCA (-200 to 0 ms)",
                     "Random middle 95%"], loc="center", ncol=3,
               bbox_to_anchor=(0.518, 0.035), frameon=False, fontsize=8.5, labelcolor=INK)
    fig.savefig(output.with_suffix(".svg"))
    fig.savefig(output.with_suffix(".png"), dpi=210)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("tmp"))
    parser.add_argument("--output", type=Path, required=True, help="output file stem")
    args = parser.parse_args()
    rows = []
    for monkey in MONKEYS:
        name = f"{monkey}_GCCA_decoder_excess.csv"
        late = args.results / f"{monkey.lower()}_capsule_gcca_decoder_excess" / name
        pre = args.results / f"{monkey.lower()}_capsule_gcca_ablation_K30_random1000_prestimulus" / name
        rows.extend(compare(late, pre, monkey))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    render(rows, args.output)
