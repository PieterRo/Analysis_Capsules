"""Plot late attention-minus-color accuracy loss for the three ablations."""

import argparse
import csv
import math
from pathlib import Path

from render_nilson_pca_ablation import AREAS, DESIGNS, INK, collect, configure_calibri, plt, style
from matplotlib.lines import Line2D


MONKEYS = ("Nilson", "Figaro")


def selective_loss(data_root):
    for monkey in MONKEYS:
        pca = (data_root / f"{monkey.lower()}_capsule_pca_ablation" /
               f"{monkey}_capsules_PCA_ablation.csv")
        data = collect(pca, data_root, monkey, ("Late",))
        for area in AREAS:
            for method, *_ in DESIGNS:
                for k in range(31):
                    att = data["Late", method, area, "Attention", k][1]
                    color = data["Late", method, area, "Color", k][1]
                    if k == 0:
                        assert abs(att) < 1e-10 and abs(color) < 1e-10
                    yield {
                        "Monkey": monkey, "Area": area, "Method": method,
                        "ComponentsRemoved": k, "AttentionLossPP": att,
                        "ColorLossPP": color, "AttentionMinusColorLossPP": att - color,
                    }


def render(rows, output, adjusted=False):
    configure_calibri()
    fig_width, fig_height = 4.7228, 4.65
    panel_width, panel_height = 1.0272, 1.4981
    width, height = panel_width / fig_width, panel_height / fig_height
    first, pitch = 0.85, 1.3076
    center = (first + pitch + panel_width / 2) / fig_width
    bottoms = (0.527, 0.145)
    metric = "SelectiveLossAboveRandomPP" if adjusted else "AttentionMinusColorLossPP"
    title = ("Selective loss above random | 300-500 ms" if adjusted
             else "Selective attention loss | 300-500 ms")
    label = ("Selective loss above random (pp)" if adjusted
             else "Attention loss minus color loss (pp)")
    values = [r[metric] for r in rows]
    lower = 5 * math.floor(min(values) / 5)
    upper = 5 * math.ceil(max(values) / 5)
    ticks = range(lower, upper + 1, 5)
    fig = plt.figure(figsize=(fig_width, fig_height), facecolor="white")
    fig.text(center, 0.956, title,
             color=INK, ha="center", va="center", size=12, weight="bold")
    for a, area in enumerate(AREAS):
        x = (first + a * pitch) / fig_width
        fig.text(x + width / 2, 0.893, area, color=INK, ha="center", va="center",
                 size=10.5, weight="bold")
        for m, monkey in enumerate(MONKEYS):
            ax = fig.add_axes([x, bottoms[m], width, height])
            ax.axhline(0, ls=":", lw=0.65, color="#a0a0a0")
            for method, color, line, _ in reversed(DESIGNS):
                series = [r for r in rows if (r["Monkey"], r["Area"], r["Method"]) ==
                          (monkey, area, method)]
                counts = [r["ComponentsRemoved"] for r in series]
                assert counts == list(range(31))
                ax.plot(counts, [r[metric] for r in series],
                        color=color, ls=line, lw=1.4, gid=f"{monkey}-{method}-{area}")
            style(ax, (lower, upper), ticks, m == 1)
            ax.tick_params(labelleft=a == 0)
            if a == 0:
                ax.set_ylabel(label, labelpad=4, fontsize=8.5)
                fig.text(0.023, bottoms[m] + height / 2, monkey, color=INK, ha="center",
                         va="center", rotation=90, weight="bold", size=11)
    fig.text(center, 0.081, "Leading components removed (k)", ha="center",
             va="center", size=9.5, color=INK)
    keys = [Line2D([], [], color=c, ls=line, lw=1.4) for _, c, line, _ in DESIGNS]
    fig.legend(keys, ["Within-area PCA (per area)", "Pooled PCA (total)", "GCCA (per area)"],
               loc="center", ncol=3, bbox_to_anchor=(0.51, 0.034), frameon=False,
               fontsize=7.3, labelcolor=INK)
    fig.savefig(output.with_suffix(".svg"))
    fig.savefig(output.with_suffix(".png"), dpi=210)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("tmp"))
    parser.add_argument("--output", type=Path, required=True, help="output file stem")
    parser.add_argument("--adjusted-table", type=Path, help="table with paired random references")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.adjusted_table:
        with args.adjusted_table.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        for r in rows:
            r["ComponentsRemoved"] = int(r["ComponentsRemoved"])
            r["SelectiveLossAboveRandomPP"] = float(r["SelectiveLossAboveRandomPP"])
    else:
        rows = list(selective_loss(args.results))
        with args.output.with_suffix(".csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    assert len(rows) == 558
    render(rows, args.output, adjusted=args.adjusted_table is not None)
