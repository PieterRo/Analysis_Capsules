"""Render the fixed-decoder accuracy panel for Fig. 2."""

import argparse
import csv
from pathlib import Path

from render_nilson_gcca_decoder_excess import configure_calibri, plt


# Visible bar colors sampled from Fig. 1h.
AREA_COLORS = {"V1": "#7fcff1", "V4": "#f9c87f", "IT": "#eb515a"}
INK = "#1a1f24"


def render(source):
    configure_calibri()
    with source.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    data = {(r["Decoder"], r["Area"], r["Monkey"]): r for r in rows}
    assert len(data) == len(rows) == 12
    fig = plt.figure(figsize=(3.45, 1.97), facecolor="white")
    for d, decoder in enumerate(("Color", "Attention")):
        ax = fig.add_axes([(0.174, 0.598)[d], 0.185, 0.372, 0.665])
        ax.set_title(decoder, fontsize=10.5, pad=5, color=INK)
        ax.set(xlim=(-0.52, 2.52), ylim=(50, 109),
               xticks=range(3), yticks=(50, 75, 100))
        ax.set_xticklabels(AREA_COLORS)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_linewidth(0.65)
        ax.tick_params(direction="out", length=2.6, width=0.6, pad=2.7,
                       colors=INK, labelsize=8, labelleft=d == 0)
        if d == 0:
            ax.set_ylabel("Balanced accuracy (%)", fontsize=9, labelpad=3.5, color=INK)
        for i, (area, fill) in enumerate(AREA_COLORS.items()):
            for m, monkey in enumerate(("N", "F")):
                row = data[decoder, area, monkey]
                accuracy = float(row["BalancedAccuracyPct"])
                sem = float(row["QuartetBootstrapSEMPP"])
                assert 50 < accuracy - sem <= accuracy + sem < 104
                x = i + (-0.17, 0.17)[m]
                bar = ax.bar(x, accuracy-50, bottom=50, width=0.28,
                             color=fill, linewidth=0, zorder=2)[0]
                bar.set_gid(f"bar-{decoder}-{area}-{monkey}")
                ax.errorbar(x, accuracy, yerr=sem, fmt="none", capsize=2,
                            color=INK, elinewidth=0.65, capthick=0.65, zorder=3)
                ax.annotate(monkey, (x, accuracy+sem), xytext=(0,2.1), textcoords="offset points",
                            ha="center", va="bottom", fontsize=7.1, color=INK)
    fig.savefig(source.with_suffix(".svg"))
    fig.savefig(source.with_suffix(".png"), dpi=270)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="accuracy summary CSV")
    args = p.parse_args()
    render(args.source)
