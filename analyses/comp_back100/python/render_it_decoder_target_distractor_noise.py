"""Plot matched target and distractor correlations for each RF animal."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np


def main(folder, font):
    stem = folder / "CompBack100_IT_decoder_target_distractor_noise"
    with stem.with_suffix(".csv").open(newline="") as src:
        rows = [r for r in csv.DictReader(src) if r["readout"] == "Held-out"]
    assert len(rows) == 16
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({
        "font.family": font_manager.FontProperties(fname=font).get_name(),
        "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, axes = plt.subplots(2, 2, sharey=True, figsize=(7.85, 6.15))
    x = np.array([0, 1, 2.45, 3.45])
    for (a, name), panels in zip((("N", "Nilson"), ("F", "Figaro")), axes):
        for area, ax in zip(("V1", "V4"), panels):
            index = {(r["rf_animal"], r["site_group"]): r for r in rows
                     if (r["animal"], r["area"]) == (a, area)}
            data = [index[obj, group] for obj in ("Monkey", "Crocodile") for group in ("A", "N")]
            ax.axhline(0, color="#858585", lw=.75)
            ymax = np.full(4, -np.inf)
            for dx, condition, color, ink in (
                (-.16, "target", "#B53B34", "#531915"),
                (+.16, "distractor", "#286CB0", "#103655"),
            ):
                mean = np.array([float(r[f"{condition}_r"]) for r in data])
                se = np.array([float(r[f"{condition}_sem"]) for r in data])
                ymax = np.maximum(ymax, mean + se)
                ax.bar(x + dx, mean, width=.28, color=color, label=f"RF on {condition}", zorder=2)
                ax.errorbar(x + dx, mean, yerr=se, fmt="none", ecolor=ink, capsize=2, lw=.9, zorder=3)
            for i, r in enumerate(data):
                if float(r["p_holm_primary"]) < .05:
                    y = ymax[i] + .017
                    ax.plot([x[i] - .18, x[i] + .18], [y, y], color="#222222", lw=.75)
                    ax.text(x[i], y + .001, "*", fontsize=11, ha="center", va="bottom")
            ax.set_title(f"{name} | {area}–IT", fontsize=11, pad=6)
            ax.set(xlim=(-.48, 3.93), ylim=(-.075, .41), xticks=x)
            ax.set_xticklabels([f'{r["site_group"]}\n{r["n_sites"]} sites' for r in data])
            ax.yaxis.set_major_locator(MultipleLocator(.1))
            ax.tick_params(labelsize=8, labelleft=True, labelbottom=True)
            for mid, label in ((.5, "Monkey RF"), (2.95, "Crocodile RF")):
                ax.text(mid, -.255, label, transform=ax.get_xaxis_transform(),
                        ha="center", va="top", fontsize=9, weight="medium")
    fig.supylabel("Noise correlation with IT evidence for the RF animal (r)", fontsize=10, x=.024)
    fig.suptitle("Comp_back100 | IT coupling for a fixed RF animal", fontsize=13, y=.975)
    fig.text(.5, .925, "300–500 ms  |  Same sites for target and distractor",
             ha="center", fontsize=9)
    h, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, labels, ncol=2, loc="lower center", bbox_to_anchor=(.5, .044),
               frameon=False, fontsize=9)
    fig.text(.5, .026, "Error bars: bootstrap SEM.    * Holm-adjusted p < 0.05.",
             ha="center", fontsize=8)
    fig.subplots_adjust(left=.115, right=.978, top=.855, bottom=.22, hspace=.60, wspace=.23)
    for ext in (".svg", ".png"):
        fig.savefig(stem.with_suffix(ext), dpi=220, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--font-file", type=Path, required=True)
    args = p.parse_args()
    main(args.folder, args.font_file)
