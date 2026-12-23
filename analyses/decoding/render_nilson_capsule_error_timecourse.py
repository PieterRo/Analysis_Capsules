"""Render pooled capsule decoders on matched correct and error trials."""

import argparse
from pathlib import Path

import numpy as np

from render_nilson_gcca_decoder_excess import configure_calibri, plt


def render(csv, pairs=168, score_label="Mean signed decoder score", monkey="Nilson"):
    configure_calibri()
    values = np.genfromtxt(csv, delimiter=",", names=True)
    time = values["TimeMs"]
    assert np.array_equal(time, np.arange(-190, 500, 20))
    fig, axes = plt.subplots(1, 2, sharex=True, sharey=True, figsize=(7.1, 3.05))
    fig.subplots_adjust(left=.115, right=.985, bottom=.22, top=.76, wspace=.16)
    for ax, decoder in zip(axes, ("color", "attention")):
        ax.axhline(0, color="#b4bbc0", lw=.65, zorder=0)
        ax.axvline(0, color="#77818a", lw=.75, ls=(0, (3, 3)), zorder=0)
        ax.plot(time, values[f"{decoder}_correct"], color="#2a6f9c", lw=1.75, label="Correct")
        ax.plot(time, values[f"{decoder}_error"], color="#ae4728", lw=1.75, label="Distractor choice")
        ax.set(xlim=(-200, 500), xticks=[-200, 0, 200, 400], title=decoder.capitalize())
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=3, labelsize=10)
    axes[0].set_ylabel(score_label, fontsize=11)
    fig.supxlabel("Time from stimulus onset (ms)", y=.045, fontsize=11)
    fig.suptitle(f"{monkey} | {pairs} matched pairs", x=.115, y=.96, ha="left", fontsize=12)
    handles, labels = axes[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(.996,.98),
               ncol=2, frameon=False, handlelength=1.55, fontsize=10)
    for suffix in (".png", ".svg"):
        fig.savefig(csv.with_suffix(suffix), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--pairs", type=int, default=168)
    parser.add_argument("--score-label", default="Mean signed decoder score")
    parser.add_argument("--monkey", default="Nilson", choices=["Nilson", "Figaro"])
    args = parser.parse_args()
    render(args.csv, args.pairs, args.score_label, args.monkey)
