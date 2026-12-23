"""Diagnose the pooled attention score offset without refitting or resampling."""

import argparse
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from render_nilson_gcca_decoder_excess import configure_calibri, plt


def balance_within(keys, label):
    _, groups = np.unique(keys, axis=0, return_inverse=True)
    weights = np.zeros(len(label))
    count = 0
    for g in np.unique(groups):
        use = groups == g
        pos = use & (label == 1)
        neg = use & (label == -1)
        if pos.any() and neg.any():
            weights[pos] = use.sum() / (2 * pos.sum())
            weights[neg] = use.sum() / (2 * neg.sum())
            count += 1
    return weights, count


def run(root):
    configure_calibri()
    data = loadmat(root / "Nilson_correct_error_timecourse.mat", simplify_cells=True,
                   variable_names=["scores"])["scores"]["attention"]
    pairs = np.genfromtxt(root / "Nilson_correct_error_pairs.csv",
                         names=True, delimiter=",", dtype=int)
    time = np.arange(-190, 500, 20)
    label = data["class"]
    intercept = np.zeros(len(pairs))
    quartet = np.zeros(len(pairs), dtype=int)
    for f in range(1, 6):
        model = loadmat(root / f"Capsule_pooled_N_attention_fold{f}.mat",
                        simplify_cells=True, variable_names=["OUT"])["OUT"]
        geom = model["preprocessing"][0]
        use = pairs["Fold"] == f
        stim = pairs["Stimulus"][use]
        index = np.searchsorted(geom["stimulus"], stim)
        assert np.array_equal(geom["stimulus"][index], stim)
        assert np.array_equal(geom["stimulusClass"][index], label[use])
        quartet[use] = geom["stimulusQuartet"][index]
        intercept[use] = model["intercept"] * label[use]
    print(f"Mean signed intercept {intercept.mean():.3f}; "
          f"late quartet-centering component {(data['fixedOffset']-intercept).mean():.3f}")

    w, q_count = balance_within(quartet[:, None], label)
    color_config = np.isin((pairs["Stimulus"]-1) % 8 + 1, [1, 3, 6, 8])
    w_same_color, g_count = balance_within(np.column_stack((quartet, color_config)), label)
    same = pairs["SameBlock"] == 1
    windows = (time < 0, (time >= 40) & (time < 120), time >= 300)

    def values(k, weights):
        return np.average(data[k], axis=0, weights=weights)

    for name, weights in (("Same block", same), ("Balanced within quartet", w),
                          ("Balanced within quartet and color", w_same_color)):
        print(name, np.count_nonzero(weights), "correct / error pre, 40-120, 300-500 ms:",
              [np.round([values(k, weights)[u].mean() for u in windows], 3).tolist()
               for k in ("correct", "error")])
    assert same.sum()==89 and np.count_nonzero(w)==37 and q_count==12
    assert np.count_nonzero(w_same_color)==22 and g_count==9

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2), sharex=True)
    fig.subplots_adjust(left=.085, right=.985, bottom=.22, top=.75, wspace=.32)
    fig.suptitle("Nilson | What drives the early attention score?", x=.085, y=.96,
                 ha="left", fontsize=13)
    fig.supxlabel("Time from stimulus onset (ms)", y=.045, fontsize=11)
    for ax in axes:
        ax.axhline(0, color="#b4bbc0", lw=.65, zorder=0)
        ax.axvline(0, color="#77818a", lw=.75, ls=(0, (3, 3)), zorder=0)
        ax.set(xlim=(-200, 500), xticks=[-200, 0, 200, 400])
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=3, labelsize=10)
    for ax, title, weights in ((axes[0], "Same block (89 pairs)", same),
                               (axes[2], "Cue-balanced quartets (37 pairs)", w)):
        ax.set_title(title, fontsize=11)
        for k, color, name in (("correct", "#2a6f9c", "Correct"),
                               ("error", "#ae4728", "Distractor choice")):
            ax.plot(time, values(k, weights), color=color, lw=1.65, label=name)
    axes[0].set_ylabel("Signed attention score", fontsize=11)
    axes[2].set_ylabel("Signed attention score", fontsize=11)
    axes[1].set_title("Before signing (correct trials)", fontsize=11)
    axes[1].set_ylabel("Raw class score", fontsize=11)
    for sign, color, line in ((1, "#3a3f46", "-"), (-1, "#767d85", "--")):
        select = label==sign
        axes[1].plot(time, sign*values("correct", select), color=color, ls=line,
                     lw=1.65, label=f"Class {sign:+d} ({select.sum()})")
    axes[1].legend(loc="upper right", fontsize=8.5, frameon=False, handlelength=1.5)
    handles, labels = axes[2].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(.987,.97),
               ncol=2, frameon=False, fontsize=10)
    for suffix in ("png","svg"):
        fig.savefig(root / f"Nilson_attention_offset_diagnostic.{suffix}", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_dir", type=Path)
    run(parser.parse_args().result_dir)
