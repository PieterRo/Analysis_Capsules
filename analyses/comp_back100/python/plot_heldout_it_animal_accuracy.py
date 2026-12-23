"""Plot fixed-decoder accuracy and score separation on the same held-out bins."""

import argparse
import csv
from pathlib import Path

import numpy as np
from plot_heldout_it_animal import score_animal, font_manager, plt
from matplotlib.ticker import PercentFormatter


def metrics(scores, monkey, quartet, rng):
    correct = (scores > 0) == monkey[:, None]
    _, cluster = np.unique(quartet, return_inverse=True)
    n = len(np.unique(cluster))
    sample_weights = rng.multinomial(n, np.full(n, 1 / n), size=4000)
    means = []
    draws = []
    for selection in (monkey, ~monkey):
        counts = np.bincount(cluster[selection], minlength=n)
        assert (counts > 0).all()
        totals = np.zeros((n, scores.shape[1], 2))
        np.add.at(totals[:, :, 0], cluster[selection], correct[selection])
        np.add.at(totals[:, :, 1], cluster[selection], scores[selection])
        means.append(totals.sum(axis=0) / counts.sum())
        draws.append(np.stack([sample_weights @ totals[:, :, j] for j in (0, 1)], axis=2)
                     / (sample_weights @ counts)[:, None, None])
    # Equal weight to both classes for accuracy; resample the same quartets for both.
    average = np.stack(((means[0][:, 0] + means[1][:, 0]) / 2,
                        means[0][:, 1] - means[1][:, 1]))
    boot = np.stack(((draws[0][:, :, 0] + draws[1][:, :, 0]) / 2,
                     draws[0][:, :, 1] - draws[1][:, :, 1]))
    low, high = np.quantile(boot, [.025, .975], axis=1)
    return average, low, high


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("analysis_root", type=Path)
    p.add_argument("normalization_dir", type=Path)
    p.add_argument("previous_curves", type=Path)
    p.add_argument("output_stem", type=Path)
    p.add_argument("--font-file", type=Path)
    args = p.parse_args()
    assert not any(args.output_stem.with_suffix(ext).exists() for ext in (".png", ".svg", ".csv"))
    with args.previous_curves.open(newline="") as stream:
        prev = list(csv.DictReader(stream))
    family = "DejaVu Sans"
    if args.font_file:
        font_manager.fontManager.addfont(args.font_file)
        family = font_manager.FontProperties(fname=args.font_file).get_name()
    plt.rcParams.update({"font.family": family, "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, sharex=True, sharey="row", figsize=(7.6, 5.1))
    rng = np.random.default_rng(42)
    out = []
    for col, name in enumerate(("Nilson", "Figaro")):
        time, scores, monkey, quartet, nsites, late_accuracy = score_animal(
            name, args.analysis_root, args.normalization_dir)
        average, low, high = metrics(scores, monkey, quartet, rng)
        previous = []
        for condition in ("Attend monkey", "Attend crocodile"):
            subset = [r for r in prev if r["condition"] == condition and r["animal"] == name]
            np.testing.assert_array_equal(time, [float(r["time_ms"]) for r in subset])
            previous.append(np.array([float(r["mean_log_odds"]) for r in subset]))
        np.testing.assert_allclose(average[1], previous[0] - previous[1], atol=1e-10)
        for row, (baseline, color, key) in enumerate(
                ((.5, "#145C70", "balanced_accuracy"), (0, "#99467F", "mean_score_difference"))):
            ax = axes[row, col]
            ax.axvspan(300, 500, color="#F1F1F1", zorder=0)
            ax.axhline(baseline, color="#808080", lw=.65, ls=(0, (3, 3)), zorder=1)
            ax.axvline(0, color="#8F8F8F", lw=.65, zorder=1)
            ax.fill_between(time, low[row], high[row], color=color, alpha=.16, linewidth=0)
            ax.plot(time, average[row], color=color, lw=1.6)
            ax.set(xlim=(-200, 500), xticks=[-200, 0, 200, 400, 500])
            ax.tick_params(labelsize=9)
            ax.spines["left"].set_linewidth(.7)
            ax.spines["bottom"].set_linewidth(.7)
            out.extend((name, key, t, m, l, u) for t, m, l, u in
                       zip(time, average[row], low[row], high[row]))
        axes[0, col].set_title(f"{name}\n{nsites} IT sites  |  {len(monkey):,} held-out trials",
                              fontsize=11, pad=8)
        axes[1, col].set_xlabel("Time from stimulus onset (ms)", fontsize=10)
        print(f"{name}: verified against the two previous curves; "
              f"late-window accuracy {late_accuracy:.3%}; "
              f"peak bin {average[0].max():.3%} at {time[np.argmax(average[0])]:.1f} ms",
              flush=True)
    axes[0, 0].set_ylabel("Balanced accuracy", fontsize=10)
    axes[0, 0].yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    axes[0, 0].set(ylim=(.42, 1), yticks=[.5, .6, .7, .8, .9, 1])
    min_ci = min(r[4] for r in out if r[1] == "balanced_accuracy")
    assert min_ci >= .42, "Expand accuracy axis to show all intervals."
    axes[1, 0].set_ylabel("Monkey − crocodile\nscore (log-odds)", fontsize=10)
    fig.suptitle("Comp_back100 | IT decoding across time", fontsize=13, y=.98)
    fig.subplots_adjust(left=.11, right=.972, bottom=.11, top=.82, wspace=.15, hspace=.23)
    for ext in (".png", ".svg"):
        fig.savefig(args.output_stem.with_suffix(ext), dpi=220, facecolor="white")
    with args.output_stem.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["animal", "metric", "time_ms", "value", "ci_low", "ci_high"])
        writer.writerows(out)


if __name__ == "__main__":
    main()
