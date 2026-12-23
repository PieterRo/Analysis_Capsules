"""Reapply the saved CompBack100 IT models to held-out 10-ms MUA bins."""

import argparse
import csv
from pathlib import Path
from xml.etree import ElementTree

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt


def vector(group, field):
    return group[field][...].ravel()


def matlab_path(group, field):
    return Path("".join(chr(c) for c in vector(group, field)))


def read_binned(raw_file, trials, sites):
    with h5py.File(raw_file, "r") as f:
        time = vector(f, "tb")
        raw = f["ALLMUA"]
        assert np.array_equal(time, np.arange(-200, 500))
        assert raw.shape[-1] == 1024 and sites.min() >= 768
        bin_start = time[::10]
        activity = np.empty((trials.size, bin_start.size, sites.size))
        for i, t in enumerate(trials):
            samples = raw[:, t, sites.min():sites.max() + 1][:, sites - sites.min()]
            activity[i] = np.nanmean(samples.reshape(-1, 10, sites.size), axis=1)
            if (i + 1) % 500 == 0:
                print(f"  Read {i + 1}/{trials.size} held-out trials", flush=True)
    if not np.isfinite(activity).all():
        raise ValueError(f"Missing IT responses in 10-ms bins: {raw_file}")
    return bin_start + 4.5, activity


def fold_scores(activity, late, groups, folds, models):
    scores = np.full(activity.shape[:2], np.nan)
    for k, (variable, weights, intercept) in enumerate(models, 1):
        test = folds == k
        centers = np.empty((len(np.unique(groups)), late.shape[1]))
        for group in range(len(centers)):
            within_train = (~test) & (groups == group)
            assert within_train.any()
            centers[group] = late[within_train].mean(axis=0)
        offset = intercept - centers[groups[test]][:, variable] @ weights
        scores[test] = activity[test][:, :, variable] @ weights + offset[:, None]
    assert np.isfinite(scores).all()
    return scores


def score_animal(name, root, normalization_dir):
    figaro = name == "Figaro"
    stem = "comp_back100_V1_V4_attention_IT_animal_decoder_noise"
    saved = root / ("FigaroCompBack100" if figaro else "CompBack100") / "metadata"
    saved = saved / ((f"figaro_{stem}" if figaro else stem) + ".mat")
    print(f"{name}: {saved}", flush=True)
    with h5py.File(saved, "r") as f:
        out = f["OUT"]
        folds = vector(out, "foldIndex").astype(int)
        source = matlab_path(out, "sourceTrialResponseFile" if figaro else "sourceTrialFile")
        candidates = [f[ref] for ref in out["models"][:, 2]]
        sites = vector(candidates[0], "sites").astype(int) - 1
        assert all(np.array_equal(vector(m, "sites"), sites + 1) for m in candidates)
        models = [(vector(m, "variable").astype(bool), vector(m, "weights"),
                   vector(m, "intercept").item()) for m in candidates]
        assert all(int(vector(m, "nTest").item()) == (folds == k).sum()
                   for k, m in enumerate(candidates, 1))
        if figaro:
            with h5py.File(source, "r") as cache:
                raw_file = matlab_path(cache, "sourceTrialFile")
                cache_sites = vector(cache, "sites").astype(int) - 1
                cache_late = cache["siteResponse"][...][np.searchsorted(cache_sites, sites)].T
                assert np.array_equal(cache_sites[np.searchsorted(cache_sites, sites)], sites)
            trials = np.arange(len(folds))
            expected_accuracy = out["accuracy"][...][:, 2]
        else:
            raw_file = source
            trials = vector(out, "trialIndex").astype(int) - 1
            saved_stimuli = vector(out, "stimulus").astype(int)
            saved_labels = vector(out, "attendedAnimalCode") == 2
            saved_scores = vector(out, "itMonkeyPositiveScore")
            with saved.with_name(stem + "_accuracy.csv").open(newline="") as stream:
                row = next(r for r in csv.DictReader(stream) if r["area"] == "IT")
            expected_accuracy = np.array([float(row["fold1"]), float(row["fold2"])])

    with h5py.File(raw_file, "r") as f:
        info = f["ALLMAT"][...].T[trials].astype(int)
    assert (info[:, 8] == 1).all() and len(folds) == len(info)
    stimuli = info[:, 0]
    quartet = (stimuli - 1) // 4
    front = np.where(info[:, 3] == 1, 3 - info[:, 4], info[:, 4])
    assert np.isin(front, [1, 2]).all()
    monkey = front == 2
    if figaro:
        assert np.isin(info[:, 9], [6, 7]).all()
        group_key = 2 * quartet + info[:, 9] - 6
    else:
        assert np.array_equal(stimuli, saved_stimuli)
        assert np.array_equal(monkey, saved_labels)
        group_key = quartet
    _, groups = np.unique(group_key, return_inverse=True)

    norm = np.loadtxt(normalization_dir / f"{name.lower()}_normalization.csv", delimiter=",")[sites]
    assert np.array_equal(norm[:, 0], sites + 1)
    sd = norm[:, -1]
    assert np.isfinite(sd).all() and (sd > 0).all()
    mu = 0 if figaro else norm[:, 1]
    t, binned = read_binned(raw_file, trials, sites)
    normalized = (binned - mu) / sd
    is_late = (t >= 300) & (t < 500)
    late = normalized[:, is_late].mean(axis=1)
    if figaro:
        reference_late = cache_late.astype(float) / sd
        np.testing.assert_allclose(late, reference_late, rtol=2e-7, atol=1e-8)
    else:
        reference_late = late
    scores = fold_scores(normalized, reference_late, groups, folds, models)
    score_late = scores[:, is_late].mean(axis=1)
    if figaro:
        ref_scores = fold_scores(reference_late[:, None], reference_late,
                                 groups, folds, models)[:, 0]
    else:
        ref_scores = saved_scores
    error = np.max(abs(ref_scores - score_late))
    np.testing.assert_allclose(score_late, ref_scores, rtol=2e-7, atol=2e-6)
    correct = (score_late > 0) == monkey
    accuracies = [correct[folds == k].mean() for k in (1, 2)]
    np.testing.assert_allclose(accuracies, expected_accuracy, rtol=0, atol=1e-12)
    print(f"{name}: {len(sites)} sites; {len(trials)} trials "
          f"({monkey.sum()} monkey); {len(np.unique(quartet))} quartets; "
          f"fold accuracies {accuracies}; max. late-score error {error:.3g}", flush=True)
    return t, scores, monkey, quartet, len(sites), correct.mean()


def summarize(scores, monkey, quartet, rng):
    _, cluster = np.unique(quartet, return_inverse=True)
    count = np.bincount(cluster).size
    draws = rng.multinomial(count, np.full(count, 1 / count), size=4000)
    summaries = []
    for label in (True, False):
        select = monkey == label
        totals = np.zeros((count, scores.shape[1]))
        np.add.at(totals, cluster[select], scores[select])
        nums = np.bincount(cluster[select], minlength=count)
        assert (nums > 0).all()
        lower, upper = np.quantile((draws @ totals) / (draws @ nums)[:, None],
                                   [.025, .975], axis=0)
        summaries.append((scores[select].mean(axis=0), lower, upper, select.sum()))
    return summaries


def render(results, output, font_file=None):
    family = "DejaVu Sans"
    if font_file:
        font_manager.fontManager.addfont(font_file)
        family = font_manager.FontProperties(fname=font_file).get_name()
    plt.rcParams.update({"font.family": family, "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, sharex=True, sharey=True, figsize=(7.6, 3.35))
    colors = ("#007A78", "#9B4585")
    conditions = ("Attend monkey", "Attend crocodile")
    rows = []
    for ax, (name, time, summaries, nsites, accuracy) in zip(axes, results):
        ax.axvspan(300, 500, color="#F1F1F1", zorder=0)
        ax.axvline(0, color="#7C7C7C", lw=.65, zorder=1)
        ax.axhline(0, color="#8F8F8F", ls=(0, (3, 3)), lw=.65, zorder=1)
        for color, condition, (mean, low, high, n) in zip(colors, conditions, summaries):
            ax.fill_between(time, low, high, color=color, alpha=.15, linewidth=0)
            ax.plot(time, mean, color=color, lw=1.6, label=condition)
            rows.extend((name, condition, tt, mm, lo, hi, n) for tt, mm, lo, hi
                        in zip(time, mean, low, high))
        ntrials = sum(s[-1] for s in summaries)
        ax.set_title(f"{name}\n{nsites} IT sites  |  {ntrials:,} held-out trials", fontsize=11, pad=8)
        ax.set(xlim=(-200, 500), xticks=[-200, 0, 200, 400, 500])
        ax.set_xlabel("Time from stimulus onset (ms)", fontsize=10)
        ax.tick_params(labelsize=9)
        ax.spines["left"].set_linewidth(.7)
        ax.spines["bottom"].set_linewidth(.7)
        ax.text(.99, .03, f"Late accuracy: {accuracy:.1%}", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=8)
    axes[0].set_ylabel("IT decoder score (log-odds)", fontsize=10)
    fig.suptitle("Comp_back100 | IT decoding of attended animal", fontsize=13, y=.98)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="lower center", ncol=2, fontsize=9)
    fig.subplots_adjust(left=.095, right=.972, bottom=.24, top=.75, wspace=.12)
    for ext in (".png", ".svg"):
        fig.savefig(output.with_suffix(ext), dpi=220, facecolor="white")
    svg_text = ["".join(el.itertext()) for el in ElementTree.parse(output.with_suffix(".svg"))
                .getroot().iter("{http://www.w3.org/2000/svg}text")]
    assert all(any(name in label for label in svg_text) for name in ("Nilson", "Figaro", *conditions))
    with output.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["animal", "condition", "time_ms", "mean_log_odds",
                         "ci_low", "ci_high", "n_trials"])
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("analysis_root", type=Path)
    p.add_argument("normalization_dir", type=Path)
    p.add_argument("output_stem", type=Path)
    p.add_argument("--font-file", type=Path)
    args = p.parse_args()
    assert not any(args.output_stem.with_suffix(ext).exists() for ext in (".png", ".svg", ".csv"))
    rng = np.random.default_rng(42)
    results = []
    for name in ("Nilson", "Figaro"):
        t, scores, monkey, quartet, nsites, accuracy = score_animal(
            name, args.analysis_root, args.normalization_dir)
        summaries = summarize(scores, monkey, quartet, rng)
        results.append((name, t, summaries, nsites, accuracy))
    render(results, args.output_stem, args.font_file)


if __name__ == "__main__":
    main()
