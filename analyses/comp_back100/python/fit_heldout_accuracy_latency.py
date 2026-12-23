"""Fit the capped half-rise sigmoid to fixed, held-out IT-animal accuracy."""

import argparse
import csv
from pathlib import Path

import numpy as np
from matplotlib.ticker import PercentFormatter
from scipy.optimize import least_squares
from scipy.special import expit
from plot_heldout_it_animal import font_manager, plt


N_BOOT = 4000


def condition_counts(scores, monkey, quartet):
    correct = (scores > 0) == monkey[:, None]
    _, cluster = np.unique(quartet, return_inverse=True)
    n = len(np.unique(cluster))
    for selected in (monkey, ~monkey):
        counts = np.bincount(cluster[selected], minlength=n)
        total = np.zeros((n, scores.shape[1]))
        np.add.at(total, cluster[selected], correct[selected])
        assert (counts > 0).all()
        yield counts, total


def accuracy_bootstrap(scores, monkey, quartet, rng):
    conditions = list(condition_counts(scores, monkey, quartet))
    n = len(conditions[0][0])
    draw = rng.multinomial(n, np.full(n, 1 / n), size=N_BOOT)
    mean = np.mean([total.sum(axis=0) / counts.sum() for counts, total in conditions], axis=0)
    curves = np.mean([(draw @ total) / (draw @ counts)[:, None]
                      for counts, total in conditions], axis=0)
    return mean, curves


def fit(t, curve, warm=None, thorough=False):
    keep = (80 <= t) & (t <= 450)
    tt, yy = t[keep], curve[keep] - .5
    smooth = np.convolve(curve - .5, np.ones(5) / 5, mode="same")
    cap = np.max(smooth[keep])
    if not cap > 0:
        raise ValueError("No above-chance rise for asymptote cap")
    # Fit amplitude as a fraction of its cap and scale time parameters by 100.
    x = tt / 100
    lo = np.array([0, (tt[0] - 100) / 100, .05])
    hi = np.array([1, (tt[-1] + 100) / 100, .8])

    def residual(p):
        amp, mid, tau = p
        return amp * cap * expit((x - mid) / tau) - yy

    def jac(p):
        amp, mid, tau = p
        z = (x - mid) / tau
        s = expit(z)
        dx = -amp * cap * s * (1 - s) / tau
        return np.column_stack((cap * s, dx, dx * z))

    half_indices = np.flatnonzero(yy >= .5 * cap)
    rough = x[half_indices[0]] if len(half_indices) else np.median(x)
    starts = [[.85, rough, .4]]
    if warm is not None:
        starts.insert(0, [warm[0] / cap, warm[1] / 100, warm[2] / 100])
    if thorough:
        starts += [[.95, mid / 100, tau / 100]
                   for mid in (85, 150, 220, 320, 445) for tau in (10, 65)]
    best = None
    for p0 in starts:
        sol = least_squares(residual, np.clip(p0, lo + 1e-8, hi - 1e-8),
                            jac=jac, bounds=(lo, hi), ftol=1e-10, xtol=1e-10, gtol=1e-10)
        if sol.success and (best is None or sol.cost < best.cost):
            best = sol
    if best is None:
        raise RuntimeError("No converged sigmoid fit")
    a, mid, tau = best.x * [cap, 100, 100]
    return np.array([a, mid, tau, cap, 2 * best.cost])


def plot(analyses, out, font_file):
    font_manager.fontManager.addfont(font_file)
    family = font_manager.FontProperties(fname=font_file).get_name()
    plt.rcParams.update({"font.family": family, "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, sharex=True, sharey=True, figsize=(7.6, 3.65))
    for ax, (name, cohort, nsites, ntrials, time, accuracy, bands, p, ci) in zip(axes, analyses):
        a, t50, tau, _, _ = p
        ax.axvspan(300, 500, color="#F1F1F1", zorder=0)
        ax.axhline(.5, color="#828282", lw=.65, ls=(0, (3, 3)), zorder=1)
        ax.axvline(0, color="#919191", lw=.65, zorder=1)
        ax.fill_between(time, bands[0], bands[1], color="#145C70", alpha=.16, linewidth=0)
        ax.plot(time, accuracy, color="#145C70", lw=1.6, label="Held-out accuracy")
        x = np.linspace(80, 450, 371)
        ax.plot(x, .5 + a * expit((x - t50) / tau), color="#222222", lw=1.35,
                ls=(0, (4, 2)), label="Sigmoid fit")
        ax.plot([t50, t50], [.5, .5 + a / 2], color="#525252", lw=.9, ls=":")
        ax.plot(t50, .5 + a / 2, "o", ms=3.5, color="#222222", zorder=5)
        ax.errorbar(t50, .5 + a / 2, xerr=[[t50 - ci[0]], [ci[1] - t50]],
                    fmt="none", ecolor="#525252", elinewidth=.8, capsize=2, zorder=4)
        ax.text(.35, .91, f"t₅₀ = {t50:.0f} ms  (95% CI {ci[0]:.0f}–{ci[1]:.0f})",
                transform=ax.transAxes, ha="left", va="top", fontsize=10)
        ax.set_title(f"{name} | {cohort}\n{nsites} sites  |  {ntrials:,} held-out trials",
                     fontsize=11, pad=8)
        ax.set(xlim=(-200, 500), ylim=(.42, 1), xticks=[-200, 0, 200, 400, 500],
               yticks=[.5, .6, .7, .8, .9, 1])
        ax.set_xlabel("Time from stimulus onset (ms)", fontsize=10)
        ax.tick_params(labelsize=9)
        ax.spines["left"].set_linewidth(.7)
        ax.spines["bottom"].set_linewidth(.7)
    axes[0].yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    axes[0].set_ylabel("Balanced accuracy", fontsize=10)
    fig.suptitle("Comp_back100 | Attended-animal decoding latency", fontsize=13, y=.98)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="lower center", ncol=2, fontsize=9)
    fig.subplots_adjust(left=.105, right=.972, bottom=.22, top=.75, wspace=.15)
    for ext in (".png", ".svg"):
        fig.savefig(out.with_suffix(ext), dpi=220, facecolor="white")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache_dir", type=Path)
    parser.add_argument("output_stem", type=Path)
    parser.add_argument("--font-file", required=True, type=Path)
    args = parser.parse_args()
    out = args.output_stem
    assert not any(out.with_suffix(ext).exists() for ext in (".png", ".svg", ".csv"))
    prior = args.cache_dir / "CompBack100_IT_heldout_accuracy_and_score_difference.csv"
    with prior.open(newline="") as stream:
        previous = list(csv.DictReader(stream))
    rng = np.random.default_rng(42)
    analyses, rows = [], []
    for name, cohort in [("Nilson", "IT"), ("Figaro", "mixed IT/V4")]:
        data = np.load(args.cache_dir / f"{name}_original_heldout_bin_scores.npz")
        t, scores, monkey, quartet = (data[key] for key in ("time", "scores", "monkey", "quartet"))
        curve, boot = accuracy_bootstrap(scores, monkey, quartet, rng)
        original = np.array([[float(r[k]) for k in ("time_ms", "value", "ci_low", "ci_high")]
                             for r in previous if r["animal"] == name and r["metric"] == "balanced_accuracy"])
        bands = np.quantile(boot, [.025, .975], axis=0)
        np.testing.assert_allclose(np.column_stack((t, curve, bands.T)), original, atol=1e-10)
        p = fit(t, curve, thorough=True)
        draws = np.array([fit(t, row, warm=p) for row in boot])
        for i in np.linspace(0, len(draws) - 1, 25, dtype=int):
            check = fit(t, boot[i], warm=p, thorough=True)
            assert abs(draws[i, 4] - check[4]) < 1e-8, (name, i, draws[i], check)
        ci = np.quantile(draws[:, 1], [.025, .975])
        a, t50, tau, cap, sse = p
        at_cap = np.sum(np.isclose(draws[:, 0], draws[:, 3], atol=1e-6, rtol=0))
        at_tau = np.sum(np.isclose(draws[:, 2], 80, atol=1e-4, rtol=0))
        t_outer = np.sum((draws[:, 1] < 80) | (draws[:, 1] > 450))
        rows.append((name, cohort, t50, *ci, tau, .5 + a, .5 + cap, sse,
                     N_BOOT, at_cap, at_tau, t_outer))
        analyses.append((name, cohort, int(data["nsites"]), len(monkey), t, curve, bands, p, ci))
        print(f"{name} ({cohort}): t50={t50:.3f}, CI {ci}, tau={tau:.3f}, "
              f"plateau={.5+a:.5f}, cap={.5+cap:.5f}, "
              f"bootstrap cap hits {at_cap}, tau hits {at_tau}, fit-window excursions {t_outer}",
              flush=True)
    plot(analyses, out, args.font_file)
    with out.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["animal", "cohort", "t50_ms", "ci_low_ms", "ci_high_ms",
                         "tau_ms", "plateau", "plateau_cap", "sse", "bootstrap_n",
                         "amplitude_cap_hits", "tau_upper_bound_hits", "t50_outside_fit_window"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
