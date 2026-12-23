"""Compare color and attention t50 with paired site resampling and fixed weights."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path

import numpy as np
from scipy.io import loadmat, savemat
from scipy.optimize import least_squares
from scipy.special import expit


WINDOW = {"color": (-100, 300), "attention": (80, 450)}
AREAS = ("V1", "V4", "IT")


def sigmoid_fit(t, y):
    """Same zero-baseline model, initialization and bounds as the figure fit."""
    peak = max(y.max(), 1e-4)
    if y.max() <= 0:
        return np.full(4, np.nan)
    observed = y / peak
    half = t[np.argmax(observed >= .5)]

    def residual(p):
        a, t50, tau = p
        return a * expit((t-t50)/tau) - observed

    def jacobian(p):
        a, t50, tau = p
        z = (t-t50)/tau
        s = expit(z)
        ds = -a * s * (1-s) / tau
        return np.column_stack((s, ds, z*ds))

    fit = least_squares(residual, x0=[1., half, 40.], jac=jacobian,
                        bounds=([0., t[0]-100, 5.], [3., t[-1]+100, 400.]),
                        max_nfev=200, ftol=1e-8, xtol=1e-8, gtol=1e-8)
    if not fit.success:
        return np.full(4, np.nan)
    a, t50, tau = fit.x
    r2 = 1 - np.dot(fit.fun, fit.fun) / np.sum((observed-observed.mean())**2)
    return np.array([a*peak, t50, tau, r2])


def case(args):
    root, monkey, area, n = args
    D = loadmat(root / f"capsule_full_decoder_curves_{monkey}.mat", simplify_cells=True)
    t = D["time"]
    tasks = ("color", "attention")
    sites = {task: D[f"{task}_{area}_sites"] for task in tasks}
    union = np.union1d(*sites.values())
    masks = {task: np.isin(union, sites[task]) for task in tasks}
    strata = [np.flatnonzero(masks["color"] & masks["attention"]),
              np.flatnonzero(masks["color"] & ~masks["attention"]),
              np.flatnonzero(masks["attention"] & ~masks["color"])]
    for mask in masks.values():
        assert mask.any()
    full = {}
    for task in tasks:
        full[task] = np.zeros((len(union), len(t)))
        full[task][np.searchsorted(union, sites[task])] = D[f"{task}_{area}_curve"]
    fit_mask = {task: (t >= WINDOW[task][0]) & (t <= WINDOW[task][1]) for task in tasks}
    curves = {task: full[task].sum(axis=0) for task in tasks}
    points = {task: sigmoid_fit(t[fit_mask[task]], curves[task][fit_mask[task]]) for task in tasks}
    assert all(np.isfinite(v).all() for v in points.values())
    rng = np.random.default_rng(20261201 + ord(monkey) + 10*AREAS.index(area))
    sample = np.full((n, 2), np.nan)
    for first in range(0, n, 250):
        stop = min(first+250, n)
        weight = np.zeros((stop-first, len(union)))
        for g in strata:
            if len(g):
                weight[:, g] = rng.multinomial(len(g), np.full(len(g), 1/len(g)), size=stop-first)
        for task in tasks:
            assert np.all(weight[:, masks[task]].sum(axis=1) == len(sites[task]))
        for i, task in enumerate(tasks):
            use = fit_mask[task]
            resampled = weight @ full[task][:, use]
            sample[first:stop, i] = [sigmoid_fit(t[use], v)[1] for v in resampled]
    valid = np.isfinite(sample).all(axis=1)
    assert valid.sum() >= .95*n, (monkey, area, valid.sum())
    difference = sample[valid, 1] - sample[valid, 0]
    low, high = np.percentile(difference, [2.5, 97.5])
    opposite = min(np.count_nonzero(difference <= 0), np.count_nonzero(difference >= 0))
    p = min(1., 2 * (1 + opposite) / (1 + len(difference)))
    row = dict(Monkey=monkey, Area=area, NColor=len(sites["color"]),
               NAttention=len(sites["attention"]), NShared=len(strata[0]),
               ColorT50Ms=points["color"][1], AttentionT50Ms=points["attention"][1],
               AttentionMinusColorMs=points["attention"][1]-points["color"][1],
               DiffLower95Ms=low, DiffUpper95Ms=high, TwoSidedBootstrapP=p,
               OppositeSignDraws=opposite, ValidDraws=len(difference), RequestedDraws=n,
               ColorFitR2=points["color"][3], AttentionFitR2=points["attention"][3],
               ColorOutsideFitWindow=int(np.count_nonzero(
                   (sample[valid, 0] < WINDOW["color"][0]) | (sample[valid, 0] > WINDOW["color"][1]))),
               AttentionOutsideFitWindow=int(np.count_nonzero(
                   (sample[valid, 1] < WINDOW["attention"][0]) | (sample[valid, 1] > WINDOW["attention"][1]))))
    savemat(root / f"capsule_latency_bootstrap_{monkey}_{area}.mat",
            dict(time=t, colorCurve=curves["color"], attentionCurve=curves["attention"],
                 colorFit=points["color"], attentionFit=points["attention"],
                 bootstrapT50=sample, bootstrapDifference=difference), oned_as="column")
    print(row, flush=True)
    return row


def run(root, n, workers):
    jobs = [(root, m, a, n) for m in "NF" for a in AREAS]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(case, jobs))
    with (root/"capsule_attention_color_latency_paired_sites.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_dir", type=Path)
    parser.add_argument("--draws", default=10_000, type=int)
    parser.add_argument("--workers", default=6, type=int)
    args = parser.parse_args()
    run(args.result_dir, args.draws, args.workers)
