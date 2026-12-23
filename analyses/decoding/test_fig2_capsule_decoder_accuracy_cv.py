"""Compare single-area held-out balanced accuracies by paired quartet bootstrap."""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.io import loadmat


AREAS = ("V1", "V4", "IT")
TASKS = ("Attention", "Color")


def load_predictions(root, monkey, task, area):
    part = 1 + AREAS.index(area) + 3 * TASKS.index(task)
    stem = root / f"Fig2_capsule_decoder_accuracy_CV_{monkey}_part{part}"
    whole = stem.with_suffix(".mat")
    paths = [whole] if whole.is_file() else [stem.with_name(f"{stem.name}_fold{f}.mat")
                                             for f in range(1, 6)]
    data = [loadmat(p, simplify_cells=True,
                    variable_names=["trial", "quartet", "fold", "prediction"]) for p in paths]
    ref = data[0]
    estimate = [s["prediction"][task][area] for s in data]
    counts = np.isfinite(np.stack([s["score"] for s in estimate])).sum(axis=0)
    assert np.all(counts == 1)
    for k, s in enumerate(data):
        np.testing.assert_array_equal(s["trial"], ref["trial"])
        np.testing.assert_array_equal(s["quartet"], ref["quartet"])
        np.testing.assert_array_equal(s["fold"], ref["fold"])
        np.testing.assert_array_equal(estimate[k]["label"], estimate[0]["label"])
        if len(data) > 1:
            np.testing.assert_array_equal(np.isfinite(estimate[k]["score"]), s["fold"] == k + 1)
    scores = np.nansum(np.stack([s["score"] for s in estimate]), axis=0)
    return ref["trial"], ref["quartet"], ref["fold"], estimate[0]["label"], scores


def holm(p):
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return adjusted


def run(root, resamples=100_000):
    with (root / "Fig2_capsule_decoder_accuracy_CV_NF.csv").open(newline="") as stream:
        expected = {(r["Monkey"], r["Decoder"], r["Area"]): float(r["BalancedAccuracyPct"])
                    for r in csv.DictReader(stream)}
    rng = np.random.default_rng(281126)
    compare = np.array(list(combinations(range(3), 2)))
    rows = []
    for monkey in "NF":
        for task in TASKS:
            decoders = [load_predictions(root, monkey, task, area) for area in AREAS]
            trial, quartet, fold, label, _ = decoders[0]
            for other in decoders[1:]:
                for a, b in zip(other[:4], (trial, quartet, fold, label)):
                    np.testing.assert_array_equal(a, b)
            assert len(np.unique(trial)) == len(trial) and np.all(fold > 0)
            _, q = np.unique(quartet, return_inverse=True)
            n_q = q.max() + 1
            correct = np.column_stack([(s[-1] >= 0) == (label == 1) for s in decoders])
            n = np.stack([np.bincount(q[label == k], minlength=n_q) for k in (-1, 1)], axis=1)
            h = np.array([[np.bincount(q[(label == k) & correct[:, j]], minlength=n_q)
                           for j in range(len(AREAS))] for k in (-1, 1)]).transpose(2, 0, 1)
            acc = 100 * (h.sum(axis=0) / n.sum(axis=0)[:, None]).mean(axis=0)
            np.testing.assert_allclose(acc, [expected[monkey, task, a] for a in AREAS], atol=1e-8)
            delta = acc[compare[:, 0]] - acc[compare[:, 1]]
            boot = np.empty((resamples, len(compare)))
            for start in range(0, resamples, 2000):
                stop = min(start + 2000, resamples)
                draw = rng.integers(n_q, size=(stop-start, n_q))
                ba = 100 * (h[draw].sum(axis=1) / n[draw].sum(axis=1)[:, :, None]).mean(axis=1)
                boot[start:stop] = ba[:, compare[:, 0]] - ba[:, compare[:, 1]]
            # Center the paired bootstrap differences on the null for two-sided tests.
            p_raw = (1 + (np.abs(boot-delta) >= np.abs(delta)-1e-12).sum(axis=0)) / (1 + resamples)
            p_holm = holm(p_raw)
            ci = np.percentile(boot, [2.5, 97.5], axis=0)
            for i, (a, b) in enumerate(compare):
                row = dict(Monkey=monkey, Decoder=task, Area1=AREAS[a], Area2=AREAS[b],
                           DifferencePP=delta[i], Lower95PP=ci[0, i], Upper95PP=ci[1, i],
                           P=p_raw[i], HolmP=p_holm[i], Trials=len(trial), Quartets=n_q,
                           BootstrapResamples=resamples)
                rows.append(row)
                print(monkey, task, f"{AREAS[a]}-{AREAS[b]}: {delta[i]:+.3f} pp; Holm p={p_holm[i]:.5g}")
    path = root / "Fig2_capsule_decoder_accuracy_CV_area_tests.csv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_dir", type=Path)
    run(parser.parse_args().result_dir)
