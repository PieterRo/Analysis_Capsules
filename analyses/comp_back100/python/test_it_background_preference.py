"""Test repeat-averaged forest/city contrasts within identical layouts and blocks."""
import argparse
from pathlib import Path

import numpy as np
from scipy.stats import false_discovery_control

from fit_animal_orientation import load_compback, save_csv, site_gate


N_PERM = 100_000
CACHES = {
    "N": "orientation_repeat_both/N_native_IT_trial_window_cache.npz",
    "F": "figaro_orientation_repeat_cv_final/native_IT_trial_window_cache.npz",
}


def sign_test(contrast, rng):
    observed = np.abs(contrast.sum(axis=0))
    exceed = np.zeros(contrast.shape[1], dtype=int)
    for _ in range(N_PERM // 1000):
        signs = 2. * rng.integers(2, size=(1000, len(contrast))) - 1
        exceed += (np.abs(signs @ contrast) >= observed - 1e-12).sum(axis=0)
    return (exceed + 1) / (N_PERM + 1)


def analyze(root, animal, early):
    m, ms, ct, pair, sites, total = load_compback(animal)
    with np.load(root / CACHES[animal]) as f:
        info, trial = f["info"], f["mean"]
        np.testing.assert_array_equal(sites, f["sites"])
    stim = info[:, 0].astype(int) - 1
    _, block = np.unique(info[:, [10, 9] if animal == "N" else [9]],
                         axis=0, return_inverse=True)
    n = np.zeros((len(total), block.max() + 1), dtype=int)
    sums = np.zeros((*n.shape, 3, len(sites)))
    np.add.at(n, (stim, block), 1)
    np.add.at(sums, (stim, block), trial)
    np.testing.assert_array_equal(n.sum(axis=1), total)
    np.testing.assert_allclose(sums.sum(axis=1).transpose(1, 0, 2)/total[:, None],
                               m, rtol=1e-9, atol=1e-8)
    means = sums / np.maximum(n, 1)[..., None, None]
    weights = n[pair].min(axis=2)
    assert (weights.sum(axis=2) > 0).all()
    # Equal weight for the two targets; pool blocks by balanced repeat count.
    d = means[pair[:, :, 0]] - means[pair[:, :, 1]]
    d = (d * weights[..., None, None]).sum(axis=2) / weights.sum(axis=2)[..., None, None]
    rng = np.random.default_rng(20261222 + (animal == "F"))
    visual, visual_sd = site_gate(m, ms, ct, pair, .7 if animal == "N" else .5)
    rows = []
    windows = ([("early_minus_pre", d[:, :, 1] - d[:, :, 0]),
                ("early_raw", d[:, :, 1])] if early else
               [("late_minus_pre", d[:, :, 2] - d[:, :, 0]),
                ("late_raw", d[:, :, 2]), ("prestimulus", d[:, :, 0])])
    for label, per_target in windows:
        contrast = per_target.mean(axis=1)
        effect = contrast.mean(axis=0)
        p = sign_test(contrast, rng)
        q = false_discovery_control(p, method="bh")
        for i, site in enumerate(sites):
            rows.append(dict(animal=animal, site=int(site), contrast=label,
                             forest_minus_city_raw_mua=effect[i],
                             forest_minus_city_baseline_sd=effect[i]/visual_sd[i]
                             if visual_sd[i] > 0 else np.nan,
                             target_1_effect=per_target[:, 0, i].mean(),
                             target_2_effect=per_target[:, 1, i].mean(),
                             p=p[i], q=q[i], visual=int(visual[i]), n_layouts=len(pair),
                             n_trials=len(stim), matched_repeats_per_background=int(weights.sum())))
        keep = q < .05
        print(animal, label, len(pair), len(sites), len(stim), weights.sum(),
              "p<.05", (p<.05).sum(), "q<.05", keep.sum(),
              "forest", (keep & (effect>0)).sum(), "city", (keep & (effect<0)).sum(),
              "visual", (keep & visual).sum(), "of", visual.sum(),
              "agree target directions",
              (keep & ((per_target.mean(axis=0) * effect) > 0).all(axis=0)).sum(),
              flush=True)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--early", action="store_true")
    args = p.parse_args()
    save_csv(args.output, [row for a in "NF" for row in analyze(args.cache_root, a, args.early)])
