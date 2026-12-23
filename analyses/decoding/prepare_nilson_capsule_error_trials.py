"""Match Nilson trials and cache only the responses needed for error decoding."""

import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat, savemat
from scipy.optimize import linear_sum_assignment


def load_selected(path, *fields):
    return loadmat(path, simplify_cells=True, variable_names=list(fields))


def match_trials(allmat, correct):
    errors = np.flatnonzero(allmat[:, 8] == -1) + 1
    metadata = allmat[:, [0, 9, 10]].astype(int)
    penalty = len(allmat) ** 2
    pairs = []
    for stim, day in np.unique(metadata[correct - 1][:, [0, 2]], axis=0):
        hits = (metadata[:, 0] == stim) & (metadata[:, 2] == day)
        c = correct[hits[correct - 1]]
        e = errors[hits[errors - 1]]
        if not len(e):
            continue
        different_block = metadata[e - 1, 1, None] != metadata[c - 1, 1]
        cost = np.abs(e[:, None] - c) + penalty * different_block
        er, co = linear_sum_assignment(cost)
        pairs.extend(zip(c[co], e[er]))
    c, e = np.array(sorted(pairs, key=lambda ce: ce[1])).T
    assert len(set(c)) == len(set(e)) == len(c)
    assert np.array_equal(metadata[c - 1][:, [0, 2]], metadata[e - 1][:, [0, 2]])
    assert np.all(allmat[c - 1, 8] == 1) and np.all(allmat[e - 1, 8] == -1)
    return c, e


def prepare(data_dir, cache_dir, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    cache = load_selected(cache_dir / "late_means_N.mat", "allSites", "allTrials")
    base = load_selected(cache_dir / "Fig2_capsule_decoder_accuracy_CV_N_part1.mat", "trial", "fold")
    sites, training = (cache[k].astype(int) for k in ("allSites", "allTrials"))
    correct = base["trial"].astype(int)
    with h5py.File(data_dir / "ObjAtt_lines_MUA_trials.mat") as f:
        allmat, tb = f["ALLMAT"][:].T, f["tb"][:].ravel()
    assert np.all(allmat[training - 1, 8] == 1)
    c, e = match_trials(allmat, correct)
    same_block = allmat[c - 1, 9] == allmat[e - 1, 9]
    assert len(c) == 168 and same_block.sum() == 89
    fold = base["fold"][np.searchsorted(correct, c)]
    scored = np.unique(np.r_[c, e])
    required = np.union1d(training, scored)
    assert np.array_equal(tb[(tb >= -200) & (tb < 500)], np.arange(-200, 500))
    start = np.flatnonzero(tb == -200)[0]
    end = np.flatnonzero(tb == 499)[0] + 1
    baseline = np.full((len(training), len(sites)), np.nan)
    binned = np.full((len(scored), len(sites), 35), np.nan, dtype=np.float32)
    print(f"{len(c)} pairs ({same_block.sum()} in the same block); reading response cache", flush=True)
    with h5py.File(data_dir / "ObjAtt_lines_normMUA.mat") as f:
        d = f["normMUA"]
        lo, hi = sites.min() - 1, sites.max()
        for first in range(required.min() - 1, required.max(), 64):
            stop = min(first + 64, required.max())
            train_rows = np.flatnonzero((training > first) & (training <= stop))
            score_rows = np.flatnonzero((scored > first) & (scored <= stop))
            if not len(train_rows) and not len(score_rows):
                continue
            last_time = end if len(score_rows) else start + 200
            x = d[start:last_time, first:stop, lo:hi][:, :, sites - lo - 1]
            if len(train_rows):
                baseline[train_rows] = x[:200, training[train_rows] - first - 1].mean(axis=0)
            if len(score_rows):
                binned[score_rows] = (
                    x[:, scored[score_rows] - first - 1].reshape(35, 20, len(score_rows), len(sites))
                    .mean(axis=1).transpose(1, 2, 0)
                )
    assert np.isfinite(binned).all() and np.isfinite(baseline).all()
    savemat(output_dir / "block_baseline_N.mat",
            dict(trial=training, sites=sites, baseline=baseline), oned_as="column")
    savemat(output_dir / "matched_response_N.mat", dict(
        correct=c, error=e, fold=fold, sameBlock=same_block, trial=scored,
        sites=sites, response=binned, time=np.arange(-190, 500, 20),
    ), oned_as="column")
    print("Saved baseline and matched time courses.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("data_dir", "cache_dir", "output_dir"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    prepare(args.data_dir, args.cache_dir, args.output_dir)
