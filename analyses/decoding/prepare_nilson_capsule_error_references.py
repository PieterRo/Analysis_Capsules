"""Cache opposite-condition reference trials from each pooled decoder's training set."""

import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.io import savemat

from prepare_nilson_capsule_error_trials import load_selected


def stimulus_design(model, stim):
    p = model["preprocessing"][0]
    i = np.searchsorted(p["stimulus"], stim)
    assert np.array_equal(p["stimulus"][i], stim)
    return p["stimulusQuartet"][i], p["stimulusClass"][i]


def prepare(data_dir, result_dir):
    with h5py.File(data_dir / "ObjAtt_lines_MUA_trials.mat") as f:
        allmat, tb = f["ALLMAT"][:].T, f["tb"][:].ravel()
    m = load_selected(result_dir / "matched_response_N.mat", "correct", "error", "fold", "sites",
                      "trial", "response", "time")
    correct, error, folds, sites = (m[k].astype(int) for k in ("correct", "error", "fold", "sites"))
    assert np.array_equal(allmat[correct-1][:, [0, 10]], allmat[error-1][:, [0, 10]])
    refs = {task: np.empty(len(correct), dtype=object) for task in ("attention", "color")}
    for f in range(1, 6):
        models = {task: load_selected(result_dir / f"Capsule_pooled_N_{task}_fold{f}.mat", "OUT")["OUT"]
                  for task in refs}
        for task, model in models.items():
            other_task = "color" if task == "attention" else "attention"
            training = model["trainingTrial"].astype(int)
            cal = allmat[training-1]
            assert np.all(cal[:, 8] == 1)
            assert not np.isin(correct[folds == f], training).any()
            stim = cal[:, 0].astype(int)
            q, label = stimulus_design(model, stim)
            other_q, control_label = stimulus_design(models[other_task], stim)
            assert np.array_equal(q, other_q)
            for i in np.flatnonzero(folds == f):
                s, day = int(allmat[correct[i]-1, 0]), allmat[correct[i]-1, 10]
                matched_q, matched_label = stimulus_design(model, s)
                _, fixed_label = stimulus_design(models[other_task], s)
                use = (q == matched_q) & (label == -matched_label) & (cal[:, 10] == day)
                use &= control_label == fixed_label
                refs[task][i] = training[use]

    n = {task: np.array([len(rows) for rows in ref]) for task, ref in refs.items()}
    assert (n["attention"] > 0).sum() == 153 and (n["color"] > 0).sum() == 161
    keep = (n["attention"] > 0) & (n["color"] > 0)
    pooled = np.unique(np.concatenate([rows for ref in refs.values() for rows in ref[keep]]))
    cached = m["trial"].astype(int)
    missing = np.setdiff1d(pooled, cached)
    binned = np.full((len(pooled), len(sites), len(m["time"])), np.nan, dtype=np.float32)
    found = np.isin(pooled, cached)
    binned[found] = m["response"][np.searchsorted(cached, pooled[found])]
    print(f"{keep.sum()}/{len(keep)} pairs support both controls; "
          f"reading {len(missing)} new reference trials ({len(pooled)} unique)", flush=True)

    assert np.array_equal(tb[(tb >= -200) & (tb < 500)], np.arange(-200, 500))
    start = np.flatnonzero(tb == -200)[0]
    with h5py.File(data_dir / "ObjAtt_lines_normMUA.mat") as f:
        d = f["normMUA"]
        lo, hi = sites.min() - 1, sites.max()
        for first in range(missing.min() - 1, missing.max(), 64):
            stop = min(first + 64, missing.max())
            trial = missing[(missing > first) & (missing <= stop)]
            if not len(trial):
                continue
            x = d[start:start+700, first:stop, lo:hi][:, :, sites-lo-1]
            binned[np.searchsorted(pooled, trial)] = (
                x[:, trial-first-1].reshape(35, 20, len(trial), len(sites))
                .mean(axis=1).transpose(1, 2, 0)
            )
    assert np.isfinite(binned).all()
    savemat(result_dir / "opposite_reference_response_N.mat", dict(
        pairIndex=np.flatnonzero(keep)+1, attentionRefs=refs["attention"][keep, None],
        colorRefs=refs["color"][keep, None], trial=pooled, response=binned, sites=sites,
        time=m["time"],
    ), oned_as="column")
    print("Saved correct training references.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path)
    parser.add_argument("result_dir", type=Path)
    args = parser.parse_args()
    prepare(args.data_dir, args.result_dir)
