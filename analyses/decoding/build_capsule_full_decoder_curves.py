"""Reconstruct the full fixed capsule decoder curves, one contribution per site."""

import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat, savemat


def build(root, monkey):
    source = loadmat(root / f"capsule_latency_readouts_{monkey}.mat", simplify_cells=True,
                     variable_names=["OUT"])["OUT"]
    directory = Path(source["dataRoot"]) / source["folder"]
    with h5py.File(directory / "ObjAtt_lines_MUA_trials.mat") as f:
        meta = f["ALLMAT"][:].T
        tb = f["tb"][:].ravel()
    assert np.array_equal(tb, np.arange(-200, 500))
    time = tb.reshape(-1, 10).mean(axis=1)
    baseline = (time >= -150) & (time < 0)
    late = (time >= 300) & (time < 500)
    all_sites = np.unique(np.concatenate([m["sites"] for m in source["readouts"]])).astype(int)
    all_trials = np.unique(np.concatenate([m["trial"] for m in source["readouts"]])).astype(int)
    bad_site = np.atleast_1d(source["excludedSite"]).ravel()
    bad_day = np.atleast_1d(source["excludedDay"]).ravel()
    factors = source["itCorrection"]
    factor_day = np.atleast_1d(source["itCorrectionDay"])
    inputs = []
    for k, model in enumerate(source["readouts"]):
        trial = model["trial"].astype(int)
        sites = model["sites"].astype(int)
        label = model["classLabel"].astype(int)
        day = meta[trial-1, source["dayCol"]-1].astype(int)
        assert np.all(meta[trial-1, 8] == 1) and np.array_equal(model["stimulus"], meta[trial-1, 0])
        assert np.array_equal(np.unique(label), [-1, 1])
        _, first, q = np.unique(model["quartet"], return_index=True, return_inverse=True)
        np.testing.assert_array_equal(model["alignment"], model["alignment"][first[q]])
        n_q = len(first)
        count = np.stack([np.bincount(q[label == c], minlength=n_q) for c in (-1, 1)])
        assert np.all(count > 0)
        row_contrast = label / count[(label+1)//2, q]
        weight = model["alignment"] * (model["weight"] / model["scale"])
        if k % 3 == 2:
            dc = np.searchsorted(factor_day, day)
            np.testing.assert_array_equal(factor_day[dc], day)
            weight = weight * factors[(sites-1)[None, :], dc[:, None]]
        masked = weight.copy()
        for s, d in zip(bad_site, bad_day):
            masked[np.ix_(day == d, sites == s)] = 0
        np.testing.assert_allclose(masked, np.nan_to_num(masked), atol=0, rtol=0)
        inputs.append(dict(model=model, trial=trial, sites=sites,
                           cols=np.searchsorted(all_sites, sites), q=q, n_q=n_q,
                           contrast=row_contrast, curve_weight=masked * (row_contrast/n_q)[:, None],
                           raw_weight=weight, raw_score=np.full(len(trial), np.nan),
                           curve=np.zeros((len(sites), len(time)))))
    print(f"{monkey}: reconstructing all six readouts from {len(all_trials)} trials", flush=True)
    lo, hi = all_sites[0]-1, all_sites[-1]
    with h5py.File(directory / "ObjAtt_lines_normMUA.mat") as f:
        raw = f["normMUA"]
        for first in range(all_trials.min()-1, all_trials.max(), 64):
            stop = min(first+64, all_trials.max())
            if not np.any((all_trials > first) & (all_trials <= stop)):
                continue
            x = raw[:, first:stop, lo:hi][:, :, all_sites-lo-1]
            bins = x.reshape(len(time), 10, stop-first, len(all_sites)).mean(axis=1)
            for m in inputs:
                use = np.flatnonzero((m["trial"] > first) & (m["trial"] <= stop))
                if not len(use):
                    continue
                y = bins[:, m["trial"][use]-first-1, :][:, :, m["cols"]]
                m["curve"] += np.einsum("tsi,si->it", y, m["curve_weight"][use])
                m["raw_score"][use] = np.einsum("si,si->s", y[late].mean(axis=0), m["raw_weight"][use])
    out = {"time": time}
    for k, m in enumerate(inputs):
        model = m["model"]
        archived = np.bincount(m["q"], weights=m["contrast"]*model["late"], minlength=m["n_q"])
        reconstructed = np.bincount(m["q"], weights=m["contrast"]*m["raw_score"], minlength=m["n_q"])
        check = np.max(np.abs(archived-reconstructed))
        assert check < 1e-4, (monkey, k, check)
        curve = m["curve"]
        curve -= curve[:, baseline].mean(axis=1, keepdims=True)
        name = f"{'attention' if k < 3 else 'color'}_{source['areas'][k % 3]}"
        out[name+"_sites"] = m["sites"]
        out[name+"_curve"] = curve
        out[name+"_nq"] = m["n_q"]
        out[name+"_reconstruction_error"] = check
        print(f"{monkey} {name}: {len(curve)} sites, {m['n_q']} quartets, "
              f"late score reconstruction error {check:.2g}", flush=True)
    savemat(root / f"capsule_full_decoder_curves_{monkey}.mat", out, oned_as="column")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result_dir", type=Path)
    parser.add_argument("monkey", choices=["N", "F"])
    args = parser.parse_args()
    build(args.result_dir, args.monkey)
