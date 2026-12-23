"""Cache grid trial means on the original MUA scale without copying raw files."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat


def affine_by_day(raw, norm, days):
    a = np.full((len(days), 1024), np.nan)
    b = a.copy()
    checked = []
    for day, trials in enumerate(days):
        take = trials[np.linspace(0, len(trials)-1, min(len(trials), 12), dtype=int)]
        assert len(take) >= 8
        x = norm[17:690:23, take, :]
        y = raw[17:690:23, take, :]
        x, y = [z.reshape(-1, 1024) for z in (x, y)]
        train = np.arange(len(x)) % 3 != 0
        test = ~train
        with np.errstate(divide="ignore", invalid="ignore"):
            xc = x[train] - x[train].mean(axis=0)
            yc = y[train] - y[train].mean(axis=0)
            mult = (xc*yc).sum(axis=0)/(xc*xc).sum(axis=0)
            add = y[train].mean(axis=0) - mult*x[train].mean(axis=0)
            yhat = x[test]*mult + add
            rel = np.max(np.abs(yhat-y[test]), axis=0)/np.ptp(y, axis=0)
        valid = np.isfinite(mult) & np.isfinite(rel) & (rel < 1e-8)
        a[day, valid], b[day, valid] = mult[valid], add[valid]
        checked.append({
            "n_trials_sampled": len(take), "n_affine_site_scalings": int(valid.sum()),
            "n_negative_affine_multipliers": int(np.count_nonzero(mult[valid] < 0)),
            "max_relative_error_on_unused_probe_samples": float(rel[valid].max(initial=0)),
        })
    return a, b, checked


def main(dropbox, server, out, monkey):
    subject = {"N": "Mr Nilson", "F": "Figaro"}[monkey]
    stem = "ObjAtt_back_grid_half_NEW1"
    local = dropbox / "data" / subject / "back_grid_half_NEW1"
    meta = loadmat(local / (stem + "_trial_metadata.mat"), variable_names=["ALLMAT", "tb"])
    trials = meta["ALLMAT"]
    tb = meta["tb"].ravel()
    assert np.array_equal(tb, np.arange(-200, 500)) and np.all(trials[:, 9] == 1)
    ids, day = np.unique(trials[:, 10], return_inverse=True)
    days = [np.flatnonzero(day == i) for i in range(len(ids))]
    rawfile = server / ("monkey" + monkey) / (stem + "_MUA_trials.mat")
    target = out / f"GridHalf_raw_moments_{monkey}.h5"
    temp = target.with_suffix(".partial")
    assert not target.exists() and not temp.exists()
    fallback = np.zeros(1024, dtype=int)
    windows = (tb <= 0, (tb >= 40) & (tb <= 240), tb >= 300)
    with h5py.File(rawfile) as rf, h5py.File(local / (stem + "_normMUA.mat")) as nf:
        raw, norm = rf["ALLMUA"], nf["normMUA"]
        assert raw.shape == norm.shape == (700, len(trials), 1024)
        assert np.array_equal(rf["ALLMAT"][:].T, trials)
        assert np.array_equal(rf["tb"][:].ravel(), tb)
        a, b, checked = affine_by_day(raw, norm, days)
        print(monkey, "verified affine probes:", checked, flush=True)
        with h5py.File(temp, "x") as f:
            bins = f.create_dataset("bins", (70, len(trials), 1024), "f4", chunks=(70,32,16))
            moments = f.create_dataset("windows", (4, len(trials), 1024), "f8")
            for start in range(0, len(trials), 64):
                stop = min(start + 64, len(trials))
                d = day[start:stop]
                block = norm[:, start:stop, :]
                block *= a[d][None, :, :]
                block += b[d][None, :, :]
                bad = np.flatnonzero(np.any(~np.isfinite(block), axis=(0, 1)))
                if len(bad):
                    # Check failures on the original file, never infer missing traces.
                    block[:, :, bad] = raw[:, start:stop, bad]
                    fallback[bad] += stop-start
                with np.errstate(invalid="ignore"):
                    bins[:, start:stop, :] = np.nanmean(
                        block.reshape(70, 10, stop-start, 1024), axis=1)
                    for j, mask in enumerate(windows):
                        moments[j, start:stop, :] = np.nanmean(block[mask], axis=0)
                    moments[3, start:stop, :] = np.nanmean(block[windows[0]]**2, axis=0)
                if start == 0 or start % 640 == 0 or stop == len(trials):
                    print(monkey, stop, "/", len(trials), flush=True)
    temp.rename(target)
    with (out / f"GridHalf_raw_scale_QC_{monkey}.json").open("x") as f:
        json.dump({"monkey": monkey, "probes_by_day": checked, "raw_source": str(rawfile),
                   "n_trials": len(trials), "n_fallback_site_trials": int(fallback.sum()),
                   "n_fallback_sites": int(np.count_nonzero(fallback)),
                   "trial_metadata_exact": True}, f, indent=2)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dropbox", type=Path)
    p.add_argument("server", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("monkey", choices=("N", "F"))
    cfg = p.parse_args()
    main(cfg.dropbox, cfg.server, cfg.out, cfg.monkey)
