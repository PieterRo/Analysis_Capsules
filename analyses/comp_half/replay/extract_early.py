"""Extract trial-by-site early-response windows from the grid export."""
import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat


def extract(dropbox, monkey, out):
    subject = {"N": "Mr Nilson", "F": "Figaro"}[monkey]
    stem = "ObjAtt_back_grid_half_NEW1"
    d = dropbox / "data" / subject / "back_grid_half_NEW1"
    meta = loadmat(d / (stem + "_trial_metadata.mat"), variable_names=["ALLMAT", "tb"])
    trials = meta["ALLMAT"].astype(int)
    assert np.array_equal(meta["tb"].ravel(), np.arange(-200, 500))
    assert np.all(trials[:, 9] == 1) and np.all(np.diff(trials[:, 10]) >= 0)
    windows = ((-100, 0), (40, 120), (60, 150))
    with h5py.File(d / (stem + "_normMUA.mat")) as f:
        traces = f["normMUA"]
        snr = f["SNR"][:]
        assert traces.shape == (700, len(trials), 1024)
        assert snr.shape == (len(np.unique(trials[:, 10])), 1024)
        result = np.empty((len(windows), len(trials), 1024), dtype=np.float32)
        for start in range(0, len(trials), 128):
            stop = min(start + 128, len(trials))
            block = traces[100:350, start:stop, :]
            for i, (lo, hi) in enumerate(windows):
                result[i, start:stop, :] = np.mean(block[lo+100:hi+100], axis=0)
            if start == 0 or start % 1024 == 0 or stop == len(trials):
                print(monkey, stop, len(trials), flush=True)
    np.savez_compressed(out / f"grid_early_windows_{monkey}.npz", windows=windows,
                        averages=result, trial_info=trials, snr=snr)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dropbox", type=Path)
    p.add_argument("monkey", choices=["N", "F"])
    p.add_argument("out", type=Path)
    a = p.parse_args()
    extract(a.dropbox, a.monkey, a.out)
