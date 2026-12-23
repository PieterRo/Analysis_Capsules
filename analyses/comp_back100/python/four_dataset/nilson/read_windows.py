from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.io import loadmat


DATA = Path.home() / "Library/CloudStorage/Dropbox/Pieter/data/Mr Nilson"
SETS = ("comp_back100", "comp_half", "back_grid4", "back_grid_half_NEW1")
HALF = {"comp_half", "back_grid_half_NEW1"}
WINDOWS = ((-200, 0), (40, 240), (300, 500))


def trial_table(name):
    root = DATA / name
    meta = root / f"ObjAtt_{name}_trial_metadata.mat"
    if meta.exists():
        m = loadmat(meta, variable_names=["ALLMAT", "tb"])
        return m["ALLMAT"], m["tb"].ravel()
    with h5py.File(root / f"ObjAtt_Shapes_{name}_MUA_trials.mat") as f:
        # Older Nilson files have a separate block column before recording day.
        return np.delete(f["ALLMAT"][:].T, -2, axis=1), f["tb"][:].ravel()


def read_windows(name):
    root = DATA / name
    trials, tb = trial_table(name)
    assert np.array_equal(tb, np.arange(-200, 500))
    ok = trials[:, -2] == 1
    if name in HALF:
        assert set(trials[:, 8]) == {0, 1}
        ok &= trials[:, 8] == 0
    assert np.all(np.diff(trials[:, -1]) >= 0)
    original_rows = np.flatnonzero(ok)
    result = np.empty((len(original_rows), 1024, len(WINDOWS)), "float32")
    windows = [slice(a + 200, b + 200) for a, b in WINDOWS]
    prefix = "ObjAtt_Shapes_" if name.startswith("comp_") else "ObjAtt_"
    with h5py.File(root / f"{prefix}{name}_normMUA.mat") as f:
        d = f["normMUA"]
        snr = f["SNR"][:]
        assert d.shape == (700, len(trials), 1024)
        assert snr.shape == (len(np.unique(trials[:, -1])), 1024)
        for i in range(0, len(original_rows), 32):
            ids = original_rows[i:i + 32]
            start, end = ids[0], ids[-1] + 1
            slab = d[:, start:end, :]
            local = ids - start
            for k, w in enumerate(windows):
                result[i:i + len(ids), :, k] = slab[w].mean(axis=0)[local]
            if i % 1024 == 0:
                print(name, i, "/", len(original_rows), flush=True)
    np.savez(Path(sys.argv[1]) / (name + "_windows.npz"),
             trials=trials[ok], means=result, snr=snr, original_rows=original_rows)
    print(name, "complete", len(original_rows), "of", len(trials), flush=True)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(read_windows, SETS))
