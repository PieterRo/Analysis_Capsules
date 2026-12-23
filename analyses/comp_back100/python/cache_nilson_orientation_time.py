"""10-ms native-bin, per-stimulus means for the verified Nilson IT cohort."""
import sys
from pathlib import Path
import h5py
import numpy as np
from audit_animal_pose import DATA

out = Path(sys.argv[1])
cohort = np.load(out / "N_heldout_fit_inputs.npz")
keep = cohort["site_gates"].any(axis=0)
sites = cohort["sites"][keep] - 1
raw_path = DATA / "Mr Nilson/comp_back100/ObjAtt_Shapes_comp_back100_MUA_trials.mat"
with h5py.File(raw_path, "r") as f:
    info = f["ALLMAT"][...].T
    data = f["ALLMUA"]
    t = f["tb"][...].ravel()
    assert np.array_equal(t, np.arange(-200, 500))
    totals = np.zeros((320, 70, len(sites)))
    counts = np.zeros(320, dtype=int)
    for k in np.flatnonzero(info[:, 8] == 1):
        samples = data[:, k, sites[0]:sites[-1]+1][:, sites-sites[0]]
        assert np.isfinite(samples).all()
        n = int(info[k, 0])-1
        totals[n] += samples.reshape(70, 10, len(sites)).mean(axis=1)
        counts[n] += 1
    means = totals/counts[:, None, None]
    np.testing.assert_allclose(means[cohort["pair"]].mean(axis=2)[:, :, t[::10]>=300].mean(axis=2),
                               cohort["y"][:, :, keep], rtol=2e-7, atol=1e-10)
    np.savez_compressed(out / "N_orientation_10ms_cache.npz", t=t[::10]+4.5,
                        keep=keep, mean_by_stimulus=means)
