"""Rebuild only missing verified input caches for the orientation omnibus."""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np
from audit_animal_pose import DATA
from fit_grid_orientation import load_grid


def figaro(source, out):
    with np.load(source / "F_heldout_fit_inputs.npz") as cohort:
        keep = cohort["site_gates"].any(axis=0)
        sites = cohort["sites"][keep] - 1
        y, pair = cohort["y"][:, :, keep], cohort["pair"]
    raw = DATA / "Figaro/comp_back100/ObjAtt_comp_back100_MUA_trials.mat"
    with h5py.File(raw, "r") as f:
        info, t = f["ALLMAT"][...].T, f["tb"][...].ravel()
        data = f["ALLMUA"]
        np.testing.assert_array_equal(t, np.arange(-200, 500))
        totals = np.zeros((120, 70, len(sites)))
        counts = np.zeros(120, dtype=int)
        for i in np.flatnonzero(info[:, 8] == 1):
            samples = data[:, i, sites[0]:sites[-1]+1][:, sites-sites[0]]
            assert np.isfinite(samples).all()
            n = int(info[i, 0])-1
            totals[n] += samples.reshape(70, 10, len(sites)).mean(axis=1)
            counts[n] += 1
    means = totals/counts[:, None, None]
    np.testing.assert_allclose(means[pair].mean(axis=2)[:, :, t[::10]>=300].mean(axis=2),
                               y, rtol=2e-7, atol=1e-10)
    np.savez_compressed(out / "F_orientation_10ms_cache.npz", t=t[::10]+4.5,
                        keep=keep, mean_by_stimulus=means)
    print("Figaro 10-ms bin means match saved 300–499 ms input.", flush=True)


def grid(source, out, geometry):
    with geometry.open() as stream:
        geom = list(csv.DictReader(stream))
    for animal in "NF":
        rows, pair, sites, m, ms, ct, counts = load_grid(animal, geom)
        with (source / f"{animal}_grid_placements.csv").open() as stream:
            baseline = list(csv.DictReader(stream))
        assert rows == baseline
        np.savez_compressed(out / f"{animal}_grid_late_cache.npz",
                            pair=pair, sites=sites, m=m, ms=ms, ct=ct)
        print(animal, "grid placements match earlier audit.", flush=True)


if __name__ == "__main__":
    mode, source, out, *geometry = sys.argv[1:]
    if mode == "figaro":
        figaro(Path(source), Path(out))
    else:
        grid(Path(source), Path(out), Path(geometry[0]))
