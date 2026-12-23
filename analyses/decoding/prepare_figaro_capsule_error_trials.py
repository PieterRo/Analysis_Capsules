"""Pair Figaro capsule trials and put both data exports on the correct-trial scale."""

import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.io import savemat
from scipy.optimize import linear_sum_assignment

from prepare_nilson_capsule_error_trials import load_selected


def match_trials(correct_meta, error_meta, eligible):
    correct_key, error_key = [a[:, [0, 9]].astype(int) for a in (correct_meta, error_meta)]
    pair_rows = []
    for stimulus, day in np.unique(error_key, axis=0):
        cr = np.flatnonzero(np.all(correct_key == (stimulus, day), axis=1))
        er = np.flatnonzero(np.all(error_key == (stimulus, day), axis=1))
        cr = cr[np.isin(cr + 1, eligible)]
        if not len(cr):
            continue
        # The correct export has no acquisition-block or within-block trial IDs.
        cr_day = np.flatnonzero(correct_key[:, 1] == day)
        er_day = np.flatnonzero(error_key[:, 1] == day)
        cr_rank = (np.searchsorted(cr_day, cr) + .5) / len(cr_day)
        er_rank = (np.searchsorted(er_day, er) + .5) / len(er_day)
        i, j = linear_sum_assignment(abs(cr_rank[:, None] - er_rank))
        pair_rows.extend(zip(cr[i], er[j]))
    cr, er = np.array(sorted(pair_rows, key=lambda pair: pair[1])).T
    assert len(set(cr)) == len(set(er)) == len(cr)
    np.testing.assert_array_equal(correct_key[cr], error_key[er])
    np.testing.assert_allclose(correct_meta[cr, :8], error_meta[er, :8], atol=1e-10, rtol=0)
    return cr, er


def prepare(data_dir, cache_dir, calibration_path, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = (data_dir / "ObjAtt_lines_MUA_trials.mat",
             data_dir / "figaro_errorTrials/ObjAtt_lines_MUA_trials_errors.mat")
    norm_paths = (data_dir / "ObjAtt_lines_normMUA.mat",
                  data_dir / "figaro_errorTrials/ObjAtt_lines_normMUA_errors.mat")
    with h5py.File(paths[0]) as c, h5py.File(paths[1]) as e:
        cm, em, cb, eb = c["ALLMAT"][:].T, e["ALLMAT"][:].T, c["tb"][:].ravel(), e["tb"][:].ravel()
        err_block, err_block_trial = [e[k][:].ravel().astype(int) for k in ("errBlock", "errTrialInBlock")]
    assert len(em) == 272 and np.all(cm[:, 8] == 1) and np.all(em[:, 8] == -1)
    np.testing.assert_array_equal(cb, eb)
    np.testing.assert_array_equal(cb, np.arange(-200, 500))
    with h5py.File(norm_paths[1]) as e:
        np.testing.assert_array_equal(e["ALLMAT"][:].T, em)
        np.testing.assert_array_equal(e["tb"][:].ravel(), cb)
    C = load_selected(calibration_path, "C")["C"]
    cache = load_selected(cache_dir / "late_means_F.mat", "allSites", "allTrials", "response")
    base = load_selected(cache_dir / "Fig2_capsule_decoder_accuracy_CV_F_part1.mat", "trial", "fold")
    sites, training = (cache[k].astype(int) for k in ("allSites", "allTrials"))
    np.testing.assert_array_equal(training, np.arange(1, len(cm) + 1))
    assert np.all(np.diff(sites) > 0) and np.all(np.diff(base["trial"]) > 0)
    cr, er = match_trials(cm, em, base["trial"].astype(int))
    folds = base["fold"][np.searchsorted(base["trial"], cr + 1)].astype(int)
    days = cm[:, 9].astype(int)
    err_day = em[:, 9].astype(int)
    print(f"{len(cr)}/{len(em)} errors paired, by session {np.bincount(err_day[er])[1:].tolist()}; "
          f"{len(sites)} sites; reading correct traces", flush=True)

    read_c = np.empty((len(cm), len(sites), 35), dtype=np.float32)
    train_base = np.empty((len(cm), len(sites)), dtype=np.float64)
    j0, j1 = sites[0] - 1, sites[-1]
    with h5py.File(norm_paths[0]) as nc:
        d = nc["normMUA"]
        assert d.shape == (700, len(cm), 1024)
        for start in range(0, len(cm), 48):
            stop = min(start + 48, len(cm))
            block = d[:, start:stop, j0:j1][:, :, sites - 1 - j0]
            assert np.isfinite(block).all()
            train_base[start:stop] = block[:200].mean(axis=0)
            read_c[start:stop] = block.reshape(35, 20, stop-start, len(sites)).mean(axis=1).transpose(1, 2, 0)
            if start % 480 == 0:
                print(f"  correct {stop}/{len(cm)}", flush=True)
    np.testing.assert_allclose(read_c[:, :, 25:].mean(axis=2), cache["response"], atol=2e-6, rtol=2e-6)
    savemat(output_dir / "block_baseline_F.mat",
            dict(trial=training, sites=sites, baseline=train_base), oned_as="column")
    savemat(output_dir / "figaro_correct_binned.mat",
            dict(trial=training, sites=sites, response=read_c), oned_as="column")

    scale = C["oldScale"][sites-1]
    offset = C["baseline"][sites-1]
    assert np.isfinite(scale).all() and (scale != 0).all() and np.isfinite(offset).all()
    np.testing.assert_array_equal(C["dayIds"], [1, 2, 3])
    print("Checking the original Figaro normalization in both exports", flush=True)
    trials = np.sort(np.concatenate([np.flatnonzero(days == day)[::200] for day in (1, 2, 3)]))
    with h5py.File(paths[0]) as raw, h5py.File(norm_paths[0]) as norm:
        for i in trials:
            x = raw["ALLMUA"][:, i, j0:j1][:, sites - 1 - j0]
            y = norm["normMUA"][:, i, j0:j1][:, sites - 1 - j0]
            np.testing.assert_allclose((x-offset[:, days[i]-1]) / scale[:, days[i]-1], y,
                                       rtol=1e-7, atol=1e-8)

    read_e = np.empty((len(em), len(sites), 35), dtype=np.float32)
    audit = np.zeros((len(sites), 3))
    with h5py.File(paths[1]) as raw, h5py.File(norm_paths[1]) as norm:
        for j, site in enumerate(sites - 1):
            x = raw["ALLMUA"][:, :, site]
            y = norm["normMUA"][:, :, site]
            on_scale = (x - offset[j, err_day - 1]) / scale[j, err_day - 1]
            assert np.isfinite(on_scale).all()
            read_e[:, j] = on_scale.reshape(35, 20, len(em)).mean(axis=1).T
            for day in (1, 2, 3):
                sel = err_day == day
                audit[j, day - 1] = np.sqrt(np.mean((on_scale[:, sel] - y[:, sel]) ** 2))
    np.savetxt(output_dir / "Figaro_error_export_scale_audit.csv", np.c_[sites, audit],
               fmt=["%d", "%.9g", "%.9g", "%.9g"], delimiter=",",
               header="Site,RMSDifferenceSession1,RMSDifferenceSession2,RMSDifferenceSession3", comments="")
    print("RMS differences from supplied error normalization (median / maximum):",
          np.median(audit, axis=0), np.max(audit, axis=0), flush=True)
    # Keep trial IDs from the two input files disjoint when scoring them together.
    combined_trial = np.r_[cr+1, len(cm)+er+1]
    savemat(output_dir / "matched_response_F.mat", dict(
        correct=cr+1, error=len(cm)+er+1, errorExportRow=er+1, errorBlock=err_block[er],
        errorTrialInBlock=err_block_trial[er], fold=folds, trial=combined_trial,
        sites=sites, response=np.concatenate([read_c[cr], read_e[er]]),
        time=np.arange(-190, 500, 20), correctMeta=cm, errorMeta=em), oned_as="column")
    print("Saved fold-baseline inputs and matched correct/error responses.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("data_dir", "cache_dir", "calibration_path", "output_dir"):
        parser.add_argument(arg, type=Path)
    prepare(**vars(parser.parse_args()))
