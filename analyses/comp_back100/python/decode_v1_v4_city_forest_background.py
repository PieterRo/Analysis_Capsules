"""Use only RFs on the true background for Comp_back100 city/forest decoding."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from decode_it_city_forest import SUBJECT, TIME, decode
from decode_rf_attention_noise import CHANNELS, rf_objects
from fit_animal_orientation import META, load_compback, save_csv


def build(root, animal, area, qc, *, window_only=False):
    _,_,_,pair,_,total = load_compback(animal)
    _, bg = rf_objects(animal,pair,root,qc,return_background=True)
    all_areas = area=="all"
    ranges = CHANNELS[animal] if all_areas or area=="IT" else CHANNELS[animal][:2]
    covered = np.column_stack([bg[:,a-1:b].sum(axis=1) for a,b in ranges])
    common = np.all(covered>0,axis=1)
    print(animal, "layouts with coverage in all requested areas",
          common.sum(),"of",len(common),flush=True)
    meta = ("CompBack100/metadata/comp_back100_responses_3window_raw_N.mat"
            if animal=="N" else
            "FigaroCompBack100/metadata/figaro_comp_back100_responses_3window_raw.mat")
    with h5py.File(META/meta,"r") as f:
        g = f["OUT" if animal=="N" else "CACHE"]
        source = Path("".join(chr(c) for c in g["sourceTrialFile"][...].ravel()))
        np.testing.assert_array_equal(g["sampledTimeWindows"][...].T,
                                     [[-200,0],[40,240],[300,499]])
    with (root/"orientation_repeat_both"/
          f"{SUBJECT[animal]}_repeat_fold_assignments.csv").open(newline="") as stream:
        fold_rows = list(csv.DictReader(stream))
    folds = np.array([int(r["fold"])-1 for r in fold_rows])
    trials = np.array([int(r["trial"])-1 for r in fold_rows])
    stim = np.array([int(r["stimulus"])-1 for r in fold_rows])
    np.testing.assert_array_equal(np.bincount(stim),total)
    q, foreground, background = np.indices(pair.shape).reshape(3,-1)[:,np.argsort(pair.ravel())]
    keep = common[q[stim]]
    if all_areas:
        first,last = 1,1024
        cols = np.flatnonzero(bg[common].any(axis=0))
        assert all(np.any((cols+1>=a)&(cols+1<=b)) for a,b in ranges)
    else:
        first,last = ranges[("V1","V4","IT").index(area)]
        cols = np.flatnonzero(bg[common,first-1:last].any(axis=0))+first-1
    with np.load(root/"rf_attention_noise"/f"{animal}_trial_windows.npz") as cache:
        np.testing.assert_array_equal(cache["trial"],trials)
        info,window = cache["info"],cache["mean"][keep][:,:,cols]
    np.testing.assert_array_equal(info[:,0]-1,stim)
    np.testing.assert_array_equal(info[:,7]-1,background[stim])
    _, block = np.unique(info[:,[10,9] if animal=="N" else [9]].astype(int),
                         axis=0,return_inverse=True)
    trials,stim = trials[keep],stim[keep]
    original_layout = q[stim]
    mask = bg[original_layout][:,cols]
    assert mask.any(axis=1).all() and mask.any(axis=0).all()
    early = (window[:,1]-window[:,0])*mask
    group = 2*np.searchsorted(np.flatnonzero(common),original_layout)+foreground[stim]
    coverage = [dict(animal=animal,layout=i+1,in_all_areas=int(common[i]),
                     n_V1_sites=c[0],n_V4_sites=c[1],
                     **({"n_IT_sites":c[2]} if len(c)==3 else {}))
                for i,c in enumerate(covered)]
    if window_only:
        assert np.isfinite(early).all()
        return (early,None,background[stim],group,block[keep],folds[keep],cols+1,trials),coverage
    activity = np.empty((len(trials),len(TIME),len(cols)))
    with h5py.File(source,"r") as f:
        np.testing.assert_array_equal(f["tb"][...].ravel(),np.arange(-200,500))
        all_trials = f["ALLMAT"][...].T
        np.testing.assert_array_equal(all_trials[trials],info[keep])
        wave = f["ALLMUA"]
        for i,k in enumerate(trials):
            nearest = wave[:,k,first-1:last][:,cols-first+1]
            bins = nearest.reshape(len(TIME),20,len(cols)).mean(axis=1)
            if i%50==0:
                np.testing.assert_allclose(nearest[240:441].mean(axis=0),window[i,1],
                                           rtol=1e-8,atol=1e-8)
                np.testing.assert_allclose(nearest[:201].mean(axis=0),window[i,0],
                                           rtol=1e-8,atol=1e-8)
                np.testing.assert_allclose(bins[25:].mean(axis=0),window[i,2],
                                           rtol=1e-8,atol=1e-8)
            activity[i] = (bins-window[i,0])*mask[i]
            if (i+1)%500==0:
                print(animal,area,"read",i+1,"trials",flush=True)
    assert np.isfinite(early).all() and np.isfinite(activity).all()
    # Each layout contributes a common mask to both background classes.
    np.testing.assert_array_equal(np.any(mask,axis=0),True)
    np.testing.assert_allclose(np.max(np.abs(early[~mask])),0)
    if len(ranges)==2:
        for row in coverage:
            row["in_both_areas"] = row.pop("in_all_areas")
    return (early,activity,background[stim],group,block[keep],folds[keep],cols+1,trials),coverage


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("animal",choices=("N","F"))
    p.add_argument("area",choices=("V1","V4","IT","all"))
    p.add_argument("--window-only",action="store_true")
    args = p.parse_args()
    data,coverage = build(args.cache_root,args.animal,args.area,args.qc,
                          window_only=args.window_only)
    tag = f"{args.animal}_{args.area}"
    outcome = decode(args.cache_root,args.animal,data=data,warm_start=True,
                     sparse_fit=args.area=="all",tag=tag)
    for rows,key in zip(outcome,("timecourses","models","weights","early_predictions")):
        save_csv(args.output/f"{tag}_{key}.csv",[dict(area=args.area,**r) for r in rows])
    if args.area in ("V1","all"):
        save_csv(args.output/f"{args.animal}_background_RF_coverage.csv",coverage)
