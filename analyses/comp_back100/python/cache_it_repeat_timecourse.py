"""Use the verified repeat splits to aggregate 20-ms raw MUA windows."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from fit_animal_orientation import META


def build(animal, fold_file, late_trial_cache, output):
    p = META/("CompBack100/metadata/comp_back100_responses_3window_raw_N.mat"
              if animal=="N" else "FigaroCompBack100/metadata/figaro_comp_back100_responses_3window_raw.mat")
    with h5py.File(p,"r") as f:
        g=f["OUT" if animal=="N" else "CACHE"]
        source=Path("".join(chr(c) for c in g["sourceTrialFile"][...].ravel()))
    with fold_file.open(newline="") as stream:
        assignments=list(csv.DictReader(stream))
    trials=np.array([int(r["trial"])-1 for r in assignments])
    fold=np.array([int(r["fold"])-1 for r in assignments])
    stimulus=np.array([int(r["stimulus"])-1 for r in assignments])
    with np.load(late_trial_cache) as cache:
        late=cache["mean"][:,2]
        sites=cache["sites"]
        np.testing.assert_array_equal(cache["info"][:,0]-1,stimulus)
        if "trial" in cache:
            np.testing.assert_array_equal(cache["trial"]-1,trials)
    n_stim=int(stimulus.max())+1
    counts=np.zeros((5,n_stim),dtype=int)
    np.add.at(counts,(fold,stimulus),1)
    assert set(counts.ravel())==({1,2} if animal=="N" else {4,5})
    sums=np.zeros((5,n_stim,35,len(sites)))
    squares=np.zeros_like(sums)
    with h5py.File(source,"r") as raw:
        time=raw["tb"][...].ravel()
        np.testing.assert_array_equal(time,np.arange(-200,500))
        meta=raw["ALLMAT"][...].T
        np.testing.assert_array_equal(trials,np.flatnonzero(meta[:,8]==1))
        np.testing.assert_array_equal(meta[trials,0]-1,stimulus)
        wave=raw["ALLMUA"]
        assert np.array_equal(sites,np.arange(sites[0],sites[-1]+1))
        for i,k in enumerate(trials):
            x=wave[:,k,sites[0]-1:sites[-1]].reshape(35,20,len(sites)).mean(axis=1)
            np.testing.assert_allclose(x[25:].mean(axis=0),late[i],atol=1e-8,rtol=1e-9)
            sums[fold[i],stimulus[i]]+=x
            squares[fold[i],stimulus[i]]+=x**2
            if (i+1)%500==0:
                print(animal,i+1,"/",len(trials),"trials",flush=True)
    assert np.isfinite(sums).all() and np.isfinite(squares).all()
    np.savez_compressed(output,time=time[::20]+9.5,counts=counts,sums=sums,
                        sum_squares=squares,sites=sites)
    print(animal,"all trial-wise late means exactly reproduced",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("animal",choices=("N","F"))
    p.add_argument("fold_assignments",type=Path)
    p.add_argument("late_trial_cache",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    assert not args.output.exists()
    build(args.animal,args.fold_assignments,args.late_trial_cache,args.output)


if __name__=="__main__":
    main()
