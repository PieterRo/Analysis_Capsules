from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.io import loadmat


ROOT = Path(os.environ.get("PAOLO_DATA_ROOT",
                           Path.home() / "Library/CloudStorage/Dropbox/Pieter/data"))
CACHE = Path(os.environ.get("SAMEOBJ_CITY_CACHE",
                            Path(__file__).resolve().parents[3] / "tmp/sameobj_city"))
SETS = ("comp_back100","comp_half","back_grid4","back_grid_half_NEW1")
HALF = {"comp_half","back_grid_half_NEW1"}
WINDOWS = ((-100,0),(40,100),(200,500))


def paths(m,ds):
    p = ROOT/("Mr Nilson" if m=="N" else "Figaro")/ds
    stem = "ObjAtt_"+("Shapes_" if m=="N" and ds.startswith("comp_") else "")+ds
    return p/f"{stem}_MUA_trials.mat",p/f"{stem}_normMUA.mat",p/f"{stem}_trial_metadata.mat"


def trial_info(m,ds):
    raw,_,meta = paths(m,ds)
    if meta.exists():
        d = loadmat(meta,variable_names=["tb","ALLMAT"])
        trials,tb = d["ALLMAT"],d["tb"].ravel()
    else:
        with h5py.File(raw) as f:
            trials,tb = f["ALLMAT"][:].T,f["tb"][:].ravel()
        if m=="N":
            trials = np.delete(trials,-2,axis=1)
    assert np.array_equal(tb,np.arange(-200,500))
    return trials


def selected(ds,trials):
    keep = trials[:,-2]==1
    if ds in HALF:
        keep &= trials[:,8]==0
    if ds.startswith("comp_"):
        keep &= trials[:,7]==2
    return np.flatnonzero(keep)


def read(job):
    m,ds = job
    CACHE.mkdir(parents=True,exist_ok=True)
    out = CACHE/f"city_{m}_{ds}.npz"
    if out.exists():
        return
    trials = trial_info(m,ds)
    j = selected(ds,trials)
    data = np.empty((len(j),1024,3),dtype=np.float32)
    _,norm,_ = paths(m,ds)
    with h5py.File(norm) as f:
        a = f["normMUA"]
        snr = f["SNR"][:]
        assert a.shape==(700,len(trials),1024)
        assert snr.shape==(len(np.unique(trials[:,-1])),1024)
        for i in range(0,len(j),32):
            ids = j[i:i+32]
            start,end = ids[0],ids[-1]+1
            slab = a[100:,start:end,:]
            for k,(lo,hi) in enumerate(WINDOWS):
                data[i:i+len(ids),:,k] = slab[lo+100:hi+100].mean(axis=0)[ids-start]
            if i%1024==0:
                print(m,ds,i,"/",len(j),flush=True)
    np.savez(out,trials=trials[j],indices=j,response=data,snr=np.min(snr,axis=0))
    print(m,ds,"complete",len(j),flush=True)


if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=6) as pool:
        list(pool.map(read,[(m,s) for s in SETS for m in "NF"]))
