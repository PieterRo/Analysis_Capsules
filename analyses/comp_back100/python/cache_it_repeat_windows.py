"""Cache native-IT trial windows and verify the original layout means."""
import sys
from pathlib import Path

import h5py
import numpy as np

from fit_animal_orientation import META, load_compback


def main(animal,out):
    p = META/("CompBack100/metadata/comp_back100_responses_3window_raw_N.mat"
              if animal=="N" else "FigaroCompBack100/metadata/figaro_comp_back100_responses_3window_raw.mat")
    with h5py.File(p,"r") as f:
        g=f["OUT" if animal=="N" else "CACHE"]
        path=Path("".join(chr(c) for c in g["sourceTrialFile"][...].ravel()))
        windows=g["sampledTimeWindows"][...].T
    expected,expected_sq,counts,_,sites,_=load_compback(animal)
    with h5py.File(path,"r") as f:
        info=f["ALLMAT"][...].T
        tb=f["tb"][...].ravel()
        raw=f["ALLMUA"]
        np.testing.assert_array_equal(tb,np.arange(-200,500))
        keep=np.flatnonzero(info[:,8]==1)
        assert len(keep)==(1920 if animal=="N" else 2880)
        ids=[np.searchsorted(tb,[a,b]) for a,b in windows]
        m=np.empty((len(keep),len(windows),len(sites)))
        ms=np.empty_like(m)
        sl=slice(sites[0]-1,sites[-1])
        assert np.array_equal(sites,np.arange(769,1025) if animal=="N" else np.arange(513,833))
        for i,k in enumerate(keep):
            values=raw[:,k,sl]
            for j,(a,b) in enumerate(ids):
                samples=values[a:b+1]
                m[i,j]=samples.mean(axis=0)
                ms[i,j]=(samples**2).mean(axis=0)
            if (i+1)%1000==0:
                print(i+1,"/",len(keep),flush=True)
    assert np.isfinite(m).all() and np.isfinite(ms).all()
    stim=info[keep,0].astype(int)-1
    n_stim=expected.shape[1]
    nm=np.bincount(stim,minlength=n_stim)
    np.testing.assert_array_equal(counts,np.broadcast_to(nm[None,:,None],counts.shape))
    for arr,want in [(m,expected),(ms,expected_sq)]:
        agg=np.zeros((n_stim,len(windows),len(sites)))
        np.add.at(agg,stim,arr)
        np.testing.assert_allclose((agg/nm[:,None,None]).transpose(1,0,2),want,rtol=1e-10,atol=1e-9)
    np.savez_compressed(out,mean=m,square_mean=ms,info=info[keep],sites=sites,trial=keep+1)
    print(f"{animal}: all {len(keep):,} trial means and second moments reproduce the original window cache.",
          flush=True)


if __name__=="__main__":
    main(sys.argv[1],Path(sys.argv[2]))
