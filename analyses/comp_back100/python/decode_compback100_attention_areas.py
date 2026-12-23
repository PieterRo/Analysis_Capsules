"""Fit the component area readouts of the Comp_back100 hybrid attention decoder."""
import argparse
import csv
from pathlib import Path

import numpy as np

from decode_pooled_attention_hybrid import (
    AREAS, CHANNELS, CS, OBJECTS, path_fit, prepare, repeat_inner, repeat_outer, response,
    rf_objects, save_csv,
)


def area_ids(animal,idx):
    return [((idx+1)>=lo)&((idx+1)<=hi) for lo,hi in CHANNELS[animal]]


def run(root,output,animal,qc_file):
    raw,pre_sq,pair,q,y,group,block,stim,trial = response(root,root/"rf_attention_noise",animal)
    signs = rf_objects(animal,pair,root,qc_file)
    lo,hi = CHANNELS[animal][2]
    signs[:,lo-1:hi] = 1
    with qc_file.open(newline="") as stream:
        qc = [int(r["SiteGlobal"])-1 for r in csv.DictReader(stream) if r["Monkey"]==animal]
    fold = repeat_outer(root,animal,stim,trial)
    scores = np.full((len(y),3),np.nan)
    params,coeff = [],[]
    args = (animal,raw,pre_sq,signs,q,y)
    for k in range(5):
        test = fold==k
        train = ~test
        inner = repeat_inner(stim,group,train,3,np.random.default_rng(831+k))
        loss = np.zeros((3,len(CS)))
        for j in range(3):
            val = inner==j
            fit_rows = train & ~val
            x,ids,_,_ = prepare(*args,fit_rows,qc)
            for a,use in enumerate(area_ids(animal,ids)):
                local = x[:,use]
                for h,beta in enumerate(path_fit(local[fit_rows],y[fit_rows],CS)):
                    loss[a,h] += np.logaddexp(0,(1-2*y[val])*(local[val]@beta)).sum()
        x,ids,centre,scale = prepare(*args,train,qc)
        used = []
        for a,use in enumerate(area_ids(animal,ids)):
            local = x[:,use]
            c = CS[np.argmin(loss[a])]
            (b,) = path_fit(local[train],y[train],[c])
            scores[test,a] = local[test]@b
            effective = signs[q[test]][:,ids[use]]*(b/scale[use])
            np.testing.assert_allclose(scores[test,a],
                ((raw[test,2,:][:,ids[use]]-centre[q[test]][:,use])*effective).sum(axis=1),
                atol=1e-10,rtol=1e-9)
            params.append(dict(animal=animal,area=AREAS[a],fold=k+1,C=c,n_sites=use.sum(),
                               n_active=np.count_nonzero(b),n_train=train.sum(),n_test=test.sum()))
            coeff.extend(dict(animal=animal,area=AREAS[a],fold=k+1,site=i+1,beta=bb,scale=sd)
                         for i,bb,sd in zip(ids[use],b,scale[use]))
            used.append((AREAS[a],c,int(np.count_nonzero(b))))
        print(animal,"fold",k+1,used,flush=True)
    assert np.isfinite(scores).all()
    rows = [dict(animal=animal,trial=t+1,stimulus=s+1,layout=g+1,block=b+1,
                 fold=f+1,target=OBJECTS[v],V1=r[0],V4=r[1],IT=r[2])
            for t,s,g,b,f,v,r in zip(trial,stim,q,block,fold,y,scores)]
    for suffix,data in (("scores",rows),("parameters",params),("weights",coeff)):
        save_csv(output/f"{animal}_area_attention_{suffix}.csv",data)
    print(animal,"late balanced accuracy:",
          np.mean([((scores[y==c]>0)==c).mean(axis=0) for c in (0,1)],axis=0),flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("animal",choices=("N","F"))
    args = p.parse_args()
    run(args.cache_root,args.output,args.animal,args.qc)
