"""Replay the area-average pRF fits to export paired target/distractor scores."""
import argparse
import csv
from pathlib import Path

import numpy as np

from fit_animal_orientation import design, make_folds, save_csv, site_gate
from fit_compback100_prf import MODELS, fit_error, responses, weights


METRICS = ("target","distractor","target-minus-distractor","joint","target_only","distractor_only")


def replay(animal, rows, selected, args):
    time,y,var,sites,pair,gate_data,trials=responses(animal,args)
    _,_,placement=design(rows)
    fold=make_folds(placement,5123)
    with np.load(args.prf_folder/f"{animal}_gaussian_visible_library.npz") as lib:
        mass,areas,coords=(lib[k] for k in ("mass","areas","templates"))
    location={tuple(t):i for i,t in enumerate(coords)}
    fields={(int(r["fold"])-1,int(r["site"])):
            location[tuple(float(r[k]) for k in ("x_pixels","y_pixels","sigma_pixels"))]
            for r in selected}
    pos=(mass.astype(float)*1e6/areas[...,None]).reshape(-1,2,len(coords))
    condition_fold=np.repeat(fold,2)
    z=np.c_[np.ones(len(y)),(np.arange(len(y))%2==1)]
    error=np.zeros((len(sites),4,len(time)+1))
    used=np.zeros(len(sites),dtype=bool)
    for k in range(5):
        gate,_=site_gate(*gate_data,pair[fold!=k],.7 if animal=="N" else .5)
        used|=gate
        train,test=condition_fold!=k,condition_fold==k
        w=weights(var,train)
        for i in np.flatnonzero(gate):
            col=fields[k,int(sites[i])]
            spatial=pos[:,:,col]/pos[train,:,col].max(axis=0)
            x=np.c_[z,spatial]
            for j,cols in enumerate(MODELS):
                error[i,j]+=fit_error(y[:,:,i],w[:,:,i],x[:,cols],train,test)
    e=error[used]
    target=(e[:,2]-e[:,3])/e[:,0]
    distractor=(e[:,1]-e[:,3])/e[:,0]
    target_only=1-e[:,1]/e[:,0]
    distractor_only=1-e[:,2]/e[:,0]
    np.testing.assert_allclose(target-distractor,target_only-distractor_only,atol=1e-10)
    result=np.stack((target,distractor,target-distractor,1-e[:,3]/e[:,0],
                     target_only,distractor_only),axis=2)
    return time,result,sites[used],len(pair),trials


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("prf_folder",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("time_cache_dir",type=Path)
    p.add_argument("nilson_trial_cache",type=Path)
    p.add_argument("figaro_trial_cache",type=Path)
    args=p.parse_args()
    def read(path):
        with path.open(newline="") as stream:
            return list(csv.DictReader(stream))
    g=read(args.geometry)
    f=[r for r in read(args.prf_folder/"CompBack100_IT_pRF_selected_fields.csv")
       if r["method"]=="mask_average"]
    original={(r["animal"],r["time_ms"],r["metric"]):float(r["value"])
              for r in read(args.prf_folder/"CompBack100_IT_pRF_scores.csv")
              if r["method"]=="mask_average"}
    rows=[]; per_site=[]
    rng=np.random.default_rng(23102)
    for animal in "NF":
        time,scores,sites,nq,trials=replay(animal,[r for r in g if r["monkey"]==animal],
                                         [r for r in f if r["animal"]==animal],args)
        assert len(sites)==(137 if animal=="N" else 207)
        draw=rng.integers(len(sites),size=(5000,len(sites)))
        for j,t in enumerate(["",*time]):
            med=np.median(scores[:,j],axis=0)
            boot=np.median(scores[:,j][draw],axis=1)
            s=np.std(boot,axis=0,ddof=1)
            lo,hi=np.quantile(boot,[.025,.975],axis=0)
            for i,key in enumerate(METRICS):
                if key in METRICS[:4]:
                    np.testing.assert_allclose(med[i],original[animal,str(t),key],rtol=0,atol=1e-10)
                rows.append(dict(animal=animal,time_ms=t,metric=key,value=med[i],bootstrap_sd=s[i],
                                 ci_low=lo[i],ci_high=hi[i],n_sites=len(sites),n_layouts=nq,n_trials=trials))
        for j,site in enumerate(sites):
            per_site.append(dict(animal=animal,site=int(site),**dict(zip(METRICS,scores[j,0]))))
        print(animal,len(sites),"sites; all 144 original mask-average estimates matched",flush=True)
    save_csv(args.output/"CompBack100_pRF_target_distractor_timecourses.csv",rows)
    save_csv(args.output/"CompBack100_pRF_target_distractor_late_sites.csv",per_site)


if __name__=="__main__":
    main()
