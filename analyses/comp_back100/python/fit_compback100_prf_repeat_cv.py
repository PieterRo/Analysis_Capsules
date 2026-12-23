"""Fit the area-average CompBack100 pRF on held-out stimulus repeats."""
import argparse
import csv
from pathlib import Path

import numpy as np

from fit_animal_orientation import load_compback, save_csv, site_gate
from compare_it_trial_layout_cv import windows_by_stimulus
from fit_compback100_prf import choose, numerical_check
from replay_compback100_prf_target_distractor import METRICS


def mean_by_stimulus(trials,stimulus,fold,n_stim):
    a=np.zeros((5,n_stim,trials.shape[1]))
    s=np.zeros_like(a)
    n=np.zeros((5,n_stim),dtype=int)
    np.add.at(a,(fold,stimulus),trials)
    np.add.at(s,(fold,stimulus),trials**2)
    np.add.at(n,(fold,stimulus),1)
    return a,s,n


def inputs(animal,args):
    subject="Nilson" if animal=="N" else "Figaro"
    all_m,_,ct,pair,sites,n_trials=load_compback(animal)
    path=args.nilson_trial_cache if animal=="N" else args.figaro_trial_cache
    with np.load(path) as f:
        mean,square,info=(f[k] for k in ("mean","square_mean","info"))
        raw_trial=f["trial"] if "trial" in f else 1+np.arange(len(mean))
        np.testing.assert_array_equal(sites,f["sites"])
    with (args.repeat_cv_dir/f"{subject}_repeat_fold_assignments.csv").open(newline="") as stream:
        rows=list(csv.DictReader(stream))
    folds=np.array([int(r["fold"])-1 for r in rows])
    stim=info[:,0].astype(int)-1
    np.testing.assert_array_equal(stim,[int(r["stimulus"])-1 for r in rows])
    np.testing.assert_array_equal(raw_trial,[int(r["trial"]) for r in rows])
    s0,q0,c0=mean_by_stimulus(mean[:,2],stim,folds,len(n_trials))
    with np.load(args.time_cache_dir/f"{animal}_20ms_cv_windows.npz") as f:
        time=f["time"]
        counts=f["counts"]
        x=np.concatenate((s0[:,:,None],f["sums"]),axis=2)
        xx=np.concatenate((q0[:,:,None],f["sum_squares"]),axis=2)
        np.testing.assert_array_equal(f["sites"],sites)
    np.testing.assert_array_equal(c0,counts)
    np.testing.assert_array_equal(counts.sum(axis=0),n_trials)
    np.testing.assert_allclose(x[:,:,0].sum(axis=0)/n_trials[:,None],
                               all_m[2],atol=1e-8,rtol=1e-9)
    np.testing.assert_allclose(x[:,:,1:][:,:,time>=300].mean(axis=2),s0,
                               atol=1e-7,rtol=1e-9)
    assert set(counts.ravel())==({1,2} if animal=="N" else {4,5})
    gates=[]
    for k in range(5):
        source=windows_by_stimulus(mean,square,stim,folds!=k)
        gates.append(site_gate(*source,pair,.7 if animal=="N" else .5)[0])
    return time,x,xx,counts,sites,pair,gates


def fold_responses(total,total_sq,count,pair,k):
    train_count=count.sum(axis=0)-count[k]
    test_count=count[k]
    train_mean=(total.sum(axis=0)-total[k])/train_count[:,None,None]
    train_second=(total_sq.sum(axis=0)-total_sq[k])/train_count[:,None,None]
    trial_var=np.maximum(0,train_second-train_mean**2)*(
        train_count/(train_count-1))[:,None,None]
    train_var=trial_var/train_count[:,None,None]
    test_var=trial_var/test_count[:,None,None]
    test_mean=total[k]/test_count[:,None,None]
    test_second=total_sq[k]/test_count[:,None,None]
    def avg(a):
        return a[pair].mean(axis=2).reshape(-1,*a.shape[1:])
    y_train,y_test=avg(train_mean),avg(test_mean)
    v_train,v_test=avg(train_var)/2,avg(test_var)/2
    v_individual=np.maximum(0,avg(test_second)-y_test**2)
    # Both floor values are derived from training repetitions, even where
    # the test side contains only a single repeat of a stimulus.
    wt=1/np.maximum(v_train,np.maximum(1e-6,1e-3*np.median(v_train,axis=0)))
    we=1/np.maximum(v_test,np.maximum(1e-6,1e-3*np.median(v_test,axis=0)))
    return y_train,y_test,wt,we,v_individual


def compute_error(y_train,y_test,wt,we,x):
    gram=np.einsum("ni,nj,nt->tij",x,x,wt,optimize=True)
    rhs=np.einsum("ni,nt->ti",x,wt*y_train,optimize=True)
    p=np.linalg.solve(gram,rhs[:,:,None])[:,:,0]
    return np.sum(we*(y_test-x@p.T)**2,axis=0)


def run(animal,args):
    time,sums,ss,n,sites,pair,gates=inputs(animal,args)
    with np.load(args.prf_folder/f"{animal}_gaussian_visible_library.npz") as f:
        mass,areas,coords=(f[k] for k in ("mass","areas","templates"))
    assert mass.shape[:3]==(len(pair),2,2)
    spatial=mass.astype(float)*1e6/areas[...,None]
    t=spatial[:,:,0].reshape(len(pair)*2,-1)
    d=spatial[:,:,1].reshape(len(pair)*2,-1)
    foreground=np.arange(len(t))%2==1
    z=np.c_[np.ones(len(t)),foreground]
    errors=np.zeros((len(sites),4,len(time)+1))
    noise=np.zeros((len(sites),len(time)+1))
    membership=np.zeros(len(sites),dtype=bool)
    fields=[]
    for k,gate in enumerate(gates):
        yr,ye,wr,we,trial_noise=fold_responses(sums,ss,n,pair,k)
        active=np.flatnonzero(gate)
        membership|=gate
        chosen=choose(yr[:,0][:,active],wr[:,0][:,active],foreground,t,d)
        for i,col in zip(active,chosen):
            x=np.c_[z,t[:,col]/max(t[:,col]),d[:,col]/max(d[:,col])]
            for j,terms in enumerate((slice(0,2),[0,1,2],[0,1,3],slice(0,4))):
                errors[i,j]+=compute_error(yr[:,:,i],ye[:,:,i],wr[:,:,i],we[:,:,i],x[:,terms])
            noise[i]+=np.sum(we[:,:,i]*trial_noise[:,:,i],axis=0)
            fields.append(dict(animal=animal,fold=k+1,site=int(sites[i]),
                               x_pixels=coords[col,0],y_pixels=coords[col,1],sigma_pixels=coords[col,2]))
        print(animal,k+1,"sites",len(active),"test trials",n[k].sum(),flush=True)
    e=errors[membership]
    spread=noise[membership]
    assert len(e)==(141 if animal=="N" else 213) and (e[:,0]>0).all()
    rng=np.random.default_rng(23102)
    draw=rng.integers(len(e),size=(5000,len(e)))
    rows=[]
    for scoring,den in [("repeat_means",e[:,0]),("single_trials",e[:,0]+spread)]:
        dt=(e[:,2]-e[:,3])/den
        dd=(e[:,1]-e[:,3])/den
        scores=np.stack((dt,dd,dt-dd,(e[:,0]-e[:,3])/den,
                         (e[:,0]-e[:,1])/den,(e[:,0]-e[:,2])/den),axis=2)
        np.testing.assert_allclose(scores[:,:,2],scores[:,:,4]-scores[:,:,5],atol=1e-10)
        for j,t0 in enumerate(["",*time]):
            med=np.median(scores[:,j],axis=0)
            boot=np.median(scores[:,j][draw],axis=1)
            lo,hi=np.quantile(boot,[.025,.975],axis=0)
            sd=np.std(boot,axis=0,ddof=1)
            for i,metric in enumerate(METRICS):
                rows.append(dict(animal=animal,scoring=scoring,time_ms=t0,metric=metric,value=med[i],
                                 bootstrap_sd=sd[i],ci_low=lo[i],ci_high=hi[i],n_sites=len(e),
                                 n_layouts=len(pair),n_trials=int(n.sum())))
    return rows,fields


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("prf_folder",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("time_cache_dir",type=Path)
    p.add_argument("repeat_cv_dir",type=Path)
    p.add_argument("nilson_trial_cache",type=Path)
    p.add_argument("figaro_trial_cache",type=Path)
    args=p.parse_args()
    numerical_check()
    results=[]; fields=[]
    for animal in "NF":
        local,parameters=run(animal,args)
        results.extend(local); fields.extend(parameters)
    save_csv(args.output/"CompBack100_IT_pRF_repeat_CV.csv",results)
    save_csv(args.output/"CompBack100_IT_pRF_repeat_CV_selected_fields.csv",fields)


if __name__=="__main__":
    main()
