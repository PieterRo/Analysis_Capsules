"""Time-resolved attended/rear orientation prediction with fixed repeat folds."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from compare_it_trial_layout_cv import fit_models, repeat_losses, windows_by_stimulus
from fit_animal_orientation import OBJECTS, load_compback, save_csv, site_gate
from fit_signed_pca_orientation import build_angles, design


WORK = {}


def setup(animal, geometry, time_cache, trial_cache, fold_file, validate_table):
    with geometry.open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["monkey"] == animal]
    theta, _ = build_angles(rows)
    _, _, place = design(rows)
    _, _, _, pair, sites, _ = load_compback(animal)
    with np.load(time_cache) as cache:
        sums, sum_sq, n, time = [cache[k] for k in ("sums","sum_squares","counts","time")]
        np.testing.assert_array_equal(cache["sites"], sites)
    with np.load(trial_cache) as cache:
        r, s = cache["mean"], cache["square_mean"]
    with fold_file.open(newline="") as stream:
        f = list(csv.DictReader(stream))
    folds = np.array([int(x["fold"])-1 for x in f])
    stim = np.array([int(x["stimulus"])-1 for x in f])
    observed = sums/n[...,None,None]
    observed_sq = sum_sq/n[...,None,None]
    training = (sums.sum(axis=0)-sums)/(n.sum(axis=0)-n)[...,None,None]
    np.testing.assert_array_equal(time, np.arange(-190.5, 500, 20))
    late_obs = []
    late_train = []
    late_sq = []
    gates = []
    for k in range(5):
        mean, square, count = windows_by_stimulus(r,s,stim,folds!=k)
        mask, sd = site_gate(mean,square,count,pair,.7 if animal=="N" else .5)
        gates.append((mask,sd))
        late_train.append(mean[-1])
        m, _, nn = windows_by_stimulus(r,s,stim,folds==k)
        late_obs.append(m[-1])
        second = np.zeros_like(m[-1])
        np.add.at(second,stim[folds==k],r[folds==k,2,:]**2)
        late_sq.append(second/nn[-1])
    late_train, late_obs, late_sq = [np.array(x) for x in (late_train,late_obs,late_sq)]
    np.testing.assert_allclose(observed[:,:,time>=300].mean(axis=2),late_obs,atol=1e-8,rtol=1e-9)
    np.testing.assert_allclose(training[:,:,time>=300].mean(axis=2),late_train,atol=1e-8,rtol=1e-9)
    used = np.any([mask for mask,_ in gates],axis=0)
    n_sites = int(used.sum())
    assert n_sites == (141 if animal=="N" else 213)
    rng = np.random.default_rng(907)
    n_places = len(np.unique(place))
    boot_layout = rng.multinomial(n_places,np.full(n_places,1/n_places),4000)[:,place]
    boot_site = rng.multinomial(n_sites,np.full(n_sites,1/n_sites),len(boot_layout))
    with validate_table.open(newline="") as stream:
        reference = {(x["object"],x["role"]):float(x["delta_R2"]) for x in csv.DictReader(stream)
                     if x["validation"]=="trial_repeats_fold_means" and x["k"]=="1"}
    WORK.update(animal=animal,time=time,theta=theta,pair=pair,used=used,gates=gates,
                training=training,mean=observed,square=observed_sq,late_train=late_train,
                late_mean=late_obs,late_square=late_sq,boot_layout=boot_layout,
                boot_site=boot_site,reference=reference)


def predict_bin(j):
    w=WORK
    pair,theta=w["pair"],w["theta"]
    use=w["used"]
    if j<0:
        x,y,y2=w["late_train"],w["late_mean"],w["late_square"]
        time=""
    else:
        x,y,y2=(w[key][:,:,j] for key in ("training","mean","square"))
        time=float(w["time"][j])
    actual=y[:,pair].mean(axis=3)[:,:,:,use]
    actual_sq=y2[:,pair].mean(axis=3)[:,:,:,use]
    training=x[:,pair].mean(axis=3)[:,:,:,use]
    all_q=np.ones(len(theta),dtype=bool)
    prediction=np.full((5,4,*actual.shape[1:]),np.nan)
    noise=np.full((5,actual.shape[-1]),np.nan)
    for fold,(mask,sd) in enumerate(w["gates"]):
        mask,sd=mask[use],sd[use]
        pred=fit_models(theta,training[fold],actual[fold],all_q,all_q,mask,sd,1)
        prediction[fold][np.ix_(np.arange(4),all_q,[0,1],mask)]=pred
        noise[fold,mask]=sd[mask]
    fold_mean,_=repeat_losses(actual,actual_sq,prediction,noise)
    denominator,deltas=fold_mean
    q,sites=w["boot_layout"],w["boot_site"]

    def draws(m):
        return (q@np.nan_to_num(m)*sites).sum(axis=1)

    def normalized_delta(obj,role_idx):
        num,den=deltas[obj][:,role_idx],denominator[:,role_idx]
        return np.nansum(num)/np.nansum(den), draws(num)/draws(den)

    result=[]
    points={}
    for label,idx in [("attended",[0,1]),("unattended",[1,0])]:
        r=[normalized_delta(obj,k) for obj,k in zip(OBJECTS,idx)]
        for obj,(p,_) in zip(OBJECTS,r):
            if j<0:
                np.testing.assert_allclose(p,w["reference"][obj,label],atol=1e-8,rtol=0)
        points[label]=tuple(np.mean(c,axis=0) for c in zip(*r))
    a,b=points["attended"],points["unattended"]
    points["attended-minus-unattended"]=(a[0]-b[0],a[1]-b[1])
    for label,(v,d) in points.items():
        assert np.isfinite(d).all()
        lo,hi=np.quantile(d,[.025,.975])
        result.append(dict(animal=w["animal"],time_ms=time,role=label,value=v,
                           ci_low=lo,ci_high=hi,bootstrap_sd=np.std(d,ddof=1),
                           n_sites=int(use.sum()),n_layouts=len(theta)))
    if j<0:
        print(w["animal"], "reproduced the four late-window object/role effects", flush=True)
    elif j%5==4:
        print(w["animal"],f"fit bin {j+1}/35",flush=True)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("time_cache_dir",type=Path)
    p.add_argument("repeat_cv_dir",type=Path)
    p.add_argument("figaro_trial_cache",type=Path)
    p.add_argument("--workers",type=int,default=5)
    args=p.parse_args()
    final=[]
    for animal,sub in (("N","Nilson"),("F","Figaro")):
        source=args.repeat_cv_dir/"N_native_IT_trial_window_cache.npz" if animal=="N" else args.figaro_trial_cache
        init=(animal,args.geometry,args.time_cache_dir/f"{animal}_20ms_cv_windows.npz",source,
              args.repeat_cv_dir/f"{sub}_repeat_fold_assignments.csv",
              args.repeat_cv_dir/f"{sub}_orientation_trial_vs_layout_CV.csv")
        with ProcessPoolExecutor(max_workers=args.workers,initializer=setup,initargs=init) as pool:
            results=[r for rr in pool.map(predict_bin,range(-1,35)) for r in rr]
        final.extend(results)
        save_csv(args.time_cache_dir/f"{sub}_IT_360_orientation_timecourse.csv",results)
    save_csv(args.time_cache_dir/"CompBack100_IT_360_orientation_timecourse_NF.csv",final)


if __name__=="__main__":
    main()
