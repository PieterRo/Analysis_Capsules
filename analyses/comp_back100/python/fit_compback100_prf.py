"""Fit the capsule-style single-pRF model to visible Comp_back100 animals."""
import argparse
import csv
from pathlib import Path

import numpy as np

from fit_animal_orientation import design, load_compback, make_folds, save_csv, site_gate


MODELS = (slice(0,2), [0,1,2], [0,1,3], slice(0,4))
METHODS = ("mask_average", "overlap_mass")
CAUSES = ("target", "distractor", "target-minus-distractor", "joint")


def weights(variance, train):
    floor = np.maximum(1e-6, 1e-3*np.median(variance[train],axis=0))
    return 1 / np.maximum(variance,floor)


def choose(y,w,identity,t,d):
    # Project out foreground identity with a separate weighted mean in each
    # of the two states, then solve the 2-by-2 spatial part of every candidate.
    wt=w.T
    wy=w*y
    tt=wt@(t*t); dd=wt@(d*d); td=wt@(t*d)
    ty=wy.T@t; dy=wy.T@d
    for level in (False,True):
        use=identity==level
        wd=wt[:,use]
        n=wd.sum(axis=1,keepdims=True)
        a,b=wd@t[use],wd@d[use]
        c=wy[use].sum(axis=0)[:,None]
        tt-=a*a/n; dd-=b*b/n; td-=a*b/n
        ty-=a*c/n; dy-=b*c/n
    det=tt*dd-td*td
    nmin=int(np.ceil(.05*len(y)))
    support=((t>.1*t.max(axis=0)).sum(axis=0)>=nmin) & ((d>.1*d.max(axis=0)).sum(axis=0)>=nmin)
    good=support[None] & (tt>tt.max(axis=1,keepdims=True)*1e-12) & (
        dd>dd.max(axis=1,keepdims=True)*1e-12) & (det>1e-4*tt*dd)
    gain=np.divide(dd*ty**2+tt*dy**2-2*td*ty*dy,det,out=np.full_like(det,-np.inf),where=good)
    assert np.isfinite(gain).any(axis=1).all()
    return np.argmax(gain,axis=1)


def fit_error(y,w,x,train,test):
    tr=x[train]
    gram=np.einsum("ni,nj,nt->tij",tr,tr,w[train],optimize=True)
    rhs=np.einsum("ni,nt->ti",tr,w[train]*y[train],optimize=True)
    coef=np.linalg.solve(gram,rhs[:,:,None])[:,:,0]
    return np.sum(w[test]*(y[test]-x[test]@coef.T)**2,axis=0)


def numerical_check():
    rng=np.random.default_rng(42)
    x=rng.random((60,2,20))
    i=np.repeat([False,True],30)
    y=rng.normal(size=(60,4))
    w=rng.uniform(.5,2.,y.shape)
    got=choose(y,w,i,x[:,0],x[:,1])
    true=[]
    for s in range(y.shape[1]):
        v=[]
        for k in range(x.shape[2]):
            mat=np.c_[np.ones(60),i,x[:,:,k]]
            rw=np.sqrt(w[:,s])
            fit=np.linalg.lstsq(rw[:,None]*mat,rw*y[:,s],rcond=None)[0]
            v.append(np.sum(w[:,s]*(y[:,s]-mat@fit)**2))
        true.append(np.argmin(v))
    np.testing.assert_array_equal(got,true)


def stimulus_summary(trials,stimulus,n_stim):
    n=np.bincount(stimulus,minlength=n_stim)
    values=np.zeros((n_stim,trials.shape[-1]))
    squares=np.zeros_like(values)
    np.add.at(values,stimulus,trials)
    np.add.at(squares,stimulus,trials**2)
    mean=values/n[:,None]
    var=np.maximum(0,squares/n[:,None]-mean**2)/(n[:,None]-1)
    return mean,var,n


def responses(animal,args):
    m,ms,ct,pair,sites,trial_count=load_compback(animal)
    if animal=="N":
        late_path=args.nilson_trial_cache
    else:
        late_path=args.figaro_trial_cache
    with np.load(late_path) as f:
        stim=f["info"][:,0].astype(int)-1
        late,late_var,n = stimulus_summary(f["mean"][:,2],stim,len(trial_count))
        np.testing.assert_array_equal(sites,f["sites"])
    np.testing.assert_allclose(late,m[2],atol=1e-8,rtol=1e-9)
    with np.load(args.time_cache_dir/f"{animal}_20ms_cv_windows.npz") as f:
        time=f["time"]
        counts=f["counts"].sum(axis=0)
        timed=f["sums"].sum(axis=0)/counts[:,None,None]
        scat=f["sum_squares"].sum(axis=0)/counts[:,None,None]
        np.testing.assert_array_equal(f["sites"],sites)
    np.testing.assert_array_equal(counts,n)
    np.testing.assert_array_equal(n,trial_count)
    timed_var=np.maximum(0,scat-timed**2)/(counts[:,None,None]-1)
    obs=np.concatenate((late[:,None],timed),axis=1)
    var=np.concatenate((late_var[:,None],timed_var),axis=1)
    # Average the two backgrounds before fitting; the predictor is the same
    # for both. The variance of that mean contains both repetition variances.
    y=obs[pair].mean(axis=2).reshape(-1,len(time)+1,len(sites))
    variance=(var[pair].sum(axis=2)/4).reshape(y.shape)
    assert np.isfinite(y).all() and np.isfinite(variance).all()
    return time,y,variance,sites,pair,(m,ms,ct),int(n.sum())


def run(animal,rows,args):
    time,y,var,sites,pair,gate_data,n_trials=responses(animal,args)
    _,_,placement=design(rows)
    fold=make_folds(placement,5123)
    assert len(placement)==len(pair)==(80 if animal=="N" else 30)
    with np.load(args.output/f"{animal}_gaussian_visible_library.npz") as lib:
        m=lib["mass"].astype(float)
        dims=lib["templates"]
        area=lib["areas"]
    steps,n_sites=y.shape[1:]
    fore=(np.arange(len(y))%2==1)
    baseline=np.c_[np.ones(len(y)),fore]
    condition_fold=np.repeat(fold,2)
    fields=[]
    scores={}
    for method in METHODS:
        spatial=m*1e6/area[...,None] if method=="mask_average" else m
        t=spatial[:,:,0].reshape(len(y),-1)
        d=spatial[:,:,1].reshape(len(y),-1)
        error=np.zeros((n_sites,4,steps))
        coverage=np.zeros(n_sites,dtype=int)
        for k in range(5):
            gate,_=site_gate(*gate_data,pair[fold!=k],.7 if animal=="N" else .5)
            train,test=condition_fold!=k,condition_fold==k
            w=weights(var,train)
            active=np.flatnonzero(gate)
            chosen=choose(y[train,0][:,active],w[train,0][:,active],fore[train],t[train],d[train])
            for idx,c in zip(active,chosen):
                x=np.c_[baseline,t[:,c]/max(t[train,c]),d[:,c]/max(d[train,c])]
                for j,cols in enumerate(MODELS):
                    error[idx,j]+=fit_error(y[:,:,idx],w[:,:,idx],x[:,cols],train,test)
                fields.append(dict(animal=animal,method=method,fold=k+1,site=int(sites[idx]),
                                   x_pixels=dims[c,0],y_pixels=dims[c,1],sigma_pixels=dims[c,2]))
            coverage[active]+=1
            print(animal,method,"fold",k+1,"sites",len(active),flush=True)
        inc=coverage>0
        assert np.all(error[inc,0]>0) and inc.sum()==(137 if animal=="N" else 207)
        e=error[inc]
        unique_t=(e[:,2]-e[:,3])/e[:,0]
        unique_d=(e[:,1]-e[:,3])/e[:,0]
        joint=1-e[:,3]/e[:,0]
        scores[method]=np.stack((unique_t,unique_d,unique_t-unique_d,joint),axis=2)
    audit=dict(animal=animal,n_layouts=len(pair),n_correct_trials=n_trials,n_gaussians=len(dims),
               n_IT_sites=inc.sum(),n_with_all_folds=int((coverage==5).sum()),
               target_area_min=int(area[:,:,0].min()),target_area_max=int(area[:,:,0].max()),
               distractor_area_min=int(area[:,:,1].min()),distractor_area_max=int(area[:,:,1].max()))
    return time,scores,fields,audit


def paired_summary(all_scores,time):
    rng=np.random.default_rng(23102)
    med={}
    dr={}
    for animal,dat in all_scores.items():
        draws=rng.integers(len(dat[METHODS[0]]),size=(5000,len(dat[METHODS[0]])))
        for method,scores in dat.items():
            med[animal,method]=np.median(scores,axis=0)
            # Use time-by-time blocks rather than allocating all draws at once.
            dr[animal,method]=np.stack([np.median(scores[:,j][draws],axis=1)
                                       for j in range(scores.shape[1])],axis=1)
    grid=[""]+[float(t) for t in time]
    results=[]
    for animal in "NF":
        for method in [*METHODS,"mass_minus_average"]:
            if method in METHODS:
                v=med[animal,method]
                b=dr[animal,method]
            else:
                v=med[animal,"overlap_mass"]-med[animal,"mask_average"]
                b=dr[animal,"overlap_mass"]-dr[animal,"mask_average"]
            low,high=np.quantile(b,[.025,.975],axis=0)
            for i,t in enumerate(grid):
                for j,key in enumerate(CAUSES):
                    pv=min(1.,2*(1+min((b[:,i,j]<=0).sum(),(b[:,i,j]>=0).sum()))/(b.shape[0]+1))
                    results.append(dict(animal=animal,method=method,time_ms=t,metric=key,value=v[i,j],
                                        ci_low=low[i,j],ci_high=high[i,j],
                                        p_bootstrap=pv,n_sites=len(all_scores[animal][METHODS[0]])))
    return results


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("time_cache_dir",type=Path)
    p.add_argument("nilson_trial_cache",type=Path)
    p.add_argument("figaro_trial_cache",type=Path)
    args=p.parse_args()
    numerical_check()
    with args.geometry.open(newline="") as stream:
        geom=list(csv.DictReader(stream))
    scores,fields,audit={},[],[]
    for animal in "NF":
        time,local,fc,a=run(animal,[r for r in geom if r["monkey"]==animal],args)
        scores[animal]=local
        fields.extend(fc); audit.append(a)
    summary=paired_summary(scores,time)
    save_csv(args.output/"CompBack100_IT_pRF_scores.csv",summary)
    save_csv(args.output/"CompBack100_IT_pRF_selected_fields.csv",fields)
    save_csv(args.output/"CompBack100_IT_pRF_inclusion.csv",audit)
    for r in summary:
        if r["time_ms"]=="" and r["metric"]=="target-minus-distractor":
            print(r,flush=True)


if __name__=="__main__":
    main()
