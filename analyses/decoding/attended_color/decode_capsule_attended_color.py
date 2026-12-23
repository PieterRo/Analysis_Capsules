"""Fit an IT attended-color decoder, with factorially balanced repeat CV."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat
from scipy.special import expit
from sklearn.linear_model import LogisticRegression

CS = (.003, .01, .03, .1, .3, 1.)
TIME = np.arange(-195,500,10)
LATE = TIME>=300
BOOT = 3000


def save(path,rows):
    with path.open("w",newline="") as f:
        wr = csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


def load_inputs(root,animal,min_repeats=2):
    m = loadmat(root/f"{animal}_inputs.mat",simplify_cells=True)
    d = Path(m["dataDir"])
    with h5py.File(d/"ObjAtt_lines_MUA_trials.mat") as f:
        meta = f["ALLMAT"][:].T
        np.testing.assert_array_equal(f["tb"][:].ravel(),np.arange(-200,500))
    labels = m["labelByStimulus"].astype(int)
    assert len(labels)==(384 if animal=="N" else 216)
    s = meta[:,0].astype(int)-1
    day = meta[:,int(m["dayCol"])-1].astype(int)
    trial = np.flatnonzero((meta[:,8]==1)&np.isin(day,m["sessions"])&(s>=0)&(s<len(labels)))
    assert len(trial)==(2198 if animal=="N" else 2562)
    q,config,side,y = labels[s[trial]].T
    np.testing.assert_array_equal(y,config!=side)
    cond = config*2+side
    for k in np.unique(labels[:,0]):
        v = labels[labels[:,0]==k]
        np.testing.assert_array_equal(np.sort(v[:,1]*2+v[:,2]),np.arange(4))
    day = day[trial]
    key,g = np.unique(np.c_[day,q],axis=0,return_inverse=True)
    n = np.bincount(g*4+cond,minlength=len(key)*4).reshape(-1,4)
    selected = (n.min(axis=1)>=min_repeats)[g]
    trial,day,q,config,side,y,cond = [a[selected] for a in (trial,day,q,config,side,y,cond)]
    key,g = np.unique(np.c_[day,q],axis=0,return_inverse=True)
    sites = np.asarray(m["sites"],dtype=int).ravel()
    factors = m["C"]["factor"]
    cd = np.asarray(m["C"]["dayIds"],dtype=int).ravel()
    factor_day = np.searchsorted(cd,day)
    np.testing.assert_array_equal(cd[factor_day],day)
    factor = factors[(sites-1)[None,:],factor_day[:,None]]
    excluded = np.asarray(m["excluded"],dtype=int).reshape(-1,2)
    valid = np.ones(factor.shape,bool)
    for j,k in excluded:
        valid[np.ix_(day==k,sites==j)] = False
    ij = ((sites-1)[None,:],factor_day[:,None])
    denominator = m["C"]["absScale"][ij]
    assert np.isfinite(factor[valid]).all() and (denominator[valid]>0).all()
    # Signed legacy scale divided by a positive scale undoes any old inversion.
    np.testing.assert_allclose(factor[valid],m["C"]["oldScale"][ij][valid]/denominator[valid])
    _,first,which = np.unique(day,return_index=True,return_inverse=True)
    np.testing.assert_array_equal(valid,valid[first][which])
    print(animal,len(sites),"IT sites;",len(trial),"trials;",len(np.unique(q)),
          "quartets;",len(key),"day-quartets",flush=True)
    return d,meta,s,trial,day,q,config,side,y,cond,g,sites,factor,valid


def bin_activity(path,trial,sites,factor,valid):
    out = np.empty((len(trial),len(TIME),len(sites)))
    lo,hi = sites[0]-1,sites[-1]
    with h5py.File(path) as f:
        raw = f["normMUA"]
        assert raw.shape[0]==700
        first_valid = 0
        for start in range(int(trial[0]),int(trial[-1])+1,48):
            stop = min(start+48,int(trial[-1])+1)
            end_valid = np.searchsorted(trial,stop)
            if first_valid==end_valid:
                continue
            slab = raw[:,start:stop,lo:hi]
            ix = slice(first_valid,end_valid)
            x = slab[:,trial[ix]-start,:][:,:,sites-1-lo]
            bins = x.reshape(len(TIME),10,len(trial[ix]),len(sites)).mean(axis=1)
            out[ix] = bins.transpose(1,0,2)*factor[ix,None,:]
            if first_valid==0:
                direct_late = x[500:].mean(axis=0)*factor[ix]
                use = valid[ix]
                np.testing.assert_allclose(out[ix][:,LATE].mean(axis=1)[use],
                                           direct_late[use],atol=1e-8,rtol=1e-8)
            first_valid = end_valid
        assert first_valid==len(trial)
    # Mask excluded site-days before any collapse across rows.
    for t in range(len(TIME)):
        temp = out[:,t,:]
        temp[~valid] = 0
        assert np.isfinite(temp).all()
    return out


def counts(g,cond,take):
    return np.bincount(g[take]*4+cond[take],minlength=(g.max()+1)*4).reshape(-1,4)


def cell_weights(g,cond,take):
    n = counts(g,cond,take)
    complete = (n>0).all(axis=1)
    assert complete[g[take]].all()
    w = 1/n[g[take],cond[take]]
    np.testing.assert_allclose(np.bincount(g[take]*4+cond[take],weights=w,
                                           minlength=n.size).reshape(n.shape)[complete],1)
    return w/w.mean()


def assign_folds(g,cond,take,k,rng):
    fold = np.full(len(g),-1)
    pair = g*4+cond
    for cell in np.unique(pair[take]):
        ix = rng.permutation(np.flatnonzero(take & (pair==cell)))
        fold[ix] = (np.arange(len(ix))+rng.integers(k))%k
    return fold


def preprocess(late,valid,g,cond,train):
    n = counts(g,cond,train)
    assert (n>0).all()
    base = np.zeros((n.size,late.shape[-1]))
    np.add.at(base,g[train]*4+cond[train],late[train])
    center = (base/n.ravel()[:,None]).reshape(-1,4,late.shape[-1]).mean(axis=1)
    x = (late-center[g])*valid
    w = cell_weights(g,cond,train)
    np.testing.assert_allclose(np.average(x[train],axis=0,weights=w),0,atol=1e-10)
    scale = np.sqrt(np.average(x[train]**2,axis=0,weights=w))
    scale[scale<1e-12] = 1
    return x/scale, center, scale, w


def path_fit(x,y,w,grid):
    clf = LogisticRegression(solver="saga",penalty="elasticnet",l1_ratio=.25,
                             fit_intercept=False,max_iter=6500,tol=2e-5,
                             random_state=2704,warm_start=True)
    for c in grid:
        clf.set_params(C=c).fit(x,y,sample_weight=w)
        assert clf.n_iter_[0]<clf.max_iter
        yield clf.coef_[0].copy()


def fit(late,activity,valid,y,g,cond,animal):
    rng = np.random.default_rng(4130+(animal=="F"))
    fold = assign_folds(g,cond,np.ones(len(y),bool),5,rng)
    scores = np.full(activity.shape[:2],np.nan)
    params, methods = [], []
    for k in range(5):
        test = fold==k
        train = ~test
        # Train on all available outer-training repeats. Inner validation uses
        # the complete four-cell strata that still have repeat support.
        eligible = (counts(g,cond,train)>=2).all(axis=1)[g]&train
        inner = assign_folds(g,cond,eligible,3,rng)
        inner_weight = np.zeros(len(y))
        inner_weight[eligible] = cell_weights(g,cond,eligible)
        loss = np.zeros(len(CS))
        for j in range(3):
            iv = inner==j
            it = train&~iv
            x,_,_,w = preprocess(late,valid,g,cond,it)
            for h,beta in enumerate(path_fit(x[it],y[it],w,CS)):
                logit = x[iv]@beta
                loss[h] += np.sum(inner_weight[iv]*(np.logaddexp(0,logit)-y[iv]*logit))
        c = CS[np.argmin(loss)]
        x,center,scale,w = preprocess(late,valid,g,cond,train)
        beta, = path_fit(x[train],y[train],w,(c,))
        effective = valid[test]*(beta/scale)
        scores[test] = np.einsum("ntj,nj->nt",activity[test],effective)-(center[g[test]]*effective).sum(axis=1)[:,None]
        np.testing.assert_allclose(scores[test][:,LATE].mean(axis=1),x[test]@beta,atol=1e-9)
        params.append((beta,center,scale))
        methods.append(dict(animal=animal,fold=k+1,C=c,n_train=train.sum(),n_test=test.sum(),
                            n_inner_validation=eligible.sum(),n_active=np.count_nonzero(beta)))
        print(methods[-1],flush=True)
    assert np.isfinite(scores).all()
    return scores,fold,methods,params


def summaries(animal,scores,y,q,g,cond,n_sites):
    weight = cell_weights(g,cond,np.ones(len(y),bool))
    block_size = np.bincount(q)
    accuracy = ((scores[:,LATE].mean(axis=1)>=0)==y).astype(float)
    cube = np.zeros((len(block_size),2,len(TIME)+1))
    weighted_counts = np.zeros(cube.shape[:2])
    np.add.at(cube,(q,y),weight[:,None]*np.column_stack([scores,accuracy]))
    np.add.at(weighted_counts,(q,y),weight)
    avail = block_size>0
    cube = cube[avail]
    weighted_counts = weighted_counts[avail]
    np.testing.assert_allclose(weighted_counts[:,0],weighted_counts[:,1])
    draws = np.random.default_rng(723+(animal=="F")).multinomial(
        len(cube),np.full(len(cube),1/len(cube)),size=BOOT)
    est = cube.sum(axis=0)/weighted_counts.sum(axis=0)[:,None]
    b = (draws@cube.reshape(len(cube),-1)).reshape(BOOT,2,-1)/(draws@weighted_counts)[:,:,None]
    acc = est[:,-1].mean()
    se = b[:,:,-1].mean(axis=1).std(ddof=1)
    print(animal,"balanced accuracy",acc,"bootstrap SD",se,flush=True)
    delta = est[1,:-1]-est[0,:-1]
    db = b[:,1,:-1]-b[:,0,:-1]
    rows = [dict(animal=animal,bin_center_ms=t,attend_yellow=est[1,i],attend_purple=est[0,i],
                 yellow_bootstrap_sd=b[:,1,i].std(ddof=1),purple_bootstrap_sd=b[:,0,i].std(ddof=1),
                 yellow_minus_purple=delta[i],difference_bootstrap_sd=db[:,i].std(ddof=1),
                 n_trials=len(y),n_quartets=len(cube),n_sites=n_sites,late_balanced_accuracy=acc,
                 late_accuracy_bootstrap_sd=se) for i,t in enumerate(TIME)]
    return rows,weight


def run(root,animal):
    d,meta,s,trial,day,q,config,side,y,cond,g,sites,factor,valid = load_inputs(root,animal)
    activity = bin_activity(d/"ObjAtt_lines_normMUA.mat",trial,sites,factor,valid)
    late = activity[:,LATE].mean(axis=1)
    scores,fold,methods,params = fit(late,activity,valid,y,g,cond,animal)
    rows,w = summaries(animal,scores,y,q,g,cond,len(sites))
    trial_rows = [dict(animal=animal,trial=t+1,stimulus=s[t]+1,day=d0,quartet=q0,
                       physical_color_configuration=c,target_side=p,target_yellow=v,fold=k+1,
                       late_logit=z,late_p_yellow=expit(z),evaluation_weight=ww)
                  for t,d0,q0,c,p,v,k,z,ww in zip(trial,day,q,config,side,y,fold,scores[:,LATE].mean(axis=1),w)]
    np.savez(root/f"Capsules_IT_attended_color_{animal}_scores_weights.npz",
             trial=trial+1,sites=sites,fold=fold+1,times=TIME,scores=scores,
             beta=np.array([p[0] for p in params]),center=np.array([p[1] for p in params]),
             scale=np.array([p[2] for p in params]),day_quartets=np.unique(np.c_[day,q],axis=0))
    return rows,methods,trial_rows


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--animals",default="NF",choices=("N","F","NF"))
    a = p.parse_args()
    rows,methods,trials = [sum(col,[]) for col in zip(*(run(a.output,m) for m in a.animals))]
    stamp = "" if a.animals=="NF" else "_"+a.animals
    for suffix,data in (("timecourses",rows),("models",methods),("trials",trials)):
        save(a.output/f"Capsules_IT_attended_color_{suffix}{stamp}.csv",data)
