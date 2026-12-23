"""Attended-animal decoding with per-site factorial balance on real trials."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression

from decode_rf_attention_noise import CHANNELS, CS, response, rf_objects, visually_responsive
from fit_animal_orientation import save_csv

STEM = "CompBack100_RF_role_balanced_attended_identity"
AREAS = ("V1","V4")
METRICS = ("Balanced accuracy","Monkey RF AUC","Crocodile RF AUC")
BOOT = 5000


def folds(stim,block,take,k,seed):
    rng = np.random.default_rng(seed)
    out = np.full(len(stim),-1)
    for level in np.unique(stim[take]):
        mask = take&(stim==level)
        i = 0
        order = rng.permutation(k)
        for b in np.unique(block[mask]):
            ix = rng.permutation(np.flatnonzero(mask&(block==b)))
            out[ix] = order[(np.arange(len(ix))+i)%k]
            i += len(ix)
        n = np.bincount(out[mask],minlength=k)
        assert n.min()>0 and np.ptp(n)<=1
    return out


def cellweights(q,y,bg,take):
    cell = 4*q+2*y+bg
    n = np.bincount(cell[take],minlength=(q.max()+1)*4).reshape(-1,4)
    assert (n[q[take]]>0).all()
    w = 1/n.ravel()[cell[take]]
    np.testing.assert_allclose(np.bincount(cell[take],weights=w)[np.unique(cell[take])],1.)
    return w


def balance_mask(r,layouts,rng):
    mask = np.zeros_like(r,dtype=bool)
    for j in range(r.shape[1]):
        m = layouts[r[layouts,j]==1]
        c = layouts[r[layouts,j]==-1]
        n = min(len(m),len(c))
        assert n>0
        mask[rng.permutation(m)[:n],j] = True
        mask[rng.permutation(c)[:n],j] = True
    return mask


def features(raw,pre_sq,roles,q,y,bg,train,test,threshold,seed):
    qt,qv = np.unique(q[train]),np.unique(q[test])
    np.testing.assert_array_equal(qt,qv)
    assert not np.any(train&test)
    keep = ((roles[qt]==1).sum(axis=0)>=2)&((roles[qt]==-1).sum(axis=0)>=2)
    keep &= np.isfinite(raw[train]).all(axis=(0,1))
    keep &= visually_responsive(0,raw,pre_sq,abs(roles),q,train,threshold)
    rng = np.random.default_rng(seed)
    role = roles[:,keep]
    mask = balance_mask(role,qt,rng)
    mask = mask[q]
    late = raw[:,2,:][:,keep]
    w = cellweights(q,y,bg,train)
    count = w[:,None]*mask[train]
    den = count.sum(axis=0)
    mu = (late[train]*count).sum(axis=0)/den
    sd = np.sqrt(((late[train]-mu)**2*count).sum(axis=0)/den)
    valid = np.isfinite(sd)&(sd>1e-10)
    keep[keep] = valid
    x = np.where(mask[:,valid],(late[:,valid]-mu[valid])/sd[valid],0.)
    assert x.shape[1]>=2 and np.isfinite(x[train|test]).all()
    role = role[q][:,valid]*mask[:,valid]
    support = []
    for use in (train,test):
        ww = cellweights(q,y,bg,use)
        # Equal weighted observations in all four R by A cells per site;
        # exact for each background separately.
        masses = np.array([(ww[:,None]*((role[use]==r)&(y[use,None]==a)&
                      (bg[use,None]==b))).sum(axis=0)
                      for b in (0,1) for r in (1,-1) for a in (0,1)])
        np.testing.assert_allclose(masses,np.broadcast_to(masses[0],masses.shape),atol=1e-10)
        assert (masses>0).all()
        # A*(A*R) = R: balanced weighted dot product is exactly zero.
        np.testing.assert_allclose((ww[:,None]*role[use]).sum(axis=0),0.,atol=1e-10)
        support.append(masses[0])
    return x,role,keep,w/w.mean(),support


def fit_path(x,y,w,grid):
    x = csr_matrix(x)
    model = LogisticRegression(solver="saga",penalty="elasticnet",l1_ratio=.25,
                               fit_intercept=True,max_iter=8000,tol=3e-5,
                               warm_start=True,random_state=2704)
    for c in grid:
        model.set_params(C=c).fit(x,y,sample_weight=w)
        assert model.n_iter_[0]<model.max_iter
        yield model.coef_[0].copy(),float(model.intercept_[0])


def auc(x,y):
    n = y.sum()
    return (rankdata(x)[y==1].sum()-n*(n+1)/2)/(n*(len(y)-n))


def layout_scores(score,parts,available,q,y,bg,placement,fold):
    rows = []
    for k in np.unique(q):
        here = q==k
        bal = np.mean([np.mean((score[here&(bg==b)&(y==a)]>=0)==a)
                       for b in (0,1) for a in (0,1)])
        by_fold = []
        for f in np.unique(fold[here]):
            within = here&(fold==f)
            has = available[within][0]
            np.testing.assert_array_equal(available[within],np.broadcast_to(has,available[within].shape))
            if has.all():
                by_fold.append([np.mean([auc(parts[within&(bg==b),j],y[within&(bg==b)])
                                          for b in (0,1)]) for j in range(2)])
        role = np.mean(by_fold,axis=0) if by_fold else [np.nan,np.nan]
        rows.append((k,int(placement[here][0]),bal,*role))
    return rows


def run(root,animal,qc):
    raw,pre_sq,pair,q,y,_,block,stim,trial = response(root,root/"rf_attention_noise",animal)
    roles = rf_objects(animal,pair,root,qc)
    bg_map = np.empty(pair.size,dtype=int)
    bg_map[pair.ravel()] = np.indices(pair.shape)[2].ravel()
    bg = bg_map[stim]
    assert pair.shape[2]==2
    with (root/"compback100_pose_verified.csv").open(newline="") as src:
        geom = [r for r in csv.DictReader(src) if r["monkey"]==animal]
    keys = ("cue_x","cue_y","crocodile_end_x","crocodile_end_y","monkey_image_end_x","monkey_image_end_y")
    _,p = np.unique(np.round([[float(r[k]) for k in keys] for r in geom],5),
                    axis=0,return_inverse=True)
    counts = np.bincount(stim,minlength=pair.size)
    eligible = (counts[pair].min(axis=(1,2))>=5)[q]
    raw,pre_sq,q,y,bg,stim,block,trial = [v[eligible] for v in (raw,pre_sq,q,y,bg,stim,block,trial)]
    assert len(trial)==len(np.unique(trial))
    placement = p[q]
    all_trials = np.ones(len(q),bool)
    fold = folds(stim,block,all_trials,5,5123)
    print(animal,len(q),"trials;",len(np.unique(q)),"complete repeated quartets",flush=True)
    chance = layout_scores(np.zeros(len(y)),np.zeros((len(y),2)),
                           np.ones((len(y),2),bool),q,y,bg,placement,fold)
    assert (np.array(chance)[:,2:]==.5).all()
    thresh = .7 if animal=="N" else .5
    results,models,weights,trial_scores = [],[],[],[]
    for a,(first,last) in enumerate(CHANNELS[animal][:2]):
        ix = slice(first-1,last)
        args = (raw[:,:,ix],pre_sq[:,ix],roles[:,ix],q,y,bg)
        score = np.full(len(y),np.nan)
        parts = np.full((len(y),2),np.nan)
        available = np.zeros((len(y),2),bool)
        for k in range(5):
            train,test = fold!=k,fold==k
            assert not np.intersect1d(trial[train],trial[test]).size
            inner = folds(stim,block,train,3,830+k)
            loss = np.zeros((3,len(CS)))
            for j in range(3):
                val = inner==j
                it = train&~val
                x,_,_,w,_ = features(*args,it,val,thresh,5000+k*10+j)
                wv = cellweights(q,y,bg,val)
                for ci,(beta,intercept) in enumerate(fit_path(x[it],y[it],w,CS)):
                    z = x[val]@beta+intercept
                    loss[j,ci] = np.average(np.logaddexp(0,(1-2*y[val])*z),weights=wv)
            avg = loss.mean(axis=0)
            best = np.argmin(avg)
            se = loss[:,best].std(ddof=1)/np.sqrt(len(loss))
            c = CS[np.flatnonzero(avg<=avg[best]+se+1e-12)[0]]
            x,r,keep,w,support = features(*args,train,test,thresh,7000+k)
            (beta,intercept), = fit_path(x[train],y[train],w,(c,))
            score[test] = x[test]@beta+intercept
            for j,sign in enumerate((1,-1)):
                rr = r[test]==sign
                parts[test,j] = (x[test]*rr)@beta
                available[test,j] = rr.any(axis=1)
            np.testing.assert_allclose(parts[test].sum(axis=1)+intercept,score[test],atol=1e-10)
            row = dict(animal=animal,area=AREAS[a],fold=k+1,C=c,n_sites=keep.sum(),
                       n_active=np.count_nonzero(beta),n_train=train.sum(),n_test=test.sum(),
                       n_test_layouts=np.unique(q[test]).size,
                       n_test_layouts_both_roles=np.unique(q[test][available[test].all(axis=1)]).size,
                       n_test_layouts_without_sites=np.unique(q[test][~available[test].any(axis=1)]).size)
            models.append(row)
            print(row,flush=True)
            weights.extend(dict(animal=animal,area=AREAS[a],fold=k+1,site=s,weight=b,
                                train_layouts_per_rf_role=t,test_layouts_per_rf_role=v)
                           for s,b,t,v in zip(np.flatnonzero(keep)+first,beta,*support))
        assert np.isfinite(score).all() and np.isfinite(parts).all()
        vals = layout_scores(score,parts,available,q,y,bg,placement,fold)
        results.extend(dict(animal=animal,area=AREAS[a],layout=k+1,placement=p+1,
                            **dict(zip(METRICS,row))) for k,p,*row in vals)
        trial_scores.extend(dict(animal=animal,area=AREAS[a],trial=t+1,stimulus=s+1,layout=g+1,
                                 foreground=v,background=b,fold=f+1,score=z,
                                 monkey_rf_score=pr[0],crocodile_rf_score=pr[1])
                            for t,s,g,v,b,f,z,pr in zip(trial,stim,q,y,bg,fold,score,parts))
    return results,models,weights,trial_scores


def summarize(rows,models):
    out = []
    rng = np.random.default_rng(4130)
    for a in "NF":
        for area in AREAS:
            data = [r for r in rows if (r["animal"],r["area"])==(a,area)]
            placement = np.array([r["placement"] for r in data])
            draws = {}
            ns = [m["n_sites"] for m in models if (m["animal"],m["area"])==(a,area)]
            for metric in METRICS:
                v = np.array([r[metric] for r in data])
                use = np.isfinite(v)
                # Resample within the layouts that can contribute to the
                # metric. Share draws between the two matched-role AUCs.
                if use.tobytes() not in draws:
                    _,p = np.unique(placement[use],return_inverse=True)
                    draws[use.tobytes()] = rng.multinomial(
                        p.max()+1,np.full(p.max()+1,1/(p.max()+1)),size=BOOT)[:,p]
                w = draws[use.tobytes()]
                b = (w@v[use])/w.sum(axis=1)
                lo,hi = np.quantile(b,[.025,.975])
                row = dict(animal=a,area=area,metric=metric,estimate=v[use].mean(),low95=lo,high95=hi,
                           n_layouts=use.sum(),sites_min=min(ns),sites_max=max(ns))
                out.append(row)
                print(row,flush=True)
    return out


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    res = [run(a.cache_root,monkey,a.qc) for monkey in "NF"]
    rows,models,weights,trials = [r[0]+r[1] for r in zip(*res)]
    for suffix,data in (("layout_metrics",rows),("models",models),("weights",weights),
                        ("trials",trials),("summary",summarize(rows,models))):
        save_csv(a.output/f"{STEM}_{suffix}.csv",data)
