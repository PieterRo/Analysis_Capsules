"""Fit pooled Comp_back100 attention decoders with RF-gated V1/V4 and ungated IT."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression

from decode_rf_attention_noise import (
    AREAS, CHANNELS, CS, WINDOWS, grouped_folds, response, rf_objects, visually_responsive,
)
from fit_animal_orientation import META, OBJECTS, save_csv


TIME = np.arange(-200,500,20)+9.5


def centers(raw,q,y,use):
    out = np.empty((q.max()+1,raw.shape[1]))
    for k in range(len(out)):
        take = use & (q==k)
        assert take.any()
        out[k] = np.mean([raw[take & (y==c)].mean(axis=0) for c in np.unique(y[take])],axis=0)
    return out


def prepare(animal,raw,pre_sq,sign,q,y,use,qc):
    keep = np.isfinite(raw).all(axis=(0,1))
    for a,(first,last) in enumerate(CHANNELS[animal][:2]):
        ix = slice(first-1,last)
        keep[ix] &= visually_responsive(a,raw[:,:,ix],pre_sq[:,ix],sign[:,ix],q,use,
                                        .7 if animal=="N" else .5)
        keep[ix] &= (sign[:,ix]!=0).any(axis=0)
    keep[qc] = False
    c = centers(raw[:,2,keep],q,y,use)
    gate = sign[q][:,keep]
    late = (raw[:,2,keep]-c[q])*gate
    sd = late[use].std(axis=0)
    local = sd > 1e-10
    keep[keep] = local
    return late[:,local]/sd[local],np.flatnonzero(keep),c[:,local],sd[local]


def path_fit(x,y,values):
    model = LogisticRegression(solver="saga",penalty="elasticnet",l1_ratio=.25,
                               fit_intercept=False,max_iter=8000,tol=2e-5,
                               random_state=2704,warm_start=True)
    x = csr_matrix(x)
    for c in values:
        model.set_params(C=c).fit(x,y)
        assert model.n_iter_.max()<model.max_iter,"Elastic-net fit did not converge"
        yield model.coef_[0].copy()


def raw_path(animal):
    rel = ("CompBack100/metadata/comp_back100_responses_3window_raw_N.mat"
           if animal=="N" else
           "FigaroCompBack100/metadata/figaro_comp_back100_responses_3window_raw.mat")
    with h5py.File(META/rel,"r") as f:
        data = f["OUT" if animal=="N" else "CACHE"]
        np.testing.assert_array_equal(data["sampledTimeWindows"][...].T,WINDOWS)
        return Path("".join(chr(c) for c in data["sourceTrialFile"][...].ravel()))


def time_scores(animal,trial,stim,fold,q,weights,offset,expected):
    scores = np.empty((len(trial),len(TIME)))
    with h5py.File(raw_path(animal),"r") as f:
        np.testing.assert_array_equal(f["tb"][...].ravel(),np.arange(-200,500))
        meta = f["ALLMAT"][...].T
        np.testing.assert_array_equal(trial,np.flatnonzero(meta[:,8]==1))
        np.testing.assert_array_equal(stim+1,meta[trial,0])
        wave = f["ALLMUA"]
        for i,k in enumerate(trial):
            w = weights[fold[i],q[i]]
            active = np.flatnonzero(w)
            sample = wave[:,k,:][:,active]
            bins = sample.reshape(len(TIME),20,len(active)).mean(axis=1)
            scores[i] = bins@w[active]-offset[fold[i],q[i]]
            if (i+1)%500==0:
                print(animal,"scored",i+1,"trials across time",flush=True)
    np.testing.assert_allclose(scores[:,TIME>=300].mean(axis=1),expected,rtol=1e-9,atol=1e-8)
    return scores


def bootstrap_curve(animal,values,y,q):
    """Pool trial scores by class; resample the layouts as units."""
    n = q.max()+1
    rng = np.random.default_rng(1284)
    draw = rng.integers(n,size=(5000,n))
    count = np.zeros((n,2))
    np.add.at(count,(q,y),1)
    den = count[draw].sum(axis=1)
    means = []
    for v in (values,((values>0)==y[:,None]).astype(float)):
        by_layout = np.zeros((n,2,v.shape[1]))
        np.add.at(by_layout,(q,y),v)
        means.append((by_layout.sum(axis=0)/count.sum(axis=0)[:,None],
                      by_layout[draw].sum(axis=1)/den[:,:,None]))
    (score,bs),(acc,ba) = means
    metrics = [("attend_crocodile",score[0],bs[:,0]),("attend_monkey",score[1],bs[:,1]),
               ("balanced_accuracy",acc.mean(axis=0),ba.mean(axis=1))]
    result = []
    for metric,vals,boots in metrics:
        lo,hi = np.quantile(boots,[.025,.975],axis=0)
        sd = boots.std(axis=0,ddof=1)
        for k,t in enumerate([None,None,*TIME]):
            win = ("prestimulus" if k==0 else "late" if k==1 else "bin")
            result.append(dict(animal=animal,window=win,time_ms="" if t is None else t,
                               metric=metric,value=vals[k],bootstrap_sd=sd[k],
                               ci_low=lo[k],ci_high=hi[k],n_trials=len(q),n_layouts=n))
    print(animal,"balanced accuracy pre and late:",acc.mean(axis=0)[:2],flush=True)
    return result


def repeat_outer(root,animal,stim,trial):
    who = "Nilson" if animal=="N" else "Figaro"
    with (root/"orientation_repeat_both"/
          f"{who}_repeat_fold_assignments.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    np.testing.assert_array_equal([int(r["trial"])-1 for r in rows],trial)
    np.testing.assert_array_equal([int(r["stimulus"])-1 for r in rows],stim)
    out = np.array([int(r["fold"])-1 for r in rows])
    assert set(out)==set(range(5))
    assert all(len(np.unique(out[stim==k]))==5 for k in np.unique(stim))
    return out


def repeat_inner(stim,group,use,folds,rng):
    """Split repeats within cells while balancing each stimulus across folds."""
    out = np.full(len(stim),-1)
    for level in np.unique(stim[use]):
        local = use & (stim==level)
        cursor = rng.integers(folds)
        for g in np.unique(group[local]):
            rows = rng.permutation(np.flatnonzero(local & (group==g)))
            out[rows] = (cursor+np.arange(len(rows)))%folds
            cursor += len(rows)
        counts = np.bincount(out[local],minlength=folds)
        assert counts.max()-counts.min()<=1
    assert (out[use]>=0).all() and (out[~use]<0).all()
    return out


def run(root,animal,qc_file,*,repeat_cv=False):
    raw,pre_sq,pair,q,y,group,block,stim,trial = response(root,root/"rf_attention_noise",animal)
    obj = rf_objects(animal,pair,root,qc_file)
    sign = obj.copy()
    it0,it1 = CHANNELS[animal][2]
    sign[:,it0-1:it1] = 1
    with qc_file.open(newline="") as stream:
        qc = [int(r["SiteGlobal"])-1 for r in csv.DictReader(stream) if r["Monkey"]==animal]
    assert set(np.unique(sign))=={-1,0,1}
    np.testing.assert_equal(sign[:,it0-1:it1],1)
    fold = (repeat_outer(root,animal,stim,trial) if repeat_cv else
            grouped_folds(q,group,np.ones(len(q),bool),5,
                          np.random.default_rng(729+(animal=="F"))))
    late,pre = np.full((2,len(q)),np.nan)
    eff = np.zeros((5,len(pair),1024))
    offset = np.zeros((5,len(pair)))
    models,coeff = [],[]
    site_area = np.empty(1024,dtype="<U2")
    for area,(a,b) in zip(AREAS,CHANNELS[animal]):
        site_area[a-1:b] = area
    args = (animal,raw,pre_sq,sign,q,y)
    for k in range(5):
        test = fold==k
        train = ~test
        rng = np.random.default_rng(831+k)
        inner = (repeat_inner(stim,group,train,3,rng) if repeat_cv else
                 grouped_folds(q,group,train,3,rng))
        loss = np.zeros(len(CS))
        for j in range(3):
            val = inner==j
            fit_rows = train & ~val
            x,_,_,_ = prepare(*args,fit_rows,qc)
            for h,beta in enumerate(path_fit(x[fit_rows],y[fit_rows],CS)):
                loss[h] += np.logaddexp(0,(1-2*y[val])*(x[val]@beta)).sum()
        c = CS[np.argmin(loss)]
        x,ids,centre,scale = prepare(*args,train,qc)
        (beta,) = path_fit(x[train],y[train],[c])
        w = beta/scale
        eff[k][:,ids] = sign[:,ids]*w
        offset[k] = np.sum(centre*eff[k][:,ids],axis=1)
        late[test] = x[test]@beta
        for window,out in ((0,pre),(2,None)):
            scores = np.sum(raw[test,window,:]*eff[k,q[test]],axis=1)-offset[k,q[test]]
            if out is not None:
                out[test] = scores
            else:
                np.testing.assert_allclose(scores,late[test],rtol=1e-9,atol=1e-8)
        active = np.abs(beta)>1e-10
        counts = {area:int(np.sum((site_area[ids]==area)&active)) for area in AREAS}
        assert min(counts.values())>0
        models.append(dict(animal=animal,fold=k+1,C=c,n_sites=len(ids),n_active=int(active.sum()),
                           n_active_V1=counts["V1"],n_active_V4=counts["V4"],
                           n_active_IT=counts["IT"],n_train=train.sum(),n_test=test.sum()))
        coeff.extend(dict(animal=animal,fold=k+1,site=i+1,area=site_area[i],standardized_beta=b,
                          raw_weight=ww,scale=s,
                          n_positive_layouts=int(np.sum(sign[:,i]==1)),
                          n_negative_layouts=int(np.sum(sign[:,i]==-1)),
                          n_masked_layouts=int(np.sum(sign[:,i]==0)))
                     for i,b,ww,s in zip(ids,beta,w,scale))
        print(animal,"fold",k+1,"C",c,"active sites",counts,flush=True)
    assert np.isfinite(late).all() and np.isfinite(pre).all()
    bins = time_scores(animal,trial,stim,fold,q,eff,offset,late)
    vc = bootstrap_curve(animal,np.c_[pre,late,bins],y,q)
    rows = [dict(animal=animal,trial=t+1,stimulus=s+1,layout=g+1,block=b+1,
                 fold=f+1,target=OBJECTS[v],prestimulus=p,late=l)
            for t,s,g,b,f,v,p,l in zip(trial,stim,q,block,fold,y,pre,late)]
    return vc,models,coeff,rows


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("animal",choices=("N","F"))
    p.add_argument("--repeat-cv",action="store_true",help="Hold out repeats of each stimulus")
    args = p.parse_args()
    for rows,key in zip(run(args.cache_root,args.animal,args.qc,repeat_cv=args.repeat_cv),
                        ("timecourses","models","weights","scores")):
        save_csv(args.output/f"{args.animal}_pooled_hybrid_attention_{key}.csv",rows)
