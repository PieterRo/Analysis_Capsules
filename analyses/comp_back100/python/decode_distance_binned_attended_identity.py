"""Repeat-held-out decoding by animal distance, with matched background sensitivity."""
import argparse
import csv
from pathlib import Path

import numpy as np

from decode_distant_background_attended_identity import distant_mask
from decode_rf_attention_noise import CHANNELS, CS, response, visually_responsive
from decode_site_balanced_identity import cellweights, fit_path, folds
from fit_animal_orientation import save_csv

STEM = "CompBack100_attended_identity_by_RF_distance"
AREAS = ("V1","V4")
BINS = ("On animal","0-<2 deg",">=2 deg","2-<4 deg",">=4 deg")
NEAR,FAR = BINS[1:3]
MIN_AVAILABLE = 3
MIN_MATCHED = 5


def masks_for(root,animal,pair,qc):
    far,dist,bg,roles = distant_mask(root,animal,pair,qc,return_background=True)
    return dict(zip(BINS,(roles!=0,bg&(dist<2),far,far&(dist<4),bg&(dist>=4))))


def geometry(animal,masks):
    rows = []
    for area,(a,b) in zip(AREAS,CHANNELS[animal][:2]):
        local = {key:m[:,a-1:b] for key,m in masks.items()}
        near_far = local[NEAR].any(axis=1)&local[FAR].any(axis=1)
        for key,m in local.items():
            lengths = m.sum(axis=1)
            n = (lengths>0).sum()
            row = dict(animal=animal,area=area,bin=key,n_geometry_quartets=n,
                       n_empty_quartets=len(m)-n,n_geometry_sites=m.any(axis=0).sum(),
                       mean_rf_when_covered=lengths[lengths>0].mean() if n else 0,
                       near_far_common_quartets=near_far.sum())
            print(row,flush=True)
            rows.append(row)
    return rows


def features(raw,pre,qs,ys,bgs,masks,train,val,animal,seed):
    assert not np.any(train&val)
    threshold = .7 if animal=="N" else .5
    initially = []
    for m in masks:
        keep = visually_responsive(0,raw,pre,m,qs,train,threshold)
        keep &= np.isfinite(raw[train]).all(axis=(0,1))
        keep &= m[qs[train]].any(axis=0)
        n = m[qs[train]].sum(axis=0)
        v = raw[train,2,:]
        center = np.where(m[qs[train]],v,0).sum(axis=0)/np.maximum(n,1)
        sd = np.sqrt(np.where(m[qs[train]],(v-center)**2,0.).sum(axis=0)/np.maximum(n,1))
        initially.append(m&keep&(sd>1e-10))
    admitted = np.logical_and.reduce([m.any(axis=1) for m in initially])
    minimum = np.min([m.sum(axis=1) for m in initially],axis=0)
    if not np.any(train & admitted[qs]) or not np.any(val & admitted[qs]):
        return None
    choices = []
    rng = np.random.default_rng(seed)
    for m in initially:
        chosen = np.zeros_like(m)
        for j in np.flatnonzero(admitted):
            use = np.flatnonzero(m[j])
            # Training selected the usable sites; the subsampling itself uses
            # only geometry and a fixed RNG, never held-out data or labels.
            chosen[j,rng.permutation(use)[:minimum[j]]] = True
        choices.append(chosen)
    if len(choices)>1:
        np.testing.assert_array_equal(choices[0].sum(axis=1),choices[1].sum(axis=1))
    tr,te = train&admitted[qs],val&admitted[qs]
    w = cellweights(qs,ys,bgs,tr)
    xs,saved = [],[]
    v = raw[:,2,:]
    for m in choices:
        take = m[qs]
        count = w[:,None]*take[tr]
        den = count.sum(axis=0)
        mean = (count*v[tr]).sum(axis=0)/np.maximum(den,1e-30)
        sd = np.sqrt((count*(v[tr]-mean)**2).sum(axis=0)/np.maximum(den,1e-30))
        has = take[tr|te].any(axis=0)
        learn = (sd>1e-10)&(den>0)&np.isfinite(sd)
        assert learn[has].all(), "A retained RF has no training variance"
        norm = np.where(learn,sd,1)
        x = np.where(take[:,has]&learn[has],(v[:,has]-mean[has])/norm[has],0)
        assert np.isfinite(x[tr|te]).all() and x.shape[1]>0
        assert np.count_nonzero(x[~take[:,has]])==0
        xs.append(x)
        saved.append(np.flatnonzero(has))
    return xs,saved,tr,te,w/w.mean(),minimum


def accuracy_by_q(q,y,bg,score):
    good = np.isfinite(score)
    out = []
    for j in np.unique(q[good]):
        take = good&(q==j)
        vals = [np.mean((score[take&(y==a)&(bg==b)]>=0)==a) for a in (0,1) for b in (0,1)]
        assert np.isfinite(vals).all()
        out.append((j,float(np.mean(vals)),int(take.sum())))
    return out


def fit_comparison(raw,pre,q,y,bg,fold,stim,block,trial,masks,bins,animal,area,first,name):
    common = np.logical_and.reduce([m.any(axis=1) for m in masks])
    geometry_n = common.sum()
    minimum = MIN_MATCHED if len(masks)>1 else MIN_AVAILABLE
    if geometry_n<minimum:
        print(animal,area,name,bins,"insufficient geometric quartets",geometry_n,flush=True)
        return [],[],[],[dict(animal=animal,area=area,comparison=name,bin=b,
                            status="sparse geometry",n_quartets=0) for b in bins]
    predicted = np.full((len(q),len(masks)),np.nan)
    models,coverage = [],[]
    for k in range(5):
        train,test = (fold!=k)&common[q],(fold==k)&common[q]
        assert not np.intersect1d(trial[train],trial[test]).size
        inner = folds(stim,block,train,3,830+k)
        loss = np.zeros((len(masks),3,len(CS)))
        failed = False
        for j in range(3):
            f = features(raw,pre,q,y,bg,masks,train&(inner!=j),inner==j,animal,83000+k*10+j)
            if f is None:
                failed = True
                break
            xs,_,tr,val,w,_ = f
            wv = cellweights(q,y,bg,val)
            for a,x in enumerate(xs):
                for ci,(beta,intercept) in enumerate(fit_path(x[tr],y[tr],w,CS)):
                    z = x[val]@beta+intercept
                    loss[a,j,ci] = np.average(np.logaddexp(0,(1-2*y[val])*z),weights=wv)
        f = features(raw,pre,q,y,bg,masks,train,test,animal,70000+k) if not failed else None
        if f is None:
            print(animal,area,name,bins,"insufficient training-selected support in fold",k+1,flush=True)
            return [],[],[],[dict(animal=animal,area=area,comparison=name,bin=b,
                                status="sparse after site screening",n_quartets=0) for b in bins]
        xs,sites,tr,te,w,ns = f
        for a,x in enumerate(xs):
            avg = loss[a].mean(axis=0)
            best = np.argmin(avg)
            se = loss[a,:,best].std(ddof=1)/np.sqrt(3)
            c = CS[np.flatnonzero(avg<=avg[best]+se+1e-12)[0]]
            (beta,intercept), = fit_path(x[tr],y[tr],w,(c,))
            predicted[te,a] = x[te]@beta+intercept
            models.append(dict(animal=animal,area=area,comparison=name,bin=bins[a],fold=k+1,
                               C=c,n_sites=len(sites[a]),n_active=np.count_nonzero(beta),
                               n_train=tr.sum(),n_test=te.sum(),
                               sites=" ".join(map(str,first+sites[a]))))
            for j in np.unique(q[te]):
                coverage.append(dict(animal=animal,area=area,comparison=name,bin=bins[a],
                                     fold=k+1,layout=j+1,rf_count=ns[j]))
    layouts,status = [],[]
    for a,b in enumerate(bins):
        point = accuracy_by_q(q,y,bg,predicted[:,a])
        nc = len(point)
        print(animal,area,name,b,"usable quartets",nc,flush=True)
        status.append(dict(animal=animal,area=area,comparison=name,bin=b,
                           status="ok" if nc>=minimum else "sparse after site screening",
                           n_quartets=nc))
        if nc>=minimum:
            layouts.extend(dict(animal=animal,area=area,comparison=name,bin=b,layout=j+1,
                                accuracy=v,n_trials=n) for j,v,n in point)
    return models,coverage,layouts,status


def run(root,animal,qc,geometry_only=False):
    raw,pre,pair,q,y,_,block,stim,trial = response(root,root/"rf_attention_noise",animal)
    masks = masks_for(root,animal,pair,qc)
    geo = geometry(animal,masks)
    if geometry_only:
        return geo,[],[],[],[]
    assert (np.bincount(stim,minlength=pair.size)[pair]>=5).all()
    bg_map = np.empty(pair.size,dtype=int)
    bg_map[pair.ravel()] = np.indices(pair.shape)[2].ravel()
    bg = bg_map[stim]
    fold = folds(stim,block,np.ones(len(q),bool),5,5123)
    result = ([],[],[],[])
    for area,(lo,hi) in zip(AREAS,CHANNELS[animal][:2]):
        local = {k:v[:,lo-1:hi] for k,v in masks.items()}
        for name,bins in [("Available",(b,)) for b in BINS[1:]]+[("Matched",(NEAR,FAR))]:
            fits = fit_comparison(raw[:,:,lo-1:hi],pre[:,lo-1:hi],q,y,bg,fold,stim,
                                  block,trial,[local[b] for b in bins],bins,animal,area,lo,name)
            for col,part in zip(result,fits):
                col.extend(part)
    return geo,*result


def read(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def add_existing_on_animal(source):
    base = "CompBack100_RF_role_balanced_attended_identity"
    trials = read(source/f"{base}_trials.csv")
    quarters = read(source/f"{base}_layout_metrics.csv")
    weights = read(source/f"{base}_weights.csv")
    old = read(source/f"{base}_summary.csv")
    rows = []
    for a in "NF":
        for area in AREAS:
            key = (a,area)
            src = next(r for r in old if (r["animal"],r["area"])==key and r["metric"]=="Balanced accuracy")
            qq = [r for r in quarters if (r["animal"],r["area"])==key]
            t = {int(r["trial"]) for r in trials if (r["animal"],r["area"])==key}
            used_weights = [r for r in weights if (r["animal"],r["area"])==key]
            n = {int(r["site"]) for r in used_weights}
            rf_per_q = sum(2*float(r["test_layouts_per_rf_role"]) for r in used_weights)/(
                len(qq)*len({r["fold"] for r in used_weights}))
            v = np.array([float(r["Balanced accuracy"]) for r in qq])
            point = v.mean()
            np.testing.assert_allclose(point,float(src["estimate"]),atol=1e-12)
            draw = np.random.default_rng(1284).integers(len(v),size=(5000,len(v)))
            b = v[draw].mean(axis=1)
            lo,hi = np.quantile(b,[.025,.975])
            rows.append(dict(animal=a,area=area,comparison="Available",bin=BINS[0],status="ok",
                             accuracy=point,sem=b.std(ddof=1),low95=lo,high95=hi,n_quartets=len(v),
                             n_trials=len(t),n_sites=len(n),mean_rf_per_quartet=rf_per_q))
    return rows


def summarize(models,coverage,layouts,status,source):
    rows = add_existing_on_animal(source)
    contrast = []
    for r in status:
        a = {k:r[k] for k in ("animal","area","comparison","bin")}
        match = lambda t: all(t[k]==v for k,v in a.items())
        local = [t for t in layouts if match(t)]
        v = np.array([t["accuracy"] for t in local])
        if r["status"]!="ok":
            rows.append(dict(**a,status=r["status"],accuracy="",sem="",low95="",high95="",
                             n_quartets=r["n_quartets"],n_trials="",n_sites="",mean_rf_per_quartet=""))
            continue
        draw = np.random.default_rng(1284).integers(len(v),size=(5000,len(v)))
        b = v[draw].mean(axis=1)
        lo,hi = np.quantile(b,[.025,.975])
        ns = {int(s) for t in models if match(t) for s in t["sites"].split()}
        rf = [t["rf_count"] for t in coverage if match(t)]
        row = dict(**a,status="ok",accuracy=v.mean(),sem=b.std(ddof=1),low95=lo,high95=hi,
                   n_quartets=len(v),n_trials=sum(t["n_trials"] for t in local),n_sites=len(ns),
                   mean_rf_per_quartet=np.mean(rf))
        print(row,flush=True)
        rows.append(row)
    for animal in "NF":
        for area in AREAS:
            sub = [[r for r in layouts if (r["animal"],r["area"],r["comparison"],r["bin"])==
                    (animal,area,"Matched",b)] for b in (NEAR,FAR)]
            if not sub[0]:
                continue
            np.testing.assert_array_equal([r["layout"] for r in sub[0]],[r["layout"] for r in sub[1]])
            np.testing.assert_array_equal([r["n_trials"] for r in sub[0]],[r["n_trials"] for r in sub[1]])
            dd = np.array([f["accuracy"]-n["accuracy"] for n,f in zip(*sub)])
            d = np.random.default_rng(1284).integers(len(dd),size=(5000,len(dd)))
            lo,hi = np.quantile(dd[d].mean(axis=1),[.025,.975])
            row = dict(animal=animal,area=area,far_minus_near=dd.mean(),low95=lo,high95=hi,n_quartets=len(dd))
            print(row,flush=True)
            contrast.append(row)
    return rows,contrast


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("on_animal_source",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--geometry-only",action="store_true")
    a = p.parse_args()
    res = [run(a.cache_root,animal,a.qc,a.geometry_only) for animal in "NF"]
    geo,models,coverage,layouts,status = [x[0]+x[1] for x in zip(*res)]
    if a.geometry_only:
        output = [("geometry_preview",geo)]
    else:
        rows,contrast = summarize(models,coverage,layouts,status,a.on_animal_source)
        output = [("geometry",geo),("models",models),("fold_coverage",coverage),
                  ("quartet_accuracy",layouts),("summary",rows),("matched_contrast",contrast)]
    for suffix,data in output:
        if data:
            save_csv(a.output/f"{STEM}_{suffix}.csv",data)
