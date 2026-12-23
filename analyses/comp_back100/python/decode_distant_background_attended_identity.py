"""Attended-animal decoding with background RF centers >=2 deg from both objects."""
import argparse
import csv
from pathlib import Path

import numpy as np
from matplotlib.path import Path as Polygon
from scipy.io import loadmat

from audit_animal_pose import PAPER, Template, polygon
from decode_rf_attention_noise import CHANNELS, CS, response, rf_objects, visually_responsive
from decode_site_balanced_identity import cellweights, fit_path, folds
from fit_animal_orientation import META, OBJECTS, save_csv

PPD = {"N":28.9,"F":26.9}
DEGREES = 2.
AREAS = ("V1","V4")
STEM = "CompBack100_distant_background_attended_identity_2deg"


def edge_distance(points,vertices):
    a = vertices
    vec = np.roll(vertices,-1,axis=0)-a
    square = (vec**2).sum(axis=1)
    keep = square>0
    a,vec,square = a[keep],vec[keep],square[keep]
    d = points[:,None,:]-a
    t = np.clip(np.einsum("nvi,vi->nv",d,vec)/square,0,1)
    return np.sqrt(np.min(np.sum((d-t[...,None]*vec)**2,axis=2),axis=1))


def distant_mask(root,animal,pair,qc,*,return_background=False):
    rf = loadmat(META/"data_mat"/f"THINGS_RF1s_{animal}.mat",
                 variable_names=("all_centrex","all_centrey"))
    points = np.column_stack([rf[k].ravel() for k in ("all_centrex","all_centrey")])
    assert points.shape==(1024,2)
    valid = np.isfinite(points).all(axis=1)&(abs(points)<=[512,384]).all(axis=1)
    with qc.open(newline="") as src:
        bad = [int(r["SiteGlobal"])-1 for r in csv.DictReader(src) if r["Monkey"]==animal]
    valid[bad] = False
    with (root/"compback100_pose_verified.csv").open(newline="") as src:
        geo = [r for r in csv.DictReader(src) if r["monkey"]==animal]
    with (root/"compback100_prf/CompBack100_pRF_mask_audit.csv").open(newline="") as src:
        audit = [r for r in csv.DictReader(src) if r["animal"]==animal]
    assert len(geo)==len(pair) and len(audit)==2*len(pair)
    assert min(float(r["mask_union_iou"]) for r in audit)>=.94
    raw = loadmat(PAPER/"Extras/monkeyN/_logs/temp_figs.mat",
                  simplify_cells=True)["temp_figures"]
    templates = [Template(raw[f"class{i}_complexity4"]) for i in (1,2)]
    bg = np.zeros((len(pair),1024),bool)
    distance = np.full(bg.shape,np.nan)
    np.testing.assert_allclose(edge_distance(np.array([[2,2],[9,9],[4,2.]]),
        np.array([[0,0],[4,0],[4,4],[0,4.]])),[2,np.sqrt(50),0])
    for k,row in enumerate(geo):
        assert int(row["quartet"])==k+1 and int(row["unique_pose"])==1
        start = complex(float(row["cue_x"]),float(row["cue_y"]))
        outside = np.ones(valid.sum(),bool)
        ds = np.full(valid.sum(),np.inf)
        masks = []
        for obj,tmp in zip(OBJECTS,templates):
            end = complex(float(row[obj+"_end_x"]),float(row[obj+"_end_y"]))
            z, _, _, _, _ = tmp.pose(start,end,int(row[obj+"_cue"])-1,
                                    bool(int(row[obj+"_reflected"])))
            vertices = np.c_[z.real,z.imag]
            outside &= ~Polygon(vertices).contains_points(points[valid])
            ds = np.minimum(ds,edge_distance(points[valid],vertices))
            masks.append(polygon(z))
        assert (masks[0]&masks[1]).sum()==int(row["overlap_px"])
        bg[k,valid] = outside
        distance[k,valid] = ds/PPD[animal]
    roles,old_bg = rf_objects(animal,pair,root,qc,return_background=True)
    np.testing.assert_array_equal(bg,old_bg)
    keep = bg&(distance>=DEGREES)
    assert (distance[keep]>=DEGREES).all()
    return (keep,distance,bg,roles) if return_background else (keep,distance)


def coverage_rows(animal,mask):
    channels = [mask[:,a-1:b] for a,b in CHANNELS[animal][:2]]
    count = np.column_stack([m.sum(axis=1) for m in channels])
    common = (count>0).all(axis=1)
    for i,area in enumerate(AREAS):
        print(animal,area,"unique geometry-eligible sites",channels[i].any(axis=0).sum(),
              "empty layouts",(count[:,i]==0).sum(),"mean RFs in common layouts",
              round(count[common,i].mean(),2),flush=True)
    print(animal,"geometry-common quartets",common.sum(),"of",len(common),flush=True)
    rows = [dict(animal=animal,layout=j+1,geometry_common=int(common[j]),n_V1=int(c[0]),
                 n_V4=int(c[1])) for j,c in enumerate(count)]
    return rows,common


def selected_features(raw,pre_sq,mask,q,train,animal):
    selected = []
    for first,last in CHANNELS[animal][:2]:
        r = raw[:,:,first-1:last]
        on = mask[:,first-1:last]
        keep = visually_responsive(0,r,pre_sq[:,first-1:last],on,q,train,
                                    .7 if animal=="N" else .5)
        keep &= np.isfinite(r[train]).all(axis=(0,1))
        keep &= on[np.unique(q[train])].any(axis=0)
        # A truly constant site cannot be used even if an earlier window
        # made it pass the visual-response screen.
        n = on[q[train]].sum(axis=0)
        late = r[train,2,:]
        s = np.where(on[q[train]],late,0.)
        mu = s.sum(axis=0)/np.maximum(n,1)
        sd = np.sqrt(np.where(on[q[train]],(late-mu)**2,0.).sum(axis=0)/np.maximum(n,1))
        keep &= sd>1e-10
        selected.append(np.flatnonzero(keep)+first-1)
    return selected


def fit_features(raw,pre_sq,mask,q,y,bg,train,val,animal):
    assert not np.any(train&val)
    sites = selected_features(raw,pre_sq,mask,q,train,animal)
    while True:
        n = np.column_stack([mask[:,ix].sum(axis=1) for ix in sites])
        common = (n>0).all(axis=1)
        tr,te = train&common[q],val&common[q]
        assert tr.any() and te.any()
        w = cellweights(q,y,bg,tr)
        result,new = [],[]
        for ix in sites:
            use = mask[:,ix][q]
            x = raw[:,2,:][:,ix]
            weights = w[:,None]*use[tr]
            den = weights.sum(axis=0)
            center = np.where(use[tr],x[tr],0.).T@w/np.maximum(den,1e-30)
            sd = np.sqrt((weights*(x[tr]-center)**2).sum(axis=0)/np.maximum(den,1e-30))
            keep = (sd>1e-10)&(den>0)&np.isfinite(sd)
            new.append(ix[keep])
            result.append(np.where(use[:,keep],(x[:,keep]-center[keep])/sd[keep],0.))
        if all(np.array_equal(a,b) for a,b in zip(sites,new)):
            break
        sites = new
    assert all(len(ix)>0 for ix in sites)
    assert all(np.isfinite(x[tr|te]).all() for x in result)
    assert all(np.count_nonzero(x[~mask[:,ix][q]])==0 for x,ix in zip(result,sites))
    return result,sites,tr,te,w/w.mean(),n


def run(root,animal,qc,coverage_only=False):
    raw,pre_sq,pair,q,y,_,block,stim,trial = response(root,root/"rf_attention_noise",animal)
    mask,distance = distant_mask(root,animal,pair,qc)
    coverage,common = coverage_rows(animal,mask)
    if coverage_only:
        return coverage,[],[],[],[]
    bg_map = np.empty(pair.size,dtype=int)
    bg_map[pair.ravel()] = np.indices(pair.shape)[2].ravel()
    bg = bg_map[stim]
    n = np.bincount(stim,minlength=pair.size)
    keep = (common&(n[pair].min(axis=(1,2))>=5))[q]
    raw,pre_sq,q,y,bg,block,stim,trial = [a[keep] for a in (raw,pre_sq,q,y,bg,block,stim,trial)]
    assert len(np.unique(trial))==len(trial)
    fold = folds(stim,block,np.ones(len(q),bool),5,5123)
    score = np.full((len(q),2),np.nan)
    rows,weights,fold_coverage = [],[],[]
    for k in range(5):
        train,test = fold!=k,fold==k
        assert not np.intersect1d(trial[train],trial[test]).size
        inner = folds(stim,block,train,3,830+k)
        loss = np.zeros((2,3,len(CS)))
        for j in range(3):
            x,_,tr,val,w,_ = fit_features(raw,pre_sq,mask,q,y,bg,train&(inner!=j),
                                          inner==j,animal)
            wv = cellweights(q,y,bg,val)
            for a,x0 in enumerate(x):
                for ci,(beta,intercept) in enumerate(fit_path(x0[tr],y[tr],w,CS)):
                    z = x0[val]@beta+intercept
                    loss[a,j,ci] = np.average(np.logaddexp(0,(1-2*y[val])*z),weights=wv)
        x,sites,tr,te,w,counts = fit_features(raw,pre_sq,mask,q,y,bg,train,test,animal)
        for j,c in enumerate(counts):
            fold_coverage.append(dict(animal=animal,fold=k+1,layout=j+1,n_V1=c[0],n_V4=c[1],
                                      used=int(np.any(te&(q==j)))))
        for a,x0 in enumerate(x):
            avg = loss[a].mean(axis=0)
            best = np.argmin(avg)
            se = loss[a,:,best].std(ddof=1)/np.sqrt(3)
            c = CS[np.flatnonzero(avg<=avg[best]+se+1e-12)[0]]
            (beta,intercept), = fit_path(x0[tr],y[tr],w,(c,))
            score[te,a] = x0[te]@beta+intercept
            row = dict(animal=animal,area=AREAS[a],fold=k+1,C=c,n_sites=len(sites[a]),
                       n_active=np.count_nonzero(beta),n_train=tr.sum(),n_test=te.sum(),
                       n_test_layouts=len(np.unique(q[te])),
                       mean_rf_per_test_quartet=counts[np.unique(q[te]),a].mean())
            print(row,flush=True)
            rows.append(row)
            weights.extend(dict(animal=animal,area=AREAS[a],fold=k+1,site=s+1,weight=b)
                           for s,b in zip(sites[a],beta))
    use = np.isfinite(score).all(axis=1)
    np.testing.assert_array_equal(np.isfinite(score[:,0]),np.isfinite(score[:,1]))
    # Matched trial coverage in both areas, and no incomplete condition per layout.
    cellweights(q,y,bg,use)
    trials = [dict(animal=animal,trial=t+1,layout=j+1,stimulus=s+1,attended=v,background=b,
                   fold=k+1,score_V1=z[0],score_V4=z[1])
              for t,j,s,v,b,k,z in zip(trial[use],q[use],stim[use],y[use],bg[use],fold[use],score[use])]
    return coverage,rows,weights,fold_coverage,trials


def summarize(trials,models,weights,geometry):
    out = []
    for animal in "NF":
        rows = [r for r in trials if r["animal"]==animal]
        _,q = np.unique([r["layout"] for r in rows],return_inverse=True)
        y = np.array([r["attended"] for r in rows])
        bg = np.array([r["background"] for r in rows])
        cond = 4*q+2*y+bg
        n = q.max()+1
        counts = np.bincount(cond,minlength=n*4)
        draw = np.random.default_rng(1284).integers(n,size=(5000,n))
        for area in AREAS:
            z = np.array([r[f"score_{area}"] for r in rows])
            acc = np.bincount(cond,weights=(z>=0)==y,minlength=n*4)/counts
            by_q = acc.reshape(-1,4).mean(axis=1)
            b = by_q[draw].mean(axis=1)
            lo,hi = np.quantile(b,[.025,.975])
            params = [r for r in models if (r["animal"],r["area"])==(animal,area)]
            sites = {r["site"] for r in weights if (r["animal"],r["area"])==(animal,area)}
            geom = [r for r in geometry if r["animal"]==animal]
            row = dict(animal=animal,area=area,balanced_accuracy=by_q.mean(),sem=b.std(ddof=1),
                       low95=lo,high95=hi,n_trials=len(q),n_quartets=n,n_sites=len(sites),
                       sites_min=min(r["n_sites"] for r in params),
                       sites_max=max(r["n_sites"] for r in params),
                       mean_rf_per_quartet=np.average([r["mean_rf_per_test_quartet"] for r in params],
                                                     weights=[r["n_test_layouts"] for r in params]),
                       empty_geometry_layouts=sum(r[f"n_{area}"]==0 for r in geom),
                       geometry_common_layouts=sum(r["geometry_common"] for r in geom))
            out.append(row)
            print(row,flush=True)
    return out


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--coverage-only",action="store_true")
    a = p.parse_args()
    res = [run(a.cache_root,m,a.qc,a.coverage_only) for m in "NF"]
    geo,models,weights,coverage,trials = [t[0]+t[1] for t in zip(*res)]
    suffixes = [("geometry_coverage",geo)]
    if a.coverage_only:
        suffixes = [("geometry_preview",geo)]
    else:
        suffixes.extend((("models",models),("weights",weights),("fold_coverage",coverage),
                         ("trials",trials),("summary",summarize(trials,models,weights,geo))))
    for suffix,data in suffixes:
        save_csv(a.output/f"{STEM}_{suffix}.csv",data)
