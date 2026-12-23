"""Use RF-aligned late attention decoders to measure trial-residual coupling."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
from matplotlib.path import Path as Polygon
from scipy.io import loadmat
from sklearn.linear_model import LogisticRegression

from audit_animal_pose import PAPER, Template, polygon
from fit_animal_orientation import META, OBJECTS, load_compback, save_csv
from test_it_background_preference import CACHES


AREAS = ("V1", "V4", "IT")
PAIRS = ((0, 1), (0, 2), (1, 2))
CHANNELS = {"N": ((1,512),(513,768),(769,1024)),
            "F": ((1,512),(833,1024),(513,832))}
WINDOWS = np.array([[-200,0],[40,240],[300,499]])
CS = (.003, .01, .03, .1, .3)


def rf_objects(animal, pair, root, qc_file, *, return_background=False):
    p = META/"data_mat"/f"THINGS_RF1s_{animal}.mat"
    fields = ("all_centrex", "all_centrey")
    rf = loadmat(p, variable_names=fields)
    centers = np.column_stack([rf[k].ravel() for k in fields])
    assert centers.shape == (1024, 2)
    valid = np.isfinite(centers).all(axis=1) & (np.abs(centers)<=[512,384]).all(axis=1)
    with qc_file.open(newline="") as stream:
        exclusions = [int(r["SiteGlobal"])-1 for r in csv.DictReader(stream)
                      if r["Monkey"] == animal]
    valid[exclusions] = False
    with (root/"compback100_pose_verified.csv").open(newline="") as stream:
        geometry = [r for r in csv.DictReader(stream) if r["monkey"] == animal]
    raw = loadmat(PAPER/"Extras/monkeyN/_logs/temp_figs.mat",
                  simplify_cells=True)["temp_figures"]
    templates = [Template(raw[f"class{i}_complexity4"]) for i in (1,2)]
    with (root/"compback100_prf/CompBack100_pRF_mask_audit.csv").open(newline="") as stream:
        check = [r for r in csv.DictReader(stream) if r["animal"] == animal]
    assert len(geometry) == len(pair) and len(check) == 2*len(pair)
    assert min(float(r["mask_union_iou"]) for r in check) >= .94
    on = np.zeros((len(pair),2,1024),dtype=bool)
    for k,row in enumerate(geometry):
        assert int(row["quartet"]) == k+1 and int(row["unique_pose"]) == 1
        start = complex(float(row["cue_x"]),float(row["cue_y"]))
        masks = []
        for j,(obj,tmp) in enumerate(zip(OBJECTS,templates)):
            end = complex(float(row[obj+"_end_x"]),float(row[obj+"_end_y"]))
            z, _, _, _, _ = tmp.pose(start,end,int(row[obj+"_cue"])-1,
                                    bool(int(row[obj+"_reflected"])))
            on[k,j,valid] = Polygon(np.c_[z.real,z.imag]).contains_points(centers[valid])
            masks.append(polygon(z))
        assert (masks[0]&masks[1]).sum() == int(row["overlap_px"])
    obj = np.where(on[:,0] & ~on[:,1], -1, np.where(on[:,1] & ~on[:,0], 1, 0))
    for name,(first,last) in zip(AREAS,CHANNELS[animal]):
        v = obj[:,first-1:last]
        print(animal,name,"RF sites with usable layouts",np.any(v!=0,axis=0).sum(),
              "switching animal across layouts",((v<0).any(axis=0)&(v>0).any(axis=0)).sum(),
              flush=True)
    if return_background:
        return obj, valid[None,:] & ~on.any(axis=1)
    return obj


def response(root, out, animal):
    mm, ms, ct, pair, native_it, total = load_compback(animal)
    with np.load(root/CACHES[animal]) as f:
        info, it = f["info"], f["mean"]
        np.testing.assert_array_equal(native_it,f["sites"])
    trial_stim = info[:,0].astype(int)-1
    np.testing.assert_array_equal(np.bincount(trial_stim),total)
    path = out/f"{animal}_trial_windows.npz"
    if path.exists():
        with np.load(path) as f:
            mean, pre_sq, trials = f["mean"], f["pre_sq"], f["trial"]
            np.testing.assert_array_equal(f["info"],info)
            np.testing.assert_array_equal(f["windows"],WINDOWS)
    else:
        meta = ("CompBack100/metadata/comp_back100_responses_3window_raw_N.mat"
                if animal == "N" else
                "FigaroCompBack100/metadata/figaro_comp_back100_responses_3window_raw.mat")
        with h5py.File(META/meta,"r") as f:
            g = f["OUT" if animal=="N" else "CACHE"]
            src = Path("".join(chr(c) for c in g["sourceTrialFile"][...].ravel()))
            np.testing.assert_array_equal(g["sampledTimeWindows"][...].T,WINDOWS)
        with h5py.File(src,"r") as f:
            meta = f["ALLMAT"][...].T
            trials = np.flatnonzero(meta[:,8]==1)
            np.testing.assert_array_equal(info,meta[trials])
            t = f["tb"][...].ravel()
            np.testing.assert_array_equal(t,np.arange(-200,500))
            samples = [slice(a+200,b+201) for a,b in WINDOWS]
            mean = np.empty((len(trials),3,1024))
            pre_sq = np.empty((len(trials),1024))
            for i,k in enumerate(trials):
                raw = f["ALLMUA"][:,k,:]
                for j,s in enumerate(samples):
                    mean[i,j] = raw[s].mean(axis=0)
                pre_sq[i] = (raw[samples[0]]**2).mean(axis=0)
                if (i+1)%500==0:
                    print(animal,"read",i+1,"trials",flush=True)
        np.savez(path,info=info,mean=mean,pre_sq=pre_sq,trial=trials,windows=WINDOWS)
    np.testing.assert_allclose(mean[:,:,native_it-1],it,atol=1e-8,rtol=1e-9)
    agg = np.zeros((len(total),3,len(native_it)))
    np.add.at(agg,trial_stim,mean[:,:,native_it-1])
    np.testing.assert_allclose((agg/total[:,None,None]).transpose(1,0,2),
                               mm,atol=1e-8,rtol=1e-9)
    _, block = np.unique(info[:,[10,9] if animal=="N" else [9]].astype(int),
                         axis=0,return_inverse=True)
    layout, foreground, background = np.indices(pair.shape).reshape(3,-1)[:,np.argsort(pair.ravel())]
    assert np.array_equal(background[trial_stim],info[:,7]-1)
    _, group = np.unique(np.c_[trial_stim,block],axis=0,return_inverse=True)
    return mean,pre_sq,pair,layout[trial_stim],foreground[trial_stim],group,block,trial_stim,trials


def grouped_folds(q, group, use, folds, rng):
    """Keep stimulus/block cells intact; distribute the cells of each quartet."""
    out = np.full(len(q),-1)
    for g in np.unique(q[use]):
        idx = q == g
        levels = np.unique(group[use & idx])
        assert len(levels) >= 2
        assignment = (np.arange(len(levels))+rng.integers(folds))%folds
        for cell, k in zip(rng.permutation(levels),assignment):
            out[use & (group==cell)] = k
    assert (out[use]>=0).all() and (out[~use]<0).all()
    return out


def visually_responsive(a, raw, pre_sq, signs, q, train, threshold):
    pre = raw[train,0].mean(axis=0)
    sd = np.sqrt(np.maximum(0,pre_sq[train].mean(axis=0)-pre**2))
    signal = raw[train,1:]
    if a<2:
        # Pool RF-on-object layouts separately for each animal and epoch.
        membership = signs[q[train]]
        levels = [(membership==role).astype(float) for role in (-1,1)]
    else:
        # IT uses the original best-quartet visual responsiveness criterion.
        levels = [(q[train]==k)[:,None].astype(float) for k in np.unique(q)]
    peak = np.full(pre.shape,-np.inf)
    for m in levels:
        n = m.sum(axis=0)
        mu = (signal*m[:,None,:]).sum(axis=0)/np.maximum(n,1)
        peak = np.maximum(peak,np.where(n>0,(mu-pre).max(axis=0),-np.inf))
    return (sd>0) & (peak>threshold*sd)


def features(a, raw, pre_sq, signs, q, y, train, threshold):
    keep = (visually_responsive(a,raw,pre_sq,signs,q,train,threshold) &
            np.isfinite(raw).all(axis=(0,1)) & (signs!=0).any(axis=0))
    raw = raw[:,:,keep]
    centers = np.zeros((signs.shape[0],raw.shape[2]))
    for k in range(len(centers)):
        take = train & (q==k)
        assert take.any(),"Training fold lacks a quartet"
        # Symmetric center when possible; no test responses enter it.
        centers[k] = np.mean([raw[take & (y==c),2].mean(axis=0)
                              for c in np.unique(y[take])],axis=0)
    switch = signs[q][:,keep]
    late = (raw[:,2]-centers[q])*switch
    pre = (raw[:,0]-centers[q])*switch
    sd = late[train].std(axis=0)
    local = sd > 1e-10
    keep[keep] = local
    return late[:,local]/sd[local], pre[:,local]/sd[local],keep,sd[local]


def fit(x,y,c):
    model = LogisticRegression(solver="saga",penalty="elasticnet",l1_ratio=.25,C=c,
                               fit_intercept=False,max_iter=4000,tol=2e-5,random_state=2704)
    model.fit(x,y)
    assert model.n_iter_.max()<model.max_iter,"Elastic-net fit did not converge"
    return model.coef_[0]


def residualize(s, group):
    sums = np.zeros((group.max()+1,*s.shape[1:]))
    np.add.at(sums,group,s)
    n = np.bincount(group)
    r = s - sums[group]/n[group,None,None]
    checks = np.zeros_like(sums)
    np.add.at(checks,group,r)
    np.testing.assert_allclose(checks,0,atol=1e-9)
    return r,n[group]>1


def summarize(animal, r, q):
    out = []
    rng = np.random.default_rng(4130+(animal=="F"))
    n = q.max()+1
    covariance = np.zeros((n,2,3,3))
    np.add.at(covariance,q,r[:,:,:,None]*r[:,:,None,:])
    count = rng.multinomial(n,np.full(n,1/n),size=20000)
    boot = np.einsum("bq,qwij->bwij",count,covariance)
    obs = covariance.sum(axis=0)
    for a,b in PAIRS:
        vals = obs[...,a,b]/np.sqrt(obs[...,a,a]*obs[...,b,b])
        draws = boot[...,a,b]/np.sqrt(boot[...,a,a]*boot[...,b,b])
        ests = [vals[0],vals[1],vals[1]-vals[0]]
        boots = [draws[:,0],draws[:,1],draws[:,1]-draws[:,0]]
        for window,val,dist in zip(("prestimulus","late","late_minus_pre"),ests,boots):
            lo,hi = np.quantile(dist,[.025,.975])
            out.append(dict(animal=animal,area_pair=f"{AREAS[a]}-{AREAS[b]}",
                            window=window,r=val,ci_low=lo,ci_high=hi,
                            bootstrap_sd=dist.std(ddof=1),n_trials=len(q),n_layouts=n))
    return out


def run(root, out, animal, qc_file):
    raw,pre_sq,pair,q,y,group,block,stim,trial = response(root,out,animal)
    signs = rf_objects(animal,pair,root,qc_file)
    select = np.ones(len(q),dtype=bool)
    fold = grouped_folds(q,group,select,5,np.random.default_rng(729+aidx(animal)))
    scores = np.full((len(q),2,3),np.nan)
    models,weights = [],[]
    for k in range(5):
        test = fold==k
        train = ~test
        inner = grouped_folds(q,group,train,3,np.random.default_rng(831+k))
        for a,(first,last) in enumerate(CHANNELS[animal]):
            ix = slice(first-1,last)
            args = (a,raw[:,:,ix],pre_sq[:,ix],signs[:,ix],q,y)
            t = .7 if animal=="N" else .5
            loss = np.zeros(len(CS))
            for j in range(3):
                val = inner==j
                fit_rows = train & ~val
                x,_,_,_ = features(*args,fit_rows,t)
                for ci,c in enumerate(CS):
                    beta = fit(x[fit_rows],y[fit_rows],c)
                    loss[ci] += np.logaddexp(0,(1-2*y[val])*(x[val]@beta)).sum()
            c = CS[np.argmin(loss)]
            x,p,keep,sd = features(*args,train,t)
            beta = fit(x[train],y[train],c)
            scores[test,:,a] = np.c_[p[test]@beta,x[test]@beta]
            active = np.abs(beta)>1e-10
            assert active.any()
            models.append(dict(animal=animal,area=AREAS[a],fold=k+1,C=c,n_sites=keep.sum(),
                               n_active=active.sum(),n_train=train.sum(),n_test=test.sum()))
            weights.extend(dict(animal=animal,area=AREAS[a],fold=k+1,site=site,weight=b,scale=s,
                                n_rf_layouts=(signs[:,site-1]!=0).sum())
                           for site,b,s in zip(np.flatnonzero(keep)+first,beta,sd))
        print(animal,"fold",k+1,[(m["area"],m["n_sites"],m["n_active"]) for m in models[-3:]],flush=True)
    assert np.isfinite(scores).all()
    aligned = scores*(2*y[:,None,None]-1)
    r, keep = residualize(aligned,group)
    np.testing.assert_allclose(r[~keep],0,atol=1e-10)
    assert (np.std(r[keep],axis=0)>0).all()
    accuracy = np.mean([((scores[y==lbl]>0)==lbl).mean(axis=0) for lbl in (0,1)],axis=0)
    accuracies = [dict(animal=animal,area=area,prestimulus=accuracy[0,a],
                       late=accuracy[1,a],n_trials=len(y))
                  for a,area in enumerate(AREAS)]
    print(animal,"trials",len(y),"matched repeated trials",keep.sum(),
          "balanced accuracy",accuracy,flush=True)
    rows = []
    for i in range(len(y)):
        row = dict(animal=animal,trial=trial[i]+1,stimulus=stim[i]+1,
                   layout=q[i]+1,block=block[i]+1,fold=fold[i]+1,
                   target_animal=OBJECTS[y[i]],has_repeats=int(keep[i]))
        for w,name in enumerate(("pre","late")):
            for a,area in enumerate(AREAS):
                row[f"{name}_{area}_score"] = aligned[i,w,a]
                row[f"{name}_{area}_residual"] = r[i,w,a]
        rows.append(row)
    return summarize(animal,r[keep],q[keep]),models,weights,accuracies,rows


def aidx(animal):
    return int(animal=="F")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc_file",type=Path)
    p.add_argument("--animal",choices=("N","F"),required=True)
    args = p.parse_args()
    res = run(args.cache_root,args.output,args.animal,args.qc_file)
    for rows,name in zip(res,("correlations","models","weights","accuracy","scores")):
        save_csv(args.output/f"{args.animal}_rf_attention_noise_{name}.csv",rows)
