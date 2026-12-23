"""Fit the same models to physically matched, bitmap-validated back_grid4 poses."""
import csv
from pathlib import Path
import sys

import h5py
import numpy as np
from cache_city import paths, selected, trial_info
from sameobj_city import build_layouts
from fit_animal_orientation import make_folds, site_gate, design, fit_cv, bootstrap_tables, save_csv


def load_grid(animal, geom):
    ds = "back_grid4"
    trials = trial_info(animal, ds)
    tindex = selected(ds, trials)
    layouts = build_layouts(animal, ds, trials[tindex])
    match, rows, info = [], [], []
    for (meta, code1, code2) in layouts:
        _, _, prim, cue, (s, first, second), _ = meta
        axis = [first, second] if prim == 0 else [second, first]
        recorded = [s.real, s.imag, axis[0].real, axis[0].imag, axis[1].real, axis[1].imag]
        compatible = []
        for g in geom:
            if g["monkey"] != animal or not int(g["unique_pose"]):
                continue
            k = ["cue_x", "cue_y", "crocodile_end_x", "crocodile_end_y",
                 "monkey_image_end_x", "monkey_image_end_y"]
            if np.allclose([float(g[v]) for v in k], recorded, atol=1e-5, rtol=0):
                assert int(g["primary"]) == prim+1 and int(g["primary_cue"]) == cue+1
                compatible.append(g)
        if not compatible:
            continue
        assert len(compatible) == 1
        rows.append(compatible[0])
        target_trials = (code2, code1) if prim == 0 else (code1, code2)
        s0 = len(rows)*2-2
        for obj, indexes in enumerate(target_trials):
            match.extend((int(tindex[v]), s0+obj) for v in indexes)
            info.append((animal, int(compatible[0]["quartet"]), obj+1, len(indexes)))
    assert len(rows) >= 20
    print(animal, "bitmap-verified matched placements",len(rows), "trials",len(match),flush=True)
    assert len({i for i, _ in match})==len(match)
    pair = np.arange(2*len(rows)).reshape(-1,2,1)
    _,norm,_ = paths(animal, ds)
    sites = np.arange(768,1024) if animal=="N" else np.arange(512,832)
    w = np.zeros((3,2*len(rows),len(sites)))
    ss = np.zeros_like(w)
    ct = np.zeros_like(w)
    windows = (slice(0,201), slice(240,441), slice(500,700))
    with h5py.File(norm, "r") as f:
        activity=f["normMUA"]
        assert activity.shape==(700,len(trials),1024)
        for j,(t,k) in enumerate(sorted(match)):
            sample=activity[:,t,sites[0]:sites[-1]+1]
            for i,win in enumerate(windows):
                q=sample[win]
                valid=np.isfinite(q).all(axis=0)
                w[i,k,valid]+=q[:,valid].mean(axis=0)
                ss[i,k,valid]+=(q[:,valid]**2).mean(axis=0)
                ct[i,k,valid]+=1
            if (j+1)%1000==0:
                print(animal,j+1,"/",len(match),flush=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        return rows,pair,sites+1,w/ct,ss/ct,ct,info


def main(path, output):
    geom=list(csv.DictReader(Path(path).open()))
    rng=np.random.default_rng(202)
    rows, counts = [], []
    for animal in "NF":
        geom_use,pair,sites,m,ms,ct,info=load_grid(animal,geom)
        counts.extend(dict(animal=a,bitmap_pair=i,foreground=o,n_trials=n) for a,i,o,n in info)
        x, blocks, placement=design(geom_use)
        # back_grid4 only has the city background and the same anatomical cue
        # endpoints throughout; constant columns are removed within each fit.
        fold=make_folds(placement,5123)
        cutoff=.7 if animal=="N" else .5
        gates=[site_gate(m,ms,ct,pair[fold!=k],cutoff) for k in range(5)]
        y=m[-1,pair].mean(axis=2)
        bad=~np.isfinite(y).all(axis=(0,1))
        gates=[(g & ~bad,sd) for g,sd in gates]
        print(animal,"grid fold site counts", [mask.sum() for mask,_ in gates],flush=True)
        err,null=fit_cv(x,y,blocks,fold,gates,1)
        for r in bootstrap_tables(err,null,placement,rng):
            rows.append(dict(animal=animal,n_quartets=len(geom_use),**r))
        save_csv(output / f"{animal}_grid_placements.csv", geom_use)
    order=np.argsort([r["p_bootstrap"] for r in rows])
    adj=np.maximum.accumulate([(len(order)-k)*rows[i]["p_bootstrap"] for k,i in enumerate(order)])
    for i,a in zip(order,adj):
        rows[i]["p_holm"]=min(1.,a)
    save_csv(output / "grid_heldout.csv",rows)
    save_csv(output / "grid_trial_counts.csv",counts)


if __name__=="__main__":
    main(sys.argv[1],Path(sys.argv[2]))
