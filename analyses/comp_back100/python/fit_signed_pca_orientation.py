"""Compare object orientation models with matched no-orientation models."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from audit_animal_pose import PAPER, Template
from fit_animal_orientation import (
    OBJECTS, bootstrap_tables, design, fit_predict, load_compback, make_folds,
    save_csv, site_gate,
)


TERMS = ("180", "360", "joint")


def build_angles(rows):
    source = PAPER / "Extras/monkeyN/_logs/temp_figs.mat"
    data = loadmat(source, simplify_cells=True)["temp_figures"]
    templates = [Template(data[f"class{i}_complexity4"]) for i in (1, 2)]
    theta, audit = np.zeros((len(rows), len(OBJECTS))), []
    for j, r in enumerate(rows):
        junction = complex(float(r["cue_x"]), float(r["cue_y"]))
        for k, (obj, t) in enumerate(zip(OBJECTS, templates)):
            end = complex(float(r[obj+"_end_x"]), float(r[obj+"_end_y"]))
            first = int(r[obj+"_cue"])-1
            reflected = bool(int(r[obj+"_reflected"]))
            orig, destination = t.cues[[first, 1-first]]
            vec = destination-orig
            cue_reference = t.cues[1]-t.cues[0]
            axis = t.long_axis
            if np.real(axis*np.conj(cue_reference)) < 0:
                axis = -axis
            assert np.real(axis*np.conj(cue_reference)) > 0
            if reflected:
                vec, axis, cue_reference = np.conj([vec, axis, cue_reference])
            scale = (end-junction)/vec
            signed = scale*axis
            realized_cue_direction = scale*cue_reference
            angle = np.angle(signed) % (2*np.pi)
            theta[j,k] = angle
            np.testing.assert_allclose(np.exp(2j*angle),
                                       np.exp(2j*float(r[obj+"_axis"])), atol=1e-10)
            np.testing.assert_allclose(realized_cue_direction/abs(realized_cue_direction),
                                       np.exp(1j*float(r[obj+"_direction"])), atol=1e-10)
            assert np.real(signed*np.conj(realized_cue_direction)) > 0
            audit.append(dict(animal=r["monkey"], layout=r["quartet"], object=obj,
                              theta_360_deg=np.degrees(angle), theta_180_deg=np.degrees(angle)%180,
                              reflected=int(reflected), pose_IoU=r["iou"]))
    return theta, audit


def compare_models(x, blocks, theta, y, fold, gates, controlled):
    # Each foreground identity is modeled separately, with the backgrounds
    # balanced in y. Test samples are complete placements in all models.
    h = {}
    for j, obj in enumerate(OBJECTS):
        th = theta[:,j]
        h[obj,"180"] = np.c_[np.cos(2*th), np.sin(2*th)]
        h[obj,"360"] = np.c_[np.cos(th), np.sin(th)]
        h[obj,"joint"] = np.c_[h[obj,"180"], h[obj,"360"]]
    cols = blocks["common"] + sum((blocks[o+"_controls"] for o in OBJECTS), [])
    controls = x[:,cols] if controlled else np.empty((len(x),0))
    errors = {(o,t):np.full(y.shape,np.nan) for o in OBJECTS for t in TERMS}
    null = np.full(y.shape, np.nan)
    for k, (site_mask, noise) in enumerate(gates):
        train, test = fold!=k, fold==k
        assert site_mask.any() and np.count_nonzero(test) > 0
        alpha = .10*train.sum()
        for foreground in range(2):
            yr = y[:,foreground][:,site_mask]
            actual = yr[test]
            baseline = yr[train].mean(axis=0)
            scale = noise[site_mask]**2
            indices = np.ix_(test,[foreground],site_mask)
            null[indices] = (((actual-baseline)**2)/scale)[:,None]
            for j,obj in enumerate(OBJECTS):
                other = OBJECTS[1-j]
                reduced = np.c_[controls, h[other,"joint"]] if controlled else controls
                estimate = fit_predict(reduced,yr,train,test,alpha) if reduced.shape[1] else baseline
                reduced_sse = (actual-estimate)**2
                for term in TERMS:
                    full = fit_predict(np.c_[reduced,h[obj,term]], yr, train, test, alpha)
                    errors[obj,term][indices] = ((reduced_sse-(actual-full)**2)/scale)[:,None]
    assert all(np.array_equal(np.isfinite(null),np.isfinite(v)) for v in errors.values())
    return errors,null


def dataset_inputs(dataset, animal, layout_rows, args):
    if dataset == "CompBack100":
        m,ms,ct,pair,sites,trial_count = load_compback(animal)
        select = np.array([int(r["quartet"])-1 for r in layout_rows])
        pair = pair[select]
        trials = int(trial_count[pair].sum())
    else:
        cache = args.grid_cache / f"{animal}_grid_late_cache.npz"
        with np.load(cache) as data:
            m,ms,ct,pair,sites = (data[k] for k in ("m","ms","ct","pair","sites"))
        with (args.grid_placements/"grid_trial_counts.csv").open(newline="") as stream:
            trials = sum(int(r["n_trials"]) for r in csv.DictReader(stream) if r["animal"]==animal)
    x, blocks, placement = design(layout_rows)
    fold = make_folds(placement,5123)
    cutoff = .7 if animal=="N" else .5
    y = m[-1,pair].mean(axis=2)
    bad = ~np.isfinite(y).all(axis=(0,1))
    gates = [site_gate(m,ms,ct,pair[fold!=k],cutoff) for k in range(5)]
    gates = [(mask & ~bad, sd) for mask,sd in gates]
    if dataset=="CompBack100" and args.verify_against:
        with np.load(args.verify_against/f"{animal}_heldout_fit_inputs.npz") as prev:
            for actual, key in [(x,"features"), (fold,"fold"), (placement,"placement"),
                                (pair,"pair"), (sites,"sites"), (y,"y"),
                                (np.stack([mask for mask,_ in gates]),"site_gates")]:
                np.testing.assert_array_equal(actual,prev[key])
    return x,blocks,placement,fold,gates,y,trials


def add_holm(rows, key, eligible):
    selected = [r for r in rows if eligible(r)]
    sorted_rows = sorted(selected,key=lambda r:r["p_bootstrap"])
    corrected = np.maximum.accumulate([(len(sorted_rows)-i)*r["p_bootstrap"]
                                        for i,r in enumerate(sorted_rows)])
    for r,p in zip(sorted_rows,corrected):
        r[key] = min(1.,p)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--verify-against",type=Path)
    p.add_argument("--grid-placements",type=Path)
    p.add_argument("--grid-cache",type=Path)
    args = p.parse_args()
    assert bool(args.grid_cache)==bool(args.grid_placements)
    with args.geometry.open(newline="") as stream:
        geometry = list(csv.DictReader(stream))
    datasets = ["CompBack100"] + (["back_grid4"] if args.grid_cache else [])
    estimates, angles, folds = [], [], []
    for dataset in datasets:
        for animal in "NF":
            if dataset=="CompBack100":
                g = [r for r in geometry if r["monkey"]==animal and int(r["unique_pose"])]
            else:
                with (args.grid_placements/f"{animal}_grid_placements.csv").open(newline="") as stream:
                    g = list(csv.DictReader(stream))
            assert all(int(r["unique_pose"]) for r in g)
            theta, audit = build_angles(g)
            angles.extend(dict(dataset=dataset,**r) for r in audit)
            x,blocks,placement,fold,gates,y,trials = dataset_inputs(dataset,animal,g,args)
            for row, split, key in zip(g,fold,placement):
                folds.append(dict(dataset=dataset,animal=animal,layout=row["quartet"],
                                  fold=int(split)+1,placement=int(key)+1))
            print(dataset,animal,len(g),"layouts",trials,"correct trials",
                  [int(mask.sum()) for mask,_ in gates],"sites by fold",flush=True)
            for model in ("orientation_only","geometry_controlled"):
                err,null = compare_models(x,blocks,theta,y,fold,gates,model=="geometry_controlled")
                n_sites = np.count_nonzero(np.isfinite(null).any(axis=(0,1)))
                assert n_sites=={("CompBack100","N"):137,("CompBack100","F"):207,
                                 ("back_grid4","N"):117,("back_grid4","F"):185}[dataset,animal]
                rng = np.random.default_rng(907+(animal=="F"))
                for item in bootstrap_tables(err,null,placement,rng):
                    estimates.append(dict(dataset=dataset,animal=animal,model=model,
                                          n_layouts=len(g),n_trials=trials,**item,p_holm=1.))
    for dataset in datasets:
        for model in ("orientation_only","geometry_controlled"):
            for contrast in (False,True):
                add_holm(estimates,"p_holm",lambda r: r["dataset"]==dataset and r["model"]==model and
                         (r["role"]=="attended-minus-unattended")==contrast)
    save_csv(args.output/"signed_pca_orientation_results.csv",estimates)
    save_csv(args.output/"signed_pca_angles.csv",angles)
    save_csv(args.output/"heldout_placement_folds.csv",folds)


if __name__=="__main__":
    main()
