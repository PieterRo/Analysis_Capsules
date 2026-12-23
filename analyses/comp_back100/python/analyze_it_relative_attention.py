"""Fit the first harmonic of distractor-to-target direction in Comp_back100."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.io import loadmat
from matplotlib.path import Path as Polygon

from audit_animal_pose import PAPER, Template
from fit_animal_orientation import META, OBJECTS, load_compback, save_csv, site_gate
from test_it_background_preference import CACHES


def matched_effect(root, animal):
    m, ms, ct, pair, sites, total = load_compback(animal)
    with np.load(root/CACHES[animal]) as f:
        info, trial = f["info"], f["mean"]
        np.testing.assert_array_equal(sites, f["sites"])
    stim = info[:,0].astype(int)-1
    _, block = np.unique(info[:,[10,9] if animal=="N" else [9]], axis=0, return_inverse=True)
    n = np.zeros((len(total),block.max()+1),dtype=int)
    sums = np.zeros((*n.shape,3,len(sites)))
    np.add.at(n,(stim,block),1)
    np.add.at(sums,(stim,block),trial)
    np.testing.assert_array_equal(n.sum(axis=1),total)
    np.testing.assert_allclose((sums.sum(axis=1)/total[:,None,None]).transpose(1,0,2),
                               m,rtol=1e-9,atol=1e-8)
    means = sums/np.maximum(n,1)[...,None,None]
    weights = n[pair].min(axis=1)
    include = (weights.sum(axis=2)>0).all(axis=1)
    diff = means[pair[:,1]]-means[pair[:,0]]
    diff = (diff[include]*weights[include,...,None,None]).sum(axis=2)
    diff /= weights[include].sum(axis=2)[...,None,None]
    # Equal weight for forest and city.
    y = diff.mean(axis=1)
    visual, scale = site_gate(m,ms,ct,pair,.7 if animal=="N" else .5)
    return y,include,sites,visual,scale


def distance(points, z):
    poly = np.c_[z.real,z.imag]
    edges = np.roll(poly,-1,axis=0)-poly
    offset = points[:,None,:]-poly[None,:,:]
    num = np.sum(offset*edges,axis=2)
    den = np.sum(edges**2,axis=1)
    t = np.divide(num,den,out=np.zeros_like(num),where=den>0).clip(0,1)
    d = np.sqrt(np.min(np.sum((offset-t[...,None]*edges)**2,axis=2),axis=1))
    d[Polygon(poly).contains_points(points)] = 0
    return d


def geometry(root, animal, sites, include):
    with (root/"compback100_pose_verified.csv").open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["monkey"]==animal]
    np.testing.assert_equal([int(r["quartet"]) for r in rows],np.arange(len(include))+1)
    assert all(int(r["unique_pose"]) for r in rows)
    rows = [r for r,take in zip(rows,include) if take]
    xy = np.array([[[float(r[obj+"_x"]),float(r[obj+"_y"])] for obj in OBJECTS] for r in rows])
    delta = xy[:,1]-xy[:,0]
    length = np.linalg.norm(delta,axis=1)
    assert np.min(length)>0
    direction = delta/length[:,None]
    rf = loadmat(META/"data_mat"/f"THINGS_RF1s_{animal}.mat",
                 variable_names=("all_centrex","all_centrey"))
    points = np.column_stack([rf[k].ravel()[sites-1] for k in ("all_centrex","all_centrey")])
    mapped = np.isfinite(points).all(axis=1)&(np.abs(points)<=[512,384]).all(axis=1)
    raw = loadmat(PAPER/"Extras/monkeyN/_logs/temp_figs.mat",simplify_cells=True)["temp_figures"]
    templates = [Template(raw[f"class{i}_complexity4"]) for i in (1,2)]
    advantage = np.full((len(rows),len(sites)),np.nan)
    for k,row in enumerate(rows):
        junction = complex(float(row["cue_x"]),float(row["cue_y"]))
        dist = []
        for j,(obj,tmp) in enumerate(zip(OBJECTS,templates)):
            end = complex(float(row[obj+"_end_x"]),float(row[obj+"_end_y"]))
            silhouette,c,_,_,_ = tmp.pose(junction,end,int(row[obj+"_cue"])-1,
                                          bool(int(row[obj+"_reflected"])))
            np.testing.assert_allclose([c.real,c.imag],xy[k,j],atol=1e-8)
            dist.append(distance(points[mapped],silhouette))
        advantage[k,mapped] = dist[0]-dist[1]
    return direction,delta,advantage,mapped,length


def design_stats(x,y):
    q,r = np.linalg.qr(x)
    assert np.linalg.matrix_rank(r)==x.shape[1]
    b = np.linalg.solve(r,q.T@y)
    residual = y-x@b
    leverage = (q*q).sum(axis=1)
    press = np.sum((residual/(1-leverage))**2)
    return b, residual@residual, press


def fit(y,direction,covariates):
    x0 = np.ones((len(y),1))
    for cov in covariates:
        if np.std(cov)>1e-8:
            x0 = np.column_stack((x0,(cov-cov.mean())/cov.std()))
    x = np.column_stack((x0,direction))
    _,s0,p0 = design_stats(x0,y)
    b,s,p = design_stats(x,y)
    num = max(0,s0-s)
    d = len(y)-x.shape[1]
    f = (num/2)/(s/d)
    return (stats.f.sf(f,2,d),num/s0,1-p/p0,b[-2],b[-1])


def verify():
    th = np.linspace(0,2*np.pi,31,endpoint=False)
    direction = np.c_[np.cos(th),np.sin(th)]
    y = 2+.3*direction[:,0]+.7*direction[:,1]+.09*np.cos(2*th)
    x = np.c_[np.ones(len(th)),direction]
    residual = []
    for i in range(len(y)):
        take = np.arange(len(y))!=i
        b = np.linalg.lstsq(x[take],y[take],rcond=None)[0]
        residual.append(y[i]-x[i]@b)
    np.testing.assert_allclose(design_stats(x,y)[2],np.sum(np.square(residual)))
    np.testing.assert_allclose(fit(y,direction,[])[-2:],[.3,.7])


def run(root,animal):
    y,include,sites,visual,scale = matched_effect(root,animal)
    direction,delta,advantage,mapped,length = geometry(root,animal,sites,include)
    out,examples = [],[]
    design = [
        ("late_direction",2,np.ones(len(sites),bool),lambda i:[]),
        ("prestimulus_direction",0,np.ones(len(sites),bool),lambda i:[]),
        ("late_RF_proximity_control",2,mapped,lambda i:[advantage[:,i]]),
        ("late_absolute_gradient_control",2,np.ones(len(sites),bool),lambda i:[*delta.T]),
    ]
    for name,w,eligible,nuisance in design:
        indices = np.flatnonzero(eligible)
        values = np.array([fit(y[:,w,i],direction,nuisance(i)) for i in indices])
        correction = stats.false_discovery_control(values[:,0],method="bh")
        for i,v,q in zip(indices,values,correction):
            p,r2,cv,x,z = v
            amp = np.hypot(x,z)
            out.append(dict(animal=animal,site=int(sites[i]),model=name,n_layouts=len(y),
                            visually_responsive=int(visual[i]),mapped_RF=int(mapped[i]),
                            p=p,q=q,partial_R2=r2,heldout_partial_R2=cv,
                            direction_deg=np.degrees(np.arctan2(z,x))%360,
                            cos_coefficient=x,sin_coefficient=z,
                            amplitude_baseline_sd=amp/scale[i] if scale[i]>0 else np.nan))
        sig = correction < .05
        print(animal,name,"layouts",len(y),"n",len(indices),"p<.05",sum(values[:,0]<.05),
              "q<.05",sum(sig),"visual discoveries",sum(sig&visual[indices]),
              "of",sum(visual[indices]),"median heldout R2 of discoveries",
              np.median(values[sig,2]) if any(sig) else None,flush=True)
    for k,(dx,dy) in enumerate(direction):
        examples.append(dict(animal=animal,quartet=np.flatnonzero(include)[k]+1,
                             direction_deg=np.degrees(np.arctan2(dy,dx))%360,
                             separation_pixels=length[k]))
    return out,examples


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    verify()
    x,y = [],[]
    for a in "NF":
        rows,dirs = run(args.cache_root,a)
        x.extend(rows)
        y.extend(dirs)
    save_csv(args.output/"CompBack100_IT_relative_attention_sites.csv",x)
    save_csv(args.output/"CompBack100_IT_relative_attention_layouts.csv",y)
