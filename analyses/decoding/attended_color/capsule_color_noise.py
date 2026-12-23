"""Correlate a full-trial IT target-color readout with V1/V4 residuals."""
import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat
from sklearn.linear_model import LogisticRegression

from decode_capsule_attended_color import load_inputs, preprocess, save

BOOT = 10_000
STEM = "Capsules_IT_attended_color_RF_color_noise"


def mean_late(path,key,trial,sites):
    with h5py.File(path) as f:
        wave = f[key]
        assert wave.shape[0]==700
        out = np.empty((len(trial),len(sites)))
        lo,hi = sites.min()-1,sites.max()
        for start in range(int(trial[0]),int(trial[-1])+1,48):
            stop = min(start+48,int(trial[-1])+1)
            use = (trial>=start)&(trial<stop)
            if not use.any():
                continue
            slab = wave[500:700,start:stop,lo:hi]
            use_rows = trial[use]-start
            out[use] = slab.mean(axis=0,dtype=np.float64)[np.ix_(use_rows,sites-1-lo)]
    return out


def demean(x,g):
    mean = np.zeros((g.max()+1,*x.shape[1:]))
    np.add.at(mean,g,x)
    n = np.bincount(g)
    x = x-mean[g]/n[g].reshape((len(g),)+(1,)*(x.ndim-1))
    check = np.zeros_like(mean)
    np.add.at(check,g,x)
    np.testing.assert_allclose(check,0,atol=1e-8)
    return x


def moments(x,score,valid,rf,group,q):
    out = np.zeros((q.max()+1,x.shape[1],2,4))
    for cell in np.unique(group):
        i = np.flatnonzero(group==cell)
        j = i[0]
        assert len(i)>1
        np.testing.assert_array_equal(rf[i],np.broadcast_to(rf[j],rf[i].shape))
        take = valid[j]
        np.testing.assert_array_equal(valid[i],np.broadcast_to(take,valid[i].shape))
        u,v = x[i],score[i]
        products = np.column_stack((u.T@v,(u*u).sum(axis=0),
                                     np.full(x.shape[1],v@v),np.full(x.shape[1],len(i))))
        for k,r in enumerate((1,-1)):
            out[q[j],:,k] += products*(take&(rf[j]==r))[:,None]
    return out


def pearson(mom):
    xy,xx,yy,_ = np.moveaxis(mom,-1,0)
    den = np.sqrt(xx*yy)
    return np.divide(xy,den,out=np.full_like(den,np.nan),where=den>0).clip(-1,1)


def fisher(r):
    return np.arctanh(np.clip(r,-1+1e-12,1-1e-12))


def bootstrap(acc,draws,rng):
    n = acc.shape[1]
    bz = np.empty((len(draws),2))
    a = acc.reshape(len(acc),-1)
    for first in range(0,len(draws),160):
        sl = slice(first,first+160)
        z = fisher(pearson((draws[sl]@a).reshape(-1,n,2,4)))
        valid = np.isfinite(z).all(axis=2)
        sw = rng.multinomial(n,np.full(n,1/n),size=len(z))*valid
        den = sw.sum(axis=1)
        bz[sl] = np.divide((np.where(valid[:,:,None],z,0)*sw[:,:,None]).sum(axis=1),
                           den[:,None],out=np.full((len(z),2),np.nan),where=den[:,None]>0)
    keep = np.isfinite(bz).all(axis=1)
    assert keep.mean()>.95
    return bz[keep]


def run(input_dir,out,animal):
    d,meta,s,trial,day,q,_,_,y,cond,g,it,factor,it_valid = load_inputs(input_dir,animal,min_repeats=1)
    it_late = mean_late(d/"ObjAtt_lines_normMUA.mat","normMUA",trial,it)*factor
    it_late[~it_valid] = 0
    assert np.isfinite(it_late).all()
    x,_,_,w = preprocess(it_late,it_valid,g,cond,np.ones(len(y),bool))
    model = LogisticRegression(solver="lbfgs",C=10.,fit_intercept=False,max_iter=4000,tol=1e-9)
    model.fit(x,y,sample_weight=w)
    assert model.n_iter_[0]<model.max_iter
    score = model.decision_function(x)
    fit_acc = np.average((score>=0)==y,weights=w)

    r = loadmat(out/f"{animal}_lower_roles.mat",simplify_cells=True)
    sites = r["sites"].astype(int)
    assert not np.intersect1d(it,sites).size
    low = mean_late(d/"ObjAtt_lines_MUA_trials.mat","ALLMUA",trial,sites)
    cfg = loadmat(input_dir/f"{animal}_inputs.mat",simplify_cells=True)
    excluded = np.asarray(cfg["excluded"],dtype=int).reshape(-1,2)
    valid = np.ones(low.shape,bool)
    for j,k in excluded:
        valid[np.ix_(day==k,sites==j)] = False
    low[~valid] = 0
    assert np.isfinite(low).all()
    cols = np.c_[s[trial],day,meta[trial,9]] if animal=="N" else np.c_[s[trial],day]
    _,raw_group = np.unique(cols,axis=0,return_inverse=True)
    use = np.bincount(raw_group)[raw_group]>1
    _,group = np.unique(raw_group[use],return_inverse=True)
    _,layout = np.unique(q[use],return_inverse=True)
    # T/D assignment was computed from the geometry with overlap excluded.
    # Multiply by target-color identity to get yellow/purple RF assignment.
    rf = r["roles"][s[trial[use]]]*(2*y[use]-1)[:,None]
    low = demean(low[use],group)
    sr = demean(score[use],group)
    valid = valid[use]
    table = moments(low,sr,valid,rf,group,layout)
    total = table.sum(axis=0)
    val = pearson(total)
    n = total[...,3]
    eligible = (n>=20).all(axis=1)&np.isfinite(val).all(axis=1)
    # Verify the moment calculation against direct per-site Pearson r.
    for i in np.flatnonzero(eligible):
        for j,k in enumerate((1,-1)):
            v = valid[:,i]&(rf[:,i]==k)
            assert n[i,j]==v.sum()
            np.testing.assert_allclose(val[i,j],np.corrcoef(low[v,i],sr[v])[0,1],atol=1e-10)
    rng = np.random.default_rng(4130+(animal=="F"))
    draws = rng.multinomial(len(table),np.full(len(table),1/len(table)),size=BOOT)
    rows,details = [],[]
    for i,area in enumerate(("V1","V4"),1):
        for group,mask in (("A",(r["p"]<.05)&(r["effect"]>0)),("N",r["p"]>=.05)):
            take = eligible&(r["area"]==i)&mask
            assert take.any(), (animal,area,group)
            z = fisher(val[take]).mean(axis=0)
            b = bootstrap(table[:,take],draws,rng)
            avg = np.tanh(z)
            se = np.tanh(b).std(axis=0,ddof=1)
            dz = z[0]-z[1]
            bd = b[:,0]-b[:,1]
            lo,hi = np.quantile(bd,[.025,.975])
            row = dict(animal=animal,area=area,site_group=group,n_sites=take.sum(),
                       yellow_r=avg[0],purple_r=avg[1],yellow_sem=se[0],purple_sem=se[1],
                       delta_z=dz,delta_low95=lo,delta_high95=hi,n_fit_trials=len(y),
                       n_correlation_trials=use.sum(),n_it_sites=len(it),fit_accuracy=fit_acc)
            rows.append(row)
            print(row,flush=True)
            for j in np.flatnonzero(take):
                details.append(dict(animal=animal,area=area,site_group=group,site=sites[j],
                                    yellow_n=int(n[j,0]),purple_n=int(n[j,1]),
                                    yellow_r=val[j,0],purple_r=val[j,1]))
    return rows,details


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input_dir",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    result = [run(args.input_dir,args.output,a) for a in "NF"]
    rows,details = [d[0]+d[1] for d in zip(*result)]
    save(args.output/(STEM+".csv"),rows)
    save(args.output/(STEM+"_sites.csv"),details)
