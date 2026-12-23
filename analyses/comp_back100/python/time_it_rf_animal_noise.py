"""Time-resolved monkey-RF minus crocodile-RF noise coupling, all V1/V4 sites."""
import argparse
from pathlib import Path

import h5py
import numpy as np

from compback100_decoder_noise_fig2d import demean, read
from decode_pooled_attention_hybrid import raw_path, repeat_outer
from decode_rf_attention_noise import CHANNELS, response, rf_objects
from fit_animal_orientation import save_csv
from it_animal_decoder_site_noise import AREAS, cor, fisher, load_weights, moments

BOOT = 3000
WINDOWS = [(-200, 0), (300, 500)]


def load_activity(animal, trial, stim, keep, channels, late, windows):
    with h5py.File(raw_path(animal), "r") as f:
        np.testing.assert_array_equal(f["tb"][...].ravel(), np.arange(-200, 500))
        meta = f["ALLMAT"][...].T
        np.testing.assert_array_equal(trial, np.flatnonzero(meta[:,8]==1))
        np.testing.assert_array_equal(stim+1, meta[trial,0])
        wave = f["ALLMUA"]
        rows = np.empty((keep.sum(), len(windows), len(channels)))
        endpoints = (np.asarray(windows)+200)//10
        left,right = endpoints.T
        widths = (right-left)[:,None]
        csum = np.empty((71,len(channels)))
        csum[0] = 0
        for i,k in enumerate(trial[keep]):
            sample = wave[:,k,:][:,channels]
            ten_ms = sample.reshape(70,10,len(channels)).mean(axis=1)
            np.cumsum(ten_ms,axis=0,out=csum[1:])
            rows[i] = (csum[right]-csum[left])/widths
            if i==0:
                direct = [sample[a+200:b+200].mean(axis=0) for a,b in windows]
                np.testing.assert_allclose(rows[i],direct,atol=1e-8,rtol=1e-9)
            if (i+1)%500==0:
                print(animal, "read", i+1, "trials", flush=True)
    np.testing.assert_allclose(rows[:,-1],late,atol=1e-8,rtol=1e-9)
    return rows


def make_table(activity, weights, area_size, q, roles, group):
    r = demean(activity, group)
    score = demean(np.einsum("ni,ni->n", r[:,area_size:],weights),group)
    return moments(r[:,:area_size],score,q,roles,np.ones(len(q),bool))


def bootstrap(acc, draws, rng):
    nlayout, ntime, nsite, _, _ = acc.shape
    expected = fisher(cor(acc.sum(axis=0))).mean(axis=1)
    assert np.isfinite(expected).all()
    flat = np.ascontiguousarray(acc.reshape(nlayout,-1))
    out = np.empty((len(draws),ntime,2))
    for start in range(0,len(draws),20):
        a = slice(start,start+20)
        total = (draws[a]@flat).reshape(-1,ntime,nsite,2,4)
        z = fisher(cor(total))
        valid = np.isfinite(z).all(axis=3)
        # A site's two RF conditions and all time bins share the same draw.
        sw = rng.multinomial(nsite,np.full(nsite,1/nsite),size=len(z))[:,None,:]*valid
        n = sw.sum(axis=2)
        assert (n>0).all()
        out[a] = (np.where(valid[...,None],z,0)*sw[...,None]).sum(axis=2)/n[...,None]
    return expected, out


def run(root, animal, qc, source, window_ms):
    raw, _, pair, q, _, cells, _, stim, trial = response(root,root/"rf_attention_noise",animal)
    keep = np.bincount(cells)[cells]>1
    _, cells = np.unique(cells[keep],return_inverse=True)
    role = rf_objects(animal,pair,root,qc)
    fold = repeat_outer(root,animal,stim,trial)
    i0,i1 = CHANNELS[animal][2]
    iti = np.arange(i0-1,i1)
    weights, _, _ = load_weights(root,animal,iti)
    sites = [r for r in source if r["animal"]==animal and r["readout"]=="Held-out" and
             r["attended"]=="Pooled"]
    chosen = np.array([int(r["site"])-1 for r in sites])
    assert len(set(chosen))==len(chosen) and not np.intersect1d(chosen,iti).size
    # Omit only zero-weight IT channels when reading the time-resolved traces.
    active = np.any(weights!=0,axis=0)
    cols = np.r_[chosen,iti[active]]
    weights = weights[fold[keep]][:,active]
    q = q[keep]
    role = role[:,chosen]
    raw_late = raw[keep,2,:][:,cols]
    windows = [(a,a+window_ms) for a in range(-200,501-window_ms,20)]
    activity = load_activity(animal,trial,stim,keep,cols,raw_late,windows+WINDOWS)
    acc = np.stack([make_table(activity[:,i,:],weights,len(chosen),q,role,cells)
                    for i in range(activity.shape[1])],axis=1)
    del activity
    # Reproducing each late site correlation checks raw data, signs,
    # time alignment, fold weights, masking and the centering operation.
    late = acc[:,-1].sum(axis=0)
    np.testing.assert_array_equal(late[:,:,3],[[int(r[k+"_n"]) for k in ("monkey","crocodile")]
                                               for r in sites])
    np.testing.assert_allclose(cor(late),[[float(r[k+"_r"]) for k in ("monkey","crocodile")]
                                         for r in sites],atol=1e-8,rtol=1e-8)
    print(animal,"verified all",len(sites),"site-level late-window correlations against prior plot",
          flush=True)
    rng = np.random.default_rng(413126+(animal=="F"))
    draws = rng.multinomial(len(role),np.full(len(role),1/len(role)),size=BOOT)
    curves, summary = [], []
    for area in AREAS:
        indices = np.flatnonzero([r["area"]==area for r in sites])
        point,b = bootstrap(acc[:,:,indices],draws,rng)
        dz = point[:,0]-point[:,1]
        bd = b[:,:,0]-b[:,:,1]
        for j,(lo,hi) in enumerate(windows+WINDOWS):
            low,high = np.quantile(bd[:,j],[.025,.975])
            row = dict(animal=animal,area=area,n_sites=len(indices),n_trials=keep.sum(),
                       start_ms=lo,end_ms=hi,center_ms=(lo+hi)/2,
                       monkey_r=np.tanh(point[j,0]),crocodile_r=np.tanh(point[j,1]),
                       delta_z=dz[j],bootstrap_sd=bd[:,j].std(ddof=1),
                       low95=low,high95=high)
            (curves if j<len(windows) else summary).append(row)
        change = bd[:,-1]-bd[:,-2]
        effect = dz[-1]-dz[-2]
        lo,hi = np.quantile(change,[.025,.975])
        p = (1+np.sum(abs(change-effect)>=abs(effect)))/(len(change)+1)
        summary[-1].update(late_minus_pre_z=effect,change_low95=lo,change_high95=hi,p_change=p)
        for r in summary[-2:]:
            r.setdefault("late_minus_pre_z","")
            r.setdefault("change_low95","")
            r.setdefault("change_high95","")
            r.setdefault("p_change","")
            print(r,flush=True)
    return curves,summary


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("original_csv",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--window-ms",type=int,choices=(20,50),default=20)
    a = p.parse_args()
    res = [run(a.cache_root,animal,a.qc,read(a.original_csv),a.window_ms) for animal in "NF"]
    rows,summary = [x+y for x,y in zip(*res)]
    save_csv(a.output.with_suffix(".csv"),rows)
    save_csv(a.output.with_name(a.output.name+"_windows").with_suffix(".csv"),summary)
