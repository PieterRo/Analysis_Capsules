"""Compare fixed background and attention axes on Comp_back100 noise residuals."""
import argparse
import csv
from pathlib import Path

import numpy as np

from decode_compback100_attention_areas import area_ids
from decode_it_city_forest import train as fit_background, weights as balance
from decode_pooled_attention_hybrid import path_fit, prepare
from decode_rf_attention_noise import AREAS, CHANNELS, PAIRS, response, rf_objects
from fit_animal_orientation import save_csv

TASKS = ("Background","Attention")
WINDOWS = ("Prestimulus","Early","Late")
BOOT = 20_000


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def mode_c(rows):
    values,counts = np.unique([float(r["C"]) for r in rows],return_counts=True)
    assert len(rows)==5
    return float(values[np.argmax(counts)])


def demean(x,g):
    accum = np.zeros((g.max()+1,*x.shape[1:]))
    np.add.at(accum,g,x)
    n = np.bincount(g,minlength=len(accum))
    out = x-accum[g]/n[g].reshape((-1,)+(1,)*(x.ndim-1))
    check = np.zeros_like(accum)
    np.add.at(check,g,out)
    np.testing.assert_allclose(check,0,atol=2e-8)
    return out


def fixed_axes(root,animal,qc_file):
    raw,pre_sq,pair,q,y,group,block,stim,trial = response(root,root/"rf_attention_noise",animal)
    obj,bg = rf_objects(animal,pair,root,qc_file,return_background=True)
    prev = root/"compback100_fig2a"
    bg_roots = (root/"v1_v4_city_forest_background",root/"v1_v4_city_forest_background",prev)
    background = [read(f/f"{animal}_{a}_early_predictions.csv") for a,f in zip(AREAS,bg_roots)]
    key = lambda rows:[(r["trial"],r["fold"],r["weight"],r["layout"],
                       r["target_code"],r["background"]) for r in rows]
    assert all(key(z)==key(background[0]) for z in background)
    background = background[0]
    btrial = np.array([int(r["trial"])-1 for r in background])
    j = np.searchsorted(trial,btrial)
    np.testing.assert_array_equal(trial[j],btrial)
    y_bg = np.array([int(r["background"])-1 for r in background])
    g_bg = np.array([2*(int(r["layout"])-1)+int(r["target_code"])-1 for r in background])
    test_weight = np.array([float(r["weight"]) for r in background])
    use_bg = np.ones(len(j),bool)
    np.testing.assert_allclose(test_weight,balance(y_bg,g_bg,block[j],use_bg),atol=1e-14)
    assert (bg[q[j]].any(axis=1)).all()
    _,group_analysis = np.unique(group[j],return_inverse=True)
    use = (test_weight>0)
    sizes = np.bincount(group_analysis[use],minlength=group_analysis.max()+1)
    j = j[use & (sizes[group_analysis]>1)]
    _,g = np.unique(group[j],return_inverse=True)
    assert (np.bincount(g)>1).all()
    np.testing.assert_array_equal(group[j],np.unique(group[j])[g])
    resid = demean(raw[j],g)
    scores = np.zeros((len(j),3,2,3))
    before_center = np.zeros_like(scores)
    gate = obj.copy()
    lo,hi = CHANNELS[animal][2]
    gate[:,lo-1:hi] = 1
    qc = [int(x["SiteGlobal"])-1 for x in read(qc_file) if x["Monkey"]==animal]
    xx,ids,_,scale_att = prepare(animal,raw,pre_sq,gate,q,y,np.ones(len(y),bool),qc)
    att_params = read(prev/f"{animal}_area_attention_parameters.csv")
    assert len(np.unique(btrial))==len(background)
    ii = np.searchsorted(trial,btrial)
    model_rows,weight_rows = [],[]
    for a,(name,root_bg) in enumerate(zip(AREAS,bg_roots)):
        bounds = CHANNELS[animal][a]
        candidate = np.flatnonzero(bg[q[ii]].any(axis=0))
        cols = candidate[(candidate+1>=bounds[0])&(candidate+1<=bounds[1])]
        mask = bg[q[ii]][:,cols]
        early = (raw[ii,1,:][:,cols]-raw[ii,0,:][:,cols])*mask
        c_bg = mode_c(read(root_bg/f"{animal}_{name}_models.csv"))
        (model,),_,sd_bg,_,_ = fit_background(early,y_bg,g_bg,block[ii],use_bg,[c_bg])
        w_bg = model.coef_[0]/sd_bg
        ba = area_ids(animal,ids)[a]
        c_att = mode_c([v for v in att_params if v["area"]==name])
        (beta,) = path_fit(xx[:,ba],y,[c_att])
        w_att = beta/scale_att[ba]
        for task,(idx,weight,sign,c) in enumerate(((cols,w_bg,bg,c_bg),
                                                   (ids[ba],w_att,gate,c_att))):
            switch = sign[q[j]][:,idx]
            coef = weight*switch
            scores[:,:,task,a] = (resid[:,:,idx]*coef[:,None,:]).sum(axis=2)
            before_center[:,:,task,a] = (raw[j][:,:,idx]*coef[:,None,:]).sum(axis=2)
            model_rows.append(dict(animal=animal,area=name,task=TASKS[task],C=c,
                                   n_sites=len(idx),n_nonzero=np.count_nonzero(weight)))
            weight_rows.extend(dict(animal=animal,area=name,task=TASKS[task],site=k+1,
                                    raw_weight=w) for k,w in zip(idx,weight))
    # For one fixed readout, projecting neural residuals and demeaning scores
    # are equivalent: score offsets and feature centres cancel inside a cell.
    np.testing.assert_allclose(demean(before_center,g),scores,atol=2e-8,rtol=1e-9)
    assert np.isfinite(scores).all()
    # Attention can also be oriented to the true target without changing r:
    # the sign flip is shared across all areas and constant within each cell.
    alignment = (2*y[j]-1)[:,None,None]
    s = scores[:,:,1,:]
    np.testing.assert_allclose(np.einsum("twi,twj->wij",s,s),
                               np.einsum("twi,twj->wij",s*alignment,s*alignment))
    return scores,j,g,trial,stim,block,q,model_rows,weight_rows


def summarize(animal,scores,layouts,n_stim_group):
    _,q = np.unique(layouts,return_inverse=True)
    n = q.max()+1
    gram = np.zeros((n,3,2,3,3))
    np.add.at(gram,q,scores[...,None]*scores[...,None,:])
    rng = np.random.default_rng(4130+(animal=="F"))
    weights = rng.multinomial(n,np.full(n,1/n),size=BOOT)
    vals = gram.sum(axis=0)
    boot = np.einsum("bq,qwtij->bwtij",weights,gram)
    rows = []
    for ai,bi in PAIRS:
        corr = lambda M:M[...,ai,bi]/np.sqrt(M[...,ai,ai]*M[...,bi,bi])
        r = corr(vals)
        b = corr(boot)
        for k,window in enumerate(WINDOWS):
            delta = r[k,1]-r[k,0]
            d = b[:,k,1]-b[:,k,0]
            lo,hi = np.quantile(d,[.025,.975])
            rows.append(dict(animal=animal,window=window,area_pair=f"{AREAS[ai]}-{AREAS[bi]}",
                n_trials=len(q),n_layouts=n,n_stimulus_block_cells=n_stim_group,
                background_r=r[k,0],background_sem=b[:,k,0].std(ddof=1),
                attention_r=r[k,1],attention_sem=b[:,k,1].std(ddof=1),
                attention_minus_background=delta,delta_ci_low=lo,delta_ci_high=hi,
                delta_p=min(1.,2*(1+min((d<=0).sum(),(d>=0).sum()))/(1+BOOT))))
    return rows


def run(root,output,qc):
    summary,models,weights = [],[],[]
    for a in "NF":
        scores,j,g,t,s,b,q,m,w = fixed_axes(root,a,qc)
        summary.extend(summarize(a,scores,q[j],len(np.unique(g))))
        models.extend(m)
        weights.extend(w)
        rows = []
        for k,i in enumerate(j):
            row = dict(animal=a,trial=t[i]+1,stimulus=s[i]+1,block=b[i]+1,layout=q[i]+1)
            for wi,win in enumerate(WINDOWS):
                for ti,task in enumerate(TASKS):
                    for j0,area in enumerate(AREAS):
                        row[f"{win}_{task}_{area}"] = scores[k,wi,ti,j0]
            rows.append(row)
        save_csv(output/f"{a}_fixed_decoder_residual_scores.csv",rows)
    # Holm adjustment covers the six area-pair-by-monkey contrasts per window.
    for win in WINDOWS:
        local = [r for r in summary if r["window"]==win]
        p = np.array([r["delta_p"] for r in local])
        order = np.argsort(p)
        adj = np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
        for k,j in enumerate(order):
            local[j]["delta_p_holm_within_window"] = adj[k]
    save_csv(output/"CompBack100_Fig2d_style_decoder_noise.csv",summary)
    save_csv(output/"fixed_models.csv",models)
    save_csv(output/"fixed_weights.csv",weights)
    for r in summary:
        print(r["animal"],r["window"],r["area_pair"],
              *(round(r[k],4) for k in ("background_r","attention_r","attention_minus_background",
                                        "delta_p_holm_within_window")),r["n_trials"],flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc",type=Path)
    args = p.parse_args()
    run(args.cache_root,args.output,args.qc)
