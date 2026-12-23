"""Reproduce the Fig. 2e projection of pooled decoder weights onto noise PCs."""
import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh

from compback100_decoder_noise_fig2d import read
from decode_it_city_forest import centers as bg_center, weights as balance
from decode_pooled_attention_hybrid import centers as att_center, repeat_outer
from decode_rf_attention_noise import CHANNELS, response, rf_objects
from fit_animal_orientation import OBJECTS, save_csv

MAX_PC = 30
BOOT_PC = 10
TASKS = ("Attention","Background")


def saved_coefficients(path,raw_key,scale_key=None):
    rows = read(path)
    assert {int(r["fold"]) for r in rows}==set(range(1,6))
    w = np.zeros((5,1024))
    support = np.zeros_like(w,dtype=bool)
    for r in rows:
        k,i = int(r["fold"])-1,int(r["site"])-1
        assert not support[k,i]
        support[k,i] = True
        w[k,i] = float(r[raw_key])
        if scale_key:
            w[k,i] /= float(r[scale_key])
    return w,support


def inputs(root,animal,qc):
    raw,_,pair,q,y,group,block,stim,trial = response(root,root/"rf_attention_noise",animal)
    gate,bg = rf_objects(animal,pair,root,qc,return_background=True)
    lo,hi = CHANNELS[animal][2]
    gate[:,lo-1:hi] = 1
    folds = repeat_outer(root,animal,stim,trial)
    adir = root/"pooled_hybrid_attention_repeat"
    bdir = root/"all_areas_city_forest_background"
    aw,ac = saved_coefficients(adir/f"{animal}_pooled_hybrid_attention_weights.csv","raw_weight")
    bw,bc = saved_coefficients(bdir/f"{animal}_all_weights.csv","beta")
    ar = read(adir/f"{animal}_pooled_hybrid_attention_scores.csv")
    br = read(bdir/f"{animal}_all_early_predictions.csv")
    bm = read(bdir/f"{animal}_all_models.csv")
    np.testing.assert_array_equal([int(r["trial"])-1 for r in ar],trial)
    np.testing.assert_array_equal([int(r["fold"])-1 for r in ar],folds)
    np.testing.assert_array_equal([r["target"] for r in ar],np.asarray(OBJECTS)[y])
    j = np.searchsorted(trial,[int(r["trial"])-1 for r in br])
    np.testing.assert_array_equal(trial[j],[int(r["trial"])-1 for r in br])
    np.testing.assert_array_equal(folds[j],[int(r["fold"])-1 for r in br])
    by = np.array([int(r["background"])-1 for r in br])
    groups = np.array([2*(int(r["layout"])-1)+int(r["target_code"])-1 for r in br])
    all_weights = np.array([float(r["weight"]) for r in br])
    use = all_weights>0
    ng = np.bincount(group[j][use],minlength=group.max()+1)
    matched = j[use & (ng[group[j]]>1)]
    expected_a = np.array([float(r["late"]) for r in ar])
    expected_b = np.array([float(r["early_logit"]) for r in br])
    eff = []
    for k in range(5):
        test = folds==k
        fit_a = ac[k]
        late = raw[:,2,fit_a]
        center = att_center(late,q,y,~test)
        got = ((late[test]-center[q[test]])*gate[q[test]][:,fit_a])@aw[k,fit_a]
        np.testing.assert_allclose(got,expected_a[test],rtol=1e-8,atol=1e-8)
        fit_b = bc[k]
        bt = test[j]
        early = (raw[j,1,:][:,fit_b]-raw[j,0,:][:,fit_b])*bg[q[j]][:,fit_b]
        wt = balance(by,groups,block[j],~bt)
        missing = np.bincount(groups,weights=wt)==0
        fallback = ~bt & missing[groups]
        cells = 2*groups+by
        n = np.bincount(cells[fallback],minlength=2*len(missing))
        wt[fallback] = 1/n[cells[fallback]]
        center = bg_center(early,wt,groups)
        z = (early[bt]-center[groups[bt]])@bw[k,fit_b]+float(bm[k]["intercept"])
        np.testing.assert_allclose(z,expected_b[bt],rtol=1e-8,atol=1e-8)
        support = ac[k]|bc[k]
        raw_w = np.stack((gate[:,support]*aw[k,support],bg[:,support]*bw[k,support]))
        eff.append((support,raw_w))
    print(animal,len(matched),"matched trials before fold-specific support check;",flush=True)
    return raw[matched,2],q[matched],group[matched],folds[matched],trial[matched],eff


def fold_data(raw,q,g,folds,k):
    train = folds!=k
    counts = np.bincount(g[train],minlength=g.max()+1)
    test = ~train & (counts[g]>0)
    means = np.zeros((len(counts),raw.shape[1]))
    np.add.at(means,g[train],raw[train])
    means /= np.maximum(counts,1)[:,None]
    r = raw-means[g]
    by_group = np.zeros_like(means)
    np.add.at(by_group,g[train],r[train])
    np.testing.assert_allclose(by_group,0,atol=1e-8)
    qg = np.full(len(counts),-1)
    qg[g] = q
    degrees = np.bincount(qg[counts>0],weights=counts[counts>0]-1,minlength=q.max()+1)
    return r[train],r[test],q[train],q[test],test,degrees


def decomposition(gram,df,n_pc=None):
    sd = np.sqrt(np.diag(gram)/df)
    assert np.isfinite(sd).all() and (sd>0).all()
    corr = gram/(df*sd[:,None]*sd)
    np.testing.assert_allclose(np.diag(corr),1,atol=1e-12)
    if n_pc is None:
        eigen,v = eigh(corr,driver="evd",check_finite=False)
    else:
        eigen,v = eigsh(corr,k=n_pc,which="LA",tol=1e-7,
                        v0=np.linspace(.5,1.5,len(sd)))
    assert np.min(eigen)>-1e-8
    return sd,np.maximum(eigen[::-1],0),v[:,::-1],corr


def run(root,output,animal,qc,draws):
    raw,q,g,folds,trial,eff = inputs(root,animal,qc)
    nq = q.max()+1
    holdout = np.zeros(len(q),bool)
    projected = np.zeros((2,MAX_PC))
    total = np.zeros(2)
    raw_score = np.zeros((len(q),2))
    pc_score = np.zeros((len(q),2,MAX_PC))
    rng = np.random.default_rng(20261206)
    multi = rng.multinomial(nq,np.full(nq,1/nq),size=draws)
    boot_numer = np.zeros((draws,2,BOOT_PC))
    boot_denom = np.zeros((draws,2))
    metadata = []
    for k,(sites,w) in enumerate(eff):
        xr,xe,qr,qe,test,df = fold_data(raw[:,sites],q,g,folds,k)
        holdout |= test
        n = np.bincount(qe,minlength=nq)
        nsite = sites.sum()
        scatter = np.zeros((nq,nsite,nsite))
        for i in np.unique(qr):
            x = xr[qr==i]
            scatter[i] = x.T@x
        gram = scatter.sum(axis=0)
        sd,eigen,v,corr = decomposition(gram,df.sum())
        np.testing.assert_allclose(eigen.sum(),len(sd),atol=1e-8)
        scaled = w*sd
        coeff = scaled@v
        signal_var = np.sum(coeff**2*eigen,axis=-1)
        np.testing.assert_allclose(signal_var,((scaled@corr)*scaled).sum(axis=-1),rtol=1e-8,atol=1e-8)
        projected += np.einsum("q,tqp,p->tp",n,coeff[:,:,:MAX_PC]**2,eigen[:MAX_PC])
        total += signal_var@n
        xt = xe/sd
        comp = xt@v[:,:MAX_PC]
        raw_score[test] = np.einsum("ti,kti->tk",xe,w[:,qe,:])
        pc_score[test] = np.transpose(np.cumsum(coeff[:,qe,:MAX_PC]*comp[None,:,:],axis=2),
                                      (1,0,2))
        np.testing.assert_allclose(raw_score[test],
            np.einsum("ti,kti->tk",xt,scaled[:,qe,:]),atol=1e-8,rtol=1e-9)
        # A bootstrap draw resamples complete layouts in training and testing.
        # Within-group subtraction is unchanged because whole groups repeat.
        both = np.empty((2,nq,nq))
        for t in range(2):
            cov = (xr@w[t].T)**2
            z = np.zeros((nq,nq))
            np.add.at(z,qr,cov)
            both[t] = z*n
        np.testing.assert_allclose(both.sum(axis=(1,2))/df.sum(),signal_var@n,rtol=1e-8)
        bsdf = multi@df
        boot_denom += np.einsum("bi,tij,bj->bt",multi,both,multi,optimize=True)/bsdf[:,None]
        flat = scatter.reshape(nq,-1)
        for start in range(0,draws,16):
            stop = min(start+16,draws)
            batch = (multi[start:stop]@flat).reshape(-1,nsite,nsite)
            for h,b in enumerate(range(start,stop)):
                sd_b,ev,loading,_ = decomposition(batch[h],bsdf[b],BOOT_PC)
                pr = w@(sd_b[:,None]*loading)
                boot_numer[b] += np.einsum("q,tqp,p->tp",multi[b]*n,pr**2,ev)
        metadata.append(dict(animal=animal,fold=k+1,n_sites=nsite,n_test=int(test.sum()),
                             n_test_without_training_cell=int(((folds==k)&~test).sum()),
                             train_residual_df=int(df.sum())))
        print(animal,"fold",k+1,"sites",nsite,"test trials",test.sum(),
              "cumulative fraction",projected[:,:BOOT_PC].sum(axis=1)/total,flush=True)
    ratio = projected.cumsum(axis=1)/total[:,None]
    boot = boot_numer.cumsum(axis=2)/boot_denom[:,:,None]
    y = raw_score[holdout]
    heldout = 1-np.var(y[:,:,None]-pc_score[holdout],axis=0)/np.var(y,axis=0)[:,None]
    assert np.isfinite(ratio).all() and np.isfinite(boot).all() and (boot>=0).all() and (boot<=1+1e-8).all()
    p = BOOT_PC-1
    delta = ratio[0,p]-ratio[1,p]
    delta_boot = boot[:,0,p]-boot[:,1,p]
    p10 = (1+np.count_nonzero(np.abs(delta_boot-delta)>=abs(delta)))/(draws+1)
    ld,ud = np.quantile(delta_boot,[.025,.975])
    text = dict(animal=animal,pcs=BOOT_PC,attention_pct=100*ratio[0,p],background_pct=100*ratio[1,p],
                difference_pp=100*delta,ci_low_pp=100*ld,ci_high_pp=100*ud,p=p10,
                bootstrap_draws=draws,n_trials=holdout.sum(),n_layouts=len(np.unique(q[holdout])))
    lo,hi = np.quantile(boot,[.025,.975],axis=0)*100
    curves = []
    for i in range(MAX_PC):
        for t,name in enumerate(TASKS):
            curves.append(dict(animal=animal,task=name,pcs=i+1,variance_pct=100*ratio[t,i],
                               heldout_variance_pct=100*heldout[t,i],
                               ci_low_pct=lo[t,i] if i<BOOT_PC else "",
                               ci_high_pct=hi[t,i] if i<BOOT_PC else ""))
    np.savez_compressed(output/f"{animal}_noise_pc_bootstrap.npz",pc_variance_pct=100*boot,
                        heldout_trial=trial[holdout]+1)
    print(text,flush=True)
    for data,key in (([text],"pc10_test"),(metadata,"folds"),(curves,"curve")):
        save_csv(output/f"{animal}_CompBack100_Fig2e_{key}.csv",data)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("animal",choices=("N","F"))
    p.add_argument("--draws",type=int,default=1000)
    args = p.parse_args()
    run(args.cache_root,args.output,args.animal,args.qc,args.draws)
