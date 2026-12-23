"""Use the same shared-phase model with held-out repeats or held-out layouts."""
import argparse
import csv
from pathlib import Path

import numpy as np

from fit_animal_orientation import OBJECTS, load_compback, make_folds, save_csv, site_gate
from fit_shared_phase_orientation import fit_variant
from fit_signed_pca_orientation import build_angles, design


VARIANTS = ((0,1),(0,),(1,))


def fold_repeats(info):
    stimulus = info[:,0].astype(int)-1
    if info.shape[1]==11:
        # Nilson's block numbers repeat across sessions.
        _,block = np.unique(info[:,[10,9]].astype(int),axis=0,return_inverse=True)
    else:
        block = info[:,9].astype(int)
    rng = np.random.default_rng(241002)
    fold = np.full(len(info),-1)
    for level in sorted(np.unique(stimulus)):
        names = rng.permutation(5)
        i = 0
        for b in sorted(np.unique(block)):
            j = rng.permutation(np.flatnonzero((stimulus==level)&(block==b)))
            fold[j] = names[(np.arange(len(j))+i)%5]
            i += len(j)
        assert np.ptp(np.bincount(fold[stimulus==level],minlength=5))<=1
    assert (fold>=0).all()
    return fold,stimulus


def windows_by_stimulus(raw, square, stim, select):
    n_stim = int(stim.max())+1
    n = np.bincount(stim[select],minlength=n_stim)
    assert (n>0).all()
    result = []
    for arr in (raw,square):
        tot = np.zeros((n_stim,*arr.shape[1:]))
        np.add.at(tot,stim[select],arr[select])
        result.append((tot/n[:,None,None]).transpose(1,0,2))
    return *result,np.broadcast_to(n[None,:,None],result[0].shape)


def fit_models(angle,y_train,y_test,train,test,mask,noise,k):
    # Separate rows allow training and testing on the same poses without
    # passing any held-out responses to the fitter.
    theta = np.r_[angle[train],angle[test]]
    kept = np.arange(len(theta))<np.sum(train)
    mu = y_train[train][:,:,mask]/noise[mask]
    target = np.r_[mu,np.zeros_like(y_test[test][:,:,mask])]
    control = np.empty((len(theta),0))
    prediction = [np.repeat(mu.mean(axis=0)[None,:,:],test.sum(),axis=0)]
    for active in VARIANTS:
        p,_,_ = fit_variant(theta,target,control,kept,~kept,k,active)
        prediction.append(p)
    return np.array(prediction)*noise[mask]


def build_predictions(theta,pair,full_windows,repeat_training,whole_fold,k,cutoff):
    all_m,all_sq,all_n = full_windows
    y = all_m[-1,pair].mean(axis=2)
    # Arrays use model = intercept-only, both directions, crocodile, monkey.
    whole = np.full((4,*y.shape),np.nan)
    repeated = np.full((5,4,*y.shape),np.nan)
    repeat_noise = np.full((5,y.shape[-1]),np.nan)
    whole_noise = np.full((len(theta),y.shape[-1]),np.nan)
    for f in range(5):
        train,test = whole_fold!=f,whole_fold==f
        mask,sd = site_gate(all_m,all_sq,all_n,pair[train],cutoff)
        whole[np.ix_(np.arange(4),test,[0,1],mask)] = fit_models(
            theta,y,y,train,test,mask,sd,k)
        whole_noise[np.ix_(test,mask)] = sd[mask]

        rm,rs,rn = repeat_training[f]
        mask,sd = site_gate(rm,rs,rn,pair,cutoff)
        all_layouts = np.ones(len(theta),dtype=bool)
        y_repeat = rm[-1,pair].mean(axis=2)
        repeated[f][np.ix_(np.arange(4),all_layouts,[0,1],mask)] = fit_models(
            theta,y_repeat,y,all_layouts,all_layouts,mask,sd,k)
        repeat_noise[f,mask] = sd[mask]
        print(f"  k={k} fold {f+1}: {mask.sum()} repeat-CV IT sites",flush=True)
    return y,whole,whole_noise,repeated,repeat_noise


def losses(actual,predictions,variance):
    values = (actual[None,:,:,:]-predictions)**2/variance[None,:,:,:]
    return values[0], {
        "both_objects":values[0]-values[1],
        "crocodile":values[3]-values[1],
        "monkey_image":values[2]-values[1],
    }


def repeat_losses(actual,actual_sq,repeat,noise,whole=None):
    # Square each error before combining folds. Averaging the predictions
    # first would correlate the train/test noise across held-out repeats.
    variance = noise[:,None,None,:]**2
    valid = np.isfinite(repeat[:,0])
    if whole is not None:
        valid &= np.isfinite(whole[None,0])
    predictions = repeat if whole is None else np.broadcast_to(whole[None],repeat.shape)
    m = np.where(valid[:,None],
                 (actual[:,None]-predictions)**2/variance[:,None],np.nan)
    c = valid.sum(axis=0)

    def collapse(v):
        return np.divide(np.nansum(v,axis=0),c,out=np.full(c.shape,np.nan),where=c>0)

    # The within-test variance cancels from the numerator, but belongs in
    # the denominator when estimating prediction of individual repeats.
    residual_trial_variance = np.maximum(0,actual_sq-actual**2)/variance
    denom_single = np.where(valid,m[:,0]+residual_trial_variance,np.nan)
    delta = {"both_objects":collapse(m[:,0]-m[:,1]),
             "crocodile":collapse(m[:,3]-m[:,1]),
             "monkey_image":collapse(m[:,2]-m[:,1])}
    return (collapse(m[:,0]),delta),(collapse(denom_single),delta)


def stats(all_losses,placement,k):
    rng = np.random.default_rng(8402)
    n,s = len(np.unique(placement)),all_losses["trial_repeats_fold_means"][0].shape[-1]
    q = rng.multinomial(n,np.full(n,1/n),6000)[:,placement]
    w = rng.multinomial(s,np.full(s,1/s),6000)

    def dist(v):
        return (q@np.nan_to_num(v)*w).sum(axis=1)

    def collapse(arr,where):
        return np.nansum(arr,axis=1) if where=="pooled" else arr[:,where]

    def ratio(den,num,where):
        a,b = collapse(num,where),collapse(den,where)
        return np.nansum(a)/np.nansum(b),dist(a)/dist(b)

    def row(cv,obj,role,value,draw,n_sites):
        assert np.isfinite(draw).all()
        lo,hi=np.quantile(draw,[.025,.975])
        p=min(1.,2*(1+min((draw<=0).sum(),(draw>=0).sum()))/(len(draw)+1))
        return dict(validation=cv,k=k,object=obj,role=role,delta_R2=value,ci_low=lo,ci_high=hi,
                    p_bootstrap=p,p_holm=np.nan,n_sites=n_sites)

    vd={}
    for key,(den,nums) in all_losses.items():
        ns=int(np.isfinite(den).any(axis=(0,1)).sum())
        for obj,num in nums.items():
            idx = OBJECTS.index(obj) if obj in OBJECTS else 0
            roles=[("pooled","pooled")]
            if obj in OBJECTS:
                roles.extend([("attended",idx),("unattended",1-idx)])
            for role,where in roles:
                value,draw = ratio(den,num,where)
                vd[key,obj,role] = value,draw,ns
                yield row(key,obj,role,value,draw,ns)
    for (key,obj,role),(value,draw,ns) in vd.items():
        if key.startswith("matched_trial_repeats"):
            unit=key.removeprefix("matched_trial_repeats")
            other,otherdraw,otherns=vd["matched_whole_layout"+unit,obj,role]
            assert ns==otherns
            yield row("matched_repeat_minus_layout"+unit,obj,role,value-other,draw-otherdraw,ns)


def add_holm(rows):
    for key in sorted({(r["validation"],r["role"]) for r in rows}):
        subset=sorted((r for r in rows if (r["validation"],r["role"])==key),
                      key=lambda r:r["p_bootstrap"])
        q=np.maximum.accumulate([(len(subset)-j)*r["p_bootstrap"] for j,r in enumerate(subset)])
        for r,v in zip(subset,q):
            r["p_holm"]=min(1.,v)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("previous_fit_table",type=Path)
    p.add_argument("--animal",choices=("N","F"),required=True)
    p.add_argument("--trial-cache",type=Path)
    args=p.parse_args()
    animal=args.animal
    subject="Nilson" if animal=="N" else "Figaro"
    cutoff=.7 if animal=="N" else .5
    geom=[r for r in csv.DictReader(args.geometry.open(newline="")) if r["monkey"]==animal]
    theta,_=build_angles(geom)
    _,_,placement=design(geom)
    wholefold=make_folds(placement,5123)
    prior=list(csv.DictReader(args.previous_fit_table.open(newline="")))
    cache=args.trial_cache or args.output/f"{animal}_native_IT_trial_window_cache.npz"
    with np.load(cache) as f:
        raw,square,info,sites=(f[k] for k in ("mean","square_mean","info","sites"))
        raw_trial=f["trial"] if "trial" in f else 1+np.arange(raw.shape[0])
    fold,stim=fold_repeats(info)
    cached=windows_by_stimulus(raw,square,stim,np.ones(len(stim),dtype=bool))
    full_m,full_sq,full_n,pair,native,_=load_compback(animal)
    n_stim=full_m.shape[1]
    np.testing.assert_array_equal(sites,native)
    for arr,expected in zip(cached,(full_m,full_sq,full_n)):
        np.testing.assert_allclose(arr,expected,rtol=1e-10,atol=1e-9)
    test_means,test_squares,trained=[],[],[]
    response=raw[:,2,:]
    for f in range(5):
        m,_,_=windows_by_stimulus(raw,square,stim,fold==f)
        test_means.append(m[-1])
        selected=fold==f
        n=np.bincount(stim[selected],minlength=n_stim)
        assert set(n)==({1,2} if animal=="N" else {4,5})
        sums=np.zeros((n_stim,response.shape[1]))
        np.add.at(sums,stim[selected],response[selected]**2)
        test_squares.append(sums/n[:,None])
        trained.append(windows_by_stimulus(raw,square,stim,fold!=f))
    test_means=np.array(test_means)[:,pair].mean(axis=3)
    test_squares=np.array(test_squares)[:,pair].mean(axis=3)
    rows=[]
    for k in (2,1):
        y,whole,whole_noise,repeated,rep_noise=build_predictions(
            theta,pair,(full_m,full_sq,full_n),trained,wholefold,k,cutoff)
        baseline,difference=losses(y,whole,whole_noise[:,None,:]**2)
        original,=[float(r["value"]) for r in prior if r["animal"]==animal and int(r["k"])==k
                   and r["object"]=="both_objects" and r["role"]=="pooled"]
        replay=np.nansum(difference["both_objects"])/np.nansum(baseline)
        np.testing.assert_allclose(replay,original,atol=1e-8,rtol=0)
        repeat_mean,repeat_trial=repeat_losses(test_means,test_squares,repeated,rep_noise)
        layout_mean,layout_trial=repeat_losses(test_means,test_squares,repeated,rep_noise,whole)
        restricted=np.where(np.isfinite(whole[None,0:1]),repeated,np.nan)
        matched_mean,matched_trial=repeat_losses(test_means,test_squares,restricted,rep_noise)
        all_losses={
            "trial_repeats_fold_means":repeat_mean,
            "trial_repeats_single_trials":repeat_trial,
            "whole_layout_original_means":(baseline,difference),
            "matched_trial_repeats_fold_means":matched_mean,
            "matched_trial_repeats_single_trials":matched_trial,
            "matched_whole_layout_fold_means":layout_mean,
            "matched_whole_layout_single_trials":layout_trial,
        }
        np.testing.assert_array_equal(np.isfinite(matched_mean[0]),np.isfinite(layout_mean[0]))
        rows.extend(stats(all_losses,placement,k))
        print("  Whole-layout result reproduced:",k,replay,flush=True)
    add_holm(rows)
    save_csv(args.output/f"{subject}_orientation_trial_vs_layout_CV.csv",rows)
    save_csv(args.output/f"{subject}_repeat_fold_assignments.csv",[
        dict(trial=int(i),fold=f+1,stimulus=int(s)+1,block=int(b),session=int(day))
        for i,f,s,b,day in zip(raw_trial,fold,stim,info[:,9],
                               info[:,10] if info.shape[1]==11 else info[:,9])])


if __name__=="__main__":
    main()
