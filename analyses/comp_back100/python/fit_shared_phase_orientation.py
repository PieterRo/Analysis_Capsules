"""Fit the eight-parameter, nonnegative-amplitude model on held-out placements."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from fit_animal_orientation import OBJECTS, bootstrap_tables, save_csv
from fit_signed_pca_orientation import add_holm, build_angles, dataset_inputs


VARIANTS = ((0,1),(0,),(1,))
GRID = 16


def nnls2(aa, bb, ab, x, y):
    """Closed-form two-predictor nonnegative least squares and SSE improvement."""
    va = np.divide(np.maximum(0,x),aa,out=np.zeros_like(x),where=aa>1e-12)
    vb = np.divide(np.maximum(0,y),bb,out=np.zeros_like(y),where=bb>1e-12)
    ga, gb = va*x, vb*y
    det = aa*bb-ab**2
    ca = np.divide(bb*x-ab*y,det,out=np.zeros_like(x),where=det>1e-12)
    cb = np.divide(aa*y-ab*x,det,out=np.zeros_like(y),where=det>1e-12)
    both = (det>1e-12) & (ca>=0) & (cb>=0) & (ca*x+cb*y>=np.maximum(ga,gb))
    xa = np.where(both, ca, np.where(ga>=gb, va, 0.))
    xb = np.where(both, cb, np.where(gb>ga, vb, 0.))
    return xa,xb,xa*x+xb*y


def fit_variant(theta, y, controls, train, test, k, active):
    # y: layout x foreground(crocodile, monkey) x site; already scaled by
    # each site's training spontaneous SD. No test response enters the fit.
    z = k * theta[:,active]
    c, s = np.cos(z), np.sin(z)
    xt = np.c_[np.ones(len(z)),controls]
    xt0, xt1 = xt[train], xt[test]
    xp = np.linalg.pinv(xt0,rcond=1e-9)
    yr = y[train]
    yres = yr-np.einsum("pi,ics->pcs",xt0@xp,yr)
    cr = c[train]-xt0@(xp@c[train])
    sr = s[train]-xt0@(xp@s[train])
    p = len(active)
    theta_grid = np.arange(GRID) * 2*np.pi/GRID
    phase_pairs = np.array(np.meshgrid(theta_grid,theta_grid,indexing="ij")).reshape(2,-1).T
    phases = theta_grid[:,None] if p==1 else phase_pairs
    gd = np.cos(phases)[:,None,:]*cr[None,:,:] + np.sin(phases)[:,None,:]*sr[None,:,:]
    gram = np.einsum("gip,giq->gpq",gd,gd)
    dots = np.einsum("gip,ics->gpcs",gd,yres)
    aa = gram[:,0,0,None,None]
    if p==1:
        grid_gain = np.divide(np.maximum(0,dots[:,0])**2,aa,
                              out=np.zeros_like(dots[:,0]),where=aa>1e-12).sum(axis=1)
    else:
        _,_,score = nnls2(aa,gram[:,1,1,None,None],gram[:,0,1,None,None],dots[:,0],dots[:,1])
        grid_gain = score.sum(axis=1)
    prediction = np.empty((np.count_nonzero(test),2,y.shape[-1]))
    amps = np.empty((p,2,y.shape[-1]))
    reference = np.empty((p,y.shape[-1]))
    for j in range(y.shape[-1]):
        v = yres[:,:,j]

        def loss(phi, details=False):
            g = cr*np.cos(phi)+sr*np.sin(phi)
            dg = -cr*np.sin(phi)+sr*np.cos(phi)
            gram = g.T@g
            dot = g.T@v
            if p==1:
                w = np.maximum(0,dot)/max(1e-12,gram[0,0])
            else:
                w = np.stack(nnls2(gram[0,0],gram[1,1],gram[0,1],dot[0],dot[1])[:2])
            r = g@w-v
            if details:
                return w, np.sum(r*r)
            grad = 2*np.sum((dg.T@r)*w,axis=1)
            return np.sum(r*r),grad

        ranked = np.argsort(-grid_gain[:,j],kind="stable")
        # Refine the best grid peak and the strongest separated competitors.
        starting = []
        for ix in ranked:
            candidate = phases[ix]
            if all(np.linalg.norm(np.angle(np.exp(1j*(candidate-old)))) >= np.pi/3 for old in starting):
                starting.append(candidate)
            if len(starting)==(3 if p==2 else 2):
                break
        phi = starting[0]
        _,sse = loss(phi,details=True)
        for start in starting:
            sol = minimize(loss,start,jac=True,method="L-BFGS-B",
                           options={"maxiter":80,"gtol":1e-8,"ftol":1e-12})
            if np.isfinite(sol.fun) and sol.fun<sse:
                sse,phi=sol.fun,sol.x
        weight,_ = loss(phi,details=True)
        assert (weight>=0).all() and np.isfinite(weight).all()
        gd_train=c[train]*np.cos(phi)+s[train]*np.sin(phi)
        gd_test=c[test]*np.cos(phi)+s[test]*np.sin(phi)
        beta=xp@(yr[:,:,j]-gd_train@weight)
        prediction[:,:,j]=xt1@beta+gd_test@weight
        amps[:,:,j],reference[:,j]=weight,phi
    return prediction, amps, reference


def validate():
    rng=np.random.default_rng(501)
    theta=rng.uniform(-np.pi,np.pi,(80,2))
    train=np.arange(len(theta))%4!=0
    controls=rng.normal(size=(len(theta),3))
    amp=np.array([[.9,.35],[.1,1.05]])
    phase=np.array([.31,5.25])
    for k in (1,2):
        y=np.cos(k*theta-phase)@amp + controls@np.array([[.1,.2],[-.2,.3],[.2,-.4]]) + [.4,-.18]
        y=y[:,:,None]
        pred, coef, pfit=fit_variant(theta,y,controls,train,~train,k,(0,1))
        np.testing.assert_allclose(pred,y[~train],atol=2e-6)
        np.testing.assert_allclose(coef[:,:,0],amp,atol=2e-6)
        np.testing.assert_allclose(np.exp(1j*pfit[:,0]),np.exp(1j*phase),atol=2e-6)
        only=np.cos(k*theta[:,0]-phase[0])[:,None] @ amp[0:1] + [.4,-.18]
        pred,coef,_=fit_variant(theta,only[:,:,None],np.zeros((len(theta),0)),train,~train,k,(0,))
        np.testing.assert_allclose(pred,only[~train,:,None],atol=2e-6)
        np.testing.assert_allclose(coef[0,:,0],amp[0],atol=2e-6)
    print("Noise-free synthetic tests recovered both phases and four amplitudes for k=1 and k=2.",
          flush=True)


def evaluate(x, blocks, theta, y, fold, gates, controlled, k):
    n=y.shape[0]
    assert np.isfinite(theta).all()
    base=np.full(y.shape,np.nan)
    delta_all=np.full(y.shape,np.nan)
    unique={o:np.full(y.shape,np.nan) for o in OBJECTS}
    fit_gain=np.full(y.shape,np.nan)
    design=blocks["common"]+sum((blocks[o+"_controls"] for o in OBJECTS),[])
    # A concise, separate sensitivity: position of both centroids, two
    # log-scales and log overlap, with its own intercept per foreground.
    cols=(blocks["common"][-1:] + blocks[OBJECTS[0]+"_controls"][:3] +
          blocks[OBJECTS[1]+"_controls"][:3])
    control=x[:,[c for c in design if c in cols]] if controlled else np.empty((n,0))
    for j,(mask,sd) in enumerate(gates):
        train,test=fold!=j,fold==j
        local_control=control
        if controlled:
            local_control=(control-control[train].mean(axis=0))/np.maximum(control[train].std(axis=0),1e-9)
        obs=y[:,:,mask]/sd[mask]
        actual=obs[test]
        index=np.ix_(test,[0,1],mask)
        intercept=obs[train].mean(axis=0)
        denom=(actual-intercept)**2
        base[index]=denom
        tx=np.c_[np.ones(n),local_control]
        beta=np.einsum("pi,ics->pcs",np.linalg.pinv(tx[train],rcond=1e-9),obs[train])
        baseline=np.einsum("ip,pcs->ics",tx[test],beta)
        preds={}
        for variant in VARIANTS:
            preds[variant],amp,_=fit_variant(theta,obs,local_control,train,test,k,variant)
            if len(variant)==2:
                gs=np.stack((amp[0,0]-amp[0,1],amp[1,1]-amp[1,0]))
                fit_gain[index]=gs[None,:,:]
        full=(actual-preds[(0,1)])**2
        delta_all[index]=(actual-baseline)**2-full
        for i,obj in enumerate(OBJECTS):
            unique[obj][index]=(actual-preds[(1-i,)])**2-full
        print(f"  k={k} {'controlled' if controlled else 'primary'} fold {j+1}: "
              f"{mask.sum()} sites",flush=True)
    assert all(np.array_equal(np.isfinite(base),np.isfinite(v)) for v in
               (delta_all,*unique.values(),fit_gain))
    return delta_all,unique,base,fit_gain


def boot_summary(total, unique, denom, gain, placement, rng):
    sites=np.isfinite(denom).any(axis=(0,1))
    n,s=len(np.unique(placement)),sites.sum()
    q=rng.multinomial(n,np.full(n,1/n),6000)[:,placement]
    w=rng.multinomial(s,np.full(s,1/s),6000)

    def summary(values,label,obj,role):
        point,draws=values
        lo,hi=np.quantile(draws,[.025,.975])
        p=min(1.,2*(1+min(np.count_nonzero(draws<=0),np.count_nonzero(draws>=0)))/(len(draws)+1))
        return dict(metric=label,object=obj,role=role,value=point,low=lo,high=hi,
                    p_bootstrap=p,n_sites=s)

    def both(z):
        return np.nan_to_num(z[:,:,sites]).sum(axis=1)

    def dist(z):
        return (q@z*w).sum(axis=1)

    d=both(denom)
    for obj,v in [("both_objects",total),*unique.items()]:
        zz=both(v)
        yield summary((zz.sum()/d.sum(),dist(zz)/dist(d)),"pooled_delta_R2",obj,"pooled")
    for r in bootstrap_tables({(o,"fixed_phase"):v for o,v in unique.items()},
                              denom,placement,rng):
        yield dict(metric="condition_delta_R2",object=r["object"],role=r["role"],
                   value=r["delta_R2"],low=r["low"],high=r["high"],
                   p_bootstrap=r["p_bootstrap"],n_sites=r["n_sites"])
    for k,obj in enumerate(OBJECTS):
        vals=np.nan_to_num(gain[:,k,sites])
        counts=np.isfinite(gain[:,k,sites]).astype(float)
        g=(vals.sum()/counts.sum(),dist(vals)/dist(counts))
        row=summary(g,"fitted_gain_SD",obj,"attended-minus-unattended")
        # The fitted coefficients and preferred phases are conditional on training
        # data; this interval is descriptive rather than a held-out test.
        row["p_bootstrap"]=np.nan
        yield row


def apply_holm(rows):
    keys={(r["dataset"],r["sensitivity"],r["metric"],r["role"]) for r in rows}
    for dataset,sensitivity,metric,role in sorted(keys):
        block=[r for r in rows if (r["dataset"],r["sensitivity"],r["metric"],r["role"]) ==
               (dataset,sensitivity,metric,role) and np.isfinite(r["p_bootstrap"])]
        if not block:
            continue
        for i,r in enumerate(sorted(block,key=lambda r:r["p_bootstrap"])):
            r["p_holm"]=min(1.,max(r["p_bootstrap"]*(len(block)-i),prev if i else 0))
            prev=r["p_holm"]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--verify-against",type=Path)
    p.add_argument("--grid-placements",type=Path)
    p.add_argument("--grid-cache",type=Path)
    p.add_argument("--dataset",choices=("CompBack100","back_grid4"),default="CompBack100")
    p.add_argument("--controlled",action="store_true")
    args=p.parse_args()
    validate()
    with args.geometry.open(newline="") as stream:
        geom=list(csv.DictReader(stream))
    rows, angle_rows=[], []
    for animal in "NF":
        if args.dataset=="CompBack100":
            layout=[r for r in geom if r["monkey"]==animal and int(r["unique_pose"])]
        else:
            with (args.grid_placements/f"{animal}_grid_placements.csv").open(newline="") as stream:
                layout=list(csv.DictReader(stream))
        th, audit=build_angles(layout)
        angle_rows.extend(audit)
        x,blocks,placement,fold,gates,y,trials=dataset_inputs(args.dataset,animal,layout,args)
        print(args.dataset,animal,len(layout),"whole layouts",trials,"correct trials",flush=True)
        for k in (2,1):
            estimated=evaluate(x,blocks,th,y,fold,gates,args.controlled,k)
            for r in boot_summary(*estimated,placement,np.random.default_rng(731+(animal=="F"))):
                rows.append(dict(dataset=args.dataset,animal=animal,
                                 sensitivity="position_scale_overlap" if args.controlled else "primary",
                                 k=k,n_layouts=len(layout),n_trials=trials,**r,p_holm=np.nan))
            print("  Completed k",k,flush=True)
    apply_holm(rows)
    outstem=args.dataset+("_controlled" if args.controlled else "_primary")
    save_csv(args.output/f"{outstem}_shared_phase.csv",rows)
    if not args.controlled:
        save_csv(args.output/f"{args.dataset}_signed_pca_angles.csv",angle_rows)


if __name__=="__main__":
    main()
