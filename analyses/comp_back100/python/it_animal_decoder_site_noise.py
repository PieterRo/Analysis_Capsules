"""Correlate the signed IT decoder with V1/V4 site residuals by RF animal."""
import argparse
from pathlib import Path

import numpy as np

from compback100_decoder_noise_fig2d import demean, read
from decode_pooled_attention_hybrid import centers, repeat_outer
from decode_rf_attention_noise import CHANNELS, response, rf_objects
from fit_animal_orientation import OBJECTS, save_csv

TASKS = ("Monkey RF","Crocodile RF")
GROUPS = ("All","A","N","Responsive")
AREAS = ("V1","V4")
BOOT = 10_000


def load_weights(root,animal,sites):
    a = root/"compback100_fig2a"
    fixed_file = root/"compback100_fig2d"/"fixed_weights.csv"
    r = read(a/f"{animal}_area_attention_weights.csv")
    w = np.zeros((5,len(sites)))
    for row in r:
        if row["area"]=="IT":
            i = np.searchsorted(sites,int(row["site"])-1)
            assert sites[i]==int(row["site"])-1
            w[int(row["fold"])-1,i] = float(row["beta"])/float(row["scale"])
    w0 = np.zeros(len(sites))
    for row in read(fixed_file):
        if (row["animal"],row["area"],row["task"])==(animal,"IT","Attention"):
            i = np.searchsorted(sites,int(row["site"])-1)
            assert sites[i]==int(row["site"])-1
            w0[i] = float(row["raw_weight"])
    assert (np.count_nonzero(w,axis=1)>0).all() and np.count_nonzero(w0)>0
    expected = read(a/f"{animal}_area_attention_scores.csv")
    return w,w0,expected


def inputs(root,animal,qc):
    raw,_,pair,q,y,group,block,stim,trial = response(root,root/"rf_attention_noise",animal)
    roles = rf_objects(animal,pair,root,qc)
    it0,it1 = CHANNELS[animal][2]
    ii = np.arange(it0-1,it1)
    w,w0,expected = load_weights(root,animal,ii)
    folds = repeat_outer(root,animal,stim,trial)
    np.testing.assert_array_equal([int(r["trial"])-1 for r in expected],trial)
    np.testing.assert_array_equal([int(r["fold"])-1 for r in expected],folds)
    np.testing.assert_array_equal([r["target"] for r in expected],np.asarray(OBJECTS)[y])
    it = raw[:,2,ii]
    for k in range(5):
        test = folds==k
        c = centers(it,q,y,~test)
        fitted = (it[test]-c[q[test]])@w[k]
        np.testing.assert_allclose(fitted,[float(r["IT"]) for r,t in zip(expected,test) if t],
                                   atol=1e-8,rtol=1e-8)
    s = root/"same_animal_attention_pairs/final/CompBack100_same_animal_attention_sites.csv"
    responsive = {int(r["site"])-1:r for r in read(s) if r["animal"]==animal}
    sites,rows = [],[]
    for area,(a,b) in zip(AREAS,CHANNELS[animal][:2]):
        available = np.flatnonzero((roles[:,a-1:b]!=0).any(axis=0) &
                                   np.isfinite(raw[:,2,a-1:b]).all(axis=0))+a-1
        sites.extend(available)
        rows.extend(responsive.get(i,dict(site=i+1,area=area,group="Not selected"))
                    for i in available)
    sites = np.array(sites)
    assert not np.intersect1d(sites,ii).size
    keep = np.bincount(group)[group]>1
    _,g = np.unique(group[keep],return_inverse=True)
    ir = demean(it[keep],g)
    # Centre neural activity before applying fold-specific weights. A final
    # score centring removes any remaining exact-stimulus/block offset.
    cross = demean(np.einsum("ni,ni->n",ir,w[folds[keep]]),g)
    fixed = ir@w0
    np.testing.assert_allclose(fixed,demean(it[keep]@w0,g),rtol=1e-9,atol=1e-8)
    lower = demean(raw[keep,2,:][:,sites],g)
    print(animal,keep.sum(),"repeat trials;",len(sites),"mapped lower-area sites;",
          len(responsive),"visually responsive",flush=True)
    return lower,cross,fixed,q[keep],y[keep],roles[:,sites],rows


def moments(x,score,q,roles,condition):
    out = np.zeros((roles.shape[0],x.shape[1],2,4))
    for i in np.unique(q[condition]):
        use = condition & (q==i)
        x0,s0 = x[use],score[use]
        assert np.max(np.abs(x0.sum(axis=0)))<1e-8 and abs(s0.sum())<1e-8
        v = np.column_stack((x0.T@s0,np.sum(x0*x0,axis=0),
                             np.full(x0.shape[1],s0@s0),np.full(x0.shape[1],len(s0))))
        for j,side in enumerate((1,-1)):
            out[i,:,j] = v*(roles[i,:,None]==side)
    return out


def cor(v):
    xy,xx,yy,_ = np.moveaxis(v,-1,0)
    den = np.sqrt(xx*yy)
    return np.divide(xy,den,out=np.full_like(den,np.nan),where=den>0).clip(-1,1)


def fisher(r):
    return np.arctanh(np.clip(r,-1+1e-12,1-1e-12))


def aggregate(table,take,qdraw,rng):
    x = table[:,take]
    ns = x.shape[1]
    if not ns:
        return None
    r = cor(x.sum(axis=0))
    assert np.isfinite(r).all()
    z = fisher(r).mean(axis=0)
    boot = np.empty((len(qdraw),2))
    flat = x.reshape(x.shape[0],-1)
    for start in range(0,len(qdraw),160):
        stop = min(start+160,len(qdraw))
        qr = qdraw[start:stop]@flat
        bz = fisher(cor(qr.reshape(-1,ns,2,4)))
        # Resample sites as well as layouts; preserve paired support.
        sw = rng.multinomial(ns,np.full(ns,1/ns),size=stop-start)
        valid = np.isfinite(bz).all(axis=2)
        aw = sw*valid
        denom = aw.sum(axis=1)
        boot[start:stop] = np.divide((np.where(valid[:,:,None],bz,0)*aw[:,:,None]).sum(axis=1),
                                     denom[:,None],out=np.full((stop-start,2),np.nan),
                                     where=denom[:,None]>0)
    valid = np.isfinite(boot).all(axis=1)
    assert valid.mean()>.95
    return z,boot


def run(root,animal,qc):
    x,cv,fx,q,y,roles,sites = inputs(root,animal,qc)
    rows,details,contrasts = [],[],[]
    area = np.array([r["area"] for r in sites])
    cls = np.array([r["group"] for r in sites])
    rng = np.random.default_rng(4130+(animal=="F"))
    for model,condition,score in (("Held-out","Pooled",cv),("Fixed-axis","Pooled",fx),
            ("Held-out","Monkey target",cv),("Held-out","Crocodile target",cv)):
        acc = moments(x,score,q,roles,np.ones(len(y),bool) if condition=="Pooled"
                      else (y==int(condition=="Monkey target")))
        counts = acc.sum(axis=0)[...,3]
        r = cor(acc.sum(axis=0))
        valid = (counts>=20).all(axis=1)&np.isfinite(r).all(axis=1)
        print(animal,model,condition,"matched sites by area",
              [np.sum(valid&(area==a)) for a in AREAS],flush=True)
        qdraw = rng.multinomial(roles.shape[0],np.full(roles.shape[0],1/roles.shape[0]),
                                size=BOOT)
        for a in AREAS:
            bc = {}
            for label in GROUPS:
                use = valid & (area==a)
                if label=="Responsive":
                    use &= cls!="Not selected"
                elif label!="All":
                    use &= cls==label
                result = aggregate(acc,use,qdraw,rng)
                if result is None:
                    continue
                z,bz_full = result
                bz = bz_full[np.isfinite(bz_full).all(axis=1)]
                br = np.tanh(bz)
                est = np.tanh(z)
                diff = z[0]-z[1]
                bdiff = bz[:,0]-bz[:,1]
                lo,hi = np.quantile(bdiff,[.025,.975])
                p = (1+np.sum(abs(bdiff-diff)>=abs(diff)))/(len(bdiff)+1)
                bc[label] = diff,bz_full[:,0]-bz_full[:,1]
                rows.append(dict(animal=animal,area=a,site_group=label,readout=model,
                                 attended=condition,n_sites=use.sum(),
                                 monkey_r=est[0],monkey_sem=br[:,0].std(ddof=1),
                                 crocodile_r=est[1],crocodile_sem=br[:,1].std(ddof=1),
                                 delta_z=diff,delta_z_low95=lo,delta_z_high95=hi,p=p))
            if "A" in bc and "N" in bc:
                d = bc["A"][0]-bc["N"][0]
                b = bc["A"][1]-bc["N"][1]
                b = b[np.isfinite(b)]
                assert len(b)>.9*BOOT
                lo,hi = np.quantile(b,[.025,.975])
                p = (1+np.sum(abs(b-d)>=abs(d)))/(len(b)+1)
                contrasts.append(dict(animal=animal,area=a,readout=model,attended=condition,
                                      A_minus_N_delta_z=d,ci_low95=lo,ci_high95=hi,p=p))
        for i in np.flatnonzero(valid):
            details.append(dict(animal=animal,area=area[i],site=sites[i]["site"],site_group=cls[i],
                                readout=model,attended=condition,monkey_n=int(counts[i,0]),
                                crocodile_n=int(counts[i,1]),monkey_r=r[i,0],crocodile_r=r[i,1]))
    return rows,details,contrasts


def holm(rows):
    primary = [r for r in rows if (r["readout"],r["attended"])==("Held-out","Pooled")
               and r.get("site_group")!="Responsive"]
    order = np.argsort([r["p"] for r in primary])
    adj = np.minimum(1,np.maximum.accumulate(
            np.array([primary[i]["p"] for i in order])*np.arange(len(order),0,-1)))
    for k,p in zip(order,adj):
        primary[k]["p_holm_primary"] = p
    for r in rows:
        r.setdefault("p_holm_primary","")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc",type=Path)
    args = p.parse_args()
    tables = [run(args.cache_root,a,args.qc) for a in "NF"]
    rows,details,contrasts = [d[0]+d[1] for d in zip(*tables)]
    holm(rows)
    holm(contrasts)
    save_csv(args.output/"CompBack100_IT_decoder_RF_animal_noise.csv",rows)
    save_csv(args.output/"CompBack100_IT_decoder_RF_animal_noise_sites.csv",details)
    save_csv(args.output/"CompBack100_IT_decoder_RF_animal_noise_A_vs_N.csv",contrasts)
