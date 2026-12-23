"""Reproduce the Fig. 2h pair comparison for Comp_back100."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy import stats

from decode_rf_attention_noise import CHANNELS, rf_objects, response, visually_responsive
from fit_animal_orientation import save_csv


LOWER_PAIRS = ((0,0,"V1-V1"),(0,1,"V1-V4"),(1,1,"V4-V4"))
IT_PAIRS = ((0,2,"V1-IT"),(1,2,"V4-IT"),(2,2,"IT-IT"))
AREAS = ("V1","V4","IT")
N_BOOT = 10_000


def attention_groups(raw, stim, pair, roles):
    n = np.bincount(stim)
    m = np.zeros((len(n),raw.shape[1]))
    np.add.at(m,stim,raw)
    # Average the two backgrounds equally for each foreground identity.
    by_condition = (m/n[:,None])[pair].mean(axis=2)
    td = (by_condition[:,1]-by_condition[:,0])*roles
    valid = roles!=0
    td[~valid] = np.nan
    nq = valid.sum(axis=0)
    eligible = nq>=5
    np.testing.assert_array_equal(np.isfinite(td).sum(axis=0),nq)
    p = np.full(td.shape[1],np.nan)
    change = np.full_like(p,np.nan)
    change[eligible] = np.nanmean(td[:,eligible],axis=0)
    se = np.nanstd(td[:,eligible],axis=0,ddof=1)/np.sqrt(nq[eligible])
    stat = np.divide(change[eligible],se,out=np.zeros_like(se),where=se>0)
    stat[(se==0)&(change[eligible]!=0)] = np.inf
    p[eligible] = 2*stats.t.sf(np.abs(stat),nq[eligible]-1)
    group = np.full(len(p), "-", dtype="<U1")
    group[(p<.05)&(change>0)] = "A"
    group[p>=.05] = "N"
    group[(p<.05)&(change<0)] = "S"
    return group,p,change,nq


def correlations(resid, q, roles, u, v):
    cross = np.zeros((2,len(u),len(v)))
    xx,yy,n = (np.zeros_like(cross) for _ in range(3))
    for k in np.unique(q):
        x,y = resid[q==k][:,u],resid[q==k][:,v]
        prod = roles[k,u][:,None]*roles[k,v][None,:]
        mask = np.array([prod==1,prod==-1])
        cross += mask*(x.T@y)
        xx += mask*np.sum(x*x,axis=0)[:,None]
        yy += mask*np.sum(y*y,axis=0)[None,:]
        n += mask*len(x)
    den = np.sqrt(xx*yy)
    r = np.divide(cross,den,where=den>0,out=np.full_like(cross,np.nan))
    return r.clip(-1,1),n.astype(int)


def run(root, cache, animal, qc, pair_defs):
    raw,pre_sq,pair,q,y,group,block,stim,trial = response(root,cache,animal)
    signs = rf_objects(animal,pair,root,qc)
    keep_sites, areas = [],[]
    n_areas = 1+max(max(a,b) for a,b,_ in pair_defs)
    for a,(first,last) in enumerate(CHANNELS[animal][:n_areas]):
        ix = slice(first-1,last)
        gate = visually_responsive(a,raw[:,:,ix],pre_sq[:,ix],signs[:,ix],q,
                                   np.ones(len(q),bool),.7 if animal=="N" else .5)
        gate &= np.isfinite(raw[:,:,ix]).all(axis=(0,1))
        gate &= (signs[:,ix]!=0).any(axis=0)
        keep_sites.extend(np.flatnonzero(gate)+first-1)
        areas.extend([a]*gate.sum())
    keep_sites,areas = np.array(keep_sites),np.array(areas)
    rraw = raw[:,2,keep_sites]
    signs = signs[:,keep_sites]
    cls,p,td,nq = attention_groups(rraw,stim,pair,signs)
    site_rows = [dict(animal=animal,site=int(s)+1,area=AREAS[a],group=c,p=pv,
                      target_minus_distractor=d,n_layouts=n)
                 for s,a,c,pv,d,n in zip(keep_sites,areas,cls,p,td,nq)]
    sums = np.zeros((group.max()+1,rraw.shape[1]))
    np.add.at(sums,group,rraw)
    sizes = np.bincount(group)[group]
    resid = rraw-sums[group]/sizes[:,None]
    assert np.max(np.abs(resid.sum(axis=0)))<1e-8
    repeat = sizes>1
    resid,q_rep = resid[repeat],q[repeat]
    result = []
    for a,b,name in pair_defs:
        u,v = np.flatnonzero(areas==a),np.flatnonzero(areas==b)
        r,n = correlations(resid,q_rep,signs,u,v)
        mask = (n>=20).all(axis=0) & np.isfinite(r).all(axis=0)
        if a==b:
            mask = np.triu(mask,k=1)
        i,j = np.nonzero(mask)
        z = np.arctanh(np.clip(r,-1+1e-12,1-1e-12))
        for ii,jj in zip(i[:4],j[:4]):
            local = signs[q_rep,u[ii]]*signs[q_rep,v[jj]]
            for h,match in enumerate([local==1,local==-1]):
                np.testing.assert_allclose(r[h,ii,jj],
                    np.corrcoef(resid[match,u[ii]],resid[match,v[jj]])[0,1],atol=1e-12)
        rows = [dict(animal=animal,area_pair=name,site1=int(keep_sites[u[ii]])+1,
                      site2=int(keep_sites[v[jj]])+1,
                      group1=cls[u[ii]],group2=cls[v[jj]],n_same=n[0,ii,jj],
                      n_diff=n[1,ii,jj],r_same=r[0,ii,jj],r_diff=r[1,ii,jj],
                      z_same=z[0,ii,jj],z_diff=z[1,ii,jj])
                for ii,jj in zip(i,j)]
        result.extend(rows)
        print(animal,name,"all eligible",len(rows),
              {g:sum(x["group1"]==x["group2"]==g for x in rows) for g in "AN"},flush=True)
    return result,site_rows


def pair_summary(pairs,sites,pair_defs):
    rng = np.random.default_rng(4132)
    summary, stores = [],{}
    for label in "AN":
        for a in "NF":
            used_areas = sorted({AREAS[i] for i,j,_ in pair_defs} | {AREAS[j] for i,j,_ in pair_defs})
            ids = {area:np.array([s["site"] for s in sites if
                   (s["animal"],s["area"],s["group"])==(a,area,label)]) for area in used_areas}
            draw = {k:rng.multinomial(len(v),np.full(len(v),1/len(v)),size=N_BOOT)
                    for k,v in ids.items()}
            for i,j,name in pair_defs:
                one,two = AREAS[i],AREAS[j]
                use = [p for p in pairs if p["animal"]==a and p["area_pair"]==name
                       and p["group1"]==p["group2"]==label]
                left,right = [np.searchsorted(ids[area],[p[key] for p in use])
                              for area,key in [(one,"site1"),(two,"site2")]]
                s,z = (np.array([p[k] for p in use]) for k in ("z_same","z_diff"))
                n = np.zeros((len(ids[one]),len(ids[two])))
                matrix = np.zeros((*n.shape,2))
                n[left,right] = 1
                matrix[left,right] = np.c_[s,z]
                w1,w2 = draw[one].astype(float),draw[two].astype(float)
                freq = np.sum((w1 @ n)*w2,axis=1)
                acc = np.column_stack([np.sum((w1 @ matrix[:,:,k])*w2,axis=1)
                                       for k in (0,1)])
                store = (len(s),np.array([s.sum(),z.sum()]),freq,acc)
                stores[a,name,label] = store
                summary.append(estimates(a,name,label,store))
    for _,_,name in pair_defs:
        for label in "AN":
            combine = tuple(sum(z) for z in zip(stores["N",name,label],stores["F",name,label]))
            stores["pooled",name,label] = combine
            summary.append(estimates("pooled",name,label,combine))
    contrasts = []
    for a in ("N","F","pooled"):
        for _,_,name in pair_defs:
            aa,nn = [stores[a,name,k] for k in "AN"]
            n,s,counts,totals = aa
            n0,s0,counts0,totals0 = nn
            valid = (counts>0)&(counts0>0)
            delta = lambda z: z[...,0]-z[...,1]
            estimate = delta(s/n)-delta(s0/n0)
            boot = (delta(totals[valid]/counts[valid,None])-
                    delta(totals0[valid]/counts0[valid,None]))
            se = boot.std(ddof=1)
            lo,hi = np.quantile(boot,[.025,.975])
            contrasts.append(dict(animal=a,area_pair=name,n_AA=n,n_NN=n0,
                                  delta_z_AA_minus_NN=estimate,SE=se,Lower95=lo,Upper95=hi,
                                  PUnadjusted=2*stats.norm.sf(abs(estimate/se))))
    return summary,contrasts


def estimates(animal,name,label,store):
    n,total,bn,bs = store
    valid = bn>0
    assert valid.mean()>.95 and n>0
    z = total/n
    draws = bs[valid]/bn[valid,None]
    d_r = np.tanh(z[0])-np.tanh(z[1])
    b_r = np.tanh(draws[:,0])-np.tanh(draws[:,1])
    b_z = draws[:,0]-draws[:,1]
    lo,hi = np.quantile(b_r,[.025,.975])
    dz = z[0]-z[1]
    return dict(animal=animal,area_pair=name,group=label+"-"+label,n_pairs=n,
                r_same=np.tanh(z[0]),r_different=np.tanh(z[1]),delta_r=d_r,
                sem_delta_r=b_r.std(ddof=1),low95_delta_r=lo,high95_delta_r=hi,delta_z=dz,
                p_delta_z=2*stats.norm.sf(abs(dz/b_z.std(ddof=1))))


def mixed(pairs,capsule_source,pair_defs):
    # Reuse the Fig. 2h REML implementation with two crossed site memberships.
    if capsule_source is None:
        from pair_site_reml import sufficient,fit,add,verify_precision
    else:
        # Preserve replay of an explicitly supplied legacy source bundle.
        sys.path.insert(0,str(capsule_source))
        try:
            from fit_attention_pair_mixed import sufficient,fit,add,verify_precision
        finally:
            sys.path.pop(0)
    verify_precision()
    raw,design,obs = [],[],[]
    for i,a in enumerate("NF"):
        d = [p for p in pairs if p["animal"]==a and p["group1"]==p["group2"]
             and p["group1"] in "AN"]
        ca = {name:k for k,(_,_,name) in enumerate(pair_defs)}
        area = np.array([ca[p["area_pair"]]+3*i for p in d])
        tag = np.array([p["group1"]=="A" for p in d])
        endpoints = np.array([[p["site1"],p["site2"]] for p in d])
        target = np.array([p["z_same"]-p["z_diff"] for p in d])
        X = np.c_[np.eye(6)[area],tag]
        raw.append((area,tag,endpoints,target))
        design.append(X)
        obs.append(target)
    weights = np.bincount(np.concatenate([r[0] for r in raw]),minlength=6).astype(float)
    weights /= weights.sum()
    result = []
    shared = [sufficient(X,y,r[2]) for X,y,r in zip(design,obs,raw)]
    b,cv,variances = fit(shared)
    for label,L in (("N-N",np.r_[weights,0]),("A-A",np.r_[weights,1]),
                    ("A-A minus N-N",np.eye(7)[6])):
        add(result,"Pooled, shared group effect",label,L,b,cv)
    specific = []
    for i,(area,tag,endpoints,target) in enumerate(raw):
        X = np.c_[np.eye(6)[area],tag*(i==0),tag*(i==1)]
        specific.append(sufficient(X,target,endpoints))
    b,cv,_ = fit(specific)
    for i,a in enumerate("NF"):
        w = weights.copy()
        w[np.arange(6)//3!=i]=0
        w /= w.sum()
        bgroup = np.eye(8)[6+i]
        for label,L in (("N-N",np.r_[w,0,0]),("A-A",np.r_[w,0,0]+bgroup),
                        ("A-A minus N-N",bgroup)):
            add(result,f"{a}, monkey-specific group effect",label,L,b,cv)
    if pair_defs == IT_PAIRS:
        add(result,"Monkey interaction","Figaro minus Nilson in A-A minus N-N",
            np.eye(8)[7]-np.eye(8)[6],b,cv)
    print("Shared mixed-model pair and site variance:",variances,flush=True)
    return result


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("capsule_source",type=Path,nargs="?",
                   help="Optional legacy REML helper directory")
    p.add_argument("--it",action="store_true",help="Compare V1-IT, V4-IT, and IT-IT")
    args = p.parse_args()
    out = args.output
    pair_defs = IT_PAIRS if args.it else LOWER_PAIRS
    pairs,sites = [],[]
    for a in "NF":
        pp,ss = run(args.cache_root,args.cache_root/"rf_attention_noise",a,args.qc,pair_defs)
        pairs.extend(pp)
        sites.extend(ss)
    save_csv(out/"CompBack100_same_animal_attention_sites.csv",sites)
    save_csv(out/"CompBack100_same_animal_attention_pairs.csv",pairs)
    summary,contrasts = pair_summary(pairs,sites,pair_defs)
    save_csv(out/"CompBack100_same_animal_attention_summary.csv",summary)
    save_csv(out/"CompBack100_same_animal_attention_area_contrasts.csv",contrasts)
    save_csv(out/"CompBack100_same_animal_attention_mixed.csv",mixed(pairs,args.capsule_source,pair_defs))
    min50 = [p for p in pairs if min(p["n_same"],p["n_diff"])>=50]
    save_csv(out/"CompBack100_same_animal_attention_mixed_min50.csv",mixed(min50,args.capsule_source,pair_defs))
