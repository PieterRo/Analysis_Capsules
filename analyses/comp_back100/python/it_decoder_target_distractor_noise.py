"""Compare target and distractor coupling for a fixed animal in the lower-area RF."""
import argparse
from pathlib import Path

import numpy as np

from fit_animal_orientation import save_csv
from it_animal_decoder_site_noise import AREAS, BOOT, aggregate, cor, inputs, moments

ANIMALS = ("Monkey","Crocodile")


def target_distractor(x,score,q,y,roles):
    monkey_target = moments(x,score,q,roles,y==1)
    croc_target = moments(x,score,q,roles,y==0)
    monkey_rf = np.stack((monkey_target[:,:,0],croc_target[:,:,0]),axis=2)
    croc_rf = np.stack((croc_target[:,:,1],monkey_target[:,:,1]),axis=2)
    # Reverse the decoder score for crocodile RFs. Only the cross-product
    # changes sign; now positive always supports the RF animal.
    croc_rf[...,0] *= -1
    return np.stack((monkey_rf,croc_rf),axis=2)


def run(root,animal,qc):
    x,cv,fx,q,y,roles,sites = inputs(root,animal,qc)
    area = np.array([r["area"] for r in sites])
    cls = np.array([r["group"] for r in sites])
    rows,details = [],[]
    for readout,score in (("Held-out",cv),("Fixed-axis",fx)):
        acc = target_distractor(x,score,q,y,roles)
        total = acc.sum(axis=0)
        r = cor(total)
        n = total[...,3]
        # Match the physical sites not only between T and D, but also between
        # the two RF animals to give both comparisons the same population.
        eligible = (n>=20).all(axis=(1,2))&np.isfinite(r).all(axis=(1,2))
        rng = np.random.default_rng(4130+(animal=="F"))
        ldraw = rng.multinomial(len(roles),np.full(len(roles),1/len(roles)),size=BOOT)
        for a in AREAS:
            for label in ("A","N"):
                use = eligible & (area==a) & (cls==label)
                assert use.any()
                for j,rf in enumerate(ANIMALS):
                    z,bz = aggregate(acc[:,:,j],use,ldraw,rng)
                    bz = bz[np.isfinite(bz).all(axis=1)]
                    rv = np.tanh(z)
                    br = np.tanh(bz)
                    dz = z[0]-z[1]
                    bdz = bz[:,0]-bz[:,1]
                    lo,hi = np.quantile(bdz,[.025,.975])
                    p = (1+np.sum(abs(bdz-dz)>=abs(dz)))/(len(bdz)+1)
                    rows.append(dict(animal=animal,area=a,site_group=label,rf_animal=rf,
                        readout=readout,n_sites=use.sum(),target_r=rv[0],target_sem=br[:,0].std(ddof=1),
                        distractor_r=rv[1],distractor_sem=br[:,1].std(ddof=1),
                        delta_z=dz,delta_z_low95=lo,delta_z_high95=hi,p=p))
                    print(animal,a,label,rf,readout,"sites",use.sum(),"target",round(rv[0],3),
                          "distractor",round(rv[1],3),"delta_z",round(dz,3),"p",round(p,4),flush=True)
                    for i in np.flatnonzero(use):
                        details.append(dict(animal=animal,area=a,site_group=label,rf_animal=rf,
                            site=sites[i]["site"],readout=readout,target_n=int(n[i,j,0]),
                            distractor_n=int(n[i,j,1]),target_r=r[i,j,0],distractor_r=r[i,j,1]))
    return rows,details


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("qc",type=Path)
    args = p.parse_args()
    both = [run(args.cache_root,a,args.qc) for a in "NF"]
    rows,details = [d[0]+d[1] for d in zip(*both)]
    primary = [r for r in rows if r["readout"]=="Held-out"]
    assert len(primary)==16
    order = np.argsort([r["p"] for r in primary])
    adj = np.minimum(1,np.maximum.accumulate(
        np.array([primary[i]["p"] for i in order])*np.arange(len(order),0,-1)))
    for k,p in zip(order,adj):
        primary[k]["p_holm_primary"] = p
    for r in rows:
        r.setdefault("p_holm_primary","")
    save_csv(args.output/"CompBack100_IT_decoder_target_distractor_noise.csv",rows)
    save_csv(args.output/"CompBack100_IT_decoder_target_distractor_noise_sites.csv",details)
