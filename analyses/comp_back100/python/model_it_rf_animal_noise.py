"""Site-paired mixed model for the pooled Comp_back100 RF-animal plot."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.mixed_linear_model import MixedLM
from statsmodels.stats.multitest import multipletests

from fit_animal_orientation import save_csv
from it_animal_decoder_site_noise import BOOT, cor, fisher, inputs, moments

TERMS = ("RF", "Area", "A_vs_N", "RF:Area", "RF:A_vs_N", "Area:A_vs_N", "RF:Area:A_vs_N")


def regressors(monkey, area, group, rf):
    m = .5 if monkey == "F" else -.5
    a = .5 if area == "V4" else -.5
    g = .5 if group == "A" else -.5
    return dict(intercept=1., monkey=m, RF=rf, Area=a, A_vs_N=g,
                **{"RF:Area": rf*a, "RF:A_vs_N": rf*g, "Area:A_vs_N": a*g,
                   "RF:Area:A_vs_N": rf*a*g, "RF:monkey": rf*m})


def layout_bootstrap(acc, draws, rng):
    """Paired layout and site resampling within one monkey/area/group."""
    n = acc.shape[1]
    means = np.empty((len(draws), 2))
    packed = acc.reshape(len(acc), -1)
    for start in range(0, len(draws), 160):
        sl = slice(start, start+160)
        q = draws[sl] @ packed
        z = fisher(cor(q.reshape(-1, n, 2, 4)))
        good = np.isfinite(z).all(axis=2)
        sw = rng.multinomial(n, np.full(n, 1/n), size=len(q))*good
        total = sw.sum(axis=1)
        means[sl] = np.divide((np.where(good[...,None],z,0)*sw[...,None]).sum(axis=1),
                              total[:,None], out=np.full((len(q),2),np.nan),
                              where=total[:,None]>0)
    return means


def run(root, qc, original, output):
    raw = pd.read_csv(original)
    old = raw[(raw["readout"]=="Held-out") & (raw["attended"]=="Pooled")]
    old = old[old["site_group"].isin(["A","N"])].set_index(["animal","site"])
    rows, boots, designs, ns = [], [], [], []
    rng = np.random.default_rng(413019)
    for monkey in ("N","F"):
        x, score, _, q, _, role, sites = inputs(root, monkey, qc)
        acc = moments(x,score,q,role,np.ones(len(q),bool))
        total = acc.sum(axis=0)
        r = cor(total)
        counts = total[...,3]
        keep = (counts>=20).all(axis=1)&np.isfinite(r).all(axis=1)
        draws = rng.multinomial(len(role),np.full(len(role),1/len(role)),size=BOOT)
        for area in ("V1","V4"):
            for group in ("A","N"):
                choose = np.flatnonzero([valid and s["area"]==area and s["group"]==group
                                         for valid,s in zip(keep,sites)])
                bm = layout_bootstrap(acc[:,choose],draws,rng)
                for j, rf in enumerate((.5,-.5)):
                    predictors = regressors(monkey,area,group,rf)
                    for i in choose:
                        site = int(sites[i]["site"])
                        match = old.loc[monkey,site]
                        assert match["area"]==area and match["site_group"]==group
                        obj = ("monkey","crocodile")[j]
                        assert counts[i,j]==match[obj+"_n"]
                        np.testing.assert_allclose(r[i,j],match[obj+"_r"],atol=1e-12,rtol=0)
                        rows.append(dict(site=f"{monkey}:{site}",z=fisher(r[i,j]),**predictors))
                    boots.append(bm[:,j])
                    ns.append(len(choose))
                    designs.append(list(predictors.values()))
                print(monkey,area,group,len(choose),flush=True)
    df = pd.DataFrame(rows)
    assert len(df)==2*len(old) and df.groupby("site").size().eq(2).all()
    cols = list(regressors("N","V1","N",.5))
    fit = MixedLM(df["z"],df[cols],groups=df["site"]).fit(reml=True,method="powell")
    assert fit.converged
    print("Random-intercept and residual variances",fit.cov_re.iloc[0,0],fit.scale)

    # Equal-sized paired observations have common compound-symmetric error.
    # Average and difference blocks are orthogonal with this coding; GLS and
    # OLS fixed-effect estimates coincide. Verify this before bootstrapping.
    point = np.linalg.lstsq(df[cols],df["z"],rcond=None)[0]
    np.testing.assert_allclose(point,fit.fe_params,atol=1e-9,rtol=0)
    root_n = np.sqrt(ns)
    coef_map = np.linalg.pinv(np.asarray(designs)*root_n[:,None])*root_n
    values = np.column_stack(boots)
    values = values[np.isfinite(values).all(axis=1)]@coef_map.T
    assert len(values)>.99*BOOT
    fit_terms = []
    for term in TERMS+("monkey","RF:monkey"):
        j = cols.index(term)
        effect = point[j]
        b = values[:,j]
        low,high = np.quantile(b,[.025,.975])
        res_p = (1+np.sum(np.abs(b-effect)>=abs(effect)))/(len(b)+1)
        fit_terms.append(dict(term=term,estimate_z=effect,boot_low95=low,boot_high95=high,
                              p_boot=res_p,p_wald=fit.pvalues[term],n_boot=len(b),
                              n_sites=len(old)))
    raw_p = [r["p_boot"] for r in fit_terms[:len(TERMS)]]
    wald = [r["p_wald"] for r in fit_terms[:len(TERMS)]]
    for row,p,pw in zip(fit_terms,multipletests(raw_p,method="holm")[1],
                        multipletests(wald,method="holm")[1]):
        row.update(p_boot_holm=p,p_wald_holm=pw)
    for row in fit_terms:
        row.setdefault("p_boot_holm","")
        row.setdefault("p_wald_holm","")
        print(row,flush=True)
    save_csv(output,fit_terms)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("qc",type=Path)
    p.add_argument("original_sites_csv",type=Path)
    p.add_argument("output_csv",type=Path)
    a = p.parse_args()
    run(a.cache_root,a.qc,a.original_sites_csv,a.output_csv)
