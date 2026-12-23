"""Compare matched monkey-foreground/crocodile-foreground IT responses over time."""
import argparse
from pathlib import Path

import numpy as np
from scipy.stats import false_discovery_control

from analyze_it_relative_attention import matched_effect
from fit_animal_orientation import save_csv
from test_it_background_preference import sign_test


def run(root,animal):
    contrasts,layout,sites,visual,sd = matched_effect(root,animal)
    assert np.isfinite(contrasts).all()
    rng = np.random.default_rng(4130+(animal=="F"))
    epochs = {"Early":contrasts[:,1]-contrasts[:,0],
              "Late":contrasts[:,2]-contrasts[:,0],
              "Prestimulus":contrasts[:,0],
              "Late minus early":contrasts[:,2]-contrasts[:,1],
              "Early raw":contrasts[:,1],"Late raw":contrasts[:,2]}
    results,summary = [],[]
    for label,d in epochs.items():
        mean = d.mean(axis=0)
        p = sign_test(d,rng)
        q_all = false_discovery_control(p,method="bh")
        q_visual = np.full(len(p),np.nan)
        q_visual[visual] = false_discovery_control(p[visual],method="bh")
        for i,s in enumerate(sites):
            results.append(dict(animal=animal,site=int(s),window=label,
                visually_responsive=int(visual[i]),n_layouts=int(layout.sum()),
                monkey_minus_crocodile=mean[i],
                monkey_minus_crocodile_baseline_sd=mean[i]/sd[i] if sd[i]>0 else np.nan,
                p=p[i],q_visual=q_visual[i],q_all=q_all[i]))
        for subset,sel,q in [("visually responsive",visual,q_visual),
                             ("all native IT",np.ones(len(p),bool),q_all)]:
            sig = sel & (q<.05)
            summary.append(dict(animal=animal,window=label,subset=subset,n_sites=sel.sum(),
                 n_layouts=layout.sum(),n_positive=np.sum(sig&(mean>0)),
                 n_negative=np.sum(sig&(mean<0)),
                 median_difference_sd=np.median(mean[sel]/sd[sel]),
                 median_abs_significant_sd=np.median(np.abs(mean[sig]/sd[sig])) if any(sig) else ""))
    return results,summary


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    rows,summary = [],[]
    for a in "NF":
        local,est = run(args.cache_root,a)
        rows.extend(local)
        summary.extend(est)
    save_csv(args.output/"CompBack100_IT_animal_preference_early_late_sites.csv",rows)
    save_csv(args.output/"CompBack100_IT_animal_preference_early_late_summary.csv",summary)
