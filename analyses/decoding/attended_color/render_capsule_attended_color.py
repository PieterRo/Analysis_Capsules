"""Plot held-out IT attended-color scores by monkey."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np


BOOT = 3000


def trial_bands(folder,animal,data,trials):
    rows = [r for r in trials if r["animal"]==animal]
    with np.load(folder/f"Capsules_IT_attended_color_{animal}_scores_weights.npz") as f:
        time = f["times"]
        logit = f["scores"]
        np.testing.assert_array_equal(f["trial"],[int(r["trial"]) for r in rows])
        np.testing.assert_array_equal(f["fold"],[int(r["fold"]) for r in rows])
    np.testing.assert_array_equal(time,[float(r["bin_center_ms"]) for r in data])
    y = np.array([int(r["target_yellow"]) for r in rows])
    w = np.array([float(r["evaluation_weight"]) for r in rows])
    keys = [[int(r[k]) for k in ("day","quartet","physical_color_configuration","target_side")]
            for r in rows]
    unique,group = np.unique(keys,axis=0,return_inverse=True)
    np.testing.assert_allclose(np.bincount(group,weights=w),w.sum()/len(unique))
    rng = np.random.default_rng(4130+(animal=="F"))
    b = np.zeros((2,BOOT,len(time)))
    for j in range(len(unique)):
        ix = np.flatnonzero(group==j)
        target = y[ix[0]]
        assert (y[ix]==target).all()
        np.testing.assert_allclose(w[ix],w[ix[0]])
        draw = rng.multinomial(len(ix),np.full(len(ix),1/len(ix)),size=BOOT)
        b[target] += (draw@logit[ix])*w[ix[0]]
    for target,color in enumerate(("purple","yellow")):
        np.testing.assert_allclose(np.average(logit[y==target],axis=0,weights=w[y==target]),
                                   [float(r["attend_"+color]) for r in data],atol=1e-10)
        b[target] /= w[y==target].sum()
        for r,sd in zip(data,b[target].std(axis=0,ddof=1)):
            r[color+"_bootstrap_sd"] = sd
    for r,sd in zip(data,(b[1]-b[0]).std(axis=0,ddof=1)):
        r["difference_bootstrap_sd"] = sd
        # Late accuracy is inherited from the earlier estimate, but its SD
        # is not plotted here; don't carry over its quartet-bootstrap value.
        del r["late_accuracy_bootstrap_sd"]


def main(folder,font,trial_bootstrap=False):
    source = folder/"Capsules_IT_attended_color_timecourses.csv"
    with source.open(newline="") as src:
        rows = list(csv.DictReader(src))
    stem = folder/"Capsules_IT_attended_color_timecourses"
    old_limits = None
    if trial_bootstrap:
        extents = [float(r["attend_"+c])+sign*float(r[c+"_bootstrap_sd"])
                   for r in rows for c in ("yellow","purple") for sign in (-1,1)]
        low,high = min(0,*extents),max(0,*extents)
        margin = .05*(high-low)
        old_limits = (low-margin,high+margin)
        with (folder/"Capsules_IT_attended_color_trials.csv").open(newline="") as src:
            trials = list(csv.DictReader(src))
        for animal in "NF":
            trial_bands(folder,animal,[r for r in rows if r["animal"]==animal],trials)
        stem = stem.with_name(stem.name+"_trial_bootstrap")
        with stem.with_suffix(".csv").open("w",newline="") as dst:
            writer = csv.DictWriter(dst,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(1,2,sharex=True,sharey=True,figsize=(6.55,3.38))
    for ax,(animal,name) in zip(axes,(("N","Nilson"),("F","Figaro"))):
        data = [r for r in rows if r["animal"]==animal]
        t = np.array([float(r["bin_center_ms"]) for r in data])
        np.testing.assert_array_equal(t,np.arange(-195,500,10))
        ax.axhline(0,color="#ABABAB",lw=.8,zorder=1)
        ax.axvline(0,color="#777777",lw=.85,ls=(0,(3,3)),zorder=1)
        for color,ink,label in (("yellow","#AD790F","Attend yellow"),
                                ("purple","#744496","Attend purple")):
            mean = np.array([float(r["attend_"+color]) for r in data])
            sd = np.array([float(r[color+"_bootstrap_sd"]) for r in data])
            ax.fill_between(t,mean-sd,mean+sd,color=ink,alpha=.16,lw=0)
            ax.plot(t,mean,color=ink,lw=1.65,label=label)
        acc = float(data[0]["late_balanced_accuracy"])
        ax.set_title(f"{name}  |  {100*acc:.1f}% late accuracy",fontsize=11,pad=8)
        ax.set(xlim=(-200,500),xticks=[-200,0,200,400])
        ax.tick_params(labelsize=8)
    axes[0].set_ylabel("IT decoder score (log odds)",fontsize=9)
    if old_limits is not None:
        axes[0].set_ylim(*old_limits)
    fig.supxlabel("Time from stimulus onset (ms)",fontsize=9,y=.15 if trial_bootstrap else .126)
    h,l = axes[0].get_legend_handles_labels()
    fig.legend(h,l,ncol=2,loc="lower center",bbox_to_anchor=(.5,.074 if trial_bootstrap else .024),
               frameon=False,fontsize=8)
    fig.subplots_adjust(left=.112,right=.981,top=.88,bottom=.28 if trial_bootstrap else .258,
                        wspace=.17)
    if trial_bootstrap:
        fig.text(.5,.03,"Shading: ±1 trial-bootstrap SD",fontsize=7.5,ha="center")
    for ext in (".png",".svg"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    p.add_argument("--trial-bootstrap",action="store_true")
    a = p.parse_args()
    main(a.folder,a.font_file,a.trial_bootstrap)
