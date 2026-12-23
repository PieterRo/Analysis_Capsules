"""Plot balanced 10-ms accuracy with a stratified trial bootstrap."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter
import numpy as np

BOOT = 3000
STEM = "Capsules_IT_attended_color_accuracy_timecourse_trial_bootstrap"


def estimates(folder,animal,rows):
    with np.load(folder/f"Capsules_IT_attended_color_{animal}_scores_weights.npz") as f:
        time = f["times"]
        logit = f["scores"]
        np.testing.assert_array_equal(f["trial"],[int(r["trial"]) for r in rows])
        np.testing.assert_array_equal(f["fold"],[int(r["fold"]) for r in rows])
    np.testing.assert_array_equal(time,np.arange(-195,500,10))
    y = np.array([int(r["target_yellow"]) for r in rows])
    w = np.array([float(r["evaluation_weight"]) for r in rows])
    keys = [[int(r[k]) for k in ("day","quartet","physical_color_configuration","target_side")]
            for r in rows]
    unique,group = np.unique(keys,axis=0,return_inverse=True)
    np.testing.assert_allclose(np.bincount(group,weights=w),w.sum()/len(unique))
    np.testing.assert_allclose(w[y==0].sum(),w[y==1].sum())
    ok = (logit>=0)==y[:,None]
    acc = np.average(ok,axis=0,weights=w)
    np.testing.assert_allclose(acc,np.mean([np.average(ok[y==k],axis=0,weights=w[y==k])
                                            for k in (0,1)],axis=0))
    rng = np.random.default_rng(4130+(animal=="F"))
    b = np.zeros((BOOT,len(time)))
    for j in range(len(unique)):
        ix = np.flatnonzero(group==j)
        np.testing.assert_allclose(w[ix],w[ix[0]])
        draw = rng.multinomial(len(ix),np.full(len(ix),1/len(ix)),size=BOOT)
        b += (draw@ok[ix])*w[ix[0]]
    sd = (b/w.sum()).std(axis=0,ddof=1)
    return [dict(animal=animal,time_ms=t,balanced_accuracy=a0,trial_bootstrap_sd=s,
                 n_trials=len(y),n_bootstrap=BOOT)
            for t,a0,s in zip(time,acc,sd)]


def main(folder,font):
    with (folder/"Capsules_IT_attended_color_trials.csv").open(newline="") as src:
        trials = list(csv.DictReader(src))
    rows = [r for a in "NF" for r in estimates(folder,a,[x for x in trials if x["animal"]==a])]
    stem = folder/STEM
    with stem.with_suffix(".csv").open("w",newline="") as out:
        writer = csv.DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,ax = plt.subplots(figsize=(4.8,3.2))
    ax.axhline(.5,color="#9B9B9B",lw=.8,zorder=1)
    ax.axvline(0,color="#777777",lw=.85,ls=(0,(3,3)),zorder=1)
    limits = []
    for a,name,color,style in (("N","Nilson","#292F3D","-"),
                               ("F","Figaro","#207D8B",(0,(4,2)))):
        x,y,sd = np.array([[r[k] for k in ("time_ms","balanced_accuracy","trial_bootstrap_sd")]
                           for r in rows if r["animal"]==a]).T
        lo,hi = y-sd,y+sd
        limits.extend([*lo,*hi])
        ax.fill_between(x,lo,hi,color=color,alpha=.16,lw=0)
        ax.plot(x,y,color=color,lw=1.65,ls=style,label=name)
    ax.set(xlim=(-200,500),xticks=[-200,0,200,400],
           ylim=(np.floor(min(limits)*20)/20,np.ceil(max(limits)*20)/20))
    ax.yaxis.set_major_locator(MultipleLocator(.1))
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.set_ylabel("Balanced accuracy",fontsize=9)
    ax.set_xlabel("Time from stimulus onset (ms)",fontsize=9,labelpad=6)
    ax.set_title("IT attended-color decoder",fontsize=11,pad=8)
    ax.tick_params(labelsize=8)
    ax.legend(loc="upper left",fontsize=8,facecolor="white",edgecolor="none",framealpha=1)
    fig.text(.56,.038,"10 ms bins  |  Shading: ±1 trial-bootstrap SD",ha="center",fontsize=7.5)
    fig.subplots_adjust(left=.152,right=.978,bottom=.228,top=.89)
    for ext in (".png",".svg"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    a = p.parse_args()
    main(a.folder,a.font_file)
