"""Plot the all-area background readout and matched V1/V4 reference curves."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter, MaxNLocator

from fit_animal_orientation import save_csv


CITY, FOREST, GRAY = "#AD5735", "#247867", "#343B41"


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def compare(folder, reference):
    """Compare accuracy on exactly the same weighted held-out trial repeats."""
    out = []
    for a in "NF":
        pooled = read(folder/f"{a}_all_early_predictions.csv")
        key = lambda rows: [(r["trial"],r["fold"],r["weight"],r["background"],r["layout"])
                            for r in rows]
        weights = np.array([float(r["weight"]) for r in pooled])
        layout = np.array([int(r["layout"])-1 for r in pooled])
        truth = np.array([r["background"]=="2" for r in pooled])
        is_right = lambda rows: (np.array([float(r["early_logit"]) for r in rows])>0)==truth
        joint = is_right(pooled)
        n = layout.max()+1
        rng = np.random.default_rng(1284)
        draws = rng.integers(n,size=(5000,n))
        total = np.bincount(layout,weights=weights)
        np.testing.assert_allclose(total,4)
        for area in ("V1","V4"):
            fixed = read(reference/f"{a}_{area}_early_predictions.csv")
            assert key(pooled)==key(fixed)
            comp = is_right(fixed)
            delta = joint.astype(float)-comp
            effect = np.bincount(layout,weights=weights*delta)/total
            lo,hi = np.quantile(effect[draws].mean(axis=1),[.025,.975])
            out.append(dict(animal=a,reference=area,pooled=np.average(joint,weights=weights),
                            reference_accuracy=np.average(comp,weights=weights),
                            difference=effect.mean(),ci_low=lo,ci_high=hi,n_layouts=n,
                            n_weighted_trials=np.count_nonzero(weights)))
    return out


def main(folder,reference,font_file):
    font_manager.fontManager.addfont(font_file)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font_file).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(2,2,sharex=True,sharey="row",figsize=(7.85,5.55))
    extent = 0
    pooled_rows = []
    bottom_handles = []
    for j,(animal,name) in enumerate((("N","Nilson"),("F","Figaro"))):
        pooled = read(folder/f"{animal}_all_timecourses.csv")
        pooled_rows.extend(pooled)
        assert len(pooled)==144
        for i in range(2):
            ax = axes[i,j]
            ax.axvspan(40,240,color="#F0F0F0",zorder=0)
            ax.axvline(0,color="#858585",lw=.65,zorder=1)
            ax.axhline(0 if i==0 else .5,color="#858585",lw=.65,zorder=1)
            ax.set(xlim=(-200,500),xticks=[-200,0,200,400,500])
            ax.tick_params(labelsize=9,labelleft=True)
        for metric,color,name_bg in (("city_score",CITY,"City"),("forest_score",FOREST,"Forest")):
            t,y,sd = points(pooled,metric)
            extent = max(extent,max(np.abs(y)+sd))
            axes[0,j].fill_between(t,y-sd,y+sd,color=color,alpha=.16,lw=0)
            axes[0,j].plot(t,y,color=color,lw=1.6,label=name_bg)
        t,y,sd = points(pooled,"balanced_accuracy")
        ax = axes[1,j]
        ax.fill_between(t,y-sd,y+sd,color=GRAY,alpha=.16,lw=0)
        h, = ax.plot(t,y,color=GRAY,lw=1.7,label="V1 + V4 + IT")
        local = [h]
        for area,col,ls in (("V1","#387A9A","--"),("V4","#99682A",":")):
            _,ref,_ = points(read(reference/f"{animal}_{area}_timecourses.csv"),"balanced_accuracy")
            h, = ax.plot(t,ref,color=col,linestyle=ls,lw=1.45,label=area)
            local.append(h)
        if j==0:
            bottom_handles = local
        ax.set_ylim(.4,1.02)
        ax.set_yticks([.5,.6,.7,.8,.9,1])
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.set_xlabel("Time from stimulus onset (ms)",fontsize=10)
        axes[0,j].set_title(name,fontsize=11,pad=8)
    limit = max(.5,np.ceil(1.08*extent*2)/2)
    axes[0,0].set_ylim(-limit,limit)
    axes[0,0].yaxis.set_major_locator(MaxNLocator(5,symmetric=True))
    axes[0,0].set_ylabel("Pooled score (log odds)",fontsize=10)
    axes[1,0].set_ylabel("Balanced accuracy",fontsize=10)
    fig.suptitle("Comp_back100 | Pooled city vs. forest decoder",fontsize=13,y=.975)
    fig.text(.5,.925,"Background RFs only  |  Training: 40–240 ms  |  Shading: ±1 bootstrap SD",
             ha="center",fontsize=9)
    top_handles,_ = axes[0,0].get_legend_handles_labels()
    fig.legend(handles=top_handles+bottom_handles,ncol=5,loc="lower center",
               frameon=False,fontsize=9)
    fig.subplots_adjust(left=.113,right=.977,top=.84,bottom=.18,hspace=.22,wspace=.23)
    stem = folder/"CompBack100_all_areas_city_forest_background_only"
    for ext in (".svg",".png"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    save_csv(stem.with_suffix(".csv"),pooled_rows)
    save_csv(stem.with_name(stem.name+"_comparisons").with_suffix(".csv"),compare(folder,reference))
    plt.close(fig)


def points(data,metric):
    use = [r for r in data if r["metric"]==metric and r["time_ms"]]
    t,y,sd = np.array([[float(r[k]) for k in ("time_ms","value","bootstrap_sd")]
                       for r in use]).T
    assert len(t)==35 and np.all(np.diff(t)==20)
    return t,y,sd


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("reference",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args = p.parse_args()
    main(args.folder,args.reference,args.font_file)
