"""Plot the hybrid pooled attention decoder on held-out Comp_back100 trials."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter, MaxNLocator

from fit_animal_orientation import save_csv


def main(folder, font_file, *, repeat_cv=False):
    rows = []
    for animal in "NF":
        with (folder/f"{animal}_pooled_hybrid_attention_timecourses.csv").open(newline="") as stream:
            rows.extend(csv.DictReader(stream))
    assert len(rows)==222
    font_manager.fontManager.addfont(font_file)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font_file).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(2,2,sharex=True,sharey="row",figsize=(7.85,5.55))
    extent = 0
    for j,(animal,name) in enumerate((("N","Nilson"),("F","Figaro"))):
        data = [r for r in rows if r["animal"]==animal]
        for i,series in enumerate([
                [("attend_monkey","#B53B34","Monkey target"),
                 ("attend_crocodile","#286CB0","Crocodile target")],
                [("balanced_accuracy","#343B41",None)]]):
            ax = axes[i,j]
            ax.axvspan(300,500,color="#F0F0F0",zorder=0)
            ax.axvline(0,color="#858585",lw=.65,zorder=1)
            ax.axhline(0 if i==0 else .5,color="#858585",lw=.65,zorder=1)
            for role,col,label in series:
                use = [r for r in data if r["metric"]==role and r["window"]=="bin"]
                t,y,sd = np.array([[float(r[k]) for k in ("time_ms","value","bootstrap_sd")]
                                   for r in use]).T
                assert len(t)==35 and np.all(np.diff(t)==20)
                ax.fill_between(t,y-sd,y+sd,color=col,alpha=.16,lw=0)
                ax.plot(t,y,color=col,lw=1.6,label=label)
                if i==0:
                    extent = max(extent,max(np.abs(y)+sd))
            ax.set(xlim=(-200,500),xticks=[-200,0,200,400,500])
            ax.tick_params(labelsize=9,labelleft=True)
            if i==1:
                ax.set_ylim(.4,1.02)
                ax.set_yticks([.5,.6,.7,.8,.9,1])
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
                ax.set_xlabel("Time from stimulus onset (ms)",fontsize=10)
        late = next(x for x in data if (x["metric"],x["window"])==("balanced_accuracy","late"))
        axes[0,j].set_title(f"{name} | {int(late['n_trials']):,} trials",fontsize=11,pad=8)
    limit = max(.5,np.ceil(1.08*extent*2)/2)
    axes[0,0].set_ylim(-limit,limit)
    axes[0,0].yaxis.set_major_locator(MaxNLocator(5,symmetric=True))
    axes[0,0].set_ylabel("Pooled score (log odds)",fontsize=10)
    axes[1,0].set_ylabel("Balanced accuracy",fontsize=10)
    fig.suptitle("Comp_back100 | Pooled V1 + V4 + IT attention decoder",fontsize=13,y=.975)
    subtitle = ("Trial-repeat CV  |  RF-gated V1/V4, ungated IT  |  300–500 ms training"
                "  |  ±1 bootstrap SD" if repeat_cv else
                "RF-gated V1/V4  |  Ungated IT  |  Training: 300–500 ms  |  ±1 bootstrap SD")
    fig.text(.5,.925,subtitle,ha="center",fontsize=9)
    h,l = axes[0,0].get_legend_handles_labels()
    fig.legend(h,l,ncol=2,loc="lower center",frameon=False,fontsize=9)
    fig.subplots_adjust(left=.113,right=.977,top=.84,bottom=.18,hspace=.22,wspace=.23)
    stem = folder/("CompBack100_pooled_hybrid_attention_repeat_CV_timecourses" if repeat_cv else
                   "CompBack100_pooled_hybrid_attention_timecourses")
    for ext in (".svg",".png"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    save_csv(stem.with_suffix(".csv"),rows)
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    p.add_argument("--repeat-cv",action="store_true")
    args = p.parse_args()
    main(args.folder,args.font_file,repeat_cv=args.repeat_cv)
