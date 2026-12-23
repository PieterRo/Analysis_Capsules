"""Plot Comp_back100 attention-decoder residual correlations by area pair."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MultipleLocator

from fit_animal_orientation import save_csv


def main(folder,font_file):
    rows = []
    for animal in "NF":
        with (folder/f"{animal}_rf_attention_noise_correlations.csv").open(newline="") as stream:
            rows.extend(csv.DictReader(stream))
    assert len(rows)==18
    font_manager.fontManager.addfont(font_file)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font_file).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(1,2,sharey=True,figsize=(7.1,3.8))
    pairs = ("V1-V4","V1-IT","V4-IT")
    bounds = []
    for ax,(animal,name) in zip(axes,(("N","Nilson"),("F","Figaro"))):
        ax.axhline(0,color="#858585",lw=.75,zorder=1)
        for w,offset,col,label in (("prestimulus",-.17,"#728C94","Prestimulus (−200 to 0 ms)"),
                                  ("late",.17,"#B85731","Late (300–500 ms)")):
            sub = [next(r for r in rows if r["animal"]==animal and
                        r["area_pair"]==p and r["window"]==w) for p in pairs]
            mean,lo,hi = np.array([[float(r[k]) for k in ("r","ci_low","ci_high")]
                                   for r in sub]).T
            x = np.arange(3)+offset
            bounds.extend([*lo,*hi])
            ax.bar(x,mean,width=.28,color=col,label=label,zorder=2)
            ax.errorbar(x,mean,yerr=np.maximum(0,np.array([mean-lo,hi-mean])),
                        fmt="none",ecolor="#26343A" if w=="prestimulus" else "#572A1A",
                        capsize=2.2,lw=1,zorder=3)
        ax.set_title(f"{name}\n{int(sub[0]['n_trials']):,} matched repeat trials",
                     fontsize=11,pad=8)
        ax.set(xlim=(-.48,2.48),xticks=np.arange(3),xticklabels=[p.replace("-","–") for p in pairs])
        ax.yaxis.set_major_locator(MultipleLocator(.1))
        ax.tick_params(labelsize=9,labelleft=True)
    lim = (min(-.03,np.floor((min(bounds)-.025)*10)/10),
           max(.15,np.ceil((max(bounds)+.025)*10)/10))
    axes[0].set_ylim(lim)
    axes[0].set_ylabel("Decoder residual correlation (Pearson r)",fontsize=10)
    fig.suptitle("Comp_back100 | Interareal attention-decoder correlations",fontsize=13,y=.975)
    fig.text(.5,.885,"RF-aligned scores  |  Stimulus animals pooled  |  95% layout-bootstrap intervals",
             ha="center",fontsize=9)
    h,l = axes[0].get_legend_handles_labels()
    fig.legend(h,l,ncol=2,loc="lower center",frameon=False,fontsize=9)
    fig.subplots_adjust(left=.113,right=.973,top=.72,bottom=.22,wspace=.25)
    for ext in ("svg","png"):
        fig.savefig(folder/f"CompBack100_RF_attention_noise.{ext}",dpi=220,facecolor="white")
    summary = folder/"CompBack100_RF_attention_noise.csv"
    if summary.exists():
        with summary.open(newline="") as stream:
            assert list(csv.DictReader(stream)) == rows
    else:
        save_csv(summary,rows)
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args = p.parse_args()
    main(args.folder,args.font_file)
