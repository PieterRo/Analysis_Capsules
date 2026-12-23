"""Render matched comparison plots for CompBack100 pRF predictors."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter, MultipleLocator


COLORS={"target":"#1764AA","distractor":"#282A2D","target-minus-distractor":"#B53535"}


def render(rows,method,out):
    fig,axes=plt.subplots(2,2,sharex=True,sharey="row",figsize=(7.85,5.25))
    for j,(animal,name,n) in enumerate((("N","Nilson",80),("F","Figaro",30))):
        use=[r for r in rows if r["animal"]==animal and r["method"]==method and r["time_ms"]]
        for i,series in enumerate((("target","distractor"),("target-minus-distractor",))):
            ax=axes[i,j]
            ax.axvspan(300,500,color="#F0F0F0",zorder=0)
            ax.axhline(0,color="#858585",lw=.65,zorder=1)
            ax.axvline(0,color="#858585",lw=.65,zorder=1)
            for key in series:
                c=COLORS[key]
                t,v,lo,hi=np.array([[float(r[k]) for k in ("time_ms","value","ci_low","ci_high")]
                                     for r in use if r["metric"]==key]).T
                assert len(t)==35 and np.all(np.diff(t)==20)
                ax.fill_between(t,lo,hi,color=c,alpha=.14,lw=0)
                ax.plot(t,v,color=c,lw=1.5,ls=(0,(4,2)) if key=="distractor" else "-",
                        label=key.capitalize() if i==0 else None)
            ax.set(xlim=(-200,500),xticks=[-200,0,200,400,500])
            if j==0:
                ax.set_ylabel("Unique held-out ΔR²" if i==0 else "Target − distractor\nΔR²",fontsize=10)
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
                ax.yaxis.set_major_locator(MultipleLocator(.05))
                ax.set_ylim((-.08,.16) if i==0 else (-.06,.20))
            if i==1:
                ax.set_xlabel("Time from stimulus onset (ms)",fontsize=10)
            ax.tick_params(labelsize=9)
        axes[0,j].set_title(f"{name}\n{n} layouts, {use[0]['n_sites']} IT sites",fontsize=11,pad=7)
    title=("Mask average (as in Fig. S3a)" if method=="mask_average" else
           "Gaussian mass without area division")
    fig.suptitle("Comp_back100 | IT population RF analysis",fontsize=13,y=.98)
    fig.text(.5,.925,title,ha="center",fontsize=10)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=2,loc="lower center",frameon=False,fontsize=9)
    fig.subplots_adjust(left=.113,right=.977,top=.815,bottom=.18,hspace=.22,wspace=.16)
    for ext in (".png",".svg"):
        fig.savefig(out.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args=p.parse_args()
    font_manager.fontManager.addfont(args.font_file)
    font=font_manager.FontProperties(fname=args.font_file).get_name()
    plt.rcParams.update({"font.family":font,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False})
    with (args.folder/"CompBack100_IT_pRF_scores.csv").open(newline="") as stream:
        rows=list(csv.DictReader(stream))
    for method,suffix in (("mask_average","mask_average"),("overlap_mass","Gaussian_mass")):
        render(rows,method,args.folder/f"CompBack100_IT_pRF_{suffix}")


if __name__=="__main__":
    main()
