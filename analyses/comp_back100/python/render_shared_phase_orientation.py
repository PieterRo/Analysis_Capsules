"""Plot unique held-out orientation prediction by object and foreground."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("table",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args=p.parse_args()
    font_manager.fontManager.addfont(args.font_file)
    name=font_manager.FontProperties(fname=args.font_file).get_name()
    plt.rcParams.update({"font.family":name,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False})
    with args.table.open(newline="") as stream:
        rows=list(csv.DictReader(stream))
    fig,axes=plt.subplots(2,2,sharex=True,sharey=True,figsize=(7.85,5.25))
    for i,animal in enumerate("NF"):
        for j,obj in enumerate(("crocodile","monkey_image")):
            ax=axes[i,j]
            use=[r for r in rows if r["animal"]==animal and r["object"]==obj
                 and r["metric"]=="condition_delta_R2"]
            for idx,k in enumerate(("2","1")):
                for role,dx,color,lab in [("attended",-.11,"#B53B34","Attended / foreground"),
                                          ("unattended",.11,"#286CB0","Unattended / rear")]:
                    r,=[r for r in use if r["k"]==k and r["role"]==role]
                    m,lo,hi=[float(r[v]) for v in ("value","low","high")]
                    ax.plot([idx+dx]*2,[lo,hi],color=color,lw=1.1)
                    ax.plot(idx+dx,m,color=color,marker="o",ms=4.4,ls="none",
                            label=lab if idx==0 else None)
            animal_label=("Nilson","Figaro")[i]
            obj_label=("Crocodile","Monkey image")[j]
            ax.set_title(f"{animal_label} | {obj_label}\n{use[0]['n_layouts']} quartets, "
                         f"{use[0]['n_sites']} IT sites",fontsize=11,pad=7)
            ax.axhline(0,color="#858585",lw=.65,zorder=0)
            ax.set(xlim=(-.48,1.48),ylim=(-.23,.44),xticks=[0,1],
                   xticklabels=["180° axis","360° direction"],yticks=[-.2,0,.2,.4])
            ax.tick_params(labelsize=9,labelbottom=True)
            if j==0:
                ax.set_ylabel("Unique held-out ΔR²",fontsize=10)
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    h,l=axes[0,0].get_legend_handles_labels()
    fig.legend(h,l,loc="lower center",frameon=False,ncol=2,fontsize=9)
    fig.suptitle("Comp_back100 | IT orientation tuning with a shared preferred phase",
                 fontsize=13,y=.98)
    fig.subplots_adjust(left=.11,right=.98,bottom=.15,top=.84,hspace=.61,wspace=.18)
    for suffix in (".png",".svg"):
        fig.savefig(args.out.with_suffix(suffix),dpi=220,facecolor="white")


if __name__=="__main__":
    main()
