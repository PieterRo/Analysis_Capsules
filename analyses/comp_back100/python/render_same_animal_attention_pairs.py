"""Plot raw-correlation changes and crossed-site bootstrap SEMs."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MultipleLocator


def main(folder, font_file):
    stem = folder/"CompBack100_same_animal_attention"
    with stem.with_name(stem.name+"_summary").with_suffix(".csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows)==18
    font_manager.fontManager.addfont(font_file)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font_file).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(1,3,figsize=(8.6,3.8),sharey=True)
    actions = tuple(dict.fromkeys(r["area_pair"] for r in rows))
    bounds = []
    for ax,(sub,name) in zip(axes,(("pooled","Pooled"),("N","Nilson"),("F","Figaro"))):
        ax.axhline(0,color="#858585",lw=.75,zorder=1)
        for g,shift,color,ink in [("A-A",-.17,"#B53B34","#531915"),
                                  ("N-N",.17,"#286CB0","#103655")]:
            matched = [next(r for r in rows if (r["animal"],r["area_pair"],r["group"])==
                            (sub,p,g)) for p in actions]
            mean,sem = np.array([[float(r[k]) for k in ("delta_r","sem_delta_r")]
                                 for r in matched]).T
            x = np.arange(3)+shift
            bounds.extend([*(mean-sem),*(mean+sem)])
            ax.bar(x,mean,width=.28,color=color,label=g.replace("-","–"),zorder=2)
            ax.errorbar(x,mean,yerr=sem,fmt="none",ecolor=ink,capsize=2.2,lw=1,zorder=3)
        ax.set_title(name,fontsize=11,pad=8)
        ax.set(xlim=(-.48,2.48),xticks=np.arange(3),
               xticklabels=[s.replace("-","–") for s in actions])
        ax.yaxis.set_major_locator(MultipleLocator(.025))
        ax.tick_params(labelsize=9,labelleft=True)
    axes[0].set_ylim(np.floor((min(bounds)-.007)/.025)*.025,
                     np.ceil((max(bounds)+.007)/.025)*.025)
    axes[0].set_ylabel("Same − different animal (Δr)",fontsize=10)
    fig.suptitle("Comp_back100 | Same-animal noise correlation",fontsize=13,y=.975)
    fig.text(.5,.885,"300–500 ms  |  RF-switching pairs  |  Site-bootstrap SEM",
             ha="center",fontsize=9)
    h,l = axes[0].get_legend_handles_labels()
    fig.legend(h,l,ncol=2,loc="lower center",frameon=False,fontsize=9)
    fig.subplots_adjust(left=.095,right=.973,top=.75,bottom=.22,wspace=.31)
    for ext in (".svg",".png"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args = p.parse_args()
    main(args.folder,args.font_file)
