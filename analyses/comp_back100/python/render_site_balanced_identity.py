"""Plot held-out repeat accuracy and matched-layout fixed-weight role AUCs."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter,MultipleLocator
import numpy as np

STEM = "CompBack100_RF_role_balanced_attended_identity"


def main(folder,font):
    with (folder/f"{STEM}_summary.csv").open(newline="") as src:
        rows = list(csv.DictReader(src))
    data = {(r["animal"],r["area"],r["metric"]):r for r in rows}
    assert len(data)==12
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(1,2,sharey=True,figsize=(6.55,3.35))
    x = np.array([0,1.05,2.50,3.55])
    groups = [("N","V1"),("N","V4"),("F","V1"),("F","V4")]
    for ax,metrics in zip(axes,(
        [("Balanced accuracy","Balanced accuracy","#293340",0.)],
        [("Monkey RF AUC","RF on monkey","#B53B34",-.14),
         ("Crocodile RF AUC","RF on crocodile","#286CB0",.14)],
    )):
        for metric,label,color,dx in metrics:
            mean,lo,hi = np.array([[float(data[*key,metric][k]) for k in ("estimate","low95","high95")]
                                   for key in groups]).T
            ax.errorbar(x+dx,mean,yerr=[np.maximum(0,mean-lo),np.maximum(0,hi-mean)],
                        fmt="o",ms=4,color=color,ecolor=color,lw=1,capsize=2,label=label)
        ax.axhline(.5,color="#999999",lw=.8,zorder=1)
        ax.set(xlim=(-.48,4.03),xticks=x,xticklabels=["V1","V4","V1","V4"])
        ax.tick_params(labelsize=8)
        for u,monkey in ((.525,"Nilson"),(3.025,"Figaro")):
            ax.text(u,-.19,monkey,transform=ax.get_xaxis_transform(),ha="center",fontsize=9)
    axes[0].set_title("Balanced accuracy",fontsize=11)
    axes[1].set_title("RF-specific AUC, same decoder",fontsize=10)
    axes[0].yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    axes[0].yaxis.set_major_locator(MultipleLocator(.1))
    axes[0].set_ylabel("Held-out performance",fontsize=9)
    all_low = min(.40,min(float(r["low95"]) for r in rows))
    all_high = max(.60,max(float(r["high95"]) for r in rows))
    axes[0].set_ylim(np.floor(all_low*20)/20-.008,np.ceil(all_high*20)/20+.008)
    h,l = axes[1].get_legend_handles_labels()
    fig.legend(h,l,ncol=2,loc="lower center",bbox_to_anchor=(.5,.025),frameon=False,fontsize=8)
    fig.suptitle("Comp_back100 | RF-balanced attended-animal decoding",fontsize=12,y=.975)
    fig.subplots_adjust(left=.11,right=.98,bottom=.265,top=.81,wspace=.18)
    for ext in (".png",".svg"):
        fig.savefig((folder/STEM).with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    a = p.parse_args()
    main(a.folder,a.font_file)
