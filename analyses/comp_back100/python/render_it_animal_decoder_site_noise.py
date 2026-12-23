"""Plot signed decoder–site noise correlations by RF animal and attention group."""
import argparse
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MultipleLocator

from compback100_decoder_noise_fig2d import read


def main(folder,font):
    stem = folder/"CompBack100_IT_decoder_RF_animal_noise"
    data = [r for r in read(stem.with_suffix(".csv"))
            if (r["readout"],r["attended"])==("Held-out","Pooled")
            and r["site_group"] in ("All","A","N")]
    assert len(data)==12
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(2,2,sharex=True,sharey=True,figsize=(7.85,5.25))
    bounds = []
    for j,(a,name) in enumerate((("N","Nilson"),("F","Figaro"))):
        for i,area in enumerate(("V1","V4")):
            ax = axes[j,i]
            rows = {r["site_group"]:r for r in data if (r["animal"],r["area"])==(a,area)}
            ax.axhline(0,color="#858585",lw=.75,zorder=1)
            for k,(obj,fill,ink) in enumerate((
                    ("monkey","#B53B34","#531915"),("crocodile","#286CB0","#103655"))):
                mean,sem = np.array([[float(rows[g][f"{obj}_r"]),float(rows[g][f"{obj}_sem"])]
                                     for g in ("All","A","N")]).T
                x = np.arange(3)+(-.17,.17)[k]
                bounds.extend([*(mean-sem),*(mean+sem)])
                ax.bar(x,mean,width=.28,color=fill,label=f"RF on {obj}",zorder=2)
                ax.errorbar(x,mean,yerr=sem,fmt="none",ecolor=ink,capsize=2.2,lw=1,zorder=3)
            ax.set_title(f"{name} | {area}–IT",fontsize=11,pad=8)
            ax.set(xlim=(-.48,2.48),xticks=np.arange(3),xticklabels=("All","A","N"))
            ax.yaxis.set_major_locator(MultipleLocator(.1))
            ax.tick_params(labelsize=9,labelleft=True,labelbottom=True)
    limit = np.ceil((max(abs(np.asarray(bounds)))+.015)/.05)*.05
    axes[0,0].set_ylim(-limit,limit)
    fig.supylabel("Noise correlation with IT decoder (Pearson r)",fontsize=10,x=.03)
    fig.suptitle("Comp_back100 | IT animal decoder and V1/V4 sites",fontsize=13,y=.975)
    fig.text(.5,.925,"300–500 ms  |  Same sites in both RF conditions  |  Site and layout bootstrap SEM",
             ha="center",fontsize=9)
    h,l = axes[0,0].get_legend_handles_labels()
    fig.legend(h,l,ncol=2,loc="lower center",frameon=False,fontsize=9)
    fig.subplots_adjust(left=.105,right=.977,top=.835,bottom=.15,hspace=.40,wspace=.25)
    for ext in (".svg",".png"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args = p.parse_args()
    main(args.folder,args.font_file)
