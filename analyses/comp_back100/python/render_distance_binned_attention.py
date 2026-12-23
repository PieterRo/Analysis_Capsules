"""Plot available-data and RF-count-matched attended-animal accuracies."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, PercentFormatter
import numpy as np

STEM = "CompBack100_attended_identity_by_RF_distance"
BINS = ("On animal","0-<2 deg",">=2 deg","2-<4 deg",">=4 deg")
NAMES = ("On animal","0–<2°","≥2°","2–<4°","≥4°")
SUBJECTS = (("N","Nilson","#292F3D","o"),("F","Figaro","#207D8B","s"))


def main(folder,font):
    with (folder/f"{STEM}_summary.csv").open(newline="") as src:
        rows = list(csv.DictReader(src))
    data = {(r["area"],r["animal"],r["comparison"],r["bin"]):r for r in rows}
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(2,2,sharey=True,figsize=(7.55,5.25))
    lo = min(.43,min(float(r["low95"]) for r in rows if r["status"]=="ok"))
    hi = max(.73,max(float(r["high95"]) for r in rows if r["status"]=="ok"))
    for rr,(comp,bins,names) in enumerate((("Available",BINS,NAMES),
                                            ("Matched",BINS[1:3],NAMES[1:3]))):
        x = np.arange(len(bins))
        for area,ax in zip(("V1","V4"),axes[rr]):
            ax.axhline(.5,color="#9b9b9b",lw=.8,zorder=1)
            if rr==0:
                ax.axvline(2.5,color="#c0c5ca",lw=.65,ls=(0,(3,3)),zorder=1)
            ax.set_title(f"{area} | {'Available quartets' if rr==0 else 'Matched RF counts and quartets'}",
                         fontsize=10,pad=7)
            for j,(a,name,color,marker) in enumerate(SUBJECTS):
                sub = [data[area,a,comp,b] for b in bins]
                use = np.array([s["status"]=="ok" for s in sub])
                x0 = x+(-.10,.10)[j]
                for k,r in enumerate(sub):
                    if not use[k]:
                        ax.plot(x0[k],lo-.015,marker="x",ms=4,color=color,ls="none",clip_on=False)
                if use.any():
                    m,l,h = np.array([[float(r[key]) for key in ("accuracy","low95","high95")]
                                       for r,u in zip(sub,use) if u]).T
                    ax.errorbar(x0[use],m,yerr=[np.maximum(0,m-l),np.maximum(0,h-m)],
                                marker=marker,ms=4.2,ls="-" if rr else "none",
                                color=color,lw=1,capsize=2,zorder=3)
                    for xp,yp,r in zip(x0[use],h,[r for r,u in zip(sub,use) if u]):
                        if int(r["n_quartets"])<=6:
                            ax.annotate(f'{r["n_quartets"]} q', (xp,yp), xytext=(0,3),
                                        textcoords="offset points",ha="center",va="bottom",
                                        color=color,fontsize=6.5)
            ax.set(xlim=(-.48,len(bins)-.52),xticks=x,xticklabels=names,
                   ylim=(lo-.035,hi+.025))
            ax.tick_params(labelsize=8)
            ax.yaxis.set_major_locator(MultipleLocator(.1))
            ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        axes[rr,0].set_ylabel("Balanced accuracy",fontsize=9)
    handles = [Line2D([],[],color=c,marker=m,ls="none",label=name) for _,name,c,m in SUBJECTS]
    handles.append(Line2D([],[],color="#555555",marker="x",ls="none",label="Insufficient coverage"))
    fig.legend(handles=handles,ncol=3,loc="lower center",bbox_to_anchor=(.5,.047),
               fontsize=8,frameon=False)
    fig.text(.5,.022,"Distance from RF center to nearest animal outline  |  95% quartet-bootstrap intervals",
             fontsize=7.5,ha="center")
    fig.suptitle("Comp_back100 | Attended-animal decoding by RF distance",fontsize=12,y=.975)
    fig.subplots_adjust(left=.105,right=.98,top=.88,bottom=.18,wspace=.16,hspace=.50)
    for ext in (".png",".svg"):
        fig.savefig((folder/STEM).with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    a = p.parse_args()
    main(a.folder,a.font_file)
