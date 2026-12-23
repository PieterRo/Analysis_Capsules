"""Reproduce the two-panel RF-animal layout for the capsule colors."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator
import numpy as np


def main(folder,font):
    stem = folder/"Capsules_IT_attended_color_RF_color_noise"
    with stem.with_suffix(".csv").open(newline="") as src:
        rows = list(csv.DictReader(src))
    data = {(r["area"],r["animal"],r["site_group"]):r for r in rows}
    assert len(data)==8
    bounds = [abs(float(r[c+"_r"])+sign*float(r[c+"_sem"]))
              for r in rows for c in ("yellow","purple") for sign in (-1,1)]
    limit = max(.3,np.ceil((max(bounds)+.035)/.05)*.05)
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(1,2,sharey=True,figsize=(3.95,2.7))
    for area,ax in zip(("V1","V4"),axes):
        ax.axhline(0,color="#858585",lw=.75,zorder=1)
        for start,obj,color in ((0.,"yellow","#AD790F"),(1.82,"purple","#744496")):
            for offset,animal in ((0.,"N"),(.80,"F")):
                upper = 0.
                for step,group in ((0.,"A"),(.32,"N")):
                    row = data[area,animal,group]
                    mean,se = (float(row[obj+"_"+stat]) for stat in ("r","sem"))
                    x = start+offset+step
                    ax.bar(x,mean,width=.27,facecolor=color if group=="A" else "white",
                           edgecolor=color,lw=.85,zorder=2)
                    ax.errorbar(x,mean,yerr=se,fmt="none",ecolor="#1A2026",capsize=1.55,
                                lw=.75,zorder=3)
                    upper = max(upper,mean+se)
                ax.text(start+offset+.16,upper+.015,animal,ha="center",va="bottom",fontsize=8)
        ax.set_title(f"{area}–IT",fontsize=10,pad=4)
        ax.set(xlim=(-.24,3.18),ylim=(-limit,limit),xticks=[.56,2.38],
               xticklabels=["Yellow RF","Purple RF"])
        ax.yaxis.set_major_locator(MultipleLocator(.3))
        ax.tick_params(labelsize=8,labelleft=True)
        ax.tick_params(axis="x",length=2.5,pad=3)
    axes[0].set_ylabel("Noise correlation (Pearson r)",fontsize=9,labelpad=5)
    axes[1].spines["left"].set_visible(False)
    axes[1].tick_params(axis="y",left=False,labelleft=False)
    fig.legend(handles=[Patch(facecolor="#4B4B4B",edgecolor="#4B4B4B",label="A-sites"),
                        Patch(facecolor="white",edgecolor="#4B4B4B",label="N-sites")],
               ncol=2,loc="lower center",bbox_to_anchor=(.54,.024),
               frameon=False,fontsize=8,handlelength=1.25)
    fig.subplots_adjust(left=.18,right=.982,bottom=.225,top=.89,wspace=.10)
    for ext in (".png",".svg"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    a = p.parse_args()
    main(a.folder,a.font_file)
