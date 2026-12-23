"""Rearrange the original RF-animal correlations into one panel per area."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator
import numpy as np


def main(source, output, font, compact=False, bar_width=.47, tight_pairs=False):
    with source.open(newline="") as src:
        rows = [r for r in csv.DictReader(src) if r["readout"]=="Held-out"
                and r["attended"]=="Pooled" and r["site_group"] in ("All","A","N")]
    assert len(rows)==12
    data = {(r["area"],r["animal"],r["site_group"]):r for r in rows}
    bounds = [abs(float(r[obj+"_r"])+sign*float(r[obj+"_sem"]))
              for r in rows for obj in ("monkey","crocodile") for sign in (-1,1)]
    limit = np.ceil((max(bounds)+.015)/.05)*.05

    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    if tight_pairs:
        compact = True
        size = (3.95,2.7)
        pair_gap,step_gap,rf_gap,side = .80,.32,1.82,.24
    elif compact:
        size = (5.45,2.7)
        pair_gap,step_gap,rf_gap,side = 1.33,.58,2.93,.42
    else:
        size = (8.65,3.8)
        pair_gap,step_gap,rf_gap,side = 1.52,.64,3.52,.42
    fig,axes = plt.subplots(1,2,sharey=True,figsize=size)
    rf_center = (pair_gap+step_gap)/2
    axis_color = "#1A2026"
    for area,ax in zip(("V1","V4"),axes):
        ax.axhline(0,color="#858585",lw=.75,zorder=1)
        for start,obj,color,ink in (
            (0., "monkey", "#B53B34", "#531915"),
            (rf_gap, "crocodile", "#286CB0", "#103655"),
        ):
            for offset,animal in ((0.,"N"),(pair_gap,"F")):
                upper = 0.
                for step,group in ((0.,"A"),(step_gap,"N")):
                    row = data[area,animal,group]
                    mean,se = (float(row[obj+"_"+stat]) for stat in ("r","sem"))
                    x = start+offset+step
                    ax.bar(x,mean,width=bar_width,facecolor=color if group=="A" else "white",
                           edgecolor=color,lw=.85 if compact else 1.15,zorder=2)
                    ax.errorbar(x,mean,yerr=se,fmt="none",ecolor=axis_color if compact else ink,
                                capsize=1.55 if compact else 2.2,lw=.75 if compact else 1,zorder=3)
                    upper = max(upper,mean+se)
                ax.text(start+offset+step_gap/2,upper+.015 if compact else .255,animal,
                        ha="center",va="bottom" if compact else "center",
                        fontsize=8 if compact else 10)
        ax.set_title(f"{area}–IT",fontsize=10 if compact else 12,pad=4 if compact else 8)
        ax.set(xlim=(-side,rf_gap+pair_gap+step_gap+side),ylim=(-limit,limit),
               xticks=[rf_center,rf_gap+rf_center],
               xticklabels=["Monkey RF","Crocodile RF"] if compact else
                           ["RF on monkey","RF on crocodile"])
        ax.yaxis.set_major_locator(MultipleLocator(.3 if compact else .1))
        ax.tick_params(labelsize=8 if compact else 9,labelleft=True)
        ax.tick_params(axis="x",length=2.5 if compact else 0,pad=3 if compact else 6)
    if compact:
        axes[0].set_ylabel("Noise correlation (Pearson r)",fontsize=9,labelpad=5)
        axes[1].spines["left"].set_visible(False)
        axes[1].tick_params(axis="y",left=False,labelleft=False)
    else:
        fig.supylabel("Noise correlation with IT decoder (Pearson r)",fontsize=10,x=.024)
        fig.suptitle("Comp_back100 | IT animal decoder and V1/V4 sites",fontsize=13,y=.975)
        fig.text(.5,.91,"300–500 ms  |  Same sites in both RF conditions  |  Site and layout bootstrap SEM",
                 ha="center",fontsize=9)
    fig.legend(handles=[Patch(facecolor="#4B4B4B",edgecolor="#4B4B4B",label="A-sites"),
                        Patch(facecolor="white",edgecolor="#4B4B4B",label="N-sites")],
               ncol=2,loc="lower center",bbox_to_anchor=(.54,.024) if compact else (.5,.025),
               frameon=False,fontsize=8 if compact else 9,handlelength=1.25 if compact else 2)
    if tight_pairs:
        fig.subplots_adjust(left=.18,right=.982,bottom=.225,top=.89,wspace=.10)
    elif compact:
        fig.subplots_adjust(left=.134,right=.984,bottom=.225,top=.89,wspace=.105)
    else:
        fig.subplots_adjust(left=.11,right=.978,bottom=.22,top=.79,wspace=.25)
    for ext in (".svg",".png"):
        fig.savefig(output.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    p.add_argument("--compact",action="store_true")
    p.add_argument("--bar-width",type=float,default=.47)
    p.add_argument("--tight-pairs",action="store_true")
    a = p.parse_args()
    main(a.source,a.output,a.font_file,a.compact,a.bar_width,a.tight_pairs)
