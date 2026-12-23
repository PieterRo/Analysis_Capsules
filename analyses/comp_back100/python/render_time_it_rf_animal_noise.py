"""Plot the time-resolved RF-animal contrasts for both recording monkeys."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np


def main(source, font, bootstrap_sd=False):
    with source.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    font_manager.fontManager.addfont(font)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(1,2,sharex=True,sharey=True,figsize=(6.55,3.2))
    estimates = []
    for ax,area in zip(axes,("V1","V4")):
        ax.axhline(0,color="#AEAEAE",lw=.8,zorder=1)
        ax.axvline(0,color="#777777",lw=.85,ls=(0,(3,3)),zorder=1)
        for animal,name,color,style in (("N","Nilson","#292F3D","-"),
                                       ("F","Figaro","#207D8B",(0,(4,2)))):
            part = [r for r in rows if (r["animal"],r["area"])==(animal,area)]
            width = int(part[0]["end_ms"])-int(part[0]["start_ms"])
            x,y,lo,hi = np.array([[float(r[k]) for k in ("center_ms","delta_z","low95","high95")]
                                   for r in part]).T
            np.testing.assert_array_equal(x,np.arange(-200,501-width,20)+width/2)
            if bootstrap_sd:
                sd = np.array([float(r["bootstrap_sd"]) for r in part])
                lo,hi = y-sd,y+sd
            ax.fill_between(x,lo,hi,facecolor=color,alpha=.16,lw=0,zorder=2)
            ax.plot(x,y,color=color,lw=1.6,ls=style,label=f"{name} ({part[0]['n_sites']} sites)",
                    zorder=3)
            estimates.extend([*lo,*hi])
        ax.set_title(f"{area}–IT",fontsize=11)
        ax.set(xlim=(-200,500),xticks=[-200,0,200,400])
        ax.tick_params(labelsize=8)
        ax.legend(loc="upper left",fontsize=7.5,facecolor="white",edgecolor="none",
                  framealpha=1,handlelength=1.5)
        ax.yaxis.set_major_locator(MultipleLocator(.1))
    axes[0].set_ylim(min(-.05,np.floor(min(estimates)*20)/20),
                     np.ceil(max(estimates)*20)/20+.025)
    axes[0].set_ylabel("Monkey RF minus crocodile RF (Fisher z)",fontsize=9)
    fig.supxlabel("Time from stimulus onset (ms)",fontsize=9,y=.088 if bootstrap_sd else .064)
    if bootstrap_sd:
        fig.text(.5,.034,f"{width} ms windows, 20 ms step  |  Shading: ±1 bootstrap SD",
                 ha="center",fontsize=7.5)
    fig.subplots_adjust(left=.115,right=.983,top=.89,bottom=.22,wspace=.16)
    for ext in (".png",".svg"):
        fig.savefig(source.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    p.add_argument("--bootstrap-sd",action="store_true")
    a = p.parse_args()
    main(a.source,a.font_file,a.bootstrap_sd)
