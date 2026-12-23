"""Plot background-only V1 and V4 decoder scores and balanced accuracy."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter, MaxNLocator

from fit_animal_orientation import save_csv

CITY, FOREST, GRAY = "#AD5735", "#247867", "#343B41"


def main(folder, font_file):
    rows = []
    for animal in "NF":
        for area in ("V1","V4"):
            with (folder/f"{animal}_{area}_timecourses.csv").open(newline="") as stream:
                rows.extend(csv.DictReader(stream))
    assert len(rows)==576
    font_manager.fontManager.addfont(font_file)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font_file).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axes = plt.subplots(2,4,sharex=True,sharey="row",figsize=(11.0,5.25))
    extent = 0
    for j,(animal,name,area) in enumerate((
            ("N","Nilson","V1"),("N","Nilson","V4"),("F","Figaro","V1"),("F","Figaro","V4"))):
        data = [r for r in rows if (r["animal"],r["area"])==(animal,area)]
        for i,series in enumerate([
                [("city_score",CITY,"City"),("forest_score",FOREST,"Forest")],
                [("balanced_accuracy",GRAY,None)]]):
            ax = axes[i,j]
            ax.axvspan(40,240,color="#F0F0F0",zorder=0)
            ax.axvline(0,color="#858585",lw=.65,zorder=1)
            ax.axhline(0 if i==0 else .5,color="#858585",lw=.65,zorder=1)
            for role,col,label in series:
                use = [r for r in data if r["metric"]==role and r["time_ms"]]
                t,v,sd = np.array([[float(r[k]) for k in ("time_ms","value","bootstrap_sd")]
                                   for r in use]).T
                assert len(t)==35 and np.all(np.diff(t)==20)
                ax.fill_between(t,v-sd,v+sd,color=col,alpha=.16,lw=0)
                ax.plot(t,v,color=col,lw=1.6,label=label)
                if i==0:
                    extent = max(extent,max(np.abs(v)+sd))
                else:
                    assert min(v-sd)>.4 and max(v+sd)<1.02
            ax.set(xlim=(-200,500),xticks=[-200,0,200,400])
            ax.tick_params(labelsize=9)
            if i==1:
                ax.set_ylim(.4,1.02)
                ax.set_yticks([.5,.6,.7,.8,.9,1])
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        axes[0,j].set_title(f"{name} | {area}",fontsize=11,pad=8)
    limit = max(.5, np.ceil(1.08*extent*2)/2)
    axes[0,0].set_ylim(-limit,limit)
    axes[0,0].yaxis.set_major_locator(MaxNLocator(5,symmetric=True))
    axes[0,0].set_ylabel("Decoder score (log odds)",fontsize=10)
    axes[1,0].set_ylabel("Balanced accuracy",fontsize=10)
    fig.suptitle("Comp_back100 | City versus forest from background RFs",fontsize=13,y=.98)
    fig.text(.5,.925,"Five-fold trial-repeat CV  |  Training: 40–240 ms  |  ±1 bootstrap SD",
             ha="center",fontsize=9)
    fig.supxlabel("Time from stimulus onset (ms)",fontsize=10,y=.115)
    h,l = axes[0,0].get_legend_handles_labels()
    fig.legend(h,l,ncol=2,loc="lower center",frameon=False,fontsize=9)
    fig.subplots_adjust(left=.085,right=.983,top=.81,bottom=.18,hspace=.22,wspace=.22)
    stem = folder/"CompBack100_V1_V4_city_forest_background_only"
    for ext in (".svg",".png"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    save_csv(stem.with_suffix(".csv"),rows)
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args = p.parse_args()
    main(args.folder,args.font_file)
