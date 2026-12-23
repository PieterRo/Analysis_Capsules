"""Export an orientation-style time course and a late target/D prediction scatter."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter


SUBJECTS=(("N","Nilson"),("F","Figaro"))
RED,BLUE,GRAY="#B53B34","#286CB0","#343B41"


def export(fig,stem):
    for ext in (".png",".svg"):
        fig.savefig(stem.with_suffix(ext),dpi=220,facecolor="white")
    plt.close(fig)


def timecourse(rows,out):
    fig,axes=plt.subplots(2,2,sharex=True,sharey="row",figsize=(7.85,5.45))
    for j,(animal,name) in enumerate(SUBJECTS):
        data=[r for r in rows if r["animal"]==animal and r["time_ms"]]
        for i,series in enumerate([
                [("target",RED,"Target / foreground"),("distractor",BLUE,"Distractor / rear")],
                [("target-minus-distractor",GRAY,"")]]):
            ax=axes[i,j]
            ax.axvspan(300,500,color="#F0F0F0",zorder=0)
            ax.axhline(0,color="#858585",lw=.65,zorder=1)
            ax.axvline(0,color="#858585",lw=.65,zorder=1)
            for role,c,label in series:
                use=[r for r in data if r["metric"]==role]
                t,v,sd=np.array([[float(r[k]) for k in ("time_ms","value","bootstrap_sd")]
                                 for r in use]).T
                assert len(t)==35 and np.all(np.diff(t)==20)
                ax.fill_between(t,v-sd,v+sd,color=c,alpha=.14,lw=0)
                ax.plot(t,v,color=c,lw=1.5,label=label or None)
            ax.set(xlim=(-200,500),xticks=[-200,0,200,400,500])
            if j==0:
                ax.set_ylabel("Unique position ΔR²" if i==0 else "Target − distractor\nΔR²",
                              fontsize=10)
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
                ax.yaxis.set_major_locator(MultipleLocator(.05))
                ax.set_ylim((-.06,.16) if i==0 else (-.03,.19))
            if i==1:
                ax.set_xlabel("Time from stimulus onset (ms)",fontsize=10)
            ax.tick_params(labelsize=9)
        axes[0,j].set_title(f"{name}\n{data[0]['n_layouts']} layouts, {data[0]['n_sites']} IT sites",
                            fontsize=11,pad=7)
    fig.suptitle("Comp_back100 | IT prediction from object position",fontsize=13,y=.98)
    fig.text(.5,.925,"Visible-mask average  |  Shading: ±1 bootstrap SD",ha="center",fontsize=9)
    h,l=axes[0,0].get_legend_handles_labels()
    fig.legend(h,l,ncol=2,loc="lower center",frameon=False,fontsize=9)
    fig.subplots_adjust(left=.113,right=.977,top=.825,bottom=.18,hspace=.22,wspace=.16)
    export(fig,out)


def scatter(rows,out):
    fig,axes=plt.subplots(1,2,sharex=True,sharey=True,figsize=(7.85,4.35))
    lo,hi=-.5,.75
    for ax,(animal,name) in zip(axes,SUBJECTS):
        r=[q for q in rows if q["animal"]==animal]
        d,t=np.array([[float(q[k]) for k in ("distractor_only","target_only")] for q in r]).T
        inside=(d>=lo)&(d<=hi)&(t>=lo)&(t<=hi)
        color=np.where(t>d,RED,BLUE)
        ax.axhline(0,color="#B0B0B0",lw=.65)
        ax.axvline(0,color="#B0B0B0",lw=.65)
        ax.plot([lo,hi],[lo,hi],color="#606060",lw=.8,ls="--")
        ax.scatter(d[inside],t[inside],s=11,c=color[inside],alpha=.56,linewidths=0,zorder=3)
        ax.scatter(np.clip(d[~inside],lo,hi),np.clip(t[~inside],lo,hi),s=16,
                   facecolors="none",edgecolors=color[~inside],linewidths=.65,clip_on=False,zorder=4)
        ax.set_title(f"{name} | {len(r)} sites\n{np.count_nonzero(t>d)}/{len(r)} target > distractor",
                     fontsize=11,pad=8)
        ax.set(xlim=(lo,hi),ylim=(lo,hi),aspect="equal",
               xticks=[-.5,-.25,0,.25,.5,.75],yticks=[-.5,-.25,0,.25,.5,.75],
               xlabel="Distractor-only held-out R²")
        ax.tick_params(labelsize=9)
    axes[0].set_ylabel("Target-only held-out R²",fontsize=10)
    fig.suptitle("Comp_back100 | Target versus distractor position",fontsize=13,y=.98)
    fig.text(.5,.92,"300–500 ms  |  Visible-mask average",ha="center",fontsize=10)
    fig.text(.5,.045,"Open symbols: out-of-range values shown on the boundary",ha="center",fontsize=9)
    fig.subplots_adjust(left=.105,right=.965,top=.775,bottom=.19,wspace=.19)
    export(fig,out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args=p.parse_args()
    font_manager.fontManager.addfont(args.font_file)
    font=font_manager.FontProperties(fname=args.font_file).get_name()
    plt.rcParams.update({"font.family":font,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False})
    for file,name,render in [
            ("CompBack100_pRF_target_distractor_timecourses.csv","CompBack100_pRF_target_distractor_timecourse_SD",timecourse),
            ("CompBack100_pRF_target_distractor_late_sites.csv","CompBack100_pRF_target_distractor_R2_scatter",scatter)]:
        with (args.folder/file).open(newline="") as stream:
            render(list(csv.DictReader(stream)),args.folder/name)


if __name__=="__main__":
    main()
