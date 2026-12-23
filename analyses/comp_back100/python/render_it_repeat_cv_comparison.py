"""Compare repeat-CV orientation prediction in Nilson and Figaro."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter, MultipleLocator


SUBJECTS=("Nilson","Figaro")
MODE={"trial_repeats_fold_means":"held-out repeat means",
      "trial_repeats_single_trials":"individual held-out trials"}


def render(rows,kind,output):
    fig,axes=plt.subplots(2,2,sharex=True,sharey=True,figsize=(7.85,5.25))
    data=[r for r in rows if r["validation"]==kind and r["object"]!="both_objects"
          and r["role"]!="pooled"]
    assert len(data)==16
    ymin=min(0,min(float(r["ci_low"]) for r in data))
    ymax=max(float(r["ci_high"]) for r in data)
    pad=.10*(ymax-ymin)
    for k,obj in enumerate(("crocodile","monkey_image")):
        for j,monkey in enumerate(SUBJECTS):
            ax=axes[k,j]
            use=[r for r in data if r["subject"]==monkey and r["object"]==obj]
            for idx,period in enumerate(("2","1")):
                for role,dx,color,lab in [("attended",-.10,"#B53B34","Attended / foreground"),
                                          ("unattended",.10,"#286CB0","Unattended / rear")]:
                    r,=[r for r in use if r["k"]==period and r["role"]==role]
                    m,lo,hi=[float(r[v]) for v in ("delta_R2","ci_low","ci_high")]
                    ax.plot([idx+dx]*2,[lo,hi],color=color,lw=1.1)
                    ax.plot(idx+dx,m,color=color,marker="o",ms=4.4,ls="none",
                            label=lab if idx==0 else None)
            object_name=("Crocodile","Monkey image")[k]
            n=80 if monkey=="Nilson" else 30
            ax.set_title(f"{monkey} | {object_name}\n{n} layouts, {use[0]['n_sites']} IT sites",
                         fontsize=11,pad=7)
            ax.axhline(0,color="#858585",lw=.65,zorder=0)
            ax.set(xlim=(-.48,1.48),ylim=(ymin-pad,ymax+pad),
                   xticks=[0,1],xticklabels=["180° axis","360° direction"])
            ax.tick_params(labelsize=9,labelbottom=True)
            if j==0:
                ax.set_ylabel("Unique held-out ΔR²",fontsize=10)
                ax.yaxis.set_major_locator(MultipleLocator(.10 if kind=="trial_repeats_fold_means" else .05))
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    h,l=axes[0,0].get_legend_handles_labels()
    fig.legend(h,l,loc="lower center",frameon=False,ncol=2,fontsize=9)
    fig.suptitle("Comp_back100 | IT orientation tuning",fontsize=13,y=.98)
    fig.text(.5,.91,f"Trial-repeat cross-validation: {MODE[kind]}",ha="center",fontsize=10)
    fig.subplots_adjust(left=.11,right=.98,bottom=.15,top=.81,hspace=.61,wspace=.18)
    for suffix in (".png",".svg"):
        fig.savefig(output.with_suffix(suffix),dpi=220,facecolor="white")
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args=p.parse_args()
    font_manager.fontManager.addfont(args.font_file)
    name=font_manager.FontProperties(fname=args.font_file).get_name()
    plt.rcParams.update({"font.family":name,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False})
    rows=[]
    for subject in SUBJECTS:
        with (args.folder/f"{subject}_orientation_trial_vs_layout_CV.csv").open(newline="") as stream:
            rows.extend(dict(subject=subject,**r) for r in csv.DictReader(stream)
                        if r["validation"] in MODE)
    for mode,suffix in zip(MODE,("repeat_means","single_trials")):
        render(rows,mode,args.folder/f"CompBack100_IT_orientation_{suffix}_NF")
    with (args.folder/"CompBack100_IT_orientation_repeat_CV_NF.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
