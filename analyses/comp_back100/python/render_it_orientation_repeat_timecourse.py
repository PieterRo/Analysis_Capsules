"""Plot equal-image attended and unattended prediction over time."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter, MultipleLocator


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    p.add_argument("--band",choices=("ci","sd"),default="ci")
    p.add_argument("--sigmoid",type=Path)
    args=p.parse_args()
    font_manager.fontManager.addfont(args.font_file)
    name=font_manager.FontProperties(fname=args.font_file).get_name()
    plt.rcParams.update({"font.family":name,"svg.fonttype":"none",
                         "axes.spines.top":False,"axes.spines.right":False})
    with args.table.open(newline="") as stream:
        rows=list(csv.DictReader(stream))
    fits={}
    if args.sigmoid:
        with args.sigmoid.open(newline="") as stream:
            fits={r["animal"]:r for r in csv.DictReader(stream)}
        assert set(fits)=={"N","F"}
    fig,axes=plt.subplots(2,2,sharex=True,sharey="row",figsize=(7.85,5.45))
    for j,(animal,subject) in enumerate((("N","Nilson"),("F","Figaro"))):
        data=[r for r in rows if r["animal"]==animal and r["time_ms"]]
        assert len(data)==105
        for i,series in enumerate([
                [("attended","#B53B34","Attended / foreground"),("unattended","#286CB0","Unattended / rear")],
                [("attended-minus-unattended","#343B41","")]]):
            ax=axes[i,j]
            ax.axvspan(300,500,color="#F0F0F0",zorder=0)
            ax.axhline(0,color="#7E8286",lw=.65,zorder=1)
            ax.axvline(0,color="#858585",lw=.65,zorder=1)
            for role,c,label in series:
                use=[r for r in data if r["role"]==role]
                t,v=np.array([[float(r[k]) for k in ("time_ms","value")] for r in use]).T
                if args.band=="sd":
                    sd=np.array([float(r["bootstrap_sd"]) for r in use])
                    lo,hi=v-sd,v+sd
                else:
                    lo,hi=np.array([[float(r[k]) for k in ("ci_low","ci_high")] for r in use]).T
                assert np.all(np.diff(t)==20)
                ax.fill_between(t,lo,hi,color=c,alpha=.14,linewidth=0,zorder=2)
                ax.plot(t,v,color=c,lw=1.5,zorder=3,label=label or None)
            ax.set(xlim=(-200,500),xticks=[-200,0,200,400,500])
            ax.tick_params(labelsize=9)
            ax.spines["left"].set_linewidth(.7)
            ax.spines["bottom"].set_linewidth(.7)
            if j==0:
                ax.set_ylabel("Unique orientation ΔR²" if i==0 else
                              "Attended − unattended\nΔR²",fontsize=10)
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
                ax.yaxis.set_major_locator(MultipleLocator(.05))
            if i==1:
                ax.set_xlabel("Time from stimulus onset (ms)",fontsize=10)
                if animal in fits:
                    mid,tau,a=[float(fits[animal][k]) for k in ("t50_ms","tau_ms","amplitude")]
                    xfit=np.linspace(80,450,371)
                    line_color="#846321"
                    ax.plot(xfit,a/(1+np.exp(-(xfit-mid)/tau)),color=line_color,
                            lw=1.35,ls=(0,(4,2)),zorder=4)
                    ax.vlines(mid,0,a/2,colors=line_color,lw=.85,linestyles=":",zorder=4)
                    ax.plot(mid,a/2,"o",ms=3.0,color=line_color,zorder=5)
                    ax.text(.045,.91,f"t₅₀ = {mid:.0f} ms",transform=ax.transAxes,
                            ha="left",va="top",fontsize=10,color=line_color)
        axes[0,j].set_title(f"{subject}\n{data[0]['n_layouts']} layouts, {data[0]['n_sites']} IT sites",
                            fontsize=11,pad=7)
    fig.suptitle("Comp_back100 | IT prediction from 360° orientation",fontsize=13,y=.98)
    if args.band=="sd":
        sub="Shading: ±1 bootstrap SD"
        if fits:
            sub+="  |  Dashed: sigmoid fit"
        fig.text(.5,.925,sub,ha="center",fontsize=9)
        for i in range(2):
            plotted=[r for r in rows if r["time_ms"] and (r["role"]=="attended-minus-unattended")==bool(i)]
            lo=min(0,min(float(r["ci_low"]) for r in plotted))
            hi=max(0,max(float(r["ci_high"]) for r in plotted))
            margin=(hi-lo)*axes[i,0].margins()[1]
            axes[i,0].set_ylim(lo-margin,hi+margin)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=2,loc="lower center",frameon=False,fontsize=9)
    fig.subplots_adjust(left=.113,right=.977,top=.825,bottom=.18,hspace=.22,wspace=.16)
    for suffix in (".png",".svg"):
        path=args.out.with_suffix(suffix)
        assert not path.exists()
        fig.savefig(path,dpi=220,facecolor="white")


if __name__=="__main__":
    main()
