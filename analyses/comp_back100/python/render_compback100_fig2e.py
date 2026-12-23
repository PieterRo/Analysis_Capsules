"""Use the Fig. 2e line and shading convention for Comp_back100."""
import argparse
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.lines import Line2D

from compback100_decoder_noise_fig2d import read
from fit_animal_orientation import save_csv

COLORS = {"Attention":"#276491","Background":"#956416"}
STYLES = {"N":"-","F":(0,(4,2.1))}
NAMES = {"N":"Nilson","F":"Figaro"}


def main(folder,font_file):
    rows = sum((read(folder/f"{a}_CompBack100_Fig2e_curve.csv") for a in "NF"),[])
    endpoints = sum((read(folder/f"{a}_CompBack100_Fig2e_pc10_test.csv") for a in "NF"),[])
    assert len(rows)==120 and len(endpoints)==2
    order = np.argsort([float(r["p"]) for r in endpoints])
    adj = np.minimum(1,np.maximum.accumulate(
        np.array([float(endpoints[i]["p"]) for i in order])*np.arange(2,0,-1)))
    for k,i in enumerate(order):
        endpoints[i]["holm_p"] = adj[k]
    font_manager.fontManager.addfont(font_file)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=font_file).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,ax = plt.subplots(figsize=(5.65,3.65))
    high = []
    curves = []
    for a,style in STYLES.items():
        for task,color in COLORS.items():
            rs = [r for r in rows if (r["animal"],r["task"])==(a,task) and int(r["pcs"])<=10]
            assert [int(r["pcs"]) for r in rs]==list(range(1,11))
            y,l,h = np.array([[float(r[k]) for k in ("variance_pct","ci_low_pct","ci_high_pct")]
                              for r in rs]).T
            x = np.arange(11)
            high.extend(h)
            ax.fill_between(x,np.r_[0,l],np.r_[0,h],color=color,alpha=.135,lw=0)
            curves.append((x,np.r_[0,y],color,style))
    for x,y,color,style in curves:
        ax.plot(x,y,color=color,linestyle=style,lw=1.9)
    top = max(70,10*np.ceil((max(high)+2)/10))
    ax.set(xlim=(0,10),ylim=(0,top),xticks=np.arange(11),yticks=np.arange(0,top+1,10))
    ax.set_xlabel("Number of leading noise PCs")
    ax.set_ylabel("Decoder-score variance captured (%)")
    handles = [Line2D([0],[0],color=c,lw=1.9,label=t) for t,c in COLORS.items()]
    handles += [Line2D([0],[0],color="#26333c",linestyle=s,lw=1.9,label=NAMES[a])
                for a,s in STYLES.items()]
    ax.legend(handles=handles,ncol=4,loc="lower center",bbox_to_anchor=(.5,1.025),
              handlelength=2.4,columnspacing=1.45,frameon=False,fontsize=9)
    fig.tight_layout(pad=1)
    stem = folder/"CompBack100_Fig2e_style_noise_PC_variance"
    fig.savefig(stem.with_suffix(".png"),dpi=240,facecolor="white")
    fig.savefig(stem.with_suffix(".svg"),facecolor="white")
    plt.close(fig)
    save_csv(stem.with_suffix(".csv"),rows)
    save_csv(stem.with_name(stem.name+"_PC10_test").with_suffix(".csv"),endpoints)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args = p.parse_args()
    main(args.folder,args.font_file)
