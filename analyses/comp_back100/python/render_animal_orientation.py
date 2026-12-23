"""Export the held-out late summary, Nilson time courses and example sites."""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import PercentFormatter
from fit_animal_orientation import OBJECTS, candidates, design, fit_cv, fit_predict, save_csv

COLORS = ("#B53B34", "#286CB0")
ROLES = ("attended", "unattended")


def export(fig, root):
    for suffix in (".png", ".svg"):
        fig.savefig(root.with_suffix(suffix), dpi=220, facecolor="white")
    plt.close(fig)


def late_figure(data, out, grid=None):
    fig, axes = plt.subplots(2, 2, figsize=(7.85, 5.2), sharey=True)
    labels = {"axial":"Axis (180°)", "direction":"Direction (360°)", "reflection":"Reflection"}
    for i, animal in enumerate("NF"):
        for j, obj in enumerate(OBJECTS):
            ax = axes[i, j]
            local = [r for r in data if r["animal"]==animal and r["object"]==obj]
            for role, color, shift in zip(ROLES, COLORS, (-.10,.10)):
                for k, term in enumerate(labels):
                    rows = [r for r in local if r["role"]==role and r["term"]==term]
                    if not rows:
                        continue
                    r, = rows
                    mu, a, b = [float(r[key]) for key in ("delta_R2","low","high")]
                    ax.plot([k+shift]*2, [a,b], color=color, lw=1.1)
                    ax.plot(k+shift, mu, marker="o", ms=4, color=color, ls="none",
                            label=("Attended / foreground" if role=="attended" else
                                   "Unattended / rear") if k==0 else None)
            if not any(r["term"]=="reflection" for r in local):
                ax.text(2,.015,"Not tested",ha="center",va="bottom",fontsize=8,color="#737373")
            n = int(local[0]["n_quartets"])
            s = int(local[0]["n_sites"])
            if grid:
                # Grid entries contain verified matched pairs, not quartets.
                title = f"{['Nilson','Figaro'][i]} | {['Crocodile','Monkey image'][j]}\n{n} placements, {s} IT sites"
            else:
                title = f"{['Nilson','Figaro'][i]} | {['Crocodile','Monkey image'][j]}\n{n} quartets, {s} IT sites"
            ax.set_title(title, fontsize=11, pad=6)
            ax.axhline(0,color="#858585",lw=.65,zorder=0)
            ax.set(xticks=range(3), xticklabels=labels.values(), xlim=(-.48,2.52))
            ax.set(ylim=(-.23,.26), yticks=[-.2,-.1,0,.1,.2])
            ax.tick_params(labelsize=9)
            if j==0:
                ax.set_ylabel("Held-out ΔR²",fontsize=10)
                ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    orig, l = axes[0,0].get_legend_handles_labels()
    fig.legend(orig,l,loc="lower center",frameon=False,ncol=2,fontsize=9)
    fig.suptitle("back_grid4 | Verified city placements" if grid else
                 "Comp_back100 | IT coding of object pose",fontsize=13,y=.98)
    fig.subplots_adjust(left=.11,right=.98,bottom=.15,top=.84,hspace=.61,wspace=.18)
    export(fig,out)


def timecourse(path, geom, out):
    cache = np.load(path / "N_orientation_10ms_cache.npz")
    fit = np.load(path / "N_heldout_fit_inputs.npz")
    rows = [r for r in geom if r["monkey"]=="N" and int(r["unique_pose"])]
    x, blocks, place = design(rows)
    np.testing.assert_array_equal(x, fit["features"])
    ko, t, means = (cache[k] for k in ("keep", "t", "mean_by_stimulus"))
    y = means[fit["pair"]].mean(axis=2)
    prev = fit["y"][:,:,ko]
    np.testing.assert_allclose(y[:,:,t>=300].mean(axis=2),prev,rtol=2e-7,atol=1e-10)
    gates = list(zip(fit["site_gates"][:,ko],fit["site_noise"][:,ko]))
    fold = fit["fold"]
    rng = np.random.default_rng(815)
    n = len(np.unique(place))
    q = rng.multinomial(n, np.full(n,1/n), 2000)[:,place]
    s = rng.multinomial(int(ko.sum()), np.full(ko.sum(),1/ko.sum()), len(q))

    def draws(m):
        return (q @ np.nan_to_num(m) * s).sum(axis=1)

    results=[]
    for j,time in enumerate(t):
        errors,null=fit_cv(x,y[:,:,j],blocks,fold,gates,1)
        d=np.array([draws(null[:,c]) for c in range(2)])
        for k,obj in enumerate(OBJECTS):
            for ci,role in ((k,"attended"),(1-k,"unattended")):
                delta=errors[obj,"direction"][:,ci]
                avg=np.nansum(delta)/np.nansum(null[:,ci])
                lo,hi=np.quantile(draws(delta)/d[ci],[.025,.975])
                results.append(dict(object=obj,role=role,time_ms=time,delta_R2=avg,low=lo,high=hi))
    save_csv(path / "nilson_direction_timecourse.csv",results)
    fig,axes=plt.subplots(1,2,sharex=True,sharey=True,figsize=(7.85,3.55))
    for ax,obj,title in zip(axes,OBJECTS,("Crocodile","Monkey image")):
        ax.axhline(0,color="#858585",lw=.65)
        ax.axvline(0,color="#AAA9A8",lw=.65)
        ax.axvspan(300,500,color="#F1F1F1",zorder=0)
        for role,c in zip(ROLES,COLORS):
            rr=[r for r in results if r["object"]==obj and r["role"]==role]
            tt,y,lo,hi=np.array([[r[k] for k in ("time_ms","delta_R2","low","high")] for r in rr]).T
            ax.fill_between(tt,lo,hi,color=c,alpha=.12,lw=0)
            ax.plot(tt,y,color=c,lw=1.35,label=role.capitalize())
        ax.set_title(title,fontsize=11)
        ax.set(xlim=(-200,500),xticks=[-200,0,200,400,500],xlabel="Time from stimulus onset (ms)")
        ax.tick_params(labelsize=9)
    axes[0].set_ylabel("Held-out direction ΔR²",fontsize=10)
    axes[0].yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    handles,l=axes[0].get_legend_handles_labels()
    fig.legend(handles,l,loc="lower center",frameon=False,ncol=2,fontsize=9)
    fig.suptitle("Nilson | IT direction coding across time",fontsize=13,y=.98)
    fig.subplots_adjust(left=.11,right=.98,bottom=.23,top=.83,wspace=.16)
    export(fig,out)


def sample_examples(path,geom,out):
    rows=[r for r in geom if r["monkey"]=="N" and int(r["unique_pose"])]
    x, blocks, _=design(rows)
    fit=np.load(path/"N_heldout_fit_inputs.npz")
    fold,y=fit["fold"],fit["y"]
    gates=list(zip(fit["site_gates"],fit["site_noise"]))
    errors,null=fit_cv(x,y,blocks,fold,gates,1)
    fig,axes=plt.subplots(1,2,figsize=(7.85,3.55))
    collected=[]
    for c,(obj,ax,title) in enumerate(zip(OBJECTS,axes,("Crocodile","Monkey image"))):
        num=np.nansum(errors[obj,"direction"][:,c],axis=0)
        den=np.nansum(null[:,c],axis=0)
        eligible=fit["site_gates"].all(axis=0) & (den>0)
        gain=np.divide(num,den,out=np.zeros_like(num),where=eligible)
        site=np.argmax(np.where(eligible,gain,-np.inf))
        red,_=candidates(x,blocks,fold)[obj,"direction"]
        phi=np.mod(np.degrees([float(r[obj+"_direction"]) for r in rows]),360)
        for j,(role,color) in enumerate(zip(ROLES,COLORS)):
            k=c if j==0 else 1-c
            residual=np.empty(len(phi))
            for outer in range(5):
                train,test=fold!=outer,fold==outer
                v=y[:,k,site:site+1]
                residual[test]=(v[test,0]-fit_predict(x[:,red],v,train,test,.10*train.sum())[:,0]
                                )/fit["site_noise"][outer,site]
            a=np.deg2rad(phi)
            a_grid=np.deg2rad(np.arange(361))
            beta=np.linalg.lstsq(np.c_[np.ones(len(a)),np.cos(a),np.sin(a)],residual,rcond=None)[0]
            line=beta[0]+beta[1]*np.cos(a_grid)+beta[2]*np.sin(a_grid)
            ax.scatter(phi,residual,color=color,s=8,alpha=.35,linewidths=0)
            ax.plot(np.arange(361),line,color=color,lw=1.5,label=role.capitalize())
            collected.extend(dict(object=obj,role=role,site=int(fit["sites"][site]),angle_deg=d,
                                  adjusted_response_sd=r) for d,r in zip(phi,residual))
        ax.set_title(f"{title} | IT site {fit['sites'][site]}",fontsize=11)
        ax.set(xlim=(0,360),xticks=[0,90,180,270,360],xlabel="Cue 1 → cue 2 direction (°)")
        ax.axhline(0,color="#858585",lw=.65)
        ax.tick_params(labelsize=9)
    save_csv(path/"nilson_example_adjusted_responses.csv",collected)
    axes[0].set_ylabel("Held-out residual response (SD)",fontsize=10)
    hh,ll=axes[0].get_legend_handles_labels()
    fig.legend(hh,ll,loc="lower center",frameon=False,ncol=2,fontsize=9)
    fig.suptitle("Nilson | Example IT direction tuning",fontsize=13,y=.98)
    fig.subplots_adjust(left=.11,right=.98,bottom=.23,top=.83,wspace=.20)
    export(fig,out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("results",type=Path)
    p.add_argument("--font-file",type=Path,required=True)
    args=p.parse_args()
    font_manager.fontManager.addfont(args.font_file)
    plt.rcParams.update({"font.family":font_manager.FontProperties(fname=args.font_file).get_name(),
                         "svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    path=args.results
    with args.geometry.open(newline="") as stream:
        g=list(csv.DictReader(stream))
    with (path / "orientation_heldout.csv").open(newline="") as stream:
        late_figure(list(csv.DictReader(stream)),path/"CompBack100_IT_orientation_heldout")
    if (path/"grid_heldout.csv").exists():
        with (path/"grid_heldout.csv").open(newline="") as stream:
            late_figure(list(csv.DictReader(stream)),path/"BackGrid4_IT_orientation_heldout",grid=True)
    timecourse(path,g,path/"CompBack100_Nilson_IT_direction_timecourse")
    sample_examples(path,g,path/"CompBack100_Nilson_IT_direction_examples")


if __name__=="__main__":
    main()
