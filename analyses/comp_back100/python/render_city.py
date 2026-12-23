import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
from PIL import Image, ImageOps
from scipy.io import loadmat
from scipy.ndimage import gaussian_filter, map_coordinates

from sameobj_city import AREAS, CACHE, NLOG, SETS, animals, inverse, points, polygon_inside, poses, project


COLORS=LinearSegmentedColormap.from_list("purple_white_green",
                                        ["#7d40b5","#fcfcfc","#008653"])
LIMS=[.08,.14,.18]
KERNELS=[15,15,25]
STEP=2


def load_observations():
    rows,nums={},{}
    for m in "NF":
        for ds in SETS:
            with np.load(CACHE/f"obs_{m}_{ds}.npz") as f:
                rows[m,ds]=f["table"]
                nums[m,ds]=f["nums"]
        rows[m,"All four"]=np.concatenate([rows[m,ds] for ds in SETS])
    return rows,nums


def site_summary(rows):
    results=[]
    for ds in (*SETS,"All four"):
        for a,label in enumerate(AREAS):
            entries=[]
            for m in "NF":
                v=rows[m,ds]
                v=v[v[:,1]==a]
                idx=v[:,0].astype(int)
                count=np.bincount(idx,minlength=1024)
                bysite=np.stack([np.bincount(idx,v[:,k],minlength=1024)[count>0]/count[count>0]
                                 for k in (5,6)],axis=1)
                entries.append((len(bysite),np.mean(bysite[:,0]),np.mean(bysite[:,1])))
            assert min(e[0] for e in entries)>0
            results.append([ds,label,entries[0][0],entries[1][0],entries[0][1],entries[1][1],
                            np.mean([e[1] for e in entries]),np.mean([e[2] for e in entries])])
    return results


def example():
    # Use the same verified city example in every row for a direct map comparison.
    fn=NLOG/"ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat"
    x=loadmat(fn,simplify_cells=True,variable_names=["ALLMAT","ALLCOORDS"])
    row=x["ALLMAT"][303]
    assert row[0]==304 and row[3]==2 and row[7]==2
    c=x["ALLCOORDS"]["stim_304"]
    coords=tuple(points(c[k]).item() for k in ("s","t_fig","t_back"))
    target=int(row[4])-1
    pt,opts,_,_=poses((int(row[1]),int(row[2]),target,int(row[6])-1,coords),animals)
    paths=[NLOG.parent/"comp_back100"/f"{z}.bmp" for z in ("304","303")]
    raw=Image.open(paths[0]).convert("RGB")
    pix=np.asarray(raw)
    other=np.asarray(Image.open(paths[1]).convert("RGB"))
    yy,xx=np.mgrid[:768:4,:1024:4]
    coarse=(xx-512+1j*(384-yy)).ravel()
    equal=(abs(pix[::4,::4].astype(int)-other[::4,::4]).max(axis=2)<=4).ravel()
    options=[]
    for secondary in opts:
        tr=[None,None]
        tr[target],tr[1-target]=pt,secondary
        polys=[project(animal.outline,t) for animal,t in zip(animals,tr)]
        union=np.logical_or.reduce([polygon_inside(p,coarse) for p in polys])
        options.append(((union&equal).sum()/(union|equal).sum(),tr,polys))
    score,tr,polys=max(options,key=lambda item:item[0])
    assert score>.88,score
    yy,xx=np.mgrid[0:768:2,0:1024:2]
    screen=xx-512+1j*(384-yy)
    masks=[polygon_inside(q,screen.ravel()).reshape(screen.shape) for q in polys]
    neutral=np.asarray(ImageOps.grayscale(raw).convert("RGB"))[::2,::2]
    neutral=(neutral*.42+255*.58)/255.
    return neutral,[inverse(screen,t) for t in tr],masks,polys,coords,target,raw


def raster(rows,a,c):
    v=rows[(rows[:,1]==a)&(rows[:,2]==c)]
    outline=animals[c].outline
    lo=np.floor([outline.real.min()-42,outline.imag.min()-42]).astype(int)
    hi=np.ceil([outline.real.max()+42,outline.imag.max()+42]).astype(int)
    shape=((hi-lo)//STEP+2)[::-1]
    if not len(v):
        return np.zeros(shape),np.zeros(shape),lo
    xy=np.rint((v[:,3:5]-lo)/STEP).astype(int)
    ok=np.all((xy>=0)&(xy<shape[::-1]),axis=1)
    idx=xy[ok,1]*shape[1]+xy[ok,0]
    size=int(np.prod(shape))
    u=KERNELS[a]/STEP
    cnt=gaussian_filter(np.bincount(idx,minlength=size).reshape(shape).astype(float),
                        u,mode="constant")
    sm=gaussian_filter(np.bincount(idx,v[ok,5],minlength=size).reshape(shape),u,mode="constant")
    # Express support as the sum of Gaussian weights with unit peak.
    return sm*(2*np.pi*u*u),cnt*(2*np.pi*u*u),lo


def render(path,rows,nums):
    neutral,template,masks,polys,cues,target,raw=example()
    fig,ax=plt.subplots(5,3,figsize=(11.2,12.5),layout="constrained")
    for k,ds in enumerate((*SETS,"All four")):
        for a,area in enumerate(AREAS):
            canvas=neutral.copy()
            norm=Normalize(-LIMS[a],LIMS[a])
            for c in (1-target,target):
                s1,w1,lo=raster(rows["N",ds],a,c)
                s2,w2,lo2=raster(rows["F",ds],a,c)
                assert np.array_equal(lo,lo2)
                ij=[(template[c].imag-lo[1])/STEP,(template[c].real-lo[0])/STEP]
                support=map_coordinates(w1+w2,ij,order=1,mode="constant")
                total=map_coordinates(s1+s2,ij,order=1,mode="constant")
                val=np.divide(total,support,out=np.zeros_like(total),where=support>1e-8)
                if c!=target:
                    val=-val
                opacity=np.clip(support/8,0,1)*masks[c]
                if c!=target:
                    opacity[masks[target]]=0
                rgb=COLORS(norm(val))[:,:,:3]
                canvas=canvas*(1-opacity[:,:,None])+rgb*opacity[:,:,None]
            panel=ax[k,a]
            panel.imshow(canvas,extent=[0,1024,768,0])
            for c,l in enumerate(polys):
                panel.plot(l.real+512,384-l.imag,color=("#c58931","#468bb1")[c],lw=1)
            for i,cue in enumerate(cues):
                panel.scatter(cue.real+512,384-cue.imag,s=12,facecolor="#23b451" if i==0 else "#dd4242",
                              linewidth=.4,edgecolor="white",zorder=3)
            panel.set_xticks([])
            panel.set_yticks([])
            panel.set_xlim(0,1024)
            panel.set_ylim(768,0)
            for spine in panel.spines.values():
                spine.set_color("#dadada")
                spine.set_linewidth(.5)
            if a==0:
                panel.set_ylabel(ds.replace("_"," "),rotation=0,ha="right",va="center",fontsize=10,labelpad=9)
            if k==0:
                panel.set_title(area,fontsize=12,weight="bold")
    for a,lim in enumerate(LIMS):
        legend=matplotlib.cm.ScalarMappable(norm=Normalize(-lim,lim),cmap=COLORS)
        c=fig.colorbar(legend,ax=ax[:,a],orientation="horizontal",ticks=[-lim,0,lim],
                       shrink=.82,pad=.012,aspect=25)
        c.ax.tick_params(labelsize=8)
        c.set_label("Signed target - distractor (normMUA)",fontsize=8)
    fig.suptitle("City background: late attentional modulation\n"
                 "Nilson + Figaro | intact trials | 200-500 ms | daily SNR >= 5\n"
                 "Independent reconstruction; one verified city image used in all rows",
                 fontsize=13)
    fig.savefig(path/"Sameobj_city_normMUA_four_datasets.png",dpi=180)
    plt.close(fig)
    raw.save(path/"City_reference_stimulus_304.png")


def main(out):
    out.mkdir(parents=True,exist_ok=True)
    rows,nums=load_observations()
    stats=site_summary(rows)
    print("Combined site-weighted mean per monkey; equal weighting of monkeys:",flush=True)
    for r in stats:
        print(r,flush=True)
    with (out/"Mean_target_minus_distractor_by_dataset.csv").open("w") as f:
        w=csv.writer(f)
        w.writerow(["dataset","area","nSites_N","nSites_F","late_N","late_F",
                    "late_equal_monkey_mean","early_equal_monkey_mean"])
        w.writerows(stats)
    with (out/"Matched_trials_and_poses.csv").open("w") as f:
        w=csv.writer(f)
        w.writerow(["monkey","dataset","matched_poses","selected_correct_intact_city_trials","paired_trials"])
        for (m,ds),nums_ds in nums.items():
            w.writerow([m,ds,*nums_ds])
    render(out,rows,nums)


if __name__=="__main__":
    main(Path(sys.argv[1]))
