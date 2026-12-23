import csv
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize

from cache_city import CACHE, ROOT, SETS, HALF, selected, trial_info
from pose_geometry import Animal, inverse, layout_key, points, polygon_inside, poses, project

PAPER = Path(os.environ.get("PAOLO_PAPER_ROOT",ROOT.parent/"Text/Papers/Paolo/Object-based attention"))
NLOG = PAPER/"Extras/monkeyN/_logs"

AREAS = ("V1","V4","IT")
REGIONS = {"N":(slice(0,512),slice(512,768),slice(768,1024)),
           "F":(slice(0,512),slice(832,1024),slice(512,832))}
DATES = {
    "N": (("20220511","20220512"),("20230317","20230320"),("20240423","20240424"),
          ("20250211","20250212")),
    "F": (("20240429","20240430"),("20240507","20240508"),("20240514","20240515","20240516"),
          ("20250211","20250212","20250213","20250214")),
}
animals = [Animal(loadmat(NLOG/"temp_figs.mat",simplify_cells=True)["temp_figures"]
                  [f"class{i}_complexity4"]) for i in (1,2)]


def build_layouts(m,ds,trials):
    root = NLOG if m=="N" else ROOT/"Figaro/logs"/ds
    dates = dict(zip(np.unique(trials[:,-1]),DATES[m][SETS.index(ds)],strict=True))
    per_day,across = defaultdict(set),defaultdict(set)
    meta = {}
    for path in sorted(root.glob(f"*_{ds}_monkey{m}_*_B*.mat")):
        day = re.search(r"_monkey[FN]_(\d{8})_B",path.name)[1]
        if day not in dates.values():
            continue
        x = loadmat(path,simplify_cells=True,variable_names=["ALLMAT","RANDTAB","ALLCOORDS"])
        if "ALLCOORDS" not in x or not ("ALLMAT" in x or "RANDTAB" in x):
            continue
        for r in np.atleast_2d(x.get("ALLMAT",x.get("RANDTAB"))):
            if ds in HALF and r[8]!=0 or ds.startswith("comp_") and r[7]!=2:
                continue
            c = x["ALLCOORDS"][f"stim_{int(r[0])}"]
            s,t,d = (points(c[k]).item() for k in ("s","t_fig","t_back"))
            coords = (s,t,d) if r[3]==2 else (s,d,t)
            # Here the normalized coords and primary class/cues identify both poses.
            key = (*r[[1,4,6]],*layout_key(coords))
            design = tuple(np.round(r[:trials.shape[1]-2],6))
            per_day[day,design].add(key)
            across[design].add(key)
            meta[key] = (int(r[1]),int(r[2]),int(r[4])-1,int(r[6])-1,coords,int(r[7]))
    layouts = defaultdict(lambda:[[],[]])
    for i,r in enumerate(trials):
        design = tuple(np.round(r[:-2],6))
        choices = per_day[dates[r[-1]],design] or across[design]
        assert len(choices)==1,(m,ds,r,choices)
        key, = choices
        layouts[key][int(r[3])-1].append(i)
    matched = [(meta[k],np.asarray(v[0]),np.asarray(v[1])) for k,v in layouts.items() if all(v)]
    print(m,ds,len(matched),"paired poses /",len(layouts),"observed;",sum(len(i)+len(j)
          for _,i,j in matched),"paired trials /",len(trials),"selected",flush=True)
    return matched


def get_transforms(ds,layouts,grid_half_ref=0):
    candidates = [poses(meta[:5],animals) for meta,_,_ in layouts]
    r = None
    if ds.startswith("back_grid"):
        outside = (np.asarray([b[3] for b in candidates])>0).sum(axis=0)
        r = int(np.argmin(outside))
        if outside[0]==outside[1]:
            r = grid_half_ref if ds in HALF else 0
    out = []
    for (meta,_,_),(t,costs,overlap,_) in zip(layouts,candidates,strict=True):
        pp = meta[2]
        tr = [None,None]
        tr[pp],tr[1-pp] = t,costs[r if r is not None else int(np.argmin(overlap))]
        out.append(tr)
    return out,r


def load_things(m):
    rr = loadmat(PAPER/f"Analysis/data_mat/THINGS_RF1s_{m}.mat",simplify_cells=True)
    z = rr["all_centrex"]+1j*rr["all_centrey"]
    r = (rr["all_szx"]+rr["all_szy"])/4
    corr = rr["all_test_corr"]
    valid = np.isfinite(z)&(abs(z)<1000)&np.isfinite(r)&(r>0)
    return z,r,corr,valid


def nilson_native(ds):
    root = NLOG.parent/"RFs"
    z=np.full(512,np.nan+1j*np.nan)
    rd=np.full(512,np.nan)
    new = ds.startswith("back_grid")
    for ar in range(1,9):
        names = ([f"array{ar}_good_rfs_selection_2024.mat"] if new else
                 [f"array{ar}_good_rfs_selection.mat",f"array{ar}_good_rfs.mat"])
        files = [root/n for n in names if (root/n).is_file()]
        if not files:
            continue
        x=loadmat(files[0],simplify_cells=True,variable_names=["centrex","centrey","szx","szy","goods","fin_goods"])
        n=len(x["centrex"])
        keep=np.asarray(x.get("fin_goods",np.ones(n)),dtype=bool)
        place=np.asarray(x.get("goods",np.arange(n)),dtype=int)
        assert len(place)==len(keep)==n and np.all((place>=0)&(place<64))
        idx=(ar-1)*64+place[keep]
        z[idx]=(x["centrex"]+1j*x["centrey"])[keep]
        rd[idx]=((x["szx"]+x["szy"])/4)[keep]
    return z,rd


def design_anchors(ds,layouts,transforms):
    by_ar=defaultdict(list)
    tpl=loadmat(NLOG/"temp_figs.mat",simplify_cells=True)["temp_figures"]
    for (meta,_,_),tt in zip(layouts,transforms,strict=True):
        ar,gc,a,cue,_,pos=meta
        if ds.startswith("comp_"):
            anchor=animals[a].rf[gc//2-1 if cue==0 else 3-gc//2]
        elif ds=="back_grid4":
            anchor=points(tpl[f"class{a+1}_complexity4"]["all_centers"])[pos-1]
        else:
            continue
        by_ar[ar].append(project(anchor,tt[a]))
    return {ar:np.mean(v) for ar,v in by_ar.items()}


def fit_similarity(source,dest,good):
    keep=good.copy()
    assert keep.sum()>=12
    for _ in range(5):
        pp=np.linalg.lstsq(np.c_[source[keep],np.ones(keep.sum())],dest[keep],rcond=None)[0]
        resid=abs(pp[0]*source+pp[1]-dest)
        keep=good&(resid<=max(1e-8,2.5*np.median(resid[keep])))
        if keep.sum()<12:
            keep=good.copy()
            break
    pp=np.linalg.lstsq(np.c_[source[keep],np.ones(keep.sum())],dest[keep],rcond=None)[0]
    assert .1<abs(pp[0])<3
    return pp,keep,float(np.median(abs(pp[0]*source[keep]+pp[1]-dest[keep])))


def screen_fields(transforms,step=5):
    x=np.arange(-515,516,step)
    y=np.arange(-385,386,step)
    yy,xx=np.meshgrid(y,x,indexing="ij")
    grid=xx+1j*yy
    out=[]
    for tr in transforms:
        z=np.zeros(grid.size,dtype=bool)
        for animal,t in zip(animals,tr):
            z |= polygon_inside(animal.outline,inverse(grid.ravel(),t))
        out.append(gaussian_filter(z.reshape(grid.shape).astype(float),3,mode="constant"))
    return np.asarray(out),x[0],y[0],step


def grid_refit(m,tr0,tr1,mean_early,v1,radius,snr,valid):
    """Re-estimate the missing grid RF calibration from early responses only."""
    data=mean_early[:,:512]
    sd=np.nanstd(data,axis=0)
    y=np.divide(data-np.nanmean(data,axis=0),sd,out=np.zeros_like(data),where=(sd>1e-8))
    y=np.nan_to_num(y)
    rng=np.random.default_rng(42)
    folds=np.array_split(rng.permutation(len(data)),4)
    train=np.concatenate(folds[:3])
    test=folds[3]
    for_ref=[screen_fields(t) for t in (tr0,tr1)]
    shifts=np.arange(-125,126,25)
    dx,dy=np.meshgrid(shifts,shifts)
    starts=np.column_stack([dx.ravel(),dy.ravel()])
    calibrate=valid[:512]&(snr[:512]>=2)&np.isfinite(v1)&(sd>1e-8)

    def scores(fields,ic,xy,which):
        u,x0,y0,step=fields
        loc=xy[None,:]+which[:,0,None]+1j*which[:,1,None]
        xx=np.broadcast_to((loc.real-x0)/step,(len(ic),*loc.shape))
        yy=np.broadcast_to((loc.imag-y0)/step,xx.shape)
        z=np.broadcast_to(np.arange(len(ic))[:,None,None],xx.shape)
        pred=map_coordinates(u[ic],[z,yy,xx],order=1,mode="constant")
        pred-=pred.mean(axis=0)
        den=np.sqrt((pred**2).sum(axis=0)*(y[ic][:,None,select]**2).sum(axis=0))
        cc=np.divide((pred*y[ic][:,None,select]).sum(axis=0),den,out=np.zeros_like(den),where=den>1e-8)
        return cc.mean(axis=1)

    results=[]
    center=np.median(v1[calibrate])
    for flip in range(2):
        for scale in (.75,1,1.25):
            seeded=center+scale*(v1-center)
            center_choice=np.full_like(seeded,np.nan)
            test_by_array=[]
            for ar in range(8):
                select=np.flatnonzero(calibrate&(np.arange(512)//64==ar))
                if len(select)<4:
                    continue
                f=for_ref[flip]
                xy=seeded[select]
                start=starts[np.argmax(scores(f,train,xy,starts))]
                objective=lambda h:-scores(f,train,xy,np.asarray(h)[None,:])[0]
                fit=minimize(objective,start,method="Powell",bounds=[(-150,150),(-150,150)],
                             options={"maxiter":12,"xtol":1})
                shift=fit.x if fit.success and objective(fit.x)<=objective(start) else start
                cv=scores(f,test,xy,shift[None,:])[0]
                test_by_array.append((ar+1,cv,shift.tolist(),len(select)))
                if cv>.05:
                    idx=np.arange(ar*64,(ar+1)*64)
                    center_choice[idx]=seeded[idx]+shift[0]+1j*shift[1]
            avg=np.average([x[1] for x in test_by_array],weights=[x[3] for x in test_by_array])
            results.append((avg,flip,scale,center_choice,test_by_array))
    avg,flip,scale,z,details=max(results,key=lambda x:x[0])
    print(m,"grid early calibration: mirror",flip,"scale",scale,
          "held-out r",round(avg,3),"arrays",[(a,round(c,3),[round(x,1) for x in s])
          for a,c,s,_ in details],flush=True)
    return z,radius*scale,(tr0,tr1)[flip],details


def build_rf(m,ds,layout,transforms,snr,early):
    z,r,corr,valid=load_things(m)
    if m=="N":
        v1,rv=nilson_native(ds)
        k=.85 if ds.startswith("back_grid") else (.75*28.93/25.86 if ds=="comp_half" else .75)
        v1,rv=k*v1,k*rv
    else:
        # The task RF files for Figaro are not available locally. Align the
        # available THINGS centers to the logged array placements instead.
        z=z.conjugate()
        v1,rv=.85*z[:512],.85*r[:512]
        anchors=design_anchors(ds,layout,transforms)
        if not anchors:
            anchors={2:50.6+15.5j,5:16+8.3j,7:8.3+.4j}
        offsets=[]
        for ar,target in anchors.items():
            idx=np.arange((ar-1)*64,ar*64)
            use=idx[valid[idx]]
            if len(use)>=4:
                offsets.append(target-np.median(v1[use].real)-1j*np.median(v1[use].imag))
        off=np.median(np.real(offsets))+1j*np.median(np.imag(offsets))
        v1=v1+off
    if ds=="back_grid_half_NEW1":
        tr1,_=get_transforms(ds,layout,grid_half_ref=1)
        v1,rv,transforms,_=grid_refit(m,transforms,tr1,early,v1,rv,snr,valid)
    good=valid[:512]&np.isfinite(v1)&(rv>0)&(snr[:512]>=2)&((corr[:512]>=.3)|np.isnan(corr[:512]))
    pp,fit,resid=fit_similarity(z[:512],v1,good)
    print(m,ds,"THINGS to V1",int(fit.sum()),"fit sites;",round(resid,2),
          "px median residual",flush=True)
    return np.concatenate([v1,pp[0]*z[512:]+pp[1]]),np.concatenate([rv,abs(pp[0])*r[512:]]),transforms


def observations(m,ds):
    with np.load(CACHE/f"city_{m}_{ds}.npz") as f:
        tr=f["trials"]
        response=f["response"]
        snr=f["snr"]
    layout=build_layouts(m,ds,tr)
    bmean=np.array([np.nanmean(response[i],axis=0) for _,i,_ in layout])
    tmean=np.array([np.nanmean(response[j],axis=0) for _,_,j in layout])
    early=(bmean[:,:,1]+tmean[:,:,1])/2
    trans,_=get_transforms(ds,layout)
    z,r,trans=build_rf(m,ds,layout,trans,snr,early)
    keep=np.isfinite(z)&(abs(z)<1000)&np.isfinite(r)&(r>0)&(snr>=5)
    sd=np.nanstd(response[:,:,0],axis=0,ddof=1)
    valid_sd=np.isfinite(sd)&(sd>0)
    for sl in REGIONS[m]:
        med=np.median(sd[sl][valid_sd[sl]])
        keep[sl]&=valid_sd[sl]&(sd[sl]<=5*med)
    circle=np.arange(-4,5)/4
    aa,bb=np.meshgrid(circle,circle)
    disk=(aa+1j*bb)[aa**2+bb**2<=1]
    area_of_site=np.full(1024,-1)
    for area,sl in enumerate(REGIONS[m]):
        area_of_site[sl]=area
    idx=np.flatnonzero(keep)
    nodes=z[idx,None]+r[idx,None]*disk[None,:]
    where=np.where(disk==0)[0].item()
    assert np.all(area_of_site[idx]>=0)
    rows=[]
    for k,((meta,_,_),tt) in enumerate(zip(layout,trans,strict=True)):
        primary=meta[2]
        on=np.array([polygon_inside(animal.outline,inverse(nodes,t).ravel()).reshape(nodes.shape)
                     for animal,t in zip(animals,tt,strict=True)])
        for c in (0,1):
            here=on[c]&~on[1-c]
            other=on[1-c]&~on[c]
            strict=here[:,where]&~on[1-c].any(axis=1)
            dominant=(here.mean(axis=1)>=.25)&(other.sum(axis=1)<=here.sum(axis=1)/3)
            accepted=np.where(area_of_site[idx]==2,dominant,strict)
            accepted&=np.all(np.isfinite(bmean[k,idx,1:])&np.isfinite(tmean[k,idx,1:]),axis=1)
            ind=idx[accepted]
            v=np.where(here,nodes,0).sum(axis=1)[accepted]/here.sum(axis=1)[accepted]
            location=np.where(area_of_site[ind]==2,v,z[ind])
            q=inverse(location,tt[c])
            sign=1 if c==primary else -1
            effect=sign*(tmean[k,ind,2]-bmean[k,ind,2])
            efearly=sign*(tmean[k,ind,1]-bmean[k,ind,1])
            rows.append(np.column_stack([ind,area_of_site[ind],np.full(len(ind),c),
                                         q.real,q.imag,effect,efearly,np.full(len(ind),k)]))
    table=np.concatenate(rows)
    counts=[len(np.unique(table[table[:,1]==a,0])) for a in range(3)]
    print(m,ds,len(table),"observations, area site counts:",counts,flush=True)
    return table,(len(layout),len(tr),sum(len(i)+len(j) for _,i,j in layout))


def dry_run():
    for ds in SETS:
        for m in "NF":
            t = trial_info(m,ds)
            layouts = build_layouts(m,ds,t[selected(ds,t)])
            tr,r = get_transforms(ds,layouts)
            if ds.startswith("back_grid"):
                print("grid reflection",r)
            z,_,_,okay = load_things(m)
            ff = defaultdict(list)
            for (meta,_,_),tt in zip(layouts,tr,strict=True):
                aa,gc,p,cue,_,pos = meta
                if ds.startswith("comp_"):
                    anchor = animals[p].rf[gc//2-1 if cue==0 else 3-gc//2]
                elif ds=="back_grid4":
                    source = loadmat(NLOG/"temp_figs.mat",simplify_cells=True)["temp_figures"]
                    anchor = points(source[f"class{p+1}_complexity4"]["all_centers"])[pos-1]
                else:
                    continue
                ff[aa].append(project(anchor,tt[p]))
            print("design anchors:",[(a,np.round(np.mean(b),1),np.round(np.std(b),2)) for a,b in ff.items()])


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="calculate":
        for m in "NF":
            for ds in SETS:
                table,nums=observations(m,ds)
                np.savez(CACHE/f"obs_{m}_{ds}.npz",table=table,nums=nums)
    else:
        dry_run()
