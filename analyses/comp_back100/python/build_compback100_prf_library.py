"""Build Comp_back100 Gaussian masses from verified visible silhouettes."""
import argparse
import csv
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.io import loadmat

from audit_animal_pose import PAPER, Template, polygon, iou
from fit_animal_orientation import OBJECTS, load_compback


SIGMAS = (15, 22, 32, 47, 69, 101, 149, 219, 322, 475)
STEP = 4
HEIGHT, WIDTH = 768, 1024


def build_masks(animal, rows, templates, pair):
    root = PAPER/"Extras"/("monkeyN" if animal=="N" else "MonkeyF")/"comp_back100"
    n = len(rows)
    m = np.empty((n,2,2,HEIGHT//STEP,WIDTH//STEP),dtype=np.float32)
    area = np.empty((n,2,2))
    bbox = [WIDTH,HEIGHT,0,0]
    audit = []
    for k,row in enumerate(rows):
        assert int(row["quartet"])==k+1 and int(row["unique_pose"])
        start = complex(float(row["cue_x"]),float(row["cue_y"]))
        masks = []
        for obj,tmp in zip(OBJECTS,templates):
            end = complex(float(row[obj+"_end_x"]),float(row[obj+"_end_y"]))
            z, _, _, _, _ = tmp.pose(start,end,int(row[obj+"_cue"])-1,bool(int(row[obj+"_reflected"])))
            masks.append(polygon(z))
        shared = masks[0]&masks[1]
        assert int(shared.sum())==int(row["overlap_px"])
        union = masks[0]|masks[1]
        iy,ix=np.nonzero(union)
        bbox[0]=min(bbox[0],ix.min()); bbox[1]=min(bbox[1],iy.min())
        bbox[2]=max(bbox[2],ix.max()); bbox[3]=max(bbox[3],iy.max())
        for f in (0,1):
            t,d = masks[f],masks[1-f]&~masks[f]
            assert not (t&d).any() and np.array_equal(t|d,union)
            forest,city=(np.asarray(Image.open(root/f"{s+1:03}.bmp").convert("RGB")) for s in pair[k,f])
            observed=np.all(forest==city,axis=2)
            metric=iou(t|d,observed)
            assert metric>=.94,(animal,k,f,metric)
            for role,bitmap in enumerate((t,d)):
                a=int(bitmap.sum())
                block=bitmap.reshape(HEIGHT//STEP,STEP,WIDTH//STEP,STEP).mean(axis=(1,3))
                assert a>0 and block.sum()*STEP**2==a
                area[k,f,role]=a
                m[k,f,role]=block
            audit.append(dict(animal=animal,quartet=k+1,foreground=OBJECTS[f],
                              mask_union_iou=metric,overlap_px=int(shared.sum()),
                              target_visible_px=int(t.sum()),distractor_visible_px=int(d.sum())))
    return m,area,bbox,audit


def library(mask,bbox):
    xlo,ylo,xhi,yhi=bbox
    px=max(1,int(np.floor(.05*(xhi-xlo+1)+.5)))
    py=max(1,int(np.floor(.05*(yhi-ylo+1)+.5)))
    xlo,xhi=max(0,xlo-px),min(WIDTH-1,xhi+px)
    ylo,yhi=max(0,ylo-py),min(HEIGHT-1,yhi+py)
    xx=np.arange(WIDTH//STEP)*STEP+(STEP-1)/2
    yy=np.arange(HEIGHT//STEP)*STEP+(STEP-1)/2
    mass,coords=[],[]
    for sigma in SIGMAS:
        x=np.unique(np.floor(np.arange(xlo,xhi+.01,.5*sigma)+.5))
        y=np.unique(np.floor(np.arange(ylo,yhi+.01,.5*sigma)+.5))
        kx=np.exp(-.5*((xx[:,None]-x)/sigma)**2)/(np.sqrt(2*np.pi)*sigma)
        ky=np.exp(-.5*((yy[None,:]-y[:,None])/sigma)**2)/(np.sqrt(2*np.pi)*sigma)
        result=((ky@mask)@kx*STEP**2).reshape((*mask.shape[:-2],-1))
        assert np.isfinite(result).all() and (result>=0).all() and (result<=1.0001).all()
        mass.append(result.astype(np.float32))
        gx,gy=np.meshgrid(x-WIDTH/2,HEIGHT/2-y)
        coords.append(np.c_[gx.ravel(),gy.ravel(),np.full(gx.size,sigma)])
    return np.concatenate(mass,axis=-1),np.vstack(coords)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    with args.geometry.open(newline="") as stream:
        rows=list(csv.DictReader(stream))
    raw=loadmat(PAPER/"Extras/monkeyN/_logs/temp_figs.mat",simplify_cells=True)["temp_figures"]
    templates=[Template(raw[f"class{i}_complexity4"]) for i in (1,2)]
    audit=[]
    for animal in "NF":
        _,_,_,pair,_,_=load_compback(animal)
        g=[r for r in rows if r["monkey"]==animal]
        masks,area,bbox,checks=build_masks(animal,g,templates,pair)
        mass,coords=library(masks,bbox)
        assert mass.shape==(len(g),2,2,len(coords))
        out=args.output/f"{animal}_gaussian_visible_library.npz"
        assert not out.exists()
        np.savez_compressed(out,mass=mass,templates=coords,areas=area)
        audit.extend(checks)
        print(animal,len(coords),"Gaussian templates;",
              "visible-union IoU min",min(r["mask_union_iou"] for r in checks),flush=True)
    with (args.output/"CompBack100_pRF_mask_audit.csv").open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=audit[0].keys()); writer.writeheader(); writer.writerows(audit)


if __name__=="__main__":
    main()
