from pathlib import Path
import csv
import os
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
from PIL import Image, ImageOps
from scipy.io import loadmat
from scipy.ndimage import map_coordinates


HERE = Path(__file__).parent
REPO = HERE.resolve().parents[2]
SOURCES = {
    "N": HERE/"four_dataset/nilson",
    "F": HERE/"four_dataset/figaro",
}
WINDOW_CACHES = {
    "N": Path(os.environ.get("SAMEOBJ_N_WORK","/private/tmp/nilson_comp_pool.E3MTHd")),
    "F": Path(os.environ.get("SAMEOBJ_F_WORK","/private/tmp/figaro_comp_pool.0jS1f8")),
}
AREAS = ("V1", "V4", "IT")
NAMES = ("Crocodile", "Monkey")
RED_BLUE = LinearSegmentedColormap.from_list(
    "blue_white_red", [(.03,.22,.72), "white", (.82,0,.02)])
GREEN_PURPLE = LinearSegmentedColormap.from_list(
    "purple_white_green", ["#7340a3", "white", "#148a5f"])
NORM = Normalize(-.5,.5)


def collect(monkey):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        sys.path.insert(0,str(SOURCES[monkey]))
        import pool_maps as p
        tpl = loadmat(p.TEMPLATES,simplify_cells=True)["temp_figures"]
        animals = [p.Animal(tpl[f"class{k}_complexity4"]) for k in (1,2)]
        rr = loadmat(p.RF_FILE,simplify_cells=True)
        rf = rr["all_centrex"]+1j*rr["all_centrey"]
        with (REPO/"core/decoding/analysis_site_exclusions.csv").open() as f:
            exclude = [int(r["SiteGlobal"]) for r in csv.DictReader(f) if r["Monkey"]==monkey]
        inputs = {}
        for ds in p.SETS:
            with np.load(WINDOW_CACHES[monkey]/(ds+"_windows.npz")) as data:
                inputs[ds] = p.normalized(data)
        samples, counts, *_ = p.calculate(p.geometry(animals,rf,0),inputs,rf,
                                            np.isin(np.arange(1,1025),exclude))
        assert [counts[a][1] for a in AREAS] == (
            [288,166,108] if monkey=="N" else [84,94,111])
        np.savez(HERE/(monkey+"_samples.npz"),
                 **{f"{a}_{c}":v for (a,c),v in samples.items()})


def build_fields(p,animals):
    group = [np.load(HERE/(m+"_samples.npz")) for m in "NF"]
    fields = {}
    for area in AREAS:
        for c,animal in enumerate(animals):
            samples = [g[f"{area}_{c}"] for g in group]
            pts = np.concatenate([s[:,:2] for s in samples]+[
                np.column_stack((animal.outline.real,animal.outline.imag))])
            xmin,ymin = np.floor(pts.min(axis=0)-30).astype(int)
            xmax,ymax = np.ceil(pts.max(axis=0)+30).astype(int)
            frame = (xmin,xmax,ymin,ymax)
            values = [p.field(s,frame) for s in samples]
            weight = np.asarray([np.where(np.isfinite(z),w,0) for z,w,_ in values])
            zs = np.asarray([np.nan_to_num(z) for z,_,_ in values])
            support = weight.sum(axis=0)
            pooled = np.divide((weight*zs).sum(axis=0),support,
                               out=np.full_like(support,np.nan),where=support>0)
            assert np.isfinite(pooled).any()
            cover = np.clip(support/2,0,.55)
            alpha = np.nan_to_num(np.clip(2.5*.95*np.clip(
                (abs(pooled)-.02)/(.5-.02),0,1)*cover/.55,0,1))
            fields[(area,c)] = (pooled,cover,alpha,frame)
    return fields


def find_example(p,animals,example_id):
    log = p.TEMPLATES.parent / "ObjAtt_Shapes_comp_back100_monkeyN_20220511_B1.mat"
    s = loadmat(log,simplify_cells=True,variable_names=["ALLMAT","ALLCOORDS"])
    folder = p.TEMPLATES.parent.parent/"comp_back100"
    yy,xx = np.mgrid[:768:4,:1024:4]
    coarse = (xx-512+1j*(384-yy)).ravel()
    attempts = []
    for q in range(0,len(s["ALLMAT"]),4):
        i = q+3
        jungle,city = (s["ALLMAT"][k] for k in (i-1,i))
        assert city[7]==2 and jungle[7]==1 and city[3]==jungle[3]==2
        if int(city[0]) != example_id:
            continue
        grid = s["ALLCOORDS"][f"stim_{int(city[0])}"]
        coords = tuple(p.points(grid[k]).item() for k in ("s","t_fig","t_back"))
        primary = int(city[4])-1
        pt, choices, _, _ = p.poses((city[1],int(city[2]),primary,int(city[6])-1,coords),animals)
        image_paths = [folder/f"{int(v[0]):03d}.bmp" for v in (city,jungle)]
        pix,comp = [np.asarray(Image.open(f).convert("RGB")) for f in image_paths]
        assert pix.shape==comp.shape==(768,1024,3)
        equal = (abs(pix[::4,::4].astype(int)-comp[::4,::4]).max(axis=2)<=4).ravel()
        for secondary in choices:
            tr = [None,None]
            tr[primary],tr[1-primary] = pt,secondary
            polys = [p.project(animal.outline,t) for animal,t in zip(animals,tr)]
            if any(np.any((abs(z.real)>508)|(abs(z.imag)>380)) for z in polys):
                continue
            masks = [p.polygon_inside(z,coarse) for z in polys]
            union = masks[0]|masks[1]
            iou = np.count_nonzero(union & equal)/np.count_nonzero(union | equal)
            if iou>.88:
                overlap = np.count_nonzero(masks[0]&masks[1])/np.count_nonzero(union)
                attempts.append((overlap,-iou,int(city[0]),tr,polys,coords,primary,image_paths[0]))
    if not attempts:
        raise RuntimeError("No city bitmap matched the recorded outlines.")
    best = min(attempts,key=lambda x:x[:3])
    print("Example bitmap",best[7],"mask IoU",round(-best[1],3),
          "overlap fraction",round(best[0],3),flush=True)
    return best


def views(out):
    sys.path.insert(0,str(SOURCES["N"]))
    import pool_maps as p
    tpl = loadmat(p.TEMPLATES,simplify_cells=True)["temp_figures"]
    animals = [p.Animal(tpl[f"class{k}_complexity4"]) for k in (1,2)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        fields = build_fields(p,animals)
    out.mkdir(parents=True,exist_ok=True)
    fig,ax = plt.subplots(3,4,figsize=(11,8),layout="constrained")
    for j,area in enumerate(AREAS):
        for c,animal in enumerate(animals):
            z,cover,alpha,frame = fields[(area,c)]
            yy,xx = np.mgrid[frame[2]:frame[3]+1,frame[0]:frame[1]+1]
            inside = p.polygon_inside(animal.outline,(xx+1j*yy).ravel()).reshape(z.shape)
            for mode in (0,1):
                a = ax[j,2*c+mode]
                transparent = np.where(inside,1.,1.-mode)
                base = np.dstack((np.full((*z.shape,3),.55),cover*transparent))
                rgba = RED_BLUE(NORM(np.nan_to_num(z)))
                rgba[:,:,3] = alpha*transparent
                a.imshow(base,extent=frame,origin="lower")
                a.imshow(rgba,extent=frame,origin="lower")
                a.plot(animal.outline.real,animal.outline.imag,color="black",lw=1)
                a.set_axis_off()
                a.set_title(f"{area} | {NAMES[c]} | "+("Contour only" if mode else "Full map"),
                            fontsize=9)
    fig.colorbar(matplotlib.cm.ScalarMappable(norm=NORM,cmap=RED_BLUE),ax=ax,shrink=.7,
                 label="Attention d-prime; same values and scale")
    fig.suptitle("Display control: same pooled d-prime / with or without contour masking")
    fig.savefig(out/"Same_data_masked_vs_full.png",dpi=180)
    plt.close(fig)

    _,score,zid,tr,polys,cues,target,bitmap = find_example(p,animals,304)
    raw_image = Image.open(bitmap).convert("RGB")
    gray = np.asarray(ImageOps.grayscale(raw_image).convert("RGB"))
    neutral = gray*.42+255*.58
    xx,yy = np.meshgrid(np.arange(1024)-512,384-np.arange(768))
    screen = xx+1j*yy
    masks = [p.polygon_inside(z,screen.ravel()).reshape(screen.shape) for z in polys]
    xy = [p.inverse(screen,t) for t in tr]
    edge = ("#d49a33","#468bb1")
    fig,ax = plt.subplots(1,4,figsize=(12,3.8),layout="constrained")
    ax[0].imshow(raw_image)
    ax[0].set_title("Recorded city example",fontsize=10)
    for j,area in enumerate(AREAS):
        a = ax[j+1]
        canvas = neutral.copy()/255
        for c in (1-target,target):
            z,_,alpha,frame = fields[(area,c)]
            x = xy[c]
            ji = (x.imag-frame[2],x.real-frame[0])
            vals = map_coordinates(np.nan_to_num(z),ji,order=1,mode="constant")
            opacity = map_coordinates(alpha,ji,order=1,mode="constant")*masks[c]
            if c!=target:
                opacity[masks[target]] = 0
            sign = 1 if c==target else -1
            rgba = GREEN_PURPLE(NORM(sign*vals))[:,:,:3]
            canvas = canvas*(1-opacity[:,:,None])+rgba*opacity[:,:,None]
        a.imshow(canvas)
        a.set_title(area,fontsize=10)
    for a in ax:
        for c,z in enumerate(polys):
            a.plot(z.real+512,384-z.imag,color=edge[c],lw=.95)
        for idx,c in enumerate(cues):
            a.scatter(c.real+512,384-c.imag,s=13,color=("#31b55a" if idx==0 else "#e04343"),
                      edgecolors="white",linewidths=.35,zorder=3)
        a.set_xlim(0,1023)
        a.set_ylim(767,0)
        a.set_axis_off()
    fig.colorbar(matplotlib.cm.ScalarMappable(norm=NORM,cmap=GREEN_PURPLE),ax=ax,
                 orientation="horizontal",shrink=.54,pad=.02,label="Signed attention d-prime")
    fig.suptitle("Pooled d-prime on one recorded city image\n"
                 "Display test only: four datasets and both backgrounds in the source maps",
                 fontsize=12)
    fig.savefig(out/"Pooled_dprime_on_city_example.png",dpi=190)
    plt.close(fig)
    (out/"example_geometry.txt").write_text(
        f"Nilson comp_back100 stimulus {zid:03d}.bmp\n"
        f"Approximate animal-mask agreement (intersection over union): {-score:.3f}\n"
        "Cross-check: measured pixel similarity of the same layout on city and jungle.\n"
        "The source analyses were not refit and were not restricted to city trials.\n")


if __name__=="__main__":
    if sys.argv[1]=="collect":
        collect(sys.argv[2])
    else:
        views(Path(sys.argv[2]))
