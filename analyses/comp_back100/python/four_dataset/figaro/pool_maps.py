from collections import defaultdict
from pathlib import Path
import csv
import re
import sys
import warnings

import h5py
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.path import Path as Polygon
import numpy as np
from scipy.io import loadmat
from scipy.ndimage import gaussian_filter
from scipy.stats import ttest_1samp

from read_windows import DATA, HALF, SETS


ROOT = DATA.parent.parent / "Text/Papers/Paolo/Object-based attention"
RF_FILE = ROOT / "Analysis/data_mat/THINGS_RF1s_F.mat"
TEMPLATES = ROOT / "Extras/monkeyN/_logs/temp_figs.mat"
AREAS = {"V1": slice(0, 512), "V4": slice(832, 1024), "IT": slice(512, 832)}
DATES = (
    ("20240429", "20240430"),
    ("20240507", "20240508"),
    ("20240514", "20240515", "20240516"),
    ("20250211", "20250212", "20250213", "20250214"),
)
SHOW = ("Crocodile", "Monkey")
ALPHA, SCORE = .05, .5


def points(x):
    a = np.asarray(x, dtype=float).reshape(-1, 2)
    return a[:, 0] + 1j*a[:, 1]


class Animal:
    def __init__(self, x):
        self.outline = x["X"] + 1j*x["Y"]
        self.cues = points(x["cues"])
        self.rf = points(x["RFs"])
        self.radius = x["mean_size"]


def mat_trials(name):
    root = DATA / name
    meta = root / f"ObjAtt_{name}_trial_metadata.mat"
    if meta.exists():
        return loadmat(meta, variable_names=["ALLMAT"])["ALLMAT"]
    with h5py.File(root / f"ObjAtt_{name}_MUA_trials.mat") as f:
        return f["ALLMAT"][:].T


def layout_key(coords):
    return tuple(np.round(np.asarray(coords).view(float), 6))


def matched_layouts(name, i, trials):
    dates = dict(zip(np.unique(trials[:, -1]), DATES[i], strict=True))
    assert len(dates) == len(DATES[i])
    index = defaultdict(set)
    exact_design = defaultdict(set)
    meta = {}
    for path in sorted((DATA / "logs" / name).glob("*monkeyF_*_B*.mat")):
        date = re.search(r"_monkeyF_(\d{8})_B", path.name)[1]
        if date not in dates.values():
            continue
        f = loadmat(path, simplify_cells=True, variable_names=["ALLMAT", "RANDTAB", "ALLCOORDS"])
        if "ALLCOORDS" not in f or not ("ALLMAT" in f or "RANDTAB" in f):
            continue
        for row in np.atleast_2d(f.get("ALLMAT", f.get("RANDTAB"))):
            if name in HALF and row[8] != 0:
                continue
            cc = f["ALLCOORDS"][f"stim_{int(row[0])}"]
            s, target, distractor = (points(cc[k]).item() for k in ("s", "t_fig", "t_back"))
            coords = (s, target, distractor) if row[3] == 2 else (s, distractor, target)
            pose = (*row[[1, 2, 4, 6]], *layout_key(coords))
            design = tuple(np.round(row[:trials.shape[1]-2], 6))
            index[date, design].add(pose)
            exact_design[design].add(pose)
            meta[pose] = (int(row[1]), int(row[2]), int(row[4])-1, int(row[6])-1, coords)

    sides = defaultdict(lambda: [[], []])
    for k, row in enumerate(trials):
        design = tuple(np.round(row[:-2], 6))
        hits = index[dates[row[-1]], design] or exact_design[design]
        assert len(hits) == 1, (name, row, hits)
        key, = hits
        # Match both attention states separately for each recorded background and day.
        sides[key, row[7], row[-1]][int(row[3])-1].append(k)
    merged = defaultdict(lambda: [[], []])
    for (key, _, _), ij in sides.items():
        if not (ij[0] and ij[1]):
            continue
        for k in (0, 1):
            merged[key][k].extend(ij[k])
    usable = [(meta[key], [np.asarray(j) for j in ij])
              for key, ij in merged.items() if min(map(len, ij)) >= 2]
    print(name, "matched", len(usable), "poses;", sum(sum(map(len, ij)) for _,ij in usable),
          "trials", flush=True)
    return usable


def transform(source, s, end, reflect=False):
    origin, outer = source
    a = (end - s) / ((outer-origin).conjugate() if reflect else outer-origin)
    return a, s, origin, reflect


def project(x, tr):
    a, s, origin, ref = tr
    return s + a*((x-origin).conjugate() if ref else x-origin)


def inverse(x, tr):
    a, s, origin, ref = tr
    z = (x-s)/a
    return origin + (z.conjugate() if ref else z)


def polygon_inside(outline, z):
    p = Polygon(np.column_stack([outline.real, outline.imag]))
    return p.contains_points(np.column_stack([z.real, z.imag]), radius=1e-8)


def poses(meta, animals):
    _, gc, primary, cue, (s, end, other) = meta
    p = animals[primary]
    q = animals[1-primary]
    pt = transform(p.cues[[cue, 1-cue]], s, end)
    candidates = [transform(q.cues, s, other, ref) for ref in (False, True)]
    rf_center = project(p.rf[gc//2-1 if cue == 0 else 3-gc//2], pt)
    rf_radius = p.radius * abs(pt[0])
    rf_disc = rf_center + rf_radius*np.exp(1j*np.linspace(0,2*np.pi,361))
    local_cost = [polygon_inside(project(q.outline, t), rf_disc).sum() for t in candidates]
    outside = []
    for t in candidates:
        z = project(q.outline, t)
        outside.append(np.count_nonzero((abs(z.real)>512.01) | (abs(z.imag)>384.01)))
    return pt, candidates, local_cost, outside


def locate_layouts(name, matched, animals, rf, grid_choice=None):
    built = [poses(meta, animals) for meta, _ in matched]
    global_ref = None
    if name.startswith("back_grid"):
        outside = np.asarray([b[3] for b in built])
        a = (outside > 0).sum(axis=0)
        # The grid generators reuse one mirror choice. Their accepted outlines stay on screen.
        if np.count_nonzero(a == 0) == 1:
            global_ref = int(np.argmin(a))
        elif np.argmax(a)-np.argmin(a) != 0 and min(a) <= 1 and max(a) >= 5:
            global_ref = int(np.argmin(a))
        if global_ref is None:
            global_ref = grid_choice
        print(name, "off-screen secondary layouts, unmirrored / mirrored:", a,
              "grid reflection:", global_ref, flush=True)
        if global_ref is None:
            raise RuntimeError(f"No unambiguous grid reflection for {name}: {a}")
    pos = []
    for (meta, ij), (pt, candidates, cost, outside) in zip(matched, built, strict=True):
        primary = meta[2]
        ref = global_ref if global_ref is not None else int(np.argmin(cost))
        tr = [None, None]
        tr[primary], tr[1-primary] = pt, candidates[ref]
        cxy = [inverse(rf, t) for t in tr]
        on = np.asarray([polygon_inside(animal.outline, xy) for animal,xy in zip(animals,cxy)])
        pos.append((primary, ij, cxy, on))
    return pos


def geometry(animals, rf, half_mirror):
    layouts = {}
    for i, name in enumerate(SETS):
        tr = mat_trials(name)
        ok = tr[:, -2] == 1
        if name in HALF:
            ok &= tr[:, 8] == 0
        matched = matched_layouts(name, i, tr[ok])
        grid_choice = half_mirror if name == "back_grid_half_NEW1" else None
        layouts[name] = locate_layouts(name,matched,animals,rf,grid_choice)
    return layouts


def normalized(info):
    a = info["means"].astype(float)
    tr = info["trials"]
    for row, day in enumerate(np.unique(tr[:, -1])):
        ix = tr[:, -1] == day
        sgn = np.sign(info["snr"][row])
        block = a[ix] * sgn[None,:,None]
        base = np.nanmean(block[:,:,0],axis=0)
        sd = np.nanstd(block[:,:,0],axis=0,ddof=1)
        sd[(sd<=0) | ~np.isfinite(sd) | (sgn==0)] = np.nan
        a[ix] = (block-base[None,:,None])/sd[None,:,None]
    return a


def calculate(layouts, inputs, rf, exclusions):
    screen = np.isfinite(rf) & (abs(rf.real)<=512) & (abs(rf.imag)<=384)
    raw = []
    area_counts = []
    delta = []
    visual_sum = np.zeros((2,1024,2))
    visual_n = np.zeros_like(visual_sum)
    it_layers = []
    early_known = []
    for name in SETS:
        x = inputs[name]
        print("Scoring",name, flush=True)
        for primary, ij, cxy, on in layouts[name]:
            means = np.asarray([np.mean(x[j],axis=0) for j in ij])
            sqs = np.asarray([np.mean(x[j,:,2]**2,axis=0) for j in ij])
            mid = np.average(means,axis=0,weights=list(map(len,ij)))[:,1:]
            n_trials = sum(map(len,ij))
            preferred_obj = np.where(on[0] & ~on[1],0,np.where(on[1] & ~on[0],1,-1))
            stable = screen & (preferred_obj>=0) & np.all(np.isfinite(means),axis=(0,2))
            for c in range(2):
                keep = stable & (preferred_obj==c)
                visual_sum[c,keep] += mid[keep]*n_trials
                visual_n[c,keep] += n_trials
            it_layers.append(np.nanmax(mid,axis=1))
            d = means[1,:,2]-means[0,:,2]
            d = np.where(preferred_obj==primary,d,-d)
            delta.append(np.where(stable,d,np.nan))
            raw.append((name, primary, cxy, stable, preferred_obj, means[:,:,2], sqs, min(map(len,ij))))
            if name == "back_grid_half_NEW1":
                # Check the two possible outlines using the early visual response only.
                secondary = (preferred_obj == (1-primary)) & stable
                background = ~on.any(axis=0) & screen
                early_known.append((secondary,background,mid[:,0]))

    qsc = np.nanmax(np.asarray(it_layers),axis=0)
    vsc = np.nanmax((visual_sum/visual_n),axis=(0,2))
    vsc[AREAS["IT"]] = qsc[AREAS["IT"]]
    delta = np.asarray(delta)
    p = ttest_1samp(delta,0,axis=0,nan_policy="omit").pvalue
    valid = (np.isfinite(delta).sum(axis=0)>=5) & (vsc>SCORE) & ~exclusions
    keep_sites = valid & (p<ALPHA)
    subs = {label: (int(valid[sites].sum()),int(keep_sites[sites].sum()))
            for label,sites in AREAS.items()}
    print("Pooled eligible / late-significant sites:",subs,flush=True)

    out = defaultdict(list)
    for name, primary, cxy, stable, on, means, sqs, n in raw:
        for area, sl in AREAS.items():
            idx = np.arange(1024)[sl]
            idx = idx[keep_sites[idx] & stable[idx]]
            if not len(idx):
                continue
            for c in (0,1):
                t = int(c==primary)
                xy = cxy[c][idx]
                scale = vsc[idx]
                out[area,c].append(np.column_stack((
                    xy.real,xy.imag,means[t,idx]/scale,sqs[t,idx]/scale**2,
                    means[1-t,idx]/scale,sqs[1-t,idx]/scale**2,
                    np.full(len(idx),n),on[idx]==c,
                )))
                area_counts.append((name,area,c,len(idx),int(np.sum(on[idx]==c))))

    early_on = np.zeros(512)
    early_off = np.zeros(512)
    on_count = np.zeros(512)
    off_count = np.zeros(512)
    for on,bg,early in early_known:
        for mask,acc,n in [(on,early_on,on_count),(bg,early_off,off_count)]:
            good = mask[:512] & np.isfinite(early[:512])
            acc[good] += early[:512][good]
            n[good] += 1
    enough = (on_count>=2) & (off_count>=2) & ~exclusions[:512]
    geom_delta = (early_on/on_count-early_off/off_count)
    return {k:np.concatenate(v) for k,v in out.items()}, subs, area_counts, early_on, geom_delta, enough


def field(samples, frame):
    x0,x1,y0,y1 = frame
    width,height = x1-x0+1,y1-y0+1
    ij = np.rint(samples[:,:2]).astype(int)
    lin = (ij[:,1]-y0)*width+ij[:,0]-x0
    w = samples[:,6]
    def blur(v):
        x = np.bincount(lin,v,minlength=height*width).reshape(height,width)
        return gaussian_filter(x,15,mode="constant",truncate=3)
    wt = blur(w)
    threshold = .01*wt.max()
    m = [blur(w*samples[:,i])/np.maximum(wt,np.finfo(float).eps) for i in range(2,6)]
    sd = np.sqrt(.5*(np.maximum(0,m[1]-m[0]**2)+np.maximum(0,m[3]-m[2]**2)))
    use = (wt>=threshold) & (sd>1e-6)
    z = np.divide(m[0]-m[2],sd,out=np.full_like(sd,np.nan),where=use)
    support_alpha = np.clip((wt-threshold)/(4*threshold),0,1)
    cover = .55*support_alpha
    color_alpha = np.clip(2.5*.95*np.clip((abs(z)-.02)/(.5-.02),0,1)*support_alpha,0,1)
    return z,cover,np.nan_to_num(color_alpha)


def render(path, animals, results, counts, frames, note):
    cmap = LinearSegmentedColormap.from_list("attention",[(.03,.22,.72),"white",(.82,0,.02)])
    fig,axes = plt.subplots(3,2,figsize=(10,9.3),layout="constrained")
    for j,(area,_) in enumerate(AREAS.items()):
        for c,animal in enumerate(animals):
            ax = axes[j,c]
            samples = results[area,c]
            frame = frames[area,c]
            z,cover,alpha = field(samples,frame)
            base = np.full((*z.shape,3),.55)
            ax.imshow(np.dstack((base,cover)),extent=frame,origin="lower",interpolation="nearest")
            im = matplotlib.cm.ScalarMappable(norm=matplotlib.colors.Normalize(-.5,.5),cmap=cmap)
            rgba = im.to_rgba(z)
            rgba[:,:,3] = alpha
            ax.imshow(rgba,extent=frame,origin="lower",interpolation="nearest")
            ax.plot(animal.outline.real,animal.outline.imag,color="black",lw=1)
            ax.scatter(animal.cues.real,animal.cues.imag,marker="*",s=19,
                       facecolors="white",edgecolors="black",linewidths=.65)
            ax.set_title(f"{area} | {SHOW[c]} | N = {counts[area][1]} significant sites",fontsize=10)
            ax.set_axis_off()
    bar = fig.colorbar(im,ax=axes,shrink=.72,pad=.02,ticks=[-.5,-.25,0,.25,.5])
    bar.set_label("Attention d-prime (focal attended - unattended)",fontsize=10)
    fig.suptitle("Figaro: pooled attention d-prime | 300-500 ms\n"
                 "Four datasets, intact only | Visual score > 0.5 | p < 0.05 uncorrected\n"
                 +note,fontsize=12)
    fig.savefig(path,dpi=180)
    plt.close(fig)


def export(animals, rf, out):
    cache = Path(__file__).parent
    inputs = {}
    for ds in SETS:
        with np.load(cache/(ds+"_windows.npz")) as f:
            inputs[ds] = normalized(f)
    exclusion_path = Path.cwd()/"core/decoding/analysis_site_exclusions.csv"
    with exclusion_path.open() as f:
        excludes = {int(r["SiteGlobal"]) for r in csv.DictReader(f) if r["Monkey"]=="F"}
    exclusion = np.isin(np.arange(1,1025),list(excludes))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        results = [calculate(geometry(animals,rf,i), inputs, rf, exclusion) for i in (0,1)]
    paired = results[0][-1] & results[1][-1]
    if np.any(paired):
        difference = results[0][-2][paired]-results[1][-2][paired]
        print("Early V1 geometry check, second animal vs background; paired sites",paired.sum(),
              "both contrasts", [float(np.mean(z[-2][paired])) for z in results],
              "difference p-value",ttest_1samp(difference,0).pvalue,flush=True)
        primary = 0 if np.mean(difference)>=0 else 1
    else:
        primary = 0
    frames = {}
    for region in results[primary][0]:
        c = region[1]
        coords = np.concatenate([r[0][region][:,:2] for r in results])
        xy = np.concatenate([coords,np.column_stack([animals[c].outline.real,animals[c].outline.imag])])
        amin = np.floor(xy.min(axis=0)-30).astype(int)
        amax = np.ceil(xy.max(axis=0)+30).astype(int)
        frames[region] = [amin[0],amax[0],amin[1],amax[1]]
    out.mkdir(parents=True,exist_ok=True)
    for k,i in enumerate((primary,1-primary)):
        note = (("Preferred by early V1 check" if k==0 else "Alternative") +
                " | Provisional RF geometry | Grid-half secondary " +
                ("mirrored" if i else "unmirrored"))
        name = "Figaro_four_datasets_pooled" if k==0 else "Figaro_four_datasets_alternate_grid_mirror"
        render(out/(name+".png"),animals,*results[i][:2],frames,note)
        with (out/(name+"_counts.csv")).open("w") as f:
            w = csv.writer(f)
            w.writerow(["dataset","area","focal_animal","site_layout_samples","focal_samples",
                        "pooled_eligible_sites","pooled_significant_sites"])
            totals = defaultdict(lambda:np.zeros(2,dtype=int))
            for ds,area,c,n,fo in results[i][2]:
                totals[ds,area,c] += [n,fo]
            for (ds,area,c),(n,fo) in sorted(totals.items()):
                w.writerow([ds,area,SHOW[c],n,fo,*results[i][1][area]])


if __name__ == "__main__":
    templates = loadmat(TEMPLATES, simplify_cells=True)["temp_figures"]
    animals = [Animal(templates[f"class{k}_complexity4"]) for k in (1,2)]
    rr = loadmat(RF_FILE, simplify_cells=True)
    rf = rr["all_centrex"] + 1j*rr["all_centrey"]
    if len(sys.argv) > 1:
        export(animals,rf,Path(sys.argv[1]))
    else:
        for i in (0,1):
            geometry(animals,rf,i)
