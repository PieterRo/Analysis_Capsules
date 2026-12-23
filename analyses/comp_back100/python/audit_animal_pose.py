"""Reconstruct Comp_back100 poses from ALLCOORDS and validate against bitmaps."""
import argparse
import csv
import itertools
import os
from pathlib import Path

import h5py
import numpy as np
from PIL import Image, ImageDraw
from scipy.io import loadmat


DEFAULT_DROPBOX = Path.home() / "Library/CloudStorage/Dropbox/Pieter"
PAPER = Path(os.environ.get("PAOLO_PAPER_ROOT",
                            DEFAULT_DROPBOX / "Text/Papers/Paolo/Object-based attention"))
DATA = Path(os.environ.get("PAOLO_DATA_ROOT", DEFAULT_DROPBOX / "data"))


def complex_xy(x):
    a = np.asarray(x).reshape(-1, 2)
    return a[:, 0] + 1j * a[:, 1]


def load_logs(animal, dataset):
    n = PAPER / "Extras/monkeyN/_logs"
    root = n if animal == "N" else DATA / "Figaro/logs" / dataset
    files = sorted(root.glob(f"ObjAtt_Shapes_{dataset}_monkey{animal}_*_B*.mat"))
    assert files, root
    return [(f, loadmat(f, simplify_cells=True, variable_names=["ALLMAT", "ALLCOORDS"]))
            for f in files]


def polygon(z, size=(1024, 768), origin=512 + 384j):
    m = Image.new("1", size)
    pix = z.real + origin.real + 1j * (origin.imag - z.imag)
    ImageDraw.Draw(m).polygon(list(zip(pix.real, pix.imag)), fill=1)
    return np.asarray(m, dtype=bool)


class Template:
    def __init__(self, x):
        self.outline = x["X"].ravel() + 1j*x["Y"].ravel()
        self.cues = complex_xy(x["cues"])
        z = self.outline
        x0 = int(np.floor(z.real.min())) - 4
        y1 = int(np.ceil(z.imag.max())) + 4
        shape = (int(np.ceil(z.real.max())) - x0 + 5, y1 - int(np.floor(z.imag.min())) + 5)
        iy, ix = np.nonzero(polygon(z, shape, -x0 + 1j*y1))
        xy = np.column_stack((ix + x0, y1 - iy))
        self.center = complex(*xy.mean(axis=0))
        val, vec = np.linalg.eigh(np.cov(xy.T))
        self.long_axis = complex(*vec[:, -1])
        self.eigen_ratio = val[-1] / val[0]

    def pose(self, anchor, end, first, reflect):
        ori, dst = self.cues[[first, 1-first]]

        def signed(z):
            return np.conj(z) if reflect else z

        scale = (end - anchor) / signed(dst - ori)
        outline = anchor + scale*signed(self.outline - ori)
        center = anchor + scale*signed(self.center - ori)
        axis = np.angle(scale*signed(self.long_axis)) % np.pi
        direction = np.angle(scale*signed(self.cues[1] - self.cues[0])) % (2*np.pi)
        return outline, center, abs(scale), axis, direction


def iou(pred, obs):
    return np.count_nonzero(pred & obs) / np.count_nonzero(pred | obs)


def coords(c, front_code):
    def p(k):
        return complex_xy(c[k]).item()
    return (p("s"), p("t_back"), p("t_fig")) if front_code == 1 else (
        p("s"), p("t_fig"), p("t_back"))


def prepare(animal, templates):
    logs = load_logs(animal, "comp_back100")
    root = PAPER / "Extras" / ("monkeyN" if animal == "N" else "MonkeyF") / "comp_back100"
    src, log = logs[0]
    d = log["ALLMAT"]
    coords0 = log["ALLCOORDS"]
    for path, other in logs[1:]:
        if "ALLCOORDS" not in other:
            print("No repeated coordinates in", path.name, flush=True)
            continue
        common = set(coords0) & set(other["ALLCOORDS"])
        for key in common:
            for k in ("s", "t_fig", "t_back"):
                np.testing.assert_allclose(coords0[key][k], other["ALLCOORDS"][key][k], atol=1e-5,
                                           err_msg=str(path))
    for i, group in enumerate(d.reshape(-1, 4, d.shape[1]), 1):
        ids = group[:, 0].astype(int)
        assert np.array_equal(group[:, [3, 7]], [[1, 1], [1, 2], [2, 1], [2, 2]])
        assert (group[:, [1, 2, 4, 5, 6]] == group[0, [1, 2, 4, 5, 6]]).all()
        cc = [coords(coords0[f"stim_{s}"], c) for s, c in zip(ids, group[:, 3])]
        np.testing.assert_allclose(cc, np.repeat([cc[0]], 4, axis=0), atol=1e-5)
        s, e, f = cc[0]
        primary, cue = group[0, [4, 6]].astype(int) - 1
        secondary = 1-primary
        images = [np.asarray(Image.open(root / f"{q:03}.bmp").convert("RGB")) for q in ids]
        assert all(im.shape == (768, 1024, 3) for im in images)
        observed = [np.all(images[k] == images[k+1], axis=2) for k in (0, 2)]
        prim = [templates[primary].pose(s, e, cue, reflect) for reflect in (False, True)]
        sec = [templates[secondary].pose(s, f, cue2, reflect)
               for cue2, reflect in itertools.product((0, 1), (False, True))]
        am = [polygon(p[0]) for p in prim]
        bm = [polygon(p[0]) for p in sec]
        ranked = sorted([(np.mean([iou(am[p] | bm[q], o) for o in observed]), p, q)
                         for p in range(2) for q in range(4)], reverse=True)
        best, p, q = ranked[0]
        gap = best - ranked[1][0]
        pp = [None, None]
        pp[primary], pp[secondary] = (prim[p], am[p], p, cue), (sec[q], bm[q], q % 2, q // 2)
        overlap = np.count_nonzero(am[p] & bm[q])
        row = dict(monkey=animal, quartet=i, primary=primary+1, primary_cue=cue+1,
                   iou=best, margin=gap, unique_pose=int(best >= .94 and gap >= .01),
                   union_iou_foreground=iou(*observed), overlap_px=overlap,
                   cue_x=s.real, cue_y=s.imag)
        ends = (e, f) if primary == 0 else (f, e)
        for obj, ((z, center, scale, axis, direction), mask, reflected, cue_idx) in enumerate(pp):
            name = ("crocodile", "monkey_image")[obj]
            row.update({name+"_"+k:v for k, v in
                        dict(x=center.real, y=center.imag, logscale=np.log(scale), axis=axis,
                             direction=direction, reflected=reflected, cue=cue_idx+1,
                             end_x=ends[obj].real, end_y=ends[obj].imag,
                             clipped=int((np.abs(z.real)>512).any() or (np.abs(z.imag)>384).any()),
                             overlap_fraction=overlap / np.count_nonzero(mask)).items()})
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    f = PAPER / "Extras/monkeyN/_logs/temp_figs.mat"
    data = loadmat(f, simplify_cells=True)["temp_figures"]
    templates = [Template(data[f"class{i}_complexity4"]) for i in (1, 2)]
    print("Template covariance-axis anisotropy:",
          [o.eigen_ratio for o in templates], flush=True)
    rows = []
    for animal in "NF":
        local = list(prepare(animal, templates))
        print(animal, "n", len(local), "IoU", np.quantile([r["iou"] for r in local], [0, .5, 1]),
              "unique", sum(r["unique_pose"] for r in local),
              "reflected", [sum(r[n+"_reflected"] for r in local) for n in ("crocodile", "monkey_image")],
              "minimum separation", min(r["margin"] for r in local), flush=True)
        rows.extend(local)
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
