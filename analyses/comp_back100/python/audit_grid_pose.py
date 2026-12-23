"""Check whether the local 66-image city sets validate recorded grid poses."""
import csv
import itertools
from pathlib import Path
import sys

import numpy as np
from PIL import Image
from scipy.io import loadmat
from audit_animal_pose import PAPER, Template, coords, iou, load_logs, polygon


def image_audit(animal, templates):
    root = PAPER / "Extras" / ("monkeyN/nat_grid" if animal == "N" else "MonkeyF/back_grid")
    images = np.array([np.asarray(Image.open(root / f"{q:03}.bmp").convert("RGB"))
                       for q in range(1, 67)])
    rgb = images.astype(np.uint32)
    colors = (rgb[..., 0] << 16) | (rgb[..., 1] << 8) | rgb[..., 2]
    del rgb, images
    median = np.median(colors, axis=0).astype(np.uint32)
    good = np.sum(colors == median, axis=0) >= 36
    _, log = [pair for pair in load_logs(animal, "back_grid4") if len(pair[1].get("ALLMAT", []))==66][0]
    conditions, logs = log["ALLMAT"], log["ALLCOORDS"]
    for r in range(0, 66, 2):
        desc = conditions[r:r+2]
        assert np.array_equal(desc[:, 3], [1, 2])
        assert (desc[:, [1, 2, 4, 5, 6, 7]] == desc[0, [1, 2, 4, 5, 6, 7]]).all()
        ids = desc[:, 0].astype(int)
        p, cue = desc[0, [4, 6]].astype(int)-1
        s, e, f = coords(logs[f"stim_{ids[0]}"], 1)
        np.testing.assert_allclose([s,e,f], coords(logs[f"stim_{ids[1]}"], 2), atol=1e-5)
        parts = [templates[p].pose(s, e, cue, m) for m in (False, True)]
        others = [templates[1-p].pose(s, f, cue2, m)
                  for cue2, m in itertools.product((0, 1), (False, True))]
        am = [polygon(t[0]) for t in parts]
        bm = [polygon(t[0]) for t in others]
        changed = colors[r] != colors[r+1]
        obs = (colors[r] != median) & good
        out = sorted([(iou((am[i] | bm[j]) & good, obs), iou(am[i] & bm[j], changed), i, j)
                      for i in range(2) for j in range(4)], reverse=True)
        best, overlap, a, b = out[0]
        answers = [None, None]
        answers[p] = (parts[a], am[a], a, cue)
        answers[1-p] = (others[b], bm[b], b % 2, b // 2)
        ends = (e, f) if p == 0 else (f, e)
        row = dict(monkey=animal, quartet=r//2+1, primary=p+1, primary_cue=cue+1,
                   iou=best, margin=best-out[1][0], unique_pose=int(best >= .94 and best-out[1][0] >= .01),
                   swap_overlap_iou=overlap, overlap_px=int((am[a] & bm[b]).sum()), cue_x=s.real, cue_y=s.imag)
        for obj, ((z, center, scale, axis, direction), mask, reflected, cue_idx) in enumerate(answers):
            name = ("crocodile", "monkey_image")[obj]
            row.update({name+"_"+k:v for k, v in
                        dict(x=center.real, y=center.imag, logscale=np.log(scale), axis=axis,
                             direction=direction, reflected=reflected, cue=cue_idx+1,
                             end_x=ends[obj].real, end_y=ends[obj].imag,
                             clipped=int((np.abs(z.real)>512).any() or (np.abs(z.imag)>384).any()),
                             overlap_fraction=row["overlap_px"]/np.count_nonzero(mask)).items()})
        yield row


if __name__ == "__main__":
    data = loadmat(PAPER / "Extras/monkeyN/_logs/temp_figs.mat", simplify_cells=True)["temp_figures"]
    templates = [Template(data[f"class{i}_complexity4"]) for i in (1, 2)]
    rows = []
    for animal in "NF":
        local = list(image_audit(animal, templates))
        rows.extend(local)
        for k in ("iou", "margin", "swap_overlap_iou"):
            print(animal, k, np.quantile([r[k] for r in local], [0, .5, 1]), flush=True)
        print(animal, "verified", sum(r["unique_pose"] for r in local), "/", len(local), flush=True)
    with Path(sys.argv[1]).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
