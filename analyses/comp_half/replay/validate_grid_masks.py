"""Verify exported MATLAB masks against the logged stimuli and make a proof."""

import argparse
import csv
import json
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.io import loadmat
from scipy.ndimage import binary_erosion


def image(path):
    with Image.open(path) as src:
        assert src.mode == "RGB", path
        return np.asarray(src)


def check_monkey(server, dropbox, out, monkey, local_name, city):
    bmp = server / "_stims" / monkey / "back_grid_half_NEW"
    stem = "back_grid_half_NEW1"
    log_dir = server / monkey / "_logs"
    log_paths = sorted(log_dir.glob(f"ObjAtt_Shapes_{stem}_{monkey}_*_B*.mat"))
    assert log_paths
    first_log = loadmat(log_paths[0], simplify_cells=True,
                        variable_names=["ALLCOORDS", "ALLMAT"])
    c0 = first_log["ALLCOORDS"]
    for path in log_paths:
        c = loadmat(path, simplify_cells=True,
                    variable_names=["ALLCOORDS"])["ALLCOORDS"]
        assert c.keys() == c0.keys() and len(c) == 208, path
        for key in c:
            for landmark in ("s", "t_fig", "t_back"):
                np.testing.assert_array_equal(c[key][landmark], c0[key][landmark])
    meta = dropbox / "data" / local_name / stem / f"ObjAtt_{stem}_trial_metadata.mat"
    trials = loadmat(meta, variable_names=["ALLMAT"])["ALLMAT"].astype(int)
    np.testing.assert_array_equal(first_log["ALLMAT"][trials[:, 0] - 1], trials[:, :9])
    with (out / f"{monkey}_mask_qc.csv").open(newline="") as src:
        rows = list(csv.DictReader(src))
    stats = {
        "monkey": monkey, "same_geometry_in_session_logs": len(log_paths),
        "bitmaps": len(rows), "recorded_ids": len(set(trials[:, 0])),
        "masks_for_recorded_trials": len(trials), "paired_layouts": 0,
        "max_pixel_rgb_mismatch": 0, "total_pixel_rgb_mismatch": 0,
        "bitmaps_identical_rgb": 0, "appearance_change_outside_union": 0,
        "same_background_rgb_inside_union": 0, "intact_recorded_bitmaps": 0,
        "chimera_recorded_bitmaps": 0, "reflected_crocodile_bitmaps": 0,
    }
    examples = {}
    with h5py.File(out / f"{monkey}_grid_masks.mat") as data:
        a = data["monkeyMask"][:]
        b = data["crocodileMask"][:]
        assert a.shape == b.shape == (208, 1024, 768)
        used = data["usedInCorrectTrials"][:].ravel()
        np.testing.assert_array_equal(data["stimulusID"][:].ravel(), np.arange(1, 209))
        prev = None
        for i, row in enumerate(rows):
            sid = int(row["stimulus_id"])
            half = int(row["chimera"])
            fg = int(row["foreground_code"])
            n = int(row["n_correct_trials"])
            assert sid == i + 1 and n == np.count_nonzero(trials[:, 0] == sid)
            assert np.all(trials[trials[:, 0] == sid, 8] == half)
            assert np.all(trials[trials[:, 0] == sid, 3] == fg)
            assert bool(n) == bool(used[i])
            if n:
                stats["chimera_recorded_bitmaps" if half else "intact_recorded_bitmaps"] += 1
            ma, mb = (d[i].T.astype(bool) for d in (a, b))
            union = ma | mb
            overlap = ma & mb
            for k, expected in (("monkey_pixels", ma.sum()),
                                ("crocodile_pixels", mb.sum()),
                                ("overlap_pixels", overlap.sum()),
                                ("union_pixels", union.sum())):
                assert int(row[k]) == expected
            outside = int(row["changed_pixels_outside_union"])
            same_bg = int(row["mask_pixels_equal_to_background"])
            assert union.sum() - same_bg + outside == int(row["bitmap_changed_pixels"])
            stats["appearance_change_outside_union"] += outside
            stats["same_background_rgb_inside_union"] += same_bg
            wrong = int(row["rgb_mismatch_pixels"])
            stats["max_pixel_rgb_mismatch"] = max(stats["max_pixel_rgb_mismatch"], wrong)
            stats["total_pixel_rgb_mismatch"] += wrong
            stats["bitmaps_identical_rgb"] += int(wrong == 0)
            stats["reflected_crocodile_bitmaps"] += int(row["crocodile_reflected"])
            if fg == 1:
                assert prev is None
                prev = (row["grid_position"], half, ma, mb)
            else:
                assert prev[:2] == (row["grid_position"], half)
                assert np.array_equal(prev[2], ma)
                assert np.array_equal(prev[3], mb)
                stats["paired_layouts"] += 1
                prev = None
            if n and fg == 2:
                yy, xx = np.where(union)
                score = min(xx.min(), yy.min(), 1023 - xx.max(), 767 - yy.max())
                if half not in examples or score > examples[half][0]:
                    examples[half] = (score, sid, ma, mb)
        assert prev is None
    verified_examples = {}
    for half, (score, sid, ma, mb) in examples.items():
        actual = image(bmp / f"{sid:03d}.bmp")
        reverse = image(bmp / f"{sid-1:03d}.bmp")
        changed = np.any(actual != city, axis=2)
        assert not np.any(changed & ~(ma | mb))
        assert not np.any(np.any(actual != reverse, axis=2) & ~(ma & mb))
        verified_examples[half] = (score, sid, actual, ma, mb)
    stats["sample_bitmap_pairs_rechecked_from_disk"] = len(verified_examples)
    return stats, verified_examples


def draw(examples, path):
    fig, axs = plt.subplots(2, 4, figsize=(13.2, 5.1))
    for i, monkey in enumerate(("Nilson", "Figaro")):
        for half, label in enumerate(("Intact", "Chimera")):
            _, sid, rgb, ma, mb = examples[i][half]
            composite = rgb.copy()
            for mask, color in ((ma, (255, 195, 43)), (mb, (66, 227, 255))):
                composite[mask & ~binary_erosion(mask, iterations=3)] = color
            for j, pixels in enumerate((rgb, composite)):
                ax = axs[i, half * 2 + j]
                ax.imshow(pixels)
                ax.axis("off")
                if i == 0:
                    ax.set_title(f"{label} | {'Masks' if j else 'Recorded'}", fontsize=12)
                if j == 0:
                    ax.text(0.02, 0.96, f"{monkey} · {sid:03d}", transform=ax.transAxes,
                            color="white", fontsize=11, va="top",
                            bbox=dict(facecolor="#16191d", edgecolor="none", pad=4))
    fig.text(0.41, 0.025, "Monkey", ha="right", color="#895700", fontsize=12)
    fig.text(0.59, 0.025, "Crocodile", ha="left", color="#00728b", fontsize=12)
    fig.subplots_adjust(left=.01, right=.99, top=.92, bottom=.08, wspace=.04, hspace=.06)
    fig.savefig(path, dpi=185, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("server", type=Path)
    parser.add_argument("dropbox", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    city = image(args.server / "_stims" / "_old" / "Animals" / "city.png")
    results = [check_monkey(args.server, args.dropbox, args.out, monkey, local, city)
               for monkey, local in (("monkeyN", "Mr Nilson"), ("monkeyF", "Figaro"))]
    stats = [r[0] for r in results]
    with (args.out / "grid_mask_validation.json").open("w") as out:
        json.dump(stats, out, indent=2)
    draw([r[1] for r in results], args.out / "Grid_mask_bitmap_check.png")
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
