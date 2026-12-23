"""Exploratory held-out check of fixed CompHalf RF centers in grid recordings."""
import argparse
import csv
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.ndimage import uniform_filter


AREAS = ("V1", "V4", "IT")
OFFSETS = np.array([(0, 0)] + [(x, y) for y in (-80, -40, 0, 40, 80)
                    for x in (-80, -40, 0, 40, 80) if x or y])


def centers(paper, monkey):
    p = paper / "Analysis" / "data_mat" / f"THINGS_RF1s_{monkey}.mat"
    r = loadmat(p, variable_names=["all_centrex", "all_centrey"])
    return np.column_stack([r[f"all_centre{k}"].ravel() for k in ("x", "y")])


def mask_features(maskdir, monkey, screen_xy):
    # Channel centers were used as centered, y-up display pixels in CompHalf.
    # The last candidate checks the separately specified THINGS degree conversion.
    scale = 25.62164193 / {"N": 28.9, "F": 26.9}[monkey]
    candidates = np.concatenate((screen_xy[None] + OFFSETS[:, None], screen_xy[None] * scale))
    pixel = candidates * [1, -1] + [512, 384]
    good = np.isfinite(pixel).all(axis=2)
    good &= ((pixel >= [17, 17]) & (pixel <= [1008, 752])).all(axis=2)
    safe = np.where(good[..., None], pixel, 1)
    ix, iy = (np.rint(safe).astype(int) - 1).transpose(2, 0, 1)
    out = np.empty((len(candidates), 104, len(screen_xy), 2), dtype=np.float32)
    path = maskdir / f"monkey{monkey}_grid_masks.mat"
    with h5py.File(path) as f:
        assert np.array_equal(f["stimulusID"][:].ravel(), np.arange(1, 209))
        target = f["targetIsMonkey"][:].ravel().astype(bool)
        assert not target[::2].any() and target[1::2].all()
        for col, key in enumerate(("monkeyMask", "crocodileMask")):
            masks = f[key][:][::2]
            for i, mask in enumerate(masks):
                patch = uniform_filter(mask.T.astype(np.float32), size=31, mode="constant")
                out[:, i, :, col] = patch[iy, ix]
    qc = pd.read_csv(maskdir / f"monkey{monkey}_mask_qc.csv")
    assert len(qc) == 208
    pair_rows = qc.iloc[::2]
    assert np.array_equal(pair_rows.grid_position, qc.grid_position.to_numpy()[1::2])
    assert np.array_equal(pair_rows.chimera, qc.chimera.to_numpy()[1::2])
    return out, good, pair_rows.grid_position.to_numpy(), pair_rows.chimera.to_numpy()


def build_response(cache, positions, types, min_per_role):
    with np.load(cache) as f:
        w, trials, snr = f["averages"], f["trial_info"], f["snr"]
    pairs = (trials[:, 0] - 1) // 2
    assert np.array_equal(positions[pairs], trials[:, 7])
    assert np.array_equal(types[pairs], trials[:, 8])
    assert np.array_equal((trials[:, 0] - 1) % 2 + 1, trials[:, 3])
    rec = []
    for day_i, day in enumerate(np.unique(trials[:, 10])):
        on_day = trials[:, 10] == day
        scale = np.std(w[0, on_day, :], axis=0, ddof=1)
        ok = np.isfinite(scale) & (scale > 0) & np.isfinite(snr[day_i]) & (snr[day_i] > 0)
        d = np.divide(w[1:, on_day] - w[0, on_day], scale,
                      out=np.full_like(w[1:, on_day], np.nan), where=ok)
        selected = trials[on_day]
        for p in np.unique(pairs[on_day]):
            use = [((pairs[on_day] == p) & (selected[:, 3] == role)) for role in (1, 2)]
            counts = [int(u.sum()) for u in use]
            if min(counts) >= min_per_role:
                # Both paint/target roles get equal weight within a day-layout.
                value = (d[:, use[0]].mean(axis=1) + d[:, use[1]].mean(axis=1)) / 2
                rec.append((p, 2*day_i+types[p], counts, value))
    pair, g, n, y = zip(*rec)
    return np.array(pair), np.array(g), np.array(n), np.array(y)


def score(features, y, groups, folds):
    # feat: [candidate,row,site,predictor], y: [row,site].
    # One nuisance intercept per recording day x stimulus type, learned only on training rows.
    c, r, s, p = features.shape
    nse = np.zeros(s)
    sse = np.zeros((c, s))
    used = np.zeros(s, dtype=int)
    finite = np.isfinite(y)
    z = np.where(finite, y, 0.0)
    for fold in np.unique(folds):
        test = folds == fold
        train = ~test
        xx = np.zeros_like(features)
        yy = np.zeros_like(y)
        valid = np.zeros_like(finite)
        for g in np.unique(groups):
            use = groups == g
            train_rows = np.flatnonzero(use & train)
            count = finite[train_rows].sum(axis=0)
            if len(train_rows) == 0:
                continue
            denom = np.maximum(count, 1)
            mean_y = z[train_rows].sum(axis=0) / denom
            mean_x = np.einsum("crsp,rs->csp", features[:, train_rows], finite[train_rows],
                               optimize=True) / denom[:, None]
            xx[:, use] = features[:, use] - mean_x[:, None]
            yy[use] = z[use] - mean_y
            valid[use] = finite[use] & (count >= 5)
        good_train = valid & train[:, None]
        good_test = valid & test[:, None]
        train_x = xx * good_train[None, :, :, None]
        scale = np.maximum(np.sqrt((train_x ** 2).sum(axis=1) /
                                   np.maximum(good_train.sum(axis=0)[None, :, None], 1)), 0.03)
        tx = train_x / scale[:, None]
        cov = np.einsum("crsp,crsq->cspq", tx, tx, optimize=True) + 2.0*np.eye(p)
        rhs = np.einsum("crsp,rs->csp", tx, yy * good_train, optimize=True)
        coef = np.linalg.solve(cov, rhs[..., None])[..., 0] / scale
        pred = np.einsum("crsp,csp->crs", xx[:, test], coef, optimize=True)
        error = (yy[test][None] - pred) * good_test[test][None]
        sse += (error ** 2).sum(axis=1)
        nse += ((yy[test] * good_test[test]) ** 2).sum(axis=0)
        used += good_test.sum(axis=0)
    r2 = np.divide(sse, nse[None], out=np.full_like(sse, np.nan), where=nse[None] > 0)
    return 1 - r2, used


def analyze(paper, maskdir, work, monkey, min_per_role, exclusions):
    xy = centers(paper, monkey)
    f, onscreen, pos, typ = mask_features(maskdir, monkey, xy)
    pair, group, counts, y = build_response(work / f"grid_early_windows_{monkey}.npz",
                                             pos, typ, min_per_role)
    available = np.unique(pair)
    pix = f[:, available].sum(axis=-1)
    covered = (pix >= 0.15).sum(axis=1)
    uncovered = (pix <= 0.05).sum(axis=1)
    eligible = onscreen & (covered >= 8) & (uncovered >= 8)
    excluded = np.isin(np.arange(1, 1025),
                       exclusions.loc[exclusions.Monkey == monkey, "SiteGlobal"])
    eligible[:, excluded] = False
    rng = np.random.default_rng(20251211)
    order = rng.permutation(np.unique(pos[pair]))
    pos_fold = {v: i % 5 for i, v in enumerate(order)}
    fold = np.array([pos_fold[p] for p in pos[pair]])
    assembled = f[:, pair]
    r = []
    for win in range(y.shape[1]):
        # Slice sites so the held-out fit's temporary arrays remain small.
        vals, nheld = [], []
        for low in range(0, xy.shape[0], 64):
            j = slice(low, low+64)
            v, h = score(assembled[:, :, j].astype(np.float64), y[:, win, j], group, fold)
            vals.append(v)
            nheld.append(h)
        v = np.concatenate(vals, axis=1)
        h = np.concatenate(nheld)
        v[~eligible | (h[None] < 30)] = np.nan
        r.append(v)
    r1, r2 = r
    regions = np.repeat(["V1", "V4", "IT"] if monkey == "N" else ["V1", "IT", "V4"],
                        [512, 256, 256] if monkey == "N" else [512, 320, 192])
    out = pd.DataFrame({
        "monkey": monkey, "area": regions, "site": np.arange(1, 1025),
        "array": np.arange(1024)//64 + 1, "x_comp_half": xy[:, 0], "y_comp_half": xy[:, 1],
        "globally_excluded": excluded, "center_in_patch_bounds": onscreen[0],
        "n_layouts_covered": covered[0],
        "n_layouts_uncovered": uncovered[0], "n_layout_day_heldout": h,
        "fixed_R2_40_120": r1[0], "fixed_R2_60_150": r2[0],
        "degree_scaled_fixed_R2_40_120": r1[-1], "degree_scaled_fixed_R2_60_150": r2[-1],
    })
    for key, matrix in zip(("40_120", "60_150"), r):
        controls = matrix[1:-1]
        n = np.isfinite(controls).sum(axis=0)
        median = pd.DataFrame(controls).median().to_numpy()
        median[n < 4] = np.nan
        out[f"n_shift_controls_{key}"] = n
        out[f"shift_median_R2_{key}"] = median
        out[f"fixed_excess_R2_{key}"] = matrix[0] - median
        for i, (x, yoff) in enumerate(OFFSETS[1:]):
            out[f"shift_{x:+d}_{yoff:+d}_R2_{key}"] = matrix[i+1]
    coverage = dict(monkey=monkey, min_trials_per_role=min_per_role,
                    n_pairs=len(available), n_grid_positions=len(order),
                    n_day_layouts=len(pair), n_trials_weighted=int(counts.sum()))
    print(coverage, flush=True)
    return out, coverage


def summary(table):
    rng = np.random.default_rng(4874)
    result = []
    for (m, area), d in table.groupby(["monkey", "area"]):
        for w in ("40_120", "60_150"):
            fixed = d[f"fixed_R2_{w}"].dropna()
            delta_name = f"fixed_excess_R2_{w}"
            delta = d.dropna(subset=[delta_name])
            arrays = [v[delta_name].to_numpy() for _, v in delta.groupby("array")]
            if len(arrays) >= 3:
                boot = [np.median(np.concatenate([arrays[k] for k in draw]))
                        for draw in rng.integers(len(arrays), size=(3000, len(arrays)))]
                lo, hi = np.percentile(boot, [2.5, 97.5])
            else:
                lo = hi = np.nan
            result.append(dict(monkey=m, area=area, ms=w,
                n_sites=len(d), n_globally_excluded=int(d.globally_excluded.sum()),
                n_in_bounds=int(d.center_in_patch_bounds.sum()),
                n_testable=len(fixed), n_with_shift_control=len(delta),
                n_arrays_with_shift=len(arrays), median_fixed_r2=fixed.median(),
                n_positive_fixed=int((fixed > 0).sum()),
                median_excess_r2=delta[delta_name].median(),
                n_above_shift=int((delta[delta_name] > 0).sum()),
                cluster_ci_025=lo, cluster_ci_975=hi,
                median_fixed_r2_degree_scaled=d[f"degree_scaled_fixed_R2_{w}"].median()))
    return pd.DataFrame(result)


def figure(table, out):
    fig, axs = plt.subplots(2, 3, figsize=(10, 6), sharex=True, sharey=True)
    lim = {}
    for axis, key in (("x", "shift_median_R2_40_120"), ("y", "fixed_R2_40_120")):
        v = table[key].dropna()
        lim[axis] = (min(-.05, v.min()) - .025, max(.05, v.max()) + .025)
    for i, m in enumerate("NF"):
        for j, a in enumerate(AREAS):
            ax = axs[i, j]
            d = table.loc[(table.monkey==m) & (table.area==a)]
            n = d.fixed_excess_R2_40_120.notna().sum()
            ax.axline((0, 0), slope=1, lw=0.8, color="#89939b", zorder=0)
            ax.scatter(d.shift_median_R2_40_120,
                       d.fixed_R2_40_120, s=11, alpha=.55, color="#11677b",
                       linewidths=0)
            ax.set(xlim=lim["x"], ylim=lim["y"], title=f"{'Nilson' if i==0 else 'Figaro'} | {a} | n={n}")
            ax.spines[["top", "right"]].set_visible(False)
    fig.supxlabel("Held-out R² at shifted locations (site median)")
    fig.supylabel("Held-out R² at the fixed CompHalf RF center")
    fig.suptitle("Grid RF check | early response, 40–120 ms")
    fig.subplots_adjust(left=.10, bottom=.11, right=.985, top=.88, wspace=.20, hspace=.30)
    fig.savefig(out / "Grid_early_RF_check.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("paper", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--min-per-role", type=int, default=2)
    p.add_argument("--exclusions", type=Path, required=True)
    a = p.parse_args()
    d = a.paper / "Figures" / "Codex" / "Grid animal mask verification"
    exclusions = pd.read_csv(a.exclusions)
    runs = [analyze(a.paper, d, a.work, m, a.min_per_role, exclusions) for m in "NF"]
    sites = pd.concat([r[0] for r in runs], ignore_index=True)
    sites.to_csv(a.out / "grid_early_rf_sites.csv", index=False)
    stats = summary(sites)
    stats.to_csv(a.out / "grid_early_rf_summary.csv", index=False)
    pd.DataFrame([r[1] for r in runs]).to_csv(a.out / "grid_early_rf_coverage.csv", index=False)
    figure(sites, a.out)
    print(stats.to_string(index=False), flush=True)
