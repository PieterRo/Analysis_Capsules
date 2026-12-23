"""Fit grouped held-out IT orientation models to matched intact layouts."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
from audit_animal_pose import PAPER, load_logs


OBJECTS = ("crocodile", "monkey_image")
N_BOOT = 6000
META = PAPER / "Analysis"


def load_compback(animal):
    n = animal == "N"
    resp = META / ("CompBack100" if n else "FigaroCompBack100") / "metadata" / (
        "comp_back100_responses_3window_raw_N.mat" if n else
        "figaro_comp_back100_responses_3window_raw.mat")
    _, log = load_logs(animal, "comp_back100")[0]
    d = log["ALLMAT"]
    native = np.arange(768, 1024) if n else np.arange(512, 832)
    with h5py.File(resp, "r") as f:
        g = f["OUT" if n else "CACHE"]
        raw = Path("".join(chr(c) for c in g["sourceTrialFile"][...].ravel()))
        assert g["onlyCorrect"][...].item() == 1
        windows = g["sampledTimeWindows"][...].T
        assert np.array_equal(windows[-1], [300, 499])
        m = g["meanAct"][...][:, :, native]
        ms = g["meanSqAct"][...][:, :, native]
        counts = g["nObservations"][...][:, :, native].astype(float)
    with h5py.File(raw, "r") as f:
        info = f["ALLMAT"][...].T
    trial_stim = info[:, 0].astype(int) - 1
    np.testing.assert_allclose(info[:, :8], d[trial_stim, :8], atol=1e-8)
    total = np.bincount(trial_stim[info[:, 8] == 1], minlength=len(d))
    assert m.shape == (3, len(d), len(native)) and (counts <= total[None, :, None]).all()
    front = d[:, 4].copy()
    front[d[:, 3] == 1] = 3-front[d[:, 3] == 1]
    pair = np.array([[np.flatnonzero((np.arange(len(front))//4 == q) & (front == c))
                      for c in (1, 2)] for q in range(len(d)//4)])
    assert (d[pair, 7] == [1, 2]).all(), "Unbalanced forest/city stimulus rows"
    assert (total > 0).all()
    return m, ms, counts, pair, native+1, total


def site_gate(m, ms, counts, stim, cutoff):
    ix = stim.reshape(len(stim), -1)
    cw, cm, cs = counts[0, ix], m[0, ix], ms[0, ix]
    nn = cw.sum(axis=(0, 1))
    mean = np.nansum(cw * cm, axis=(0, 1)) / nn
    mean_sq = np.nansum(cw * cs, axis=(0, 1)) / nn
    with np.errstate(divide="ignore", invalid="ignore"):
        sd = np.sqrt(np.maximum(mean_sq - mean**2, 0) * nn / (nn-1))
        w = counts[1:, ix]
        contrast = (np.nansum(w*m[1:, ix], axis=2) / w.sum(axis=2) - mean) / sd
        peak = np.max(np.where(np.isfinite(contrast), contrast, -np.inf), axis=(0, 1))
    return np.isfinite(sd) & (sd > 0) & (peak > cutoff), sd


def design(rows):
    values = lambda k: np.array([float(r[k]) for r in rows])
    groups = {}
    x = []

    def add(key, *columns):
        groups[key] = list(range(len(x), len(x)+len(columns)))
        x.extend(columns)

    # Which anatomical cue was at the junction is already captured per object.
    add("common", values("primary")==1, values("cue_x"), values("cue_y"),
        np.log1p(values("overlap_px")))
    for obj in OBJECTS:
        add(obj+"_controls", *(values(obj+"_"+k) for k in ("x", "y", "logscale", "overlap_fraction")),
            values(obj+"_cue")==1)
        theta, phi = values(obj+"_axis"), values(obj+"_direction")
        add(obj+"_axial", np.cos(2*theta), np.sin(2*theta))
        add(obj+"_direction", np.cos(phi), np.sin(phi))
        add(obj+"_reflection", values(obj+"_reflected"))
    keys = np.column_stack([values(k) for k in ("cue_x", "cue_y",
        "crocodile_end_x", "crocodile_end_y", "monkey_image_end_x", "monkey_image_end_y")])
    return np.column_stack(x).astype(float), groups, np.unique(np.round(keys, 5), axis=0, return_inverse=True)[1]


def make_folds(placement, seed):
    n = len(np.unique(placement))
    levels = np.random.default_rng(seed).permutation(n)
    label = np.empty(n, dtype=int)
    for k, ids in enumerate(np.array_split(levels, 5)):
        label[ids] = k
    fold = label[placement]
    assert all(not np.intersect1d(placement[fold==k], placement[fold!=k]).size for k in range(5))
    return fold


def fit_predict(x, y, train, test, alpha):
    xm = x[train].mean(axis=0)
    sd = x[train].std(axis=0)
    keep = sd > 1e-8
    xx = (x[:, keep] - xm[keep]) / sd[keep]
    mean = y[train].mean(axis=0)
    xt = xx[train]
    weights = np.linalg.solve(xt.T@xt + alpha*np.eye(xt.shape[1]), xt.T@(y[train]-mean))
    return xx[test] @ weights + mean


def candidates(x, groups, fold):
    base = groups["common"] + sum((groups[o+"_controls"] for o in OBJECTS), [])
    usable_r = [o for o in OBJECTS if min(np.bincount(x[:, groups[o+"_reflection"][0]].astype(int),
                                                       minlength=2)) >= 8 and
                all(len(np.unique(x[fold!=f, groups[o+"_reflection"][0]])) == 2 for f in range(5))]
    ax = sum((groups[o+"_axial"] for o in OBJECTS), [])
    direction = sum((groups[o+"_direction"] for o in OBJECTS), [])
    reflection = sum((groups[o+"_reflection"] for o in usable_r), [])
    terms = {}
    for obj in OBJECTS:
        for key, combined in (("axial", base+ax), ("direction", base+ax+direction),
                              ("reflection", base+ax+direction+reflection)):
            if key == "reflection" and obj not in usable_r:
                continue
            omitted = groups[obj+"_"+key]
            terms[obj, key] = [c for c in combined if c not in omitted], combined
    return terms


def fit_cv(x, y, groups, fold, gates, mult, orthogonal=False):
    # y axes: quartet, foreground identity, native IT site.
    cases = candidates(x, groups, fold)
    errors = {key: np.full(y.shape, np.nan) for key in cases}
    null = np.full(y.shape, np.nan)
    for k, (site_mask, noise) in enumerate(gates):
        train, test = fold != k, fold == k
        alpha = .10*train.sum()*mult
        for c in range(2):
            yr = y[:, c][:, site_mask]
            observed = yr[test]
            null[np.ix_(test, [c], site_mask)] = (
                ((observed-yr[train].mean(axis=0))/noise[site_mask])**2)[:, None]
            predicted = {}
            for key, (r, f) in cases.items():
                for cols in (tuple(r), tuple(f)):
                    if orthogonal and cols == tuple(f):
                        continue
                    if cols not in predicted:
                        predicted[cols] = fit_predict(x[:, cols], yr, train, test, alpha)
                if orthogonal:
                    nuisance = np.c_[np.ones(len(x)),x[:, r]]
                    own = x[:, [col for col in f if col not in r]]
                    res = own - nuisance @ np.linalg.lstsq(nuisance[train], own[train], rcond=1e-10)[0]
                    full = fit_predict(np.c_[x[:, r],res],yr,train,test,alpha)
                else:
                    full = predicted[tuple(f)]
                diff = ((observed-predicted[tuple(r)])**2 - (observed-full)**2)
                errors[key][np.ix_(test, [c], site_mask)] = (diff/noise[site_mask]**2)[:, None]
    return errors, null


def bootstrap_tables(errors, null, placement, rng):
    # Resample complete placements and sites, preserving both foreground states.
    avg_sites = np.isfinite(null).any(axis=(0, 1))
    den = np.nan_to_num(null[:, :, avg_sites])
    qn, sn = len(np.unique(placement)), avg_sites.sum()
    q = rng.multinomial(qn, np.full(qn, 1/qn), N_BOOT)[:, placement]
    s = rng.multinomial(sn, np.full(sn, 1/sn), N_BOOT)

    def eval_draws(a, axis):
        return (q @ a[:, axis] * s).sum(axis=1)

    n0 = np.array([eval_draws(den, k) for k in range(2)])
    for (obj, term), value in errors.items():
        k = OBJECTS.index(obj)
        val = np.nan_to_num(value[:, :, avg_sites])
        main = val.sum(axis=(0, 2)) / den.sum(axis=(0, 2))
        draws = np.array([eval_draws(val, j)/n0[j] for j in range(2)])
        for label, obs, boot in [("attended", main[k], draws[k]),
                                 ("unattended", main[1-k], draws[1-k]),
                                 ("attended-minus-unattended", main[k]-main[1-k], draws[k]-draws[1-k])]:
            assert np.isfinite(boot).all()
            lo, hi = np.quantile(boot, [.025, .975])
            p = min(1., 2 * (1 + min(np.sum(boot <= 0), np.sum(boot >= 0))) / (len(boot)+1))
            yield dict(object=obj, term=term, role=label, delta_R2=obs, low=lo, high=hi,
                       p_bootstrap=p, n_sites=sn)


def save_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("geometry", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    geom = list(csv.DictReader(args.geometry.open(newline="")))
    rows, audit, sensitivities, no_mirrors, unique_sensitivity = [], [], [], [], []
    rng = np.random.default_rng(907)
    for animal in "NF":
        g = [r for r in geom if r["monkey"] == animal and int(r["unique_pose"])]
        x, blocks, placement = design(g)
        fold = make_folds(placement, 5123)
        m, ms, counts, pair, sites, trial_count = load_compback(animal)
        nq = len(pair)
        keep = np.array([int(r["quartet"])-1 for r in g])
        pair = pair[keep]
        cutoff = .7 if animal == "N" else .5
        gates = [site_gate(m, ms, counts, pair[fold!=k], cutoff) for k in range(5)]
        assert all(gate[0].any() for gate in gates)
        # Identical weighting of the two backgrounds for each layout/foreground.
        y = m[-1, pair].mean(axis=2)
        bad = ~np.isfinite(y).all(axis=(0, 1))
        gates = [(mask & ~bad, sd) for mask, sd in gates]
        for split, (mask, _) in enumerate(gates, 1):
            print(animal, f"fold {split}", mask.sum(), "IT sites", flush=True)
        errors, null = fit_cv(x, y, blocks, fold, gates, 1)
        for r in bootstrap_tables(errors, null, placement, rng):
            rows.append(dict(animal=animal, n_quartets=len(g), **r))
        clean, clean_null = fit_cv(x, y, blocks, fold, gates, 1, orthogonal=True)
        for r in bootstrap_tables(clean, clean_null, placement, np.random.default_rng(289)):
            unique_sensitivity.append(dict(animal=animal, n_quartets=len(g), **r))
        for mult in (.5, 1, 2):
            err, den = (errors, null) if mult == 1 else fit_cv(x, y, blocks, fold, gates, mult)
            for (obj, term), val in err.items():
                z = np.nansum(val, axis=(0, 2)) / np.nansum(den, axis=(0, 2))
                k = OBJECTS.index(obj)
                sensitivities.append(dict(animal=animal, object=obj, term=term, penalty_multiplier=mult,
                                          attended=z[k], unattended=z[1-k], difference=z[k]-z[1-k]))
        intact = np.array([not any(int(row[o+"_reflected"]) for o in OBJECTS) for row in g])
        inv_gates = [site_gate(m, ms, counts, pair[(fold!=k) & intact], cutoff) for k in range(5)]
        inv_gates = [(mask & ~bad, sd) for mask, sd in inv_gates]
        inv_err, inv_null = fit_cv(x[intact], y[intact], blocks, fold[intact], inv_gates, 1)
        err_rng = np.random.default_rng(413)
        _, inv_place = np.unique(placement[intact], return_inverse=True)
        for r in bootstrap_tables(inv_err, inv_null, inv_place, err_rng):
            no_mirrors.append(dict(animal=animal, n_quartets=intact.sum(), **r))
        for (obj, term), (r, f) in candidates(x, blocks, fold).items():
            rs = np.column_stack((np.ones(len(x)), (x[:, f]-x[:, f].mean(axis=0))/
                                  np.maximum(x[:, f].std(axis=0), 1e-9)))
            rank = np.linalg.matrix_rank(rs)
            b0 = np.column_stack((np.ones(len(x)), x[:, r]))
            own = x[:, blocks[obj+"_"+term]]
            resid = own - b0@np.linalg.lstsq(b0, own, rcond=None)[0]
            fraction = np.sum(resid**2)/np.sum((own-own.mean(axis=0))**2)
            audit.append(dict(animal=animal, object=obj, term=term, full_rank=rank, columns=len(f)+1,
                              fraction_predictor_variance_unique=fraction, n_quartets=len(g),
                              n_placement=len(np.unique(placement)), available_layouts=nq,
                              n_trials=int(trial_count[pair].sum())))
        np.savez_compressed(args.output / f"{animal}_heldout_fit_inputs.npz",
                            features=x, placement=placement, fold=fold, sites=sites,
                            site_gates=np.stack([m for m, _ in gates]), pair=pair, y=y,
                            site_noise=np.stack([s for _, s in gates]), null_loss=null)
    order = np.argsort([r["p_bootstrap"] for r in rows])
    adjusted = np.maximum.accumulate([(len(order)-k)*rows[i]["p_bootstrap"] for k, i in enumerate(order)])
    for i, adj in zip(order, adjusted):
        rows[i]["p_holm"] = min(1., adj)
    for k, data in [("orientation_heldout.csv", rows), ("model_audit.csv", audit),
                    ("ridge_sensitivity.csv", sensitivities), ("no_mirrors_sensitivity.csv", no_mirrors),
                    ("orthogonalized_predictor_sensitivity.csv", unique_sensitivity)]:
        save_csv(args.output / k, data)


if __name__ == "__main__":
    main()
