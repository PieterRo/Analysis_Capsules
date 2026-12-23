"""Decode the Comp_back100 background in IT on held-out trial repeats."""
import argparse
from copy import copy
import csv
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression

from fit_animal_orientation import META, load_compback, save_csv
from test_it_background_preference import CACHES


SUBJECT = {"N": "Nilson", "F": "Figaro"}
PENALTIES = (.003, .01, .03, .1, .3, 1.)
TIME = np.arange(-200, 500, 20) + 9.5


def load_trials(root, animal):
    with np.load(root / CACHES[animal]) as f:
        info, sites, windows = f["info"], f["sites"], f["mean"]
    with (root / "orientation_repeat_both" /
          f"{SUBJECT[animal]}_repeat_fold_assignments.csv").open(newline="") as stream:
        fold_rows = list(csv.DictReader(stream))
    folds = np.array([int(r["fold"])-1 for r in fold_rows])
    trials = np.array([int(r["trial"])-1 for r in fold_rows])
    stim = info[:, 0].astype(int) - 1
    _, _, _, pair, native, count = load_compback(animal)
    np.testing.assert_array_equal(sites, native)
    np.testing.assert_array_equal(stim, [int(r["stimulus"])-1 for r in fold_rows])
    raw_table = ("CompBack100/metadata/comp_back100_responses_3window_raw_N.mat"
                 if animal == "N" else
                 "FigaroCompBack100/metadata/figaro_comp_back100_responses_3window_raw.mat")
    with h5py.File(META / raw_table, "r") as f:
        g = f["OUT" if animal == "N" else "CACHE"]
        source = Path("".join(chr(c) for c in g["sourceTrialFile"][...].ravel()))
        np.testing.assert_array_equal(g["sampledTimeWindows"][...].T,
                                      [[-200, 0], [40, 240], [300, 499]])
    activity = np.empty((len(trials), len(TIME), len(sites)))
    with h5py.File(source, "r") as f:
        np.testing.assert_array_equal(f["tb"][...].ravel(), np.arange(-200, 500))
        meta = f["ALLMAT"][...].T
        np.testing.assert_array_equal(trials, np.flatnonzero(meta[:, 8] == 1))
        np.testing.assert_array_equal(info, meta[trials])
        wave = f["ALLMUA"]
        for i, t in enumerate(trials):
            signal = wave[:, t, sites[0]-1:sites[-1]]
            activity[i] = signal.reshape(len(TIME), 20, len(sites)).mean(axis=1)
            np.testing.assert_allclose(signal[240:441].mean(axis=0), windows[i, 1],
                                       rtol=1e-8, atol=1e-8)
            if (i+1) % 500 == 0:
                print(animal, "read", i+1, "trials", flush=True)
    np.testing.assert_allclose(activity[:, TIME >= 300].mean(axis=1), windows[:, 2],
                               rtol=1e-8, atol=1e-8)
    assert np.isfinite(activity).all()
    _, block = np.unique(info[:, [10, 9] if animal == "N" else [9]],
                         axis=0, return_inverse=True)
    layout, foreground, background = np.indices(pair.shape).reshape(3, -1)[:, np.argsort(pair.ravel())]
    np.testing.assert_array_equal(background[stim], info[:, 7]-1)
    np.testing.assert_array_equal(np.bincount(stim), count)
    group = (2*layout + foreground)[stim]
    return (windows[:, 1]-windows[:, 0], activity-windows[:, 0, None], background[stim],
            group, block, folds, sites, trials)


def weights(y, group, block, use):
    n = np.zeros((group.max()+1, block.max()+1, 2), dtype=int)
    np.add.at(n, (group[use], block[use], y[use]), 1)
    bal = n.min(axis=2)
    share = bal / np.maximum(bal.sum(axis=1, keepdims=True), 1)
    w = share[group, block] / np.maximum(n[group, block, y], 1)
    w[~use] = 0
    totals = np.zeros((group.max()+1, 2))
    np.add.at(totals, (group, y), w)
    np.testing.assert_allclose(totals[:, 0], totals[:, 1])
    return w


def centers(x, w, group):
    c = np.zeros((group.max()+1,*x.shape[1:]))
    b = w.reshape(-1, *([1]*(x.ndim-1)))
    np.add.at(c, group, x*b)
    n = np.bincount(group, weights=w, minlength=len(c))
    assert (n > 0).all(), "A training split lacks a matched layout/target"
    return c / n.reshape(-1, *([1]*(x.ndim-1)))


def train(early, y, group, block, use, cs, *, warm_start=False, sparse_fit=False):
    w = weights(y, group, block, use)
    cw = w.copy()
    # Sparse training splits may have both backgrounds but not in the same
    # block. For those cells only, center over blocks; never fit on those trials.
    missing = np.bincount(group, weights=w) == 0
    fallback = use & missing[group]
    n = np.bincount((2*group+y)[fallback], minlength=2*len(missing))
    cw[fallback] = 1/n[(2*group+y)[fallback]]
    np.testing.assert_array_equal((n.reshape(-1, 2)[missing] > 0).all(axis=1), True)
    c = centers(early, cw, group)
    x = early-c[group]
    scale = np.sqrt(np.average(x*x, axis=0, weights=w))
    assert (scale > 0).all()
    x /= scale
    weights_train = w * ((w > 0).sum()/w.sum())
    keep = w > 0
    xt = csr_matrix(x[keep]) if sparse_fit else x[keep]
    models = []
    model = None
    for penalty in cs:
        if model is None or not warm_start:
            model = LogisticRegression(solver="saga", penalty="elasticnet", l1_ratio=.25,
                                       C=penalty, max_iter=6000, tol=1e-5,
                                       random_state=405,warm_start=warm_start)
        else:
            model.set_params(C=penalty)
        model.fit(xt, y[keep], sample_weight=weights_train[keep])
        assert model.n_iter_.max() < model.max_iter, "Elastic net did not converge"
        snapshot = copy(model)
        snapshot.coef_ = model.coef_.copy()
        snapshot.intercept_ = model.intercept_.copy()
        models.append(snapshot)
    return models, c, scale, w, cw


def summarize(v, y, layout, w, rng):
    """Equal layout and target weights; bootstrap whole layouts."""
    n = layout.max()+1
    totals = np.zeros((n, 2, v.shape[1]))
    counts = np.zeros((n, 2))
    np.add.at(totals, (layout, y), w[:, None]*v)
    np.add.at(counts, (layout, y), w)
    np.testing.assert_allclose(counts, 2)
    means = totals/counts[:,:,None]
    draw = rng.integers(n, size=(5000,n))
    return means.mean(axis=0), means[draw].mean(axis=1)


def decode(root, animal, *, data=None, warm_start=False, sparse_fit=False, tag=None):
    early, activity, y, group, block, fold, sites, trials = (
        load_trials(root, animal) if data is None else data)
    time_score = np.full(activity.shape[:2], np.nan)
    early_score = np.full(len(early), np.nan)
    parameters, coef = [], []
    for k in range(5):
        test = fold == k
        validation = weights(y, group, block, ~test)
        loss = np.zeros(len(PENALTIES))
        for j in sorted(set(fold)-{k}):
            val = fold == j
            models,c,s,_,_ = train(early,y,group,block,~(test|val),PENALTIES,
                                   warm_start=warm_start,sparse_fit=sparse_fit)
            for i, model in enumerate(models):
                pred = model.decision_function((early[val]-c[group[val]])/s)
                loss[i] += np.sum(validation[val]*np.logaddexp(0, (1-2*y[val])*pred))
        penalty = PENALTIES[np.argmin(loss)]
        (model,),c,s,w,cw = train(early,y,group,block,~test,[penalty],sparse_fit=sparse_fit)
        early_score[test] = model.decision_function((early[test]-c[group[test]])/s)
        beta = model.coef_[0]/s
        intercept = model.intercept_.item()
        # Training-only centers remove the response shared by both backgrounds
        # in each time bin; spatial weights and intercept are fixed across bins.
        center_score = centers(activity @ beta, cw, group)
        time_score[test] = activity[test] @ beta - center_score[group[test]] + intercept
        parameters.append(dict(animal=animal,fold=k+1,C=penalty,
                               intercept=intercept,nonzero=np.count_nonzero(beta),
                               n_train=np.count_nonzero(w),n_test=test.sum()))
        coef.extend(dict(animal=animal,fold=k+1,site=int(site),beta=b,scale=sd)
                    for site,b,sd in zip(sites,beta,s))
        print(tag or animal, "fold", k+1, "C", penalty, "active sites",
              np.count_nonzero(beta), flush=True)
    assert np.isfinite(time_score).all() and np.isfinite(early_score).all()
    score = np.c_[early_score,time_score]
    w = weights(y,group,block,np.ones(len(y),dtype=bool))
    rng = np.random.default_rng(1284)
    m, boot = summarize(score,y,group//2,w,rng)
    good, good_boot = summarize(((score>0)==y[:,None]),y,group//2,w,rng)
    metrics = [("forest_score",m[0],boot[:,0]),("city_score",m[1],boot[:,1]),
               ("city_minus_forest",m[1]-m[0],boot[:,1]-boot[:,0]),
               ("balanced_accuracy",good.mean(axis=0),good_boot.mean(axis=1))]
    result = []
    for metric,vals,boots in metrics:
        lo,hi = np.quantile(boots,[.025,.975],axis=0)
        for t,val,sd,l,h in zip(["",*TIME],vals,boots.std(axis=0,ddof=1),lo,hi):
            result.append(dict(animal=animal,time_ms=t,metric=metric,value=val,
                               bootstrap_sd=sd,ci_low=l,ci_high=h,n_trials=len(y),
                               n_weighted_trials=np.count_nonzero(w),n_sites=len(sites)))
    print(tag or animal, "train-window balanced accuracy", good.mean(axis=0)[0],
          "matched test trials", np.count_nonzero(w), flush=True)
    predictions = [dict(animal=animal,trial=t+1,background=int(b)+1,layout=g//2+1,
                        target_code=g%2+1,block=bb+1,fold=f+1,weight=ww,early_logit=sc)
                   for t,b,g,bb,f,ww,sc in zip(trials,y,group,block,fold,w,early_score)]
    return result,parameters,coef,predictions


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache_root", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    outputs = [decode(args.cache_root, a) for a in "NF"]
    for i, suffix in enumerate(("timecourses", "models", "weights", "early_predictions")):
        save_csv(args.output/f"CompBack100_IT_city_forest_{suffix}.csv",
                 outputs[0][i]+outputs[1][i])
