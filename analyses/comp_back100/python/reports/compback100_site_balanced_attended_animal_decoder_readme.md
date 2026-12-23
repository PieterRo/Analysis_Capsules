# Comp_back100: per-site RF-role balancing for attended-animal decoding

Only exclusive RF-center assignments (center inside one animal silhouette
and outside the other) enter. No overlap, background-only, or extrapolated
grid assignments are used. The existing CompBack100 geometry, THINGS centers,
site QC, correct trials, and verified 300-499 ms response cache are reused.

Features are simultaneous V1 or V4 responses, with a binary geometry-only
mask. No pseudo-trials, RF-role predictor, sign flips, alternate role-specific
models, or nuisance projection are used. For each eligible site, randomly
retain equally many quartets with each RF role, preserving as many quartets
as possible per site. The same geometry mask is applied in training and
testing within a fold. A masked feature is zero after centering. Each
quartet's four background-by-attended-animal cells receive equal total
weight in training and evaluation. Thus each retained site's four
RF-role-by-attended-animal cells have identical effective weights within
each background and split. The weighted dot product between attended identity
(A) and local spatial attention (A times RF role) is zero at each site.
A fixed mean spatial gain at a site therefore cannot by itself yield a mean
attended-animal contrast in that site's feature. This does not remove all
layout-dependent spatial modulation or covariance structure.

Five outer folds hold out trials within exact stimuli, distributed across
recording blocks. Three inner repeat folds select regularization on the
existing C grid by a one-standard-error rule (elastic-net L1 ratio 0.25).
Visual site screening, centering, scaling and decoder coefficients use
training data only. Sites must have at least two eligible quartets for each
RF role. All 80 Nilson and 30 Figaro quartets have enough correct repeats
in every stimulus cell. The experiment assesses new repeats of known
stimuli, not generalization to novel layouts.

Accuracy is the equally weighted mean of class/background accuracies
within each quartet. RF-specific AUCs use contributions from the same
model within each fold, background and quartet, on quartets with retained
features from both RF roles. Their AUC and accuracy are different metrics
and the AUC is based on a smaller subset, especially for Figaro. Intervals
are 95% across 5,000 placement-bootstrap resamples, conditional on the fitted
readouts. A layout-constant prediction gives exactly 50% accuracy and
0.5 AUC by the same evaluation code.

Foreground and attended identity covary in this stimulus set. Above-chance
decoding after balancing is not proof of a purely attentional signal.
back_grid4 was not included: bitmap-matched subsets exist, but the prior grid
RF pipeline estimates the Figaro alignment from anchors and transfers V4
RFs through a fitted calibration. That does not meet the no-extrapolation
criterion for this comparison.

Run `decode_site_balanced_identity.py CACHE_ROOT QC_CSV OUTPUT_DIR` then
`render_site_balanced_identity.py OUTPUT_DIR --font-file FONT_FILE`.
