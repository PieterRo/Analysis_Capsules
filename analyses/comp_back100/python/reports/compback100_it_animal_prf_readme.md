# CompBack100 IT population RF analysis

Adapted from Supplementary Fig. 3a. Each model starts with one shared
circular Gaussian pRF per IT site, with widths 15, 22, 32, 47, 69, 101,
149, 219, 322 or 475 screen pixels. Candidate centers are sampled at
half a sigma with 5% padding around the observed animal footprints.
The library has 26,530 fields in Nilson and 26,087 in Figaro. No natural
image RF position or animal RF inclusion was imposed.

Visible masks use the logged poses and reflection states validated
against the recorded forest/city bitmap pairs. Overlapping pixels go
only to the foreground (target) animal, not the rear (distractor).
The union overlap with the bitmap-derived silhouettes was at least
0.950 in Nilson and 0.946 in Figaro. Integrate the unit-normalized
Gaussian by 4-by-4 block midpoint quadrature, using only visible animal
pixels and no background pixels. The S3a variant divides the Gaussian
mass by the visible mask area; the summed-mass variant does not.
These are models that omit the spatial drive of the background, not
data collected with an actual blank background.

Use the 80/30 verified layouts and native IT sites of Nilson/Figaro
(1,920/2,880 correct trials). Equal-weight the two background condition
means within a layout and target identity. Each of five outer folds
holds out complete spatial layouts, including both foreground roles
and backgrounds. Apply the established training-only visual criterion,
0.7/0.5, yielding 137/207 distinct IT sites across folds. Figaro has
only 60 background-balanced observations and 48 per training fold;
the original capsules' 80-stimulus threshold is not applied literally
to these layout-averaged data. Keep the S3a requirement that each
candidate drives both masks on a minimum fraction of training inputs.

The no-position model has an intercept and an attended-animal identity
term, analogous to S3a's target-color term. Search the Gaussian library
using precision-weighted training responses in 300–499 ms. Refit the
target-only, distractor-only, joint and identity-only coefficients on each
training fold, fixing the late winning Gaussian in the 20-ms time bins.
Weights are the inverse sampling variance of the mean of the two background
conditions, with a training-only variance floor. Report unique held-out
delta R2 by dropping the corresponding spatial predictor from the joint
model and dividing the increase in squared prediction error by the error
of the identity-only model. Thus a negative estimate is possible: adding
a predictor can worsen held-out prediction.

The population curves are medians over sites. Target minus distractor is
computed within site before taking its median, and so is not in general
the difference of the two upper traces. Bands are pointwise 95%
percentile intervals from 5,000 site-bootstrap draws conditional on the
held-out layouts and fitted models. Mean-versus-mass comparisons use
paired site draws. The late rows (blank time field) are separate fits to
the full 300–499-ms response, not averages of the binwise scores.

The target is always foreground. This analysis does not separate
attention from foreground order or feature visibility. In Figaro,
the positive relative mask-average difference is not evidence that
the joint position model beats the attended-identity baseline.

## Reproduction

The verified geometry CSV is included. Add the code folders from the
neighboring IT orientation shared phase and IT orientation repeat CV
Nilson Figaro folders to PYTHONPATH. Use the same native IT time-window
caches described in the IT 360 orientation timecourse README (correct
trials only); the large caches and Gaussian library can be rebuilt
locally and are not in this export. Create a fresh output folder.

1. `python code/build_compback100_prf_library.py GEOMETRY_CSV OUTPUT`
2. `python code/fit_compback100_prf.py GEOMETRY_CSV OUTPUT TIME_CACHE_DIR NILSON_TRIAL_CACHE FIGARO_TRIAL_CACHE`
3. `python code/render_compback100_prf.py OUTPUT --font-file CALIBRI_TTF`

Verification: validated both role-specific joint silhouettes against the
bitmaps, required disjoint visible target/distractor masks, checked
Gaussian masses were in [0,1] to numerical tolerance, reproduced the
saved late response means from the raw-trial cache, and verified the
vectorized Gaussian search against direct weighted least squares.
