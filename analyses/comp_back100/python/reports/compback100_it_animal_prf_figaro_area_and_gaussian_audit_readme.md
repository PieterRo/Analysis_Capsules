# Figaro CompBack100: Gaussian selection versus mask area

The audit crosses two already selected Gaussian libraries (selected from
summed-mass or area-normalized training features) with the two
evaluation-feature definitions. On each outer fold, hold the selected
Gaussian fixed and refit the regression coefficients on training data.
The same native IT sites, original trial means and weights, and five
complete-layout folds are used. A fold keeps both foreground assignments
and both backgrounds together; 24 layouts train each model and six
layouts test it. This is not a trial-repeat split.

Controls replace the per-stimulus denominator with the training mean
area by species (pooled over roles) or by species and role. Another
control divides by full unoccluded silhouette area: the rear object's
visible mass stays unchanged, but its divisor is taken from the same
object in front in the matched presentation. These controls reuse the
same selected Gaussians; they do not separately optimize a new library.
Dividing by a constant per role reproduces summed mass, because each
role already has its own freely estimated coefficient.

The table gives medians across 207 IT sites. The target-minus-distractor
metric is calculated within each site before taking its median. CIs use
5,000 paired site draws conditional on the fitted folds and observed
layouts. Two-path average estimates the feature effect by averaging
the feature changes at both fixed field selections, and the field
selection effect by averaging both at fixed feature definitions.
Their sum exactly reproduces the total contrast, but the two changes
interact and are not independent biological effects.

Reproduction: add the code directories for CompBack100 IT animal pRF
and IT orientation shared phase to PYTHONPATH. Rebuild the pRF geometry
cache and reuse the exact response caches described in the pRF analysis.
Run:

`python code/audit_figaro_compback100_prf_area.py GEOMETRY_CSV PRF_FOLDER OUTPUT TIME_CACHE_DIR FIGARO_TRIAL_CACHE`

Verification: recreated the original mask-average and mass results
to numerical tolerance, and confirmed that dividing by a constant
within each role leaves every site's cross-validated score unchanged.
