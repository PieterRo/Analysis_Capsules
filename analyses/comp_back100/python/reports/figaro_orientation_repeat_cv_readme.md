# Figaro CompBack100: held-out trial repeats versus layouts

The shared-phase eight-parameter orientation model, the signed verified PCA
axes, the 300-499 ms response window, and the 0.5 training-only visual
responsiveness rule are unchanged. Figaro native IT is channels 513-832.
There are 2,880 correct trials, 120 exact stimulus images and 30 layouts.

The repeat split has five folds. Within each exact stimulus image, trials
are randomized within recording block and distributed across the folds.
All images occur in both training and test for every fold. Re-estimate
visual responsiveness and spontaneous SD in the training repeats only.
Fit to the background-balanced late response for each layout/foreground
combination. For testing, compute squared error within each fold before
pooling. Forest/city means are equally weighted. For single-trial prediction,
include the within-test variance in both model errors; it cancels in the
error difference but remains in the baseline denominator. Predictions
are never refitted on test responses.

Both-object delta R2 compares the orientation model against two foreground
intercepts. The unique animal effect compares the full model against a
refit with only the other animal's orientation, using the same baseline
denominator. In the matched comparison the two CV schemes are scored on
the same site-layout-repeat observations passing both training-only site
gates and use the same spontaneous-SD scales. The site union is 213 for
repeat CV, 207 for whole-layout CV and 207 on matched support.

Intervals and two-sided tail probabilities are from 6,000 site-and-layout
bootstrap draws conditional on the fitted models. Paired comparisons
resample both schemes together. P-values are Holm-adjusted within each
validation/scoring scheme and foreground comparison. A held-out repeat
is a new neural response to a familiar configuration; this does not
demonstrate orientation coding that generalizes to new configurations.
Attention and foreground/occlusion are not separated.

Verification: re-read all native-IT trials; reproduced the saved per-image
window means and second moments; replayed both previous whole-layout
joint-model R2 values exactly to numerical tolerance; checked matched
test supports and that all 2,880 trials received exactly one repeat fold.

Run using the existing helpers from the neighboring `IT orientation shared
phase/code` folder, added to PYTHONPATH. In a new output directory:

1. `python code/cache_figaro_repeat_windows.py OUTPUT/native_IT_trial_window_cache.npz`
2. `python code/compare_figaro_trial_layout_cv.py COMPBACK100_POSE_CSV OUTPUT PREVIOUS_PRIMARY_SHARED_PHASE_CSV`

The pose CSV and previous primary-fit CSV are in the neighboring orientation
folder. The local raw-response cache is regenerated on demand and is not
part of this export.
