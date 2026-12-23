# Comp_back100 IT pRF: trial-repeat cross-validation

The five folds reuse the saved stimulus-repeat assignments from the IT orientation
analysis. Each exact stimulus has held-out repeats in every fold. Trial responses
are not shuffled. The site gate, shared Gaussian selection (300-499 ms), and
regression coefficients are trained without the test repeats. The spatial
predictors still use Gaussian mass divided by visible mask area. Forest and
city are weighted equally per layout and target identity. Responses are scored
within each fold before pooling squared errors across folds for a site.

Both training and test precision weights use the training-repeat variance
scaled by the number of repeats on the respective side. This avoids estimating
precision from a single held-out repeat. The figure uses `repeat_means`: the
background-balanced fold means. The `single_trials` column variant in the CSV
also includes within-condition trial variability in the denominator. The baseline
model predicts from the attended animal's identity alone. Each unique
contribution is the reduction in held-out squared error when adding that animal's
position to a model already containing the other animal's position, divided by
the baseline model's held-out squared error. The curves show site medians;
target minus distractor is computed within site before taking the median.
Shading is one SD of 5,000 site bootstraps, conditional on the fitted models.
Target and foreground are not dissociated in this dataset.

The CSV row with a blank `time_ms` is the separately evaluated 300-499 ms
average response, not an average of the 20-ms time-course scores. Selected
fields are listed per fold and site in the second CSV.

## Rerun on the analysis machine

The source snapshot uses the existing neural/geometry caches. Large caches and
original recording files are not copied with these outputs.

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/compback100_prf_repeat_cv"
OPENBLAS_NUM_THREADS=3 /opt/anaconda3/bin/python3 source/fit_compback100_prf_repeat_cv.py \
  "$w/compback100_prf" "$out" "$w/orientation_repeat_timecourse" source \
  "$w/orientation_repeat_both/N_native_IT_trial_window_cache.npz" \
  "$w/figaro_orientation_repeat_cv_final/native_IT_trial_window_cache.npz"
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 source/render_compback100_prf_repeat_cv.py \
  "$out" --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```
