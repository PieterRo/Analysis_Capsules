# Nilson and Figaro: IT orientation on held-out trial repeats

The shared-phase eight-parameter model and signed PCA angles are unchanged.
The responses are held-out 300-499-ms multi-unit activity means. The repeat
split uses five folds, distributed within each exact stimulus across
recording blocks (including session in Nilson). At each site, the earlier
visual-responsiveness rules (Nilson >0.7, Figaro >0.5) and spontaneous SD
are calculated using only training trial repeats. Nilson contributes 80
layouts, 1,920 trials and 141 IT sites in the union of folds; Figaro
contributes 30 layouts, 2,880 trials and 213 IT sites. Epochs, correct-trial
selection and native IT channel ranges were preserved.

The figures show the gain in held-out R2 from adding the indicated animal's
orientation to the model that has the other animal's orientation only.
Each group of test repeats is kept within fold, and forest and city
conditions contribute equally. Error bars are 95% percentile intervals
from 6,000 site-and-layout bootstrap draws conditional on the fitted
models. The separate single-trial plot includes within-stimulus variability
in the denominator and avoids the difference in test averaging between
Nilson (1-2 test repeats per stimulus per fold) and Figaro (4-5).
Attended and foreground identities coincide. All layouts are familiar to
the models in the repeat split, so this is not a test of generalization to
new stimulus configurations.

Verification: the analysis reproduced Nilson's complete raw-trial window
means and second moments, replayed both whole-layout baseline model
comparisons, and re-generated a byte-identical Figaro cross-validation
table from the generalized code. Both SVGs retain vector marks and
editable Calibri labels.

To reproduce, add the neighboring `IT orientation shared phase/code`
directory to PYTHONPATH. In a new output directory:

1. `python code/cache_it_repeat_windows.py N OUTPUT/N_native_IT_trial_window_cache.npz`
2. `python code/cache_it_repeat_windows.py F OUTPUT/F_native_IT_trial_window_cache.npz`
3. `python code/compare_it_trial_layout_cv.py POSE_CSV OUTPUT PREVIOUS_PRIMARY_SHARED_PHASE_CSV --animal N`
4. Repeat step 3 with `--animal F`.
5. `python code/render_it_repeat_cv_comparison.py OUTPUT --font-file CALIBRI_TTF`

The input pose and previous fit tables are in the neighboring orientation
folder. Large local trial caches are not part of this export.
