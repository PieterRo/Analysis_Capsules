# IT orientation with a shared preferred phase

Per site and period k, fit two condition intercepts, one phase per object,
and two nonnegative amplitudes per object (foreground and rear), eight
parameters in total. The phases are shared across conditions, so the two
foreground gains cannot shift or reverse the preferred phase. With A=1
for target crocodile, this is the model specified as b0+bA*A, plus the
crocodile harmonic with amplitude aC+gC*A and the monkey harmonic with
amplitude aM+gM*(1-A). k=2 denotes the 180-degree axis and k=1 the
360-degree signed direction. Both use the same unoccluded silhouette
principal axis, whose canonical sign is aligned with the projection of
cue1-to-cue2. Logged rotation and validated reflection transform that
axis to display coordinates before computing the harmonic. The signed
axis is not assumed to be anatomical head-to-tail.

Use CompBack100 Nilson (80 quartets, 1,920 correct trials, 137 IT sites
contributing to at least one fold) and Figaro (30, 2,880, 207), with the
same grouped five-fold splits and fold-specific IT selection as the
preceding orientation analysis. For CompBack100 use 300-499 ms raw MUA
and equal weighting of the two backgrounds. Errors and amplitudes use
training spontaneous SD units. The separate grid check uses cached
normMUA for bitmap-verified intact city placements (Nilson: 25, 1,980,
117; Figaro: 33, 2,847, 185); it is not pooled with CompBack100.

For each fixed pair of phases we solve the nonnegative amplitude
problem analytically after projecting out the intercept. The best
16-by-16 phase-grid candidate and up to two angularly separated
competitors are refined with an analytic-gradient optimizer. The
one-object reduced model uses the corresponding one-dimensional grid.
Synthetic checks recover both phases and four amplitudes and recover
the true held-out response for k=1 and k=2. No model is fitted to
held-out responses.

Pooled full-model delta R2 subtracts the full-model squared error from
the condition-intercept baseline squared error and divides by the
baseline squared error. The unique object comparison instead contrasts
the full model with a refitted model containing only the other object;
the denominator remains the condition-intercept error. Condition-level
effects use their own denominator. The mean fitted gain (foreground
minus rear amplitude) is reported in training spontaneous SD units as
a descriptive estimate, separately from the held-out comparison.
The optional controlled sensitivity projects out both centroids,
both log-scales and log overlap in the ordinary least squares baseline
and in both orientation models, using training data. Its denominator
is still the intercept-only squared error. These relative prediction
gains are not additive or direct comparisons of the two periods.

CIs use 6,000 site-and-layout draws; the bootstrap conditions on fitted
fold models, and all layouts from each resampled placement stay together.
Two-sided tail probabilities are Holm-corrected within each dataset,
sensitivity and metric/condition family over monkeys, periods and
objects. Fitted-gain intervals are descriptive without a hypothesis
test. Attended animal and foreground animal are the same condition:
neither this model nor the controls separate attention from depth
order or occlusion.

## Run order

Use Python with NumPy, h5py, SciPy, Pillow and Matplotlib. Paths to the
existing data/analysis files follow the paper Dropbox structure.
Run in a new writable output directory. Commands below assume the
current directory contains this file.

- `python code/fit_shared_phase_orientation.py compback100_pose_verified.csv OUTPUT`
- Same command with `--controlled` for the geometry sensitivity.
- For grid: first supply matched response caches using
  `python code/cache_omnibus_inputs.py grid GRID_SELECTION OUTPUT back_grid4_pose_partial_audit.csv`,
  where GRID_SELECTION contains the included `N_grid_placements.csv`,
  `F_grid_placements.csv`, and `grid_trial_counts.csv`. Then run the fitter
  with `--dataset back_grid4 --grid-cache OUTPUT --grid-placements GRID_SELECTION`.
- `python code/render_shared_phase_orientation.py OUTPUT/CompBack100_primary_shared_phase.csv OUTPUT/CompBack100_IT_orientation_shared_phase --font-file CALIBRI_TTF`

Verification: both CompBack100 cohorts, responses, geometry-derived
features and placements matched the preceding fixed-fold inputs.
The output SVG retains editable text and vector data marks. No latency
analysis was run.
