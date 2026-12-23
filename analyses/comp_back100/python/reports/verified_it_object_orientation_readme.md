# IT coding of object pose in intact monkey/crocodile stimuli

## Geometry

Comp_back100: 80 Nilson and 30 Figaro quartets, each spanning both foreground
identities and both backgrounds. The recorded ALLCOORDS cue and choice
locations give similarity transforms from the original complexity-4 templates.
We checked both mirror choices for each animal and both possible cue orders for
the secondary animal against the bitmap masks. Pixels unchanged when switching
between the forest and city bitmaps defined the observed union mask. Only
placements with union IoU >= 0.94 and a gap >= 0.01 to the next candidate were
included. All 110 quartets passed and none had a clipped animal. Minimum/median
IoU: Nilson 0.950/0.966, Figaro 0.946/0.963. All primaries were unreflected,
and secondary landmark order was cue 1 at the junction. The crocodile was
reflected in 5/80 Nilson and 1/30 Figaro layouts; the monkey image in 13/80 and
3/30. The anchor-to-anchor angle differs from the principal silhouette axis
by 3.56 degrees for the crocodile and 19.87 degrees for the monkey image,
with the offset sign reversed by reflection. The 180-degree axis came from
the covariance of the unoccluded silhouette area, not outline vertices.
Reflection is separate from changing the directed angle by 180 degrees.

Back_grid4: independently matched to the local 66-image city sets. The union
was checked where the pixel-wise median color had a majority across images;
foreground-swap differences were checked against silhouette overlap. Nilson's
local nat_grid directory matched 26/33 logged bitmap pairs by those criteria,
not the whole dataset. Figaro's back_grid directory matched all 33 candidates
in the local set. Matching these images to correct-trial poses retained 25/51
paired placements (1,980 trials) in Nilson and 33/52 (2,847 trials) in Figaro.
The early 38-stimulus bitmap set and other unmatched poses were not included.
These dates lack raw MUA in the local folder, so the grid analysis uses the
archived normMUA rather than merging it with the Comp_back100 raw responses.

## Neural model and uncertainty

IT native channels: Nilson 769-1024; Figaro 513-832. The earlier mixed
IT/V4 decoder and its weights were not used. Apply the existing best
early-or-late quartet responsiveness rule (0.7 Nilson; 0.5 Figaro) from
training layouts only, with the spontaneous SD estimated within training
layouts. No RF-position selection was applied. In Comp_back100 the union of
the fold-selected sites was 137 Nilson and 207 Figaro (125-136 and 196-206
per fold, respectively); the grid subsets contributed 117 and 185 (113-117
and 168-184 per fold).

Fit separate linear ridge models for each foreground identity, with the
same grouped five-fold splits for all models. Entire spatial placements
are held out, not trial repeats. The dependent variable is the 300-499-ms
site response, using equal weights for the city and forest condition means
within Comp_back100. Briefer intervals are not substituted for the late
window in the population comparison. Common controls: cue location,
primary identity, and log overlap area; per-animal controls: centroid x/y,
log scale, occluded fraction (complement of visible fraction for a rear
object), and anatomical cue endpoint. Models compare joint orientation
terms for both animals. Axis is the sin/cos second harmonic, direction is
the sin/cos first harmonic beyond both axes, and reflection is tested
beyond both sets of angles. A reflection predictor required >=8 layouts
in each state and both states in every training set. Ridge penalty was
0.1 times the training layout count with standardized predictors, same
for nested models; half/double-penalty and no-mirror controls are separate.

Held-out incremental R2 is (SSEreduced - SSEfull) divided by the summed
held-out squared loss from the training-mean prediction, pooled over
sites and placements after dividing each prediction error by its
training spontaneous SD. Negative values mean worse predictions.
Percentile CIs and two-sided bootstrap tail p-values condition on fitted
fold models, resampling both sites and placements, 6,000 draws. The same
draws are used for both foreground states; primary p-values are
Holm-adjusted separately for Comp_back100 and the grid subset. These are
exploratory model comparisons, not permutation tests. The two
foreground states cannot separate attention from occlusion and depth
order. Risk of position confounding remains: particularly in Figaro,
only about 5% of the crocodile direction predictor variance is
independent of the other included regressors. Orthogonalizing each
added term against the reduced-model regressors using training layouts
preserved the positive Nilson direction gains and was unstable in Figaro.

Nilson time courses refit only the orientation encoding regressions in
10-ms bins on the identical held-out layouts and fold-specific IT cohort.
Pointwise bands use 2,000 site-and-placement draws. No onset test was run.
The two illustrative sites were selected for high held-out gains; their
lines summarize partial held-out residuals, not an independent test.

## Reproduction

From a writable copy of this folder, create a fresh output directory and
run the following with NumPy, h5py, SciPy, Pillow and Matplotlib available.
The code points to the existing paper/data Dropbox layout; it does not
copy or alter those inputs.

1. `python code/audit_animal_pose.py OUTPUT/compback100_pose_verified.csv`
2. `python code/fit_animal_orientation.py OUTPUT/compback100_pose_verified.csv OUTPUT`
3. `python code/audit_grid_pose.py OUTPUT/back_grid4_pose_partial_audit.csv`
4. `python code/fit_grid_orientation.py OUTPUT/back_grid4_pose_partial_audit.csv OUTPUT`
5. `python code/cache_nilson_orientation_time.py OUTPUT`
6. `python code/render_animal_orientation.py OUTPUT/compback100_pose_verified.csv OUTPUT --font-file CALIBRI_TTF`

Verification: Comp_back100 bitmap matches were checked for both foreground
versions and across available logs; logged design and correct trials were
matched directly to the response caches. The 10-ms read reproduced the
Nilson late-window means. The late inference rerun generated an identical
primary table after adding the orthogonalized-predictor sensitivity.
