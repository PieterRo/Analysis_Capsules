# comp4 analysis

This folder contains the MATLAB code for analyses of the `comp4` stimulus set.
Large input and output files do not belong in this Git repository.

## Raw inputs

The current analysis includes Mr Nilson only. Its Dropbox-synchronized source
files are:

- `cfg.dataRoot/Mr Nilson/comp4/ObjAtt_Shapes_comp4_MUA_trials.mat`
- `cfg.dataRoot/Mr Nilson/comp4/ObjAtt_Shapes_comp4_normMUA.mat`

The original copies remain on VS03 under
`/Volumes/VS03-VandC-2/Object_attention/Shapes/monkeyN/`. Figaro is deliberately
out of scope for the current analysis.

## Generated files

Every comp4 script must initialize paths with `cfg = config()` and write only
below:

```matlab
comp4ResultsDir = fullfile(cfg.resultsRoot, 'Comp4');
```

On the current computer this resolves to the Dropbox-synchronized tree:

```text
/Users/pieter/Dropbox/Pieter/Text/Papers/Paolo/Object-based attention/Analysis/Comp4/
```

The current stimulus audit writes the canonical per-stimulus condition table
to:

```text
Comp4/metadata/comp4_stimulus_conditions.mat
Comp4/metadata/comp4_stimulus_conditions.csv
```

The table records the attended object and color for every stimulus. Later
scripts should load this table rather than infer quartet positions again.

## Stimulus geometry provenance

The bitmaps currently present in `cfg.extrasRoot/monkeyN/comp4` were regenerated
on 3 May 2022 and are not the images indexed by the neural recordings from
2 May 2022. Their geometry matches
`_logs/_old/RANDTAB_shapes_comp4_monkeyN.mat` exactly, but not the recording
session logs. The first eight columns of the neural `ALLMAT` match all 320 rows
of `ObjAtt_Shapes_comp4_monkeyN_20220502_B1.mat`; the `ALLCOORDS` structures in
blocks B1-B3 are identical. Analyses tied to the recordings must therefore use
the session `ALLCOORDS`, not the current bitmap geometry.

`Diagnose_Comp4_ALLCOORDS.m` reproduces this provenance check. The current
bitmaps have an exact mask overlap (IoU 1.0) with the 3 May regeneration for
all 80 quartets and do not match the 2 May session geometry.

`Plot_Comp4_Aligned_Cue_Locations.m` uses the original canonical object
contours and cue anchors from `temp_figs.mat`. It writes per-stimulus aligned
cue coordinates to `Comp4/metadata/comp4_cue_geometry.*` and a two-panel
monkey/crocodile cue plot to `Comp4/figures/`.

`Plot_Comp4_Crocodiles_Aligned_To_Monkey_Cue1.m` selects ten configurations
with the monkey in front at monkey cue 1, aligns the monkeys exactly, and plots
the associated crocodile contours underneath the canonical monkey. It
reconstructs the recorded shapes from the 2 May session `ALLCOORDS` and first
verifies all 320 stimulus definitions against the neural trial metadata.

`Plot_Comp4_Crocodile_Occupancy_Aligned_To_Monkey_Cue1.m` uses all 56 unique
recorded configurations (224 stimulus images) with monkey cue 1. It aligns the
monkeys, rasterizes the complete crocodile shapes, and plots crocodile pixel
occupancy outside the canonical monkey as a percentage of configurations.

`Plot_Comp4_Crocodile_Occupancy_Aligned_To_Monkey_Cue2.m` provides the same
analysis for the 24 unique configurations (96 stimulus images) with monkey
cue 2.

`Plot_Comp4_Monkey_Occupancy_Aligned_To_Crocodile_Cue1.m` reverses the
alignment: it uses all 56 unique configurations (224 stimulus images) with
crocodile cue 1 and plots monkey pixel occupancy outside the canonical
crocodile.

`Plot_Comp4_Monkey_Occupancy_Aligned_To_Crocodile_Cue2.m` provides the same
analysis for the 24 unique configurations (96 stimulus images) with crocodile
cue 2.

`Build_Comp4_RF_Metadata.m` maps every Nilson RF center into both canonical
object frames using the verified 2 May recording geometry. Its per-stimulus
tables keep `onMonkey` and `onCrocodile` as independent flags, identify
overlap/background and the visible object/color, and store raw canonical plus
cue-centered size-normalized coordinates for both objects. The generated MAT
file is `Comp4/metadata/comp4_rf_metadata_N.mat`; a small area-level summary is
written beside it as CSV.

Each per-stimulus RF table also stores `distanceToMonkeyPx`,
`distanceToCrocodilePx`, and `distanceToNearestObjectPx`, together with the
corresponding `*Deg` columns. These are distances from the RF center to the
filled object in final display coordinates: zero inside, positive outside,
and `NaN` for invalid RF centers. Degree values use `pixperdeg` from
`BarMap_Nilson.mat`; they are not corrected for object scale after measurement.
The nearest-object distance is also the distance to the union of both objects.
Do not use the current 3 May bitmaps to calculate these distances.

`Plot_Comp4_RF_Canonical_Examples.m` provides a direct visual check of the RF
mapping. For two recorded configurations it follows representative
crocodile-only, monkey-only, background, and intersection RF centers from the
display into the canonical monkey and crocodile frames without additional
coordinate normalization.

`Build_Comp4_Response_Cache.m` computes correct-trial means and second moments
from raw `ALLMUA` in the standard spontaneous, early, and late windows. It does
not select or normalize sites and writes
`Comp4/metadata/comp4_responses_3window_raw_N.mat`.

`Analyze_Comp4_Visual_Responsiveness.m` normalizes those raw responses by each
site's pooled spontaneous mean and SD. It stores all-stimulus, object-only
color-collapsed, and visible-purple/visible-yellow early and late metrics. A
maximum color-separated response above 0.7 is the Comp4 visual-responsiveness
criterion, matching the capsule analysis.

`Plot_Comp4_Visual_Responsiveness_Histograms.m` plots the maximum
color-separated response in V1, V4, and IT with common bins and marks the 0.7
inclusion threshold.

`Plot_Comp4_V1_RF_Canonical_Coverage.m` maps the RF centers of V1 sites above
the 0.7 threshold into the canonical monkey and crocodile frames. It uses one
geometry record per quartet and, by default, retains only quartets with at
least two correct trials for every stimulus. Overlap RF observations enter
both animal panels.

`Plot_Comp4_V4_RF_Canonical_Coverage.m` produces the identical canonical
coverage analysis for V4, including true-background observations and grey
zero-coverage bins.

`Plot_Comp4_IT_RF_Canonical_Coverage.m` produces the same plot for the current
SNR-selected IT population. This is the preliminary IT coverage result and
must later be repeated with the expanded functional IT mask after Comp4
tuning measures have been validated.

`Analyze_Comp4_Attention_Index_Histograms.m` computes the 300-500 ms attention
index for V1, V4, and the preliminary SNR-selected IT population. It uses only
site-quartet observations with an RF on monkey only or crocodile only. Within
each quartet, T and D each average one purple and one yellow condition;
significance is tested on paired quartet-level T-D differences.

`Plot_Comp4_Attention_Timecourses.m` plots spontaneous-normalized T and D
responses for the sites significant in that late-window analysis. Stimuli,
quartets, and sites receive equal weight at their respective aggregation
levels; shading is SEM across sites. The late separation is descriptive
because the displayed sites were selected using that same late effect.
With `SplitRFObject=true`, the same significant sites are plotted in separate
RF-on-monkey and RF-on-crocodile rows. Only each site's eligible quartets are
split; the pooled site-selection test, normalization, and smoothing are
unchanged. A reconstruction check verifies that quartet-count-weighted object
traces reproduce each site's pooled trace.

`Plot_Comp4_V1_Monkey_Early_Reversal_By_Cue.m` maps the early (60-120 ms)
V1 monkey-RF distractor-minus-target response onto the canonical monkey,
separately for cues 1 and 2. It uses the same attention-significant sites and
eligible, color-balanced quartets as the time-course analysis. The Gaussian
spatial smoother gives each site equal total weight within each cue; companion
panels show raw site-quartet coverage. Grey areas have insufficient local
support. These maps are descriptive, not pixelwise significance tests.

`Plot_Comp4_Visual_Response_Maps.m` maps the 300-500 ms visual response of
the SNR-selected V1, V4, and IT populations into canonical monkey and
crocodile coordinates. Each quartet contributes one response after equal
averaging of its four color/attention conditions. Focal-object samples are
object-only RF observations; background samples must be true background and
more than 1 degree from the other object in final display coordinates.

`Plot_Comp4_Attention_Modulation_Maps.m` maps focal-animal attended minus
unattended d-prime into canonical monkey and crocodile coordinates for the
sites significant in the paired-quartet attention analysis. Purple and yellow
conditions are matched separately. Focal-only, other-animal-only, and all
true-background RF observations are included; overlap RF observations are
excluded. Set `OutsideMode` to `other` or `background` to retain the focal
animal while isolating one of the two outside-RF categories.

`Build_Comp4_Growth_Cone_Predictors.m` implements the growth-cone path cost
from Jeurissen et al. (2016) for every object-only site-quartet. It starts at
the active central cue, uses an 8-connected object-interior lattice, and sets
each edge cost to its display length divided by the mean inscribed-circle
diameter at its endpoints. The default 1-degree minimum diameter reproduces
the paper but is an explicit parameter, not a settled Comp4 choice.

`Analyze_Comp4_Growth_Cone_Attention_Timing.m` tests whether attention arrives
later at RFs with larger predicted growth-cone distance. It uses only sites
with a significant paired 300-500 ms attention effect, retains all eligible
object-only quartets for those sites, color-balances T and D, and gives sites
equal weight within six distance groups. Shared-slope sigmoid t50 is the
primary timing estimate; the first sustained lower site-bootstrap confidence
bound above zero is shown as an amplitude-dependent secondary estimate. Each
site/group T-D trace is centered on its own pre-stimulus T-D baseline before
smoothing and timing estimation. Onset searching starts at 50 ms. Groups that
never show a sustained positive lower bootstrap confidence bound have no
identified attention-arrival time and do not enter the timing-distance
regression.

For IT, the script also repeats the complete grouping and timing fit separately
for monkey-only and crocodile-only RF quartets from the same significant-site
population. Their slope difference is tested with a paired site bootstrap: the
same resampled IT site indices are used for both objects on every iteration.
This comparison therefore tests object specificity within the sampled IT
population rather than contrasting two independently selected cell groups.
The script also saves a four-panel V1/V4 monkey/crocodile split with the same
site selection, distance groups, and timing fit. No between-object slope test
is applied to V1 or V4.

`Analyze_Comp4_V4_Growth_Cone_Exclude_First_Group.m` is a V4 regression
sensitivity check. It reads the saved timing analysis, keeps the six sigmoid
timing estimates fixed, and recomputes the monkey, crocodile, and pooled V4
slopes using only groups 2-6. The slope intervals use the saved site-bootstrap
t50 draws with the same group omission. Its figure marks group 1 as omitted.
The CSV also reports the ordinary regression p-value across the retained
group means, which is a different uncertainty calculation from the site
bootstrap interval.

Run `Analyze_Comp4_Growth_Cone_Attention_Timing.m` with `CueSplit=true` and
`SaveOutputs=false` to add cue-specific timing fits without replacing the
primary figures. For every V1, V4, and IT object-only subset, the optional
analysis fits cue 1 and cue 2 separately with the same selected sites and
paired site-bootstrap draws. It reports the cue 2 minus cue 1 slope and the
predicted timing difference at a growth distance shared by both cue fits.
The six cue comparisons are exploratory and uncorrected.
`Plot_Comp4_Cue_Timing_Comparisons.m` summarizes those comparisons as
cue-2-minus-cue-1 timing and slope intervals. It also reports Benjamini-Hochberg
q-values separately across the six comparisons for each measure.

`Analyze_Comp4_Cue1_Growth_Cone_Exclude_First_Group.m` reads those saved
cue-1 fits for monkey and crocodile in V1, V4, and IT. It preserves the six
distance categories and their sigmoid t50 estimates, then refits each slope
after omitting group 1. Other groups without an identifiable onset remain
excluded, so the number of points in the regression can be smaller than five.
Set `ExcludeFirstAreas` to `{'V1'}` to omit group 1 only in V1; V4 and IT then
use every group with an identifiable onset. This cue-1-only variant has a
separate output filename and does not change the saved cue-2 analysis.
Set `CueIndex` to `2` for the corresponding cue-2-only plot. It retains six
distance categories and writes a separate cue-2 figure and summary. A group
without an identifiable onset remains visible but is not used in the fit.

Sensitivity reminder: repeat the predictor and timing analysis over several
minimum inscribed-circle diameters. The inherited 1-degree floor is arbitrary
for Comp4 until this result is shown to be robust to that choice.

Do not copy the multi-gigabyte source files into the result tree. Read the
Dropbox data copies with `matfile` and save only compact quantities required to
reproduce figures and statistics.
