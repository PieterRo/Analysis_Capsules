# Grid early-response check of the fixed CompHalf RF centers

This is a test of spatial prediction in the new recordings, not a refit of
RF centers and not a test of late attention. A city pixel at any fixed
screen location is unchanged across layouts unless an animal covers it.
Visual responses need not increase when this happens. The signed
regression gives separate coefficients to local coverage by each animal.

## Responses, geometry and controls

- Start with all correct grid trials, intact and chimera. Subtract the
  trial's mean activity from -100 to 0 ms (upper endpoint excluded). Average
  40-120 ms for the primary test; repeat with 60-150 ms as a sensitivity check.
  The input is the local normMUA export. We keep only site-days with
  positive finite stored SNR and nonzero finite prestimulus trial SD.
  Divide by that within-day SD: the positive affine normalization of
  the original export cancels under this baseline subtraction and scaling.
  Spot checks in both animals confirmed affine agreement with ALLMUA.
  Nilson site 551 on day index 2 showed a negative multiplier and a
  negative stored SNR, so that site-day was excluded by the sign rule.
  This is not the CompHalf cross-day amplitude normalization used for t50.
- Average the two target roles with equal weights within each recording
  day and exact layout. Require at least two trials per role. Build
  separate nuisance intercepts for day and intact/chimera, in training only.
- Use the exact two masks reconstructed from the stimulus generator. Animal
  coverage in a 31 x 31 pixel patch near each candidate location is the
  predictor. Use the same fixed THINGS coordinates that the original
  CompHalf predictors used as centered, y-up display pixels; the bitmap
  mapping is [512+x,384-y]. As a sensitivity check, scale position by
  25.6216 divided by the THINGS conversion (28.9 for N, 26.9 for F).
  No neural estimate of position or fitted global offset is used.
- Spatial controls are 24 fixed displacements of the same center, with
  offsets of -80, -40, 0, 40 or 80 pixels horizontally and vertically.
  Only test a location if its patch is in bounds, at least eight eligible
  layouts have total animal occupancy >=0.15, and at least eight have
  total occupancy <=0.05. Require at least 30 usable held-out day-layout
  observations per site and four eligible displaced locations for
  a fixed-versus-shifted comparison.
- Five folds grouped by grid position, so the same position is never
  in train and test for different animal types or recording days.
  Compare the held-out mean squared prediction error of a ridge model
  (two predictors, standardized on training data, penalty 2) with that
  of the day/type intercept-only model. Report R², which can be negative.
  For each site report the fixed R², the median shifted R² and their
  difference. No location was selected from performance in the test folds.
- Intervals for median fixed-minus-shifted R² are descriptive percentile
  intervals (3,000 bootstrap samples of arrays, requiring >=3 arrays).
  A negative or inconclusive result does not demonstrate RF movement.
  The patch tests local stimulus changes, not a full RF profile or identity
  of individual neurons. Wide RFs, poor coverage and noise reduce power.
  The sensitivity run with one trial per role is in the
  `min_one_trial_per_role` subfolder.

## Area labels

Use the native channel order from README_sameobj and the original Shapes
server ROI scripts: N: V1 1-512, V4 513-768, IT 769-1024; F: V1 1-512,
IT 513-832, V4 833-1024. The local Figaro CompHalf analysis assigns
V4 to 513-768 and IT to 769-1024. Until a reorder or label error is
resolved, do not interpret area-level grid versus CompHalf comparisons
for Figaro V4 or IT or assume shared-site labels agree.
The existing global channel exclusions (11 Figaro V1 sites) were applied.
