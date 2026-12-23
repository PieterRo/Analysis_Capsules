# back_grid_half_NEW1 stimulus masks

These are stimulus geometry files only. No RF centers, trial responses or
attentional effects were fitted.

- `monkeyN_grid_masks.mat` and `monkeyF_grid_masks.mat` contain two
  independent, full logical masks (`monkeyMask` and `crocodileMask`) in
  MATLAB order [row, column, stimulus]. The intersection is the overlap
  region before occlusion. The visible distractor is its full mask with
  the target mask removed. `targetIsMonkey` identifies the top layer.
- `stimulusID` is the numbered original bitmap. `usedInCorrectTrials`
  and `nCorrectTrials` distinguish recorded correct trials from the extra
  bitmap present on disk. `isChimera` identifies the alternate templates.
- `cueXY`, `monkeyEndXY` and `crocodileEndXY` are MATLAB image
  [x,y] coordinates. The generator maps centered screen [x,y] to
  [x + 512, 384 - y] in the original 1024 x 768 images.
- `*_mask_qc.csv` records per-bitmap checks; `grid_mask_validation.json`
  summarizes an independent check of the stored masks and all session logs.
  Each pair must have identical full masks for both paint orders.
  `Grid_mask_bitmap_check.png` shows examples whose two paint orders were
  also checked directly against the original bitmap files in the validator.

The inputs are the original bitmap folders and generator in the mounted
`Shapes` share, the two species' templates in `temp_figs.mat` and
`temp_figs_half.mat`, and the cue and endpoints recorded in the block
logs' `ALLCOORDS`. We applied the generator's fixed scale and translation
to the monkey template and used its two-point Procrustes placement for
the crocodile template. The landmarks do not independently tell a flip
across their axis, so we generated both reflected and unreflected
candidates and selected the one that best reproduced the original
RGB bitmap. This is a geometric check; no neural response was involved.
We used MATLAB `poly2mask` and the generator's original city background,
image warping, and target-on-top compositing for the RGB comparison.

A pixel inside the animal mask can have the same RGB value as the city
background by coincidence. The per-bitmap counts distinguish that case
from an animal-colored pixel outside the union and from any RGB
disagreement in the recomposed image.
