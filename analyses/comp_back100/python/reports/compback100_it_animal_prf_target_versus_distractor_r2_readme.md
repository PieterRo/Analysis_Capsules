# CompBack100 IT: target versus distractor position

These are displays of the existing visible-mask average model, as in
Fig. S3a, not new model selection. Every Gaussian, training-only IT gate
and complete-layout cross-validation fold is reused. All 144 original
median estimates per animal reproduced to numerical tolerance.

The time-course figure follows the orientation display: unique
held-out target and distractor delta R2 above and their paired
within-site difference below. The shading is ±1 sample SD from
5,000 site-bootstrap draws. Each delta R2 is the additional held-out
score contributed beyond the other image's position predictor.

The late-window scatter instead compares the target-only and
distractor-only held-out R2 of each recording site, each relative
to the same target-identity baseline. Target-only minus distractor-only
equals the paired difference between unique contributions. Open
points lie outside the shared plot range and are shown on its
boundary. The per-site CSV retains unmodified values.

To reproduce, use the code and caches from the preceding CompBack100
IT animal pRF analysis. Add the preceding code directory and the
IT orientation shared phase code directory to PYTHONPATH. Running
the replay script with the original pose file, fit folder, and
response caches writes the two CSVs. The render script uses those
CSVs and a Calibri font file to draw the two editable SVGs and PNGs.
