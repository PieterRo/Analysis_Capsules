# Comp_back100: attended-animal decoding with distant background RFs

The RF center had to fall outside both complete, bitmap-validated animal
silhouettes and at least 2 degrees from the nearer silhouette boundary.
Distance is the minimum Euclidean distance to the continuous outline
segments, in the recorded pixel coordinates. We used the project THINGS
calibration: 28.9 pixels/degree in Nilson (57.8 px), 26.9 in Figaro (53.8 px).
RF geometry is identical across the four conditions of a quartet. This is
a center-distance criterion, not a guarantee that the full RF misses both
animals, especially in V4.

We used native V1 and V4, site QC, and correct CompBack100 trial responses
in 300-499 ms. The background-site mask was applied after train-only
centering and scaling. It is not a predictor and uses no test labels.
One elastic-net readout was fitted per area and monkey with five folds
holding out exact-stimulus repeats, not layouts, and three-fold nested
penalty selection on the previous grid. Each quartet's four
background-by-attended-animal conditions contributed equal weight.
Visual site screening used the training data only.

Geometry alone left 17/80 and 6/30 quartets with sites in both areas for
Nilson and Figaro. After training-fold site screening, 16 and 3 quartets
remained, with identical held-out trials for V1 and V4 within each monkey.
Layouts without a retained site in either area were excluded for that
fold. The geometry and fold-coverage tables show the counts. In Nilson V1,
the chosen penalty gave an intercept-only model in three of five folds.

The plot shows held-out balanced accuracy with SEM from 5,000 quartet
bootstrap resamples, conditional on the fitted readouts. The nominal 95%
intervals in the summary are descriptive, particularly with only three
Figaro quartets. Attended animal and foreground identity covary.
No grid data were added and no alternative distance threshold was tested.

Run `decode_distant_background_attended_identity.py CACHE_ROOT QC_CSV OUTPUT_DIR`.
Use `--coverage-only` for the geometry preflight. Then run
`render_distant_background_attention.py OUTPUT_DIR --font-file FONT_FILE`.
