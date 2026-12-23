# Comp_back100: decoding attended animal by RF-center distance

The recorded RF center was tested against both complete, bitmap-validated
silhouettes. The distance is the minimum Euclidean distance to either
outline in the calibrated screen plane (28.9 pixels/degree in Nilson,
26.9 in Figaro). On-animal means inside exactly one silhouette. Background
means outside both. Distance does not constrain the full extent of the RF.

The available-data panel uses coverage within each monkey and area, without
requiring overlap with the other area. The existing per-site RF-role-balanced
on-animal readouts were reused unchanged. The other bins use all eligible
background RFs and the same exact-stimulus held-out trial-repeat folds, late
window (300-499 ms), training-only visual site selection and normalization,
and nested elastic-net fitting. The RF mask is not a predictor. Each
layout's four background-by-attended-animal conditions contribute equal
weight. The >=2 degree result was recomputed on the area-specific coverage,
so need not equal the earlier shared-V1/V4 coverage estimate.

The matched comparison uses only layouts jointly covered by both background
bins (0 to <2 versus >=2 degrees). Within a layout, each fold uses equal
numbers of RFs per bin, by geometry-only subsampling from the training-
screened sites. Both bins contribute exactly the same held-out repeats.
Sites can differ between bins; the reference on-animal analysis is not
count-matched so as not to disturb its per-site RF-role balance. The matched
Figaro V1 result was withheld because it had only three usable layouts
(minimum five for a paired comparison). Available estimates with fewer
than three layouts were also withheld. Figaro V4 had no geometry support
at >=4 degrees. The Figaro V1 >=4-degree geometric support did not survive
the training-only site screen.

The tables say how many sites and quartets contributed. Intervals are
percentiles of 5,000 quartet-bootstrap draws, conditional on the fitted
decoders. Matched differences use paired quartet resampling. With only a
few quartets the intervals are descriptive. A difference in accuracy across
independently fitted decoders is not itself a measurement of signal decay:
site identity, contributions of RF extent, geometry, and foreground-linked
stimulus information can vary with distance.

To reproduce, run `decode_distance_binned_attended_identity.py CACHE_ROOT QC_CSV ON_ANIMAL_SOURCE OUTPUT_DIR`.
Use `--geometry-only` for preflight, then run
`render_distance_binned_attention.py OUTPUT_DIR --font-file FONT_FILE`.
