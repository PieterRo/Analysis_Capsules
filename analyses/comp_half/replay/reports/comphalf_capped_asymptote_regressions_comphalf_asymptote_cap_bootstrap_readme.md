# CompHalf asymptote-cap bootstrap

These are sensitivity analyses on the CompHalf all/all condition (intact and
chimera quartets together), not the separate grid dataset. The Figaro area
assignments are the corrected native-channel assignments. All slopes use
actual group-median growth-cone distances; the nearest group is omitted from
the IT slope, as in the original analysis.

For each animal, area and method, 1,000 draws resample recording sites with
replacement, carrying all quartets for a site together. The original weights
and distance-group assignments are fixed. Each draw is fit with the original
shared-tau model and with the amplitude capped by the largest bin in the
five-bin moving averages across the six curves within 80-450 ms. The cap is
re-estimated in each draw. The sigmoid fits use unsmoothed data, with no
additional bound on tau. A failed optimizer fit contributes no slope.

The 95% intervals are percentile intervals. The two-sided bootstrap p-value
against a zero slope is twice the smaller inclusive empirical tail at zero,
with a plus-one correction, capped at 1. This is a percentile-bootstrap
sensitivity test, not a null permutation test. The summary includes the
unadjusted p-values and Holm adjustment over the 12 slopes for each fit
variant. The auxiliary bin-regression p-values use ordinary least squares
across the five or six fitted t50 points; these are not the p-values reported
alongside the site-bootstrap intervals.

The same draws are used for both fit variants. The paired change intervals
summarize the difference between the two estimates on shared valid draws,
not an independent test between datasets. A t50 outside the fit window is
retained for exact comparability with the earlier CompHalf regressions.
No existing figure, analysis source, or raw data was edited.
