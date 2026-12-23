# CompBack100 elastic-net distance-latency regressions

This is the CompBack100 counterpart of the bounded CompHalf elastic-net
overlay, not a pooled analysis across datasets. Both backgrounds are
included. Nilson uses the archived CompBack100 in-sample decoder and
site-quartet contribution cache (80 quartets), with pooled distance
sextiles. Figaro uses 2,880 correct trials in 30 quartets and within-quartet
distance sextiles, matching the corresponding CompHalf conventions.

For Figaro the decoder was fitted from the local raw trial file, using the
native area ranges (V1 1-512, IT 513-832, V4 833-1024) and the existing V1
exclusions. Best-quartet IT visual responsiveness was recomputed for the
correct channels. The 0.5 visual threshold, RF-localized IT selection, and
existing CompBack100 growth-cone predictors were used. The Figaro RF-to-
object geometry in this predictor uses inferred registered outlines; it
was not revalidated against bitmaps in this analysis. No RFs were moved.
Figaro responses were baseline-subtracted within recording block before
pooling. The in-sample decoder used quartet centering, RF/attention role
signs, alpha 0.25, and the same fixed regularization rule as the CompHalf
Figaro decoder. Late decoder-score contrasts were checked against the
sum of the site contributions.

For each animal and area, groups have separate amplitude and t50, and
share a single sigmoid time constant. Fits use the unsmoothed curves in
80-450 ms; the shared amplitude ceiling is the maximum of the five-bin
moving-averaged curves within that interval. Error bars are one sample SD
of the valid t50 values from 1,000 fixed-weight site-bootstrap draws. The
ceiling is recomputed in each draw. Open symbols are the nearest IT group,
which is not included in the IT regression. An x marks a point estimate
outside the fit window; it is retained for comparison with the CompHalf
regression convention, but should not be read as an observed latency.

The slope table contains unadjusted two-sided percentile-bootstrap
p-values with a plus-one correction, and 95% percentile intervals. These
are exploratory in-sample results; no direct test of the difference
between monkeys or datasets is implied.
