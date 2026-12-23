# Capsules: V1/V4 noise coupling to the IT attended-color decoder

The IT score is positive for attend-yellow and negative for attend-purple.
The decoder is a weakly L2-regularized logistic regression (C=10) trained
on all correct trials in recording-day/quartet strata with all four
physical color configuration by target side conditions. These four
conditions receive equal weight. It uses 300-499 ms mean activity,
the existing site/day positive-absolute-peak normalization, and the same
functional IT population as the earlier trial-CV decoder, without RF gating.
No V1 or V4 channels enter the fit. Decoder fitting and scoring use the
same repeats; the correlations are between disjoint recording populations
and are descriptive of this all-trial readout, not held-out predictions.

V1/V4 RF assignment follows the original capsule mask data. Overlap and
background RFs do not count. A-site means significant positive target
modulation (nominal p < .05) in the established site analysis. N-site means
not significantly modulated (p >= .05). Both RF colors share the same
sites within each panel, monkey and A/N stratum, requiring at least 20
usable repeats of each RF color. Attentional status of the RF capsule is
pooled. Recording-site and site-session QC exclusions are applied.

Pearson correlations use score and raw lower-area activity residuals
within exact stimulus and recording block (or recording day in Figaro,
whose trial export lacks a separate block field). Singleton cells are
excluded. Site correlations are averaged on the Fisher-z scale and
back-transformed. Error bars show the SD of 10,000 paired site-and-layout
bootstrap estimates, on the r scale, conditional on the fitted decoder.

To reproduce, run the archived attended-color input export and
`export_capsule_lower_roles(OUTPUT_DIR)` from the MATLAB repository.
Then run `capsule_color_noise.py ATTENDED_COLOR_INPUT_DIR OUTPUT_DIR` and
`render_capsule_color_noise.py OUTPUT_DIR --font-file FONT_FILE`.
