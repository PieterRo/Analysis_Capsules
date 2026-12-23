# Exploratory p < 0.05 map overlays

The top row of each PNG is the previous all-four map on shared RF coverage,
with the same reference image and color limits. The lower row keeps its
original colors wherever a local two-sided nominal p-value is below 0.05.
Values elsewhere are not deleted from the underlying maps.

The local test is a spatially weighted site-level t approximation. Repeated
measurements of a recording site are combined over layouts and datasets
before the test; Nilson and Figaro channel IDs are distinct. The weighted
test requires an effective sample size of at least five sites. It is
evaluated on a four-template-pixel grid and projected to the reference
image. Areas of low shared coverage are not tested for the display.

The d-prime row retains the original late attention-significant site
selection. Its local nominal p-values are post-selection descriptions,
not an independent test of the attention effect. Neither map is corrected
for multiple spatial tests or for dependence among simultaneously recorded
sites. These are exploratory overlays, not a trial-permutation result or
evidence for individual significant spatial clusters.
