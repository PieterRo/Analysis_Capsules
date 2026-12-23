# Comp_back100 RF-animal noise correlations: factorial analysis

The input is the held-out IT-animal decoder versus V1/V4 site noise correlations
in the original RF-animal plot (300-499 ms, attended identities pooled).
Each of the 692 A- and N-sites contributed one signed correlation per RF
animal. The crocodile-RF correlations are not sign-reversed. Site pairing and
the minimum of 20 eligible trials per RF animal were unchanged.

The response was Fisher-transformed r. The model included the full factorial
RF animal (monkey image vs crocodile image), area (V4 vs V1), and class (A vs N),
plus fixed effects for recording monkey and recording monkey by RF animal.
The same site's two observations shared a random intercept. Fixed-effect
contrasts use centered coding (-0.5/+0.5). In particular, RF:Area and RF:A_vs_N
measure the change in the monkey-image minus crocodile-image gap, not the
change in average signed correlation across the two RF conditions.

The fitted random-intercept variance was on the zero boundary. Use the paired
bootstrap for inference rather than the nominal mixed-model Wald tests. In
each of 10,000 bootstrap replicates, layouts were resampled in common across
sites and both RF conditions within each recording monkey. Sites were resampled
as pairs within each recording monkey, area and class. The fixed effects were
recomputed from the bootstrapped Fisher-z correlations, conditional on the
original weights and group labels. The CSV includes two-sided centered
bootstrap p-values and unadjusted percentile confidence intervals. Holm
correction covers the seven factorial terms; the recording-monkey terms are
adjustment terms and are not part of this family.

Run `model_it_rf_animal_noise.py CACHE_ROOT QC_CSV ORIGINAL_SITES_CSV OUTPUT_CSV`
with the existing Comp_back100 caches; its dependencies are in the original
plot's source bundle.
