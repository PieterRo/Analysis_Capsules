# Comp_back100: target versus distractor noise coupling with fixed RF animal

The analysis uses intact Comp_back100 stimulus layouts in Nilson and Figaro,
with both city and forest backgrounds. V1/V4 RFs were assigned to one animal
per layout by the existing masks and spatial QC; ambiguous and background RFs
were not counted. Site labels are reused from the same-animal noise analysis
(A: significant late target enhancement at nominal p < 0.05; N: no significant
modulation; significantly suppressed sites not included). A and N are descriptive
groups, not a held-out test of the site labels.

The response window was 300-499 ms (the 300-500 ms bin). Site activity was
residualized within exact stimulus and block, dropping singleton cells. The
IT residuals were projected on the saved fold-specific weights from the
IT-only trial-repeat cross-validated animal-identity decoder, then re-centered
within stimulus and block. The all-data fixed-axis readout is a sensitivity
analysis. The decoder score was sign-reversed for crocodile RFs so a positive
correlation always indicates greater IT evidence for the animal in the V1/V4 RF.

The same sites were used across the four conditions (two RF animals by target
or distractor); each site had at least 20 eligible trials and a finite
correlation in each. Site correlations were averaged on the Fisher z scale
and back-transformed for plotting. The paired layout-and-site bootstrap used
10,000 resamples; error bars show bootstrap SEM. The summary CSV has two-sided
centered-bootstrap p-values and unadjusted percentile confidence intervals for
target minus distractor on the z scale. Holm correction covers all 16 held-out
contrasts; fixed-axis p-values are shown without correction. These analyses do
not test the difference between A and N.

Target and foreground status covary in this dataset. The comparison holds RF
identity fixed but does not independently control changes in object visibility
or occlusion when target and distractor are swapped.

Run `it_decoder_target_distractor_noise.py CACHE_ROOT OUTPUT_DIR EXCLUSIONS_CSV`
against the existing Comp_back100 decoder / RF caches. Then run
`render_it_decoder_target_distractor_noise.py OUTPUT_DIR --font-file FONT_FILE`.
