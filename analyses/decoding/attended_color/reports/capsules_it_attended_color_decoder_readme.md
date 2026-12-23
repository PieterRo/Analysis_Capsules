# Capsules: IT attended-yellow versus attended-purple decoder

The readout is the signed held-out logit, with positive scores favoring
attend-yellow. We used the established functional IT population and site
QC in each monkey, including sites without mapped RFs; RF position was not
used to select, sign-flip, or gate features. We applied the established
site-by-day absolute-peak correction, and excluded site-days contributed
zero after centering. Only correct trials were used.

The physical yellow/purple assignment and target side form four conditions
within each stimulus quartet. Each day/quartet contributed only if all four
conditions had at least two repeats. Each of the four conditions had equal
weight in training and in the pooled held-out estimates. This balances
physical color configuration and target side separately for each label.
Target color is their interaction, and target and overlap color covary in
the stimuli. This is a decoder of the target-color condition, not proof of
pure feature attention independent of the stimulus overlap.

Five outer folds hold out trials, not whole stimulus quartets. The held-out
response for each trial was scored exactly once. Within the outer training
data, three-fold trial-repeat CV selected the logistic elastic-net penalty
(L1 ratio 0.25). For inner validation, only strata with repeat support in all
four conditions were used; other outer training strata stayed in inner
training for all three folds. Training-fold per-day/quartet means were
estimated with equal condition weights and subtracted from the data, then
features were scaled by the weighted training SD.

The models were trained using 300-499 ms mean activity and then applied
without refitting in 10 ms bins. The time-course curves use the raw linear
logits; no class-specific baseline was removed. Accuracy in the plot is
the condition-balanced held-out accuracy for the 300-500 ms score,
using a zero-logit decision threshold. Shading is one SD of 3,000
quartet-bootstrap estimates of each curve, conditional on the fitted
decoders. Cross-validation assesses repeat-level performance, not
generalization to new stimulus quartets.

To reproduce, run `export_capsule_attended_color_inputs(OUTPUT_DIR)` in
MATLAB from the repository, then `decode_capsule_attended_color.py OUTPUT_DIR`
and `render_capsule_attended_color.py OUTPUT_DIR --font-file FONT_FILE`.
