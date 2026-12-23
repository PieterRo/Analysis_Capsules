# Comp_back100: interareal RF-aligned attention-decoder correlations

The three elastic-net logistic decoders use 300–499 ms activity and one
shared anatomical sign rule: RF centers falling exclusively on the monkey
enter with a positive sign, RF centers falling exclusively on the crocodile
enter with a negative sign. Background and overlap entries are zeroed for
that site and layout. The readout discriminates the attended animal (positive
for monkey), with no separate estimation by animal identity. After prediction
the crocodile-target scores are multiplied by minus one, so scores from
either target identity are on a target-evidence axis. The same fitted weights,
centering and scaling are applied to the prestimulus window (-200 to 0 ms).
No baseline from the same trial is subtracted from the late response.

RF membership was computed from the mapped THINGS RF centers and the
unoccluded animal outlines in the previously bitmap-validated poses.
Nilson's reconstructed center memberships reproduced the saved RF assignment.
Figaro uses the corrected native ranges V1 1–512, V4 833–1024, IT 513–832.
The global site QC exclusions were applied. Training-only visual response
selection used thresholds of 0.7 (Nilson) or 0.5 (Figaro) in units of baseline
SD. In V1/V4 the criterion uses mean early/late responses on each animal;
in IT it is the best-quartet early/late response. The thresholds are not
tests of attentional modulation.

The five outer folds keep all trials for each exact stimulus in a recording
block together. Splits distribute these cells across folds within each
quartet. The early/late visual gate and feature preprocessing were refit
within each training split; the penalty was chosen by three inner folds
on the training data (elastic-net mixing parameter 0.25). The model uses a
zero intercept to preserve the symmetry of the signed axis.

We subtract each area's score mean within exact stimulus and recording
block after held-out prediction, separately for both windows. The same
fold weights apply to all repeats in each residual group. We omit singleton
cells from both correlations and calculate Pearson r across all remaining
matched trials, pooling target identities and backgrounds. Error bars are
percentile 95% intervals from 20,000 layout bootstraps of the fixed
predictions. The summary includes the paired late-minus-prestimulus contrasts.

Attended and foreground animal are confounded. The prestimulus result measures
coupling along the later decoder axes before stimulus onset, not prestimulus
decoding of the upcoming animal.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/rf_attention_noise"
qc="$HOME/Projects/Analysis_c/core/decoding/analysis_site_exclusions.csv"
for a in N F; do
  OPENBLAS_NUM_THREADS=2 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 decode_rf_attention_noise.py "$w" "$out" "$qc" --animal "$a"
done
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 render_rf_attention_noise.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

The large trial-window caches and source recordings stay on the analysis machine.
