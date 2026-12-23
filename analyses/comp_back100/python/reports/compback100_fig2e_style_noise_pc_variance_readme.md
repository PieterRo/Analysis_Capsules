# Comp_back100: decoder-score variance captured by leading noise PCs

This follows the training-correlation estimator in manuscript Fig. 2e.
We reuse the five verified trial-repeat folds and the saved **pooled**
background and attention readouts; the readouts are not refitted for this
analysis. The original held-out decoder logits are independently
reconstructed from the weights and training centres before the PCA run.

The analysis uses the same matched trials as the Fig. 2d analogue (1,324
Nilson, 2,880 Figaro). For each fold, the noise data are the 300–499 ms
responses after subtracting the exact stimulus-by-recording-block mean
estimated from training trials. All evaluated cells have a training mean.
We divide by the training residual SD of each site and fit the PCA to
that residual correlation matrix. The population is the union of the
candidate sites of the two decoders in that fold, 836 sites in Nilson
and 691 in Figaro. It is the same population and PCA for both readouts.

For each held-out layout we express the effective weights in standardized
noise coordinates (raw coefficients times their training residual SDs).
The gates are applied before projection: background uses only RF centres
on the background; attention uses RF-switched V1/V4 and ungated IT. The
variance share is the sum of eigenvalue times squared weight projection
for the leading PCs, divided by the corresponding total over all PCs.
Contributions and denominators are summed across held-out trials and folds
before taking the ratio. This uses training noise variance and the held-out
layout mix, rather than estimating the covariance on the held-out trials.
The CSV also includes the direct held-out check, calculated as 1 minus
the variance of the score remaining after subtracting the PC contributions,
divided by the full held-out residual-score variance.

Shading: 95% intervals from 1,000 paired layout bootstraps. The same layout
draw resamples training and held-out contributions across folds. The PCA
and residual SD are refitted in every draw; decoder coefficients stay
fixed. The first-10-PC contrasts use centred two-sided bootstrap tests
with a finite-resample correction, adjusted by Holm across the two
monkeys. Exact curves and the direct check are saved up to PC 30; the
bootstrap intervals are calculated through PC 10.

This compares alignment of the two readouts with shared noise. It does not
identify the cause of the fluctuations. The readouts also differ in
training window and RF gating, mirroring the Comp_back100 accuracy panel.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/compback100_fig2e/rerun"
mkdir -p "$out"
for a in N F; do
  OPENBLAS_NUM_THREADS=3 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
    source/compback100_noise_pca_variance.py "$w" "$out" \
    source/analysis_site_exclusions.csv "$a" --draws 1000
done
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/render_compback100_fig2e.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

Previous decoder fits and large trial caches remain on the analysis machine.
