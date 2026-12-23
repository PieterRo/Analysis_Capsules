# Comp_back100: noise correlation of the IT animal decoder with V1/V4 sites

The IT score is positive for attend-monkey and negative for attend-crocodile.
It is the IT-only, ungated 300–499 ms readout from the Fig. 2a-style
trial-repeat analysis, not a pooled decoder containing V1/V4 activity.
The saved held-out logits are reconstructed before the residual analysis.
For noise correlations, subtract the mean activity within each exact
stimulus and recording block, and omit singleton cells (1,559 Nilson and
2,880 Figaro trials remain). Project the IT neural residuals with the trial's
held-out logit weights to avoid mixing fold-specific centering offsets.
Remove any remaining score mean within the same cell. The fixed-axis
sensitivity uses the all-data IT attention readout from the Fig. 2d analogue.

For each V1/V4 site, correlate its trial residual with the IT score
residual separately in layouts with the RF centre on the monkey or the
crocodile. Exclude both background and overlap; keep only sites with at
least 20 contributing repeat trials in both RF conditions. The main
comparison pools attended identities and backgrounds, keeping the IT score
sign fixed. Additional rows condition on which animal was attended.

All includes every eligible mapped V1/V4 site after channel QC, regardless
of visual responsiveness. A and N reuse the site labels from the prior
same-animal analysis of visually responsive sites: A has late target
enhancement at nominal p < .05; N has no significant effect. The Responsive
rows restrict the all-site estimate to that initial visual gate.

Bars back-transform mean Fisher-z correlations. SEMs and contrasts
resample both sites and stimulus layouts (10,000 paired bootstraps).
Differences are tested on the Fisher-z scale using a centred two-sided
bootstrap, with Holm correction across the 12 main RF-condition contrasts
and, separately, the four direct A-versus-N contrasts. Training is
conditional on the existing fitted IT decoders. Foreground and attention
are confounded, and noise correlation does not imply direction of influence.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/it_decoder_rf_animal_noise/rerun"
mkdir -p "$out"
OPENBLAS_NUM_THREADS=3 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/it_animal_decoder_site_noise.py "$w" "$out" source/analysis_site_exclusions.csv
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/render_it_animal_decoder_site_noise.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

Previous decoder fits and large trial caches remain on the analysis machine.
