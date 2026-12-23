# Comp_back100: pooled V1/V4/IT attention decoder

One elastic-net logistic decoder per monkey reads the concatenated V1, V4,
and IT responses. The target label is + for attend-monkey and - for
attend-crocodile. This is only a score sign convention, not a split into
different decoders for the two animals.

The features use the previous Comp_back100 RF-based attention decoder
preprocessing. With z denoting a training-quartet-centred, scaled response,
the score is the sum of beta times g times z. For V1/V4, g is +1 if the RF
centre falls only on the monkey, -1 if it falls only on the crocodile, and
zero if it is on background, in the overlap, or invalid. This mask depends
only on the layout, not on the target label or the background. The visual
response gate is fitted on the training data (Nilson 0.7 and Figaro 0.5
baseline SD). IT uses all finite native channels with nonzero training
variance, with g fixed to +1 across every layout. IT has no RF requirement
or visual/attention preselection. The global site-QC exclusions apply.
The elastic-net coefficients themselves are not constrained in sign.

As in the separate-area attention analysis, the five outer folds keep all
repeats of an exact stimulus in a recording block together. The inner
three-fold selection chooses the elastic-net penalty by validation log
loss (mixing parameter 0.25). The fits use the 300–499 ms samples and have
no intercept. The same fitted coefficients, gating, centres and scales are
applied to the prestimulus window (-200 to 0 ms) and to 20-ms bins. All
correct trials are used for accuracy. Error shading is one SD of 5,000
layout-level bootstrap samples conditional on the fitted models.

Attention and foreground/occlusion are confounded. An ungated IT weight
allows the readout to use attended-animal information without assigning
an RF to the animal; it does not demonstrate that a site is invariant to
RF position. This is not a generalization test on novel stimulus layouts.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/pooled_hybrid_attention/rerun"
mkdir -p "$out"
for a in N F; do
  OPENBLAS_NUM_THREADS=2 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
    source/decode_pooled_attention_hybrid.py "$w" "$out" \
    source/analysis_site_exclusions.csv "$a"
done
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/render_pooled_attention_hybrid.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

The existing raw recordings, pose verification and trial caches remain on
the analysis machine.
