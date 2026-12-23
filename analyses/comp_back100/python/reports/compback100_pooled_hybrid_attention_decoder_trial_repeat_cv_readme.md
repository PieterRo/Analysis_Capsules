# Comp_back100: pooled attention decoder, trial-repeat CV

The inputs and model match the preceding pooled attention decoder. V1 and
V4 responses are sign-aligned using RF position in each layout and
excluded when the RF centre falls on background or overlap. IT uses all
usable channels with fixed layout-independent weights. Target labels use
positive for monkey and negative for crocodile. The elastic-net logistic
regression is fit to 300–499 ms activity and reapplied to held-out 20-ms
bins and the -200 to 0 ms prestimulus window with the same weights,
centres, scale and gates.

The difference from the preceding version is the split unit: the outer
analysis reuses the saved five stimulus-repeat splits from the background
decoder, so every exact image is represented in all five test folds.
Repeats from a stimulus/recording-block cell may occur in multiple folds.
Three inner folds use trial repeats balanced by stimulus to choose the
penalty. Visual selection, feature centering, scaling and model fitting
see only the relevant training set. Performance measures prediction of
new repeats of familiar images. It does not test transfer to new layouts
or to held-out recording blocks.

The figure uses 20-ms bin scores; the CSV's `late` row gives accuracy
from the full 300–499 ms average. Bootstrap SD bands and intervals
resample layouts conditional on the fitted readout. Attended animal
and foreground/occlusion are confounded as in the original analysis.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/pooled_hybrid_attention_repeat/rerun"
mkdir -p "$out"
for a in N F; do
  OPENBLAS_NUM_THREADS=2 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
    source/decode_pooled_attention_hybrid.py "$w" "$out" \
    source/analysis_site_exclusions.csv "$a" --repeat-cv
done
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/render_pooled_attention_hybrid.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf' --repeat-cv
```

Large recording and trial-response files remain on the analysis machine.
