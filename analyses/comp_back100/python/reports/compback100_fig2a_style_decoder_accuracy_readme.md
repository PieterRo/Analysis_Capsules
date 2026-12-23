# Comp_back100 decoding accuracy, Fig. 2a format

The two panels show held-out balanced accuracy for separate V1, V4, IT and
pooled V1+V4+IT decoders. N and F are Nilson and Figaro. Geometry, Calibri
text, bar widths, N/F placement, axes and colors follow the archived
`tmp/figaro_siteQC_review/Fig2a_decoder_accuracy_siteQC.svg`.
Error bars are SEMs from 5,000 layout (quartet) bootstrap samples of the
fixed held-out predictions, using common bootstrap draws across areas
within each task and monkey.

- **Background:** city versus forest from the 40–240 ms baseline-corrected
  response. Only mapped RF centres outside both animals contribute in a
  given layout, in all three areas. The plot uses 79 layouts/1,566
  nonzero-weighted trials in Nilson and 30 layouts/2,880 trials in Figaro.
  Background tests are matched by layout, attended animal, and block.
- **Attention:** which animal was attended, from the 300–499 ms response.
  V1/V4 inputs use geometry-dependent RF sign/masking. IT uses fixed
  layout-independent weights and does not require a mapped RF. The plot
  uses 80 layouts/1,920 trials in Nilson and 30 layouts/2,880 trials in
  Figaro. Attended animal and foreground remain confounded.

Both use five trial-repeat folds, with all exact images represented in
each fold and all preprocessing and hyperparameter selection learned
from the relevant training set. Within each monkey and task, all four
bars were verified to use identical prediction trials and fold IDs
(and weights for background). Background and attention use different
time windows and task-specific inclusion/weighting.

The previously verified V1/V4 and pooled background fits, and the pooled
attention fits, were reused. The IT background fit and the three separate
attention fits were generated for this panel. The plotted IT background
bar is not the earlier all-IT, no-RF-mask result.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/compback100_fig2a/rerun"
mkdir -p "$out"
for a in N F; do
  MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
    source/decode_v1_v4_city_forest_background.py "$w" "$out" \
    source/analysis_site_exclusions.csv "$a" IT --window-only
  MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
    source/decode_compback100_attention_areas.py "$w" "$out" \
    source/analysis_site_exclusions.csv "$a"
done
/opt/anaconda3/bin/python3 source/render_compback100_fig2a.py "$w" "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

Previous decoder predictions and large response caches remain on the analysis machine.
