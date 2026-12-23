# Comp_back100: background-only city/forest decoding in V1 and V4

The readout uses native V1 or V4 channels and the established site-QC
exclusions. One mapped RF centre can contribute in some layouts and not
others. For each layout, centre positions falling inside either of the
bitmap-verified full animal silhouettes are masked, including their overlap.
Centres on the background are retained. The mask is identical for both
foreground assignments and backgrounds of the quartet and for all times.
No site was selected for its responses. This is a centre criterion, not a
test that the full extent of the RF avoids the animals.

The two areas use the same layouts within monkey. A layout is dropped if
either area has no usable background RFs. One layout is dropped in Nilson
(79 retained); all 30 Figaro layouts are retained. Retained layout IDs in
the predictions are renumbered consecutively; the ordered coverage CSV
preserves the original layout IDs.

We reuse the IT decoder pipeline: elastic-net logistic regression fit to the
40–240 ms response minus each trial's -200–0 ms baseline, five held-out
trial-repeat folds and inner-fold penalty selection by log loss. Training
centering and scoring balance forest and city within layout, attended animal
and recording block. Any masked feature is zero both before and after the
group centering, since the mask is constant within layout. The same trained
weights and scale are applied to held-out 20-ms bins; bin-specific centering
uses only training trials. Above-zero scores favor city. Shading is one SD
of 5,000 layout bootstraps conditional on the fitted models.

The earlier IT decoder used all native IT sites, not this RF mask. The two
images are fixed in the task: the measured discrimination does not
establish generalization to other forest/city scenes.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/v1_v4_city_forest_background/rerun"
mkdir -p "$out"
for a in N F; do
  for area in V1 V4; do
    OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
      source/decode_v1_v4_city_forest_background.py "$w" "$out" \
      source/analysis_site_exclusions.csv "$a" "$area"
  done
done
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/render_v1_v4_city_forest_background.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

The existing raw recordings, pose verification and trial caches remain on
the analysis machine.
