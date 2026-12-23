# Comp_back100: pooled V1+V4+IT background decoder

One elastic-net logistic decoder per monkey uses the concatenated V1, V4,
and IT trial responses, with their corrected native channel assignments.
Only mapped RF centres outside both full animal silhouettes contribute in
each layout. The mask excludes the overlap as well as both animals and
remains identical for city and forest, both targets, and all time bins.
This tests RF-centre positions, not the full spatial extent of the RFs.

The pipeline uses the same inputs and five trial-repeat folds as the V1/V4
background-only analysis. It retains 79 Nilson and 30 Figaro layouts with
background coverage in all three areas, the same subset as V1/V4. Trial
weights balance backgrounds within layout, target, and block. Inputs are
40–240 ms responses minus the same trial's -200–0 ms activity. The penalty
is selected in inner folds and all centering and scaling parameters are
computed from training trials. Zero-masked features are stored sparsely
for fitting. Fixed coefficients transform held-out 20-ms responses, with
bin-specific centering from training trials. Positive scores favor city.

The lower panels show pooled accuracy and the earlier background-only V1
and V4 time courses on the same trials. The early-window comparison uses
paired layout bootstraps of the saved held-out predictions. Shading is
one bootstrap SD for the pooled fits. The earlier IT-only fit is not a
matched reference because it used all native IT sites, without this RF mask.
This analysis discriminates the two specific backgrounds on trial repeats
of these layouts; it does not test scene-category generalization.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/all_areas_city_forest_background/rerun"
mkdir -p "$out"
for a in N F; do
  OPENBLAS_NUM_THREADS=2 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
    source/decode_v1_v4_city_forest_background.py "$w" "$out" \
    source/analysis_site_exclusions.csv "$a" all
done
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/render_pooled_background_decoder.py "$out" "$w/v1_v4_city_forest_background" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

The existing recordings, verified poses, and trial caches remain on the analysis machine.
