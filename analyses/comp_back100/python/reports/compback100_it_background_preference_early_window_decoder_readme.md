# Comp_back100 IT city/forest decoder

The inputs are the native IT sites (256 Nilson, 320 Figaro) and correct
Comp_back100 trials (1,920 Nilson, 2,880 Figaro). No site was selected for
background tuning. The analysis uses the same five stimulus-repeat folds as
the preceding pRF analysis: both training and test contain the same layouts,
but not the same trials. The 40–240 ms input is the activity averaged over
that window minus the same trial's baseline (-200–0 ms in the original cache).

Each condition matches animal layout, attended animal, and recording block.
City and forest have equal total weight within each matched condition, with
block weight proportional to the smaller of the two background counts. The
two attended animals and the layouts receive equal weight. Unmatched trials
receive zero weight in fitting and scoring. Centering uses a shared, weighted
training mean for the two backgrounds at each layout and attended animal.
Where a sparse training split lacks a block match for a layout and target,
only its centering falls back to pooling across training blocks; those trials
are not used to fit coefficients.

The logistic regression uses an elastic net (mixing parameter 0.25). Its
penalty is chosen by held-out log loss across the four remaining repeat folds
inside each training split. Feature scaling and centering are independently
fit for each inner split. For the time course, we reapply the early-window
coefficients, scales and intercept to held-out 20-ms responses, after
subtracting the same trial baseline and a training-only center for that bin.
Positive decoder scores favor city. Shading is one SD of 5,000 layout
bootstraps conditional on the fitted models. The CSV also contains the 95%
bootstrap intervals. Empty `time_ms` denotes predictions based on the
averaged 40–240 ms response rather than a single 20-ms bin.

This tests discrimination of the two images on new repeats of familiar
layouts, not generalization to new layouts or new city/forest scenes.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/it_background_decoder"
OPENBLAS_NUM_THREADS=3 PYTHONPATH="$w" /opt/anaconda3/bin/python3 decode_it_city_forest.py "$w" "$out"
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 render_it_city_forest.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

The scripts use the existing Comp_back100 logs, raw responses, trial
assignments and caches on the analysis machine; large inputs are not
duplicated with the figure.
