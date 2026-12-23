# Comp_back100: background and attention decoder residual correlations

This is the Fig. 2d analogue, using fixed decoder axes for correlations, not
using the held-out accuracy scores from Fig. 2a. Each model is refit on all
eligible training trials at the modal penalty across its five earlier
trial-repeat fits (smaller C in a tie). The fitting window is 40–240 ms for
background and 300–499 ms for attention. The background weights come from
the prior baseline-corrected, RF-background-only analysis. The attention
weights use RF-sign-gated V1/V4 and ungated native IT, as in the paired
Comp_back100 accuracy panel. These are distinct masks and recording-site
populations; the comparison is of the readouts, not a pure manipulation of
task information with the same sampled RFs.

For the correlation, both readouts are applied to the same neural residuals
in the same response window. We calculate each site's residual from the mean
within exact stimulus and recording block, after taking the trials shared
by the background and attention analyses. Only trials with positive weight
in the background design are eligible, and singleton cells are excluded.
Pearson correlations give equal weight to all remaining trials. There are
1,324 trials in Nilson (79 layouts) and 2,880 in Figaro (30 layouts).
There is no per-trial baseline subtraction during scoring; this ensures the
two sets of decoder weights project the identical late neural residuals.
Because the weights and gates are fixed within a cell, this is equivalent
to subtracting the exact stimulus-by-block mean from the decoder scores.
Scores pool the two attended animals and the two backgrounds.

Error bars are one upward SEM from 20,000 layout-cluster bootstrap draws.
The same draws are used for attention and background; the table includes
their paired difference, percentile interval, two-sided bootstrap tail
p-value with a finite-resample correction, and Holm correction across the
six area-pair-by-monkey tests within each time window. The tests are
conditional on the fixed fitted axes. The table also includes the early
40–240 ms and prestimulus -200–0 ms scores on the same trials and axes.

The fixed axes here are distinct from the trial-repeat cross-validation of
the decoding accuracies. Background discrimination concerns the particular
city and forest images; attention remains confounded with foreground.
The new panel uses Fig. 2d's ochre and blue palette without changing the
manuscript figure.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/compback100_fig2d/rerun"
mkdir -p "$out"
OPENBLAS_NUM_THREADS=3 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/compback100_decoder_noise_fig2d.py "$w" "$out" source/analysis_site_exclusions.csv
/opt/anaconda3/bin/python3 source/render_compback100_fig2d.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

Previous decoder fits and large trial caches remain on the analysis machine.
