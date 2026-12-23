# Comp_back100: time course of the RF-animal noise correlation gap

The figure uses the original "All" sets of Comp_back100 V1 and V4 sites in
each recording monkey. Sites were not split or selected by the A/N labels.
Each retained RF could fall on the monkey image in some layouts and on the
crocodile in others. Overlap and background RFs were excluded. Target and
distractor trials were pooled as in the original plot. This is a contrast
between RF-animal conditions, not between attended animals.

Nonoverlapping 20 ms bins span -200 to 500 ms. For each bin and trial, V1,
V4 and IT activity was centered within exact stimulus and recording block.
The IT residual was projected onto the original trial-repeat-fold weights
(trained in the 300-500 ms window), then centered within stimulus and
block again. No decoder was refitted. Correlations were calculated per site
using identical eligibility rules and trial repeats as the original late
analysis. The 300-500 ms result was reproduced by averaging raw activity
before correlation, not by averaging the ten late correlations.

The difference is the mean site's Fisher-z correlation in the monkey-RF
condition minus that in the crocodile-RF condition, on the original signed
IT score axis. The table also gives the two mean correlations back-transformed
to r. Shading is the pointwise 95% percentile interval from 3,000 paired
layout-and-site bootstrap replicates, with the same resample across time.
The window table also contrasts the separately aggregated 300-500 ms and
-200 to 0 ms correlations. The exploratory window comparison p-values are
two-sided and unadjusted; no binwise significance or latency was estimated.

Run `time_it_rf_animal_noise.py CACHE_ROOT QC_CSV ORIGINAL_SITES_CSV OUTPUT_STEM`
then `render_time_it_rf_animal_noise.py OUTPUT_STEM.csv --font-file FONT_FILE`.
The analysis script uses the dependencies in the original RF-animal source
bundle and the original trial data and decoder caches.
