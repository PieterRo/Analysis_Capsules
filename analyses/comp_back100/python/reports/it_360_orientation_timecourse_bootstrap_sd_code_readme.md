# IT orientation time courses, bootstrap SD

Same 360-degree repeat-cross-validated fits and same 4,000 paired
layout-and-site bootstrap draws as the previous time-course figure.
The bands show each point estimate ± one sample SD of its bootstrap
distribution. For the lower panels, compute the attended-minus-unattended
difference within each draw and then take its SD; do not combine marginal
SDs as though the conditions were independent.

The CSV keeps the previous percentile interval columns for verification
and adds `bootstrap_sd`. The plotted curves, axes, folds, and model are
unchanged. See the neighboring `IT 360 orientation timecourse` README
for inputs and run order. The updated fit script adds the SD column;
use `--band sd` with the updated renderer to draw the new version.
