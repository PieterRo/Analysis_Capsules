# Target-only city maps and inclusion sensitivity

The target-only maps use correct intact city trials from comp_back100,
comp_half, back_grid4 and back_grid_half_NEW1, pooled across Nilson and
Figaro. Only the displayed target is colored: green means higher normMUA
when that animal is attended, and purple means lower normMUA on that same
animal. The distractor is gray. The two example images are the verified
city pair 302 and 304 from Nilson comp_back100.

The main maps retain the pre-existing daily minimum SNR cutoff of 5.
The sensitivity figure uses cutoffs 3, 5 and 7 on the same trials and
keeps RF geometry, smoothing and the color limits constant within each
area. Sites are included independently in each dataset. A site may
contribute valid observations in multiple datasets, but is counted once
in the pooled site mean, which weights the monkeys equally. The maps
weight local observations by spatial support.

Dataset_contribution_SNR5.csv compares the all-four mean at SNR >= 5
with the mean after dropping each dataset. Positive values mean adding
the dataset raised the pooled mean. The common-sites column isolates
the contrast among sites shared with the other datasets. Coverage is the
mean fraction of the two target masks with Gaussian support of at least
8; the difference in coverage attributable to each dataset is in
fraction units, not percentage points. Values are descriptive.

Window_check_same_data_SNR5.csv compares 200-500 and 300-500 ms for the
same observations and site selections in normMUA. This is a window-only
check, not a conversion to d-prime. The RF calibration remains the
independently reconstructed calibration used in the city analysis.
