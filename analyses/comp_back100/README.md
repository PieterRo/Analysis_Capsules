# Figaro comp_back100 baseline caveat

Figaro comp_back100 combines recording blocks 6 and 7, whose spontaneous
activity differs at some sites. Determine the spontaneous mean separately
for each site and block before pooling baseline-subtracted responses across
blocks. A single pooled spontaneous mean can create apparent attended-animal
preference when the two conditions contain different proportions of trials
from the blocks. Keep the original pooled-baseline IT preference output as an
audit, not as the inferential result. The block-balanced analysis is a separate
sensitivity check; it is not the same operation as per-block subtraction.

For the IT attended-animal preference rerun, retain the existing SNR > 0.5
site cohort, matched quartet/background structure, 300-500 ms response window,
and quartet sign-flip permutation with FDR correction. This isolates the
effect of correcting the spontaneous baseline; visual-responsiveness selection
itself has not yet been recomputed with block-specific baselines.
