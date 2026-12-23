# Comp_back100 RF-animal noise correlation gap: 50 ms sliding windows

This is the same analysis and site set as the 20 ms figure. Each window
averages raw activity over 50 ms, centered at its midpoint, with starts
from -200 to 440 ms in 20 ms increments. V1 and V4 are shown separately
for each recording monkey, pooling all eligible sites rather than splitting
by A/N label. The original held-out IT decoder weights trained in the late
window are fixed. Stimulus and block residualization, RF assignment, and
trial eligibility are identical to the previous figure.

The curve shows the difference between signed monkey-RF and crocodile-RF
site correlations on the Fisher-z scale. Bands represent plus or minus
one standard deviation of 3,000 paired layout-and-site bootstrap estimates,
not 95% confidence intervals. Adjacent windows overlap; windows straddling
zero contain activity from both before and after stimulus onset.

Run `time_it_rf_animal_noise_sliding.py CACHE_ROOT QC_CSV ORIGINAL_SITES_CSV OUTPUT_STEM --window-ms 50`
then `render_time_it_rf_animal_noise_sliding.py OUTPUT_STEM.csv --font-file FONT_FILE --bootstrap-sd`.
