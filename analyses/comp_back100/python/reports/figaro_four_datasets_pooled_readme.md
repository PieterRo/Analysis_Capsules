# Figaro pooled attention d-prime

Exploratory maps for comp_back100, comp_half, back_grid4, and back_grid_half_NEW1.
Only correct, intact trials were kept. Within each set, day, and background or
grid position, the target roles were paired by identical logged geometry.
Repeated pairs were combined by exact pose within each set; each matched pose
needed at least two trials in each role after combining the repeated pairs.

| Dataset | Matched poses | Intact correct trials retained |
|---|---:|---:|
| comp_back100 | 30 | 2880 |
| comp_half | 30 | 1763 |
| back_grid4 | 52 | 4671 |
| back_grid_half_NEW1 | 23 | 560 |

The window means were read from normMUA in all four sets. Signed legacy
normalization was accounted for using the saved SNR sign, then trial means
were expressed relative to that site's prestimulus mean and SD for that set
and recording day. Selection used the pooled visual score > 0.5. V1/V4 scores
were the site's strongest trial-weighted response across the two animals and two
windows (40-240 ms and 300-500 ms), while IT used the strongest matched-pose
mean in either window. Each site needed at least five matched poses with
its RF center on exactly one animal and an uncorrected two-sided paired
attention test at p < 0.05 across its pooled pose contrasts (300-500 ms).

The displayed d-prime fields use the same normalized first- and second-moment
approach as the single-set maps, with sample weights equal to the smaller
trial count of the two states, Gaussian smoothing (15 template pixels), and
the same color range (-0.5 to 0.5). These are not equal-weight averages of four
map images. Neither overlapping RF centers nor background-only RF centers
contribute.

The RF geometry is provisional and uses the THINGS centers as in the
single-set exploration. The main and alternate maps differ only in the
assumed reflection of the secondary animal for the grid-half dataset.
Early V1 activity favored the unmirrored version; this check does not
replace bitmap validation or a dedicated grid RF calibration.

The CSVs count contributing site-pose samples, not independent trials.

To reproduce from the repository root, run `python read_windows.py CACHE`
with CACHE set to the folder containing the two scripts, then run
`python pool_maps.py OUTPUT`. The uncompressed window caches are generated
locally and are not included with the figures.
