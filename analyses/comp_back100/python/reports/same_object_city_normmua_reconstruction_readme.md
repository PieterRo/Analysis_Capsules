# City same-object reconstruction

Independent reconstruction of the city-only late modulation maps described in
Jisk Groot's README. Conditions: correct intact trials, city code 2 in
comp_back100 and comp_half, and all correct intact trials in the two city
grid sets. Both target assignments were matched on the exact logged pose.
There was no additional prestimulus subtraction or per-site attention
significance filter. The plotted quantity is target minus distractor in
normMUA, averaged over 200-500 ms. The early check uses 40-100 ms.

Site quality: minimum daily SNR >= 5 and prestimulus SD <= 5 times the
within-area median. RF disks consist of the points inside a unit circle on a
9 by 9 grid. For V1/V4, the center must be on the focal animal only and no
disk point can be on the other animal. For IT, at least 25% of points must be
on the focal animal exclusively and at most one third as many points can be
on the other animal exclusively; the centroid of the accepted points gives
the template location. The radial V4/IT widths use the two THINGS diameters.

Maps are smoothed in each animal's frame (2 template pixels per grid sample;
Gaussian SD 15, 15, and 25 for V1, V4, and IT). The spatial maps pool the
monkeys in proportion to local coverage. Mean effects in the CSV weight
sites equally within a monkey and then monkeys equally. Purple on the
distractor is the sign-reversed target-minus-distractor contrast, not an
independent estimate of suppression. The same validated Nilson comp_back100
reference image is deliberately used for every row so only the data change.

## What is and is not reproduced

Matched layout counts agree with the reference figure: 80/30, 80/30, 51/52,
and 59/59 for N/F. The table distinguishes selected and paired trials; some
grid trials do not have a matched target assignment.

The original Figaro task RF files and grid_rf_frame.mat were not available.
Figaro's non-grid-half V1 centers therefore use the local THINGS maps,
corrected in y and anchored to the logged array placements. For the grid-half
set, scale/mirror choices and per-array shifts were estimated from early
visual activity, independent of the late attention contrast. Arrays with
inadequate early prediction were omitted. The Nilson task RF files and the
documented scale factors were used where available. V4/IT centers were
registered to the reconstructed V1 frame by a trimmed similarity fit.
These differences mean the result is not a site-for-site reproduction.

| Area | Reconstruction, late | Jisk README, late | Reconstruction sites | Jisk sites |
|---|---:|---:|---:|---:|
| V1 | 0.02656 | 0.030 | 398 | 418 |
| V4 | 0.07015 | 0.084 | 217 | 217 |
| IT | 0.05365 | 0.061 | 67 | 67 |

Summary values are descriptive; no bootstrap intervals were computed.
The early V4 mean in back_grid_half_NEW1 was -0.0275, so that row deserves
particular care. Nilson contributes only one IT site to that row.

## Run order

Run `python cache_city.py`, `python sameobj_city.py calculate`, and
`python render_city.py OUTPUT_DIRECTORY` in a writable copy of the source
folder. The cache and observation files are generated locally, not shipped.
