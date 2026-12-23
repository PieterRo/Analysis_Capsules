# Figaro CompHalf area correction

The original Shapes server script `growth_cones_MUA_half_IT.m`, dated
September 2025, assigns Figaro V1 to 1-512, IT to 513-832 and V4 to
833-1024. This is also the assignment in Jisk's SameObj documentation.
The decoder files saved 29 September 2026 already used different groups.
The archived V4 decoder contained 38 anatomical IT sites and no V4 sites;
its RF-only IT decoder contained 23 IT sites and 96 V4 sites.

The local CompHalf file was compared with the server original. Trial metadata,
the time axis, and 70 sampled raw values for each of the 1,024 channels
matched exactly at the same indices; the per-channel signatures were unique.
The problem was the area assignment in the September analysis, not a local
channel shuffle or a difference between the CompHalf and grid data.

Corrected computations are in `results/FigaroCompHalfNativeAreas` under the
Analysis_c workspace. The original data and archived outputs were not
overwritten. The window definitions, thresholds, provisional RF geometry,
quartet grouping, sigmoidal fit and site bootstrap were retained. V1's
anatomical allocation did not change; the current global site exclusions
apply to all areas, so the regenerated V1 result is not necessarily equal
to the pre-QC export from September. See the channel audit for exact counts.
The RF-on-object assignments, growth-cone distances, active cues and
object transformations match the archived Figaro CompHalf arrays at
every channel and quartet, including missing entries. No RF was moved.

`Figaro_CompHalf_corrected_slopes.csv` reports the slope in ms per growth
cone, fixed-weight site-bootstrap confidence intervals, and the all-six-bin
slope. The primary IT slope omits bin 1, as before. The archived and corrected
area assignments are listed separately in the channel audit.
`Figaro_CompHalf_corrected_six_bins.csv` gives the fitted half-rise latencies.
The figure shows intact and chimera together, using in-sample weights as in
the original pipeline. Only successfully completed variants appear in the
tables. No Figaro V4/IT slope from grid was calculated or pooled here.

## Scope check of earlier analyses

- The saved Figaro capsule site lists for the Fig. 1e response time courses,
  Fig. 1g latency results, and the attention and color inputs used for
  Fig. 2a/d all match the native channel ranges. The tested V4 decoder
  lists have 63 sites (900-1024); tested IT lists stay within 513-832.
  This is an artifact check for these outputs, not a review of every
  earlier capsule analysis.
- Figure 3e (capsule thickness, 4.5-8.5 degrees) was checked separately.
  We matched the saved RF-distance signatures to physical channels and
  reproduced the input trial scores to 1.8e-15. The contributing Figaro
  channels were 73 V1 sites (3-501), 43 V4 sites (902-1024) and 91 IT
  sites (513-832), all in their correct areas.
- The same erroneous ranges were also found in the Figaro CompBack100
  analysis. The saved 2 October 2026 IT attended-animal baseline site
  table has 177 sites: 49 native IT and 128 native V4. The CompBack100
  outputs were not corrected in this CompHalf run.

The corrected all-data elastic-net V1 fit has an extrapolated half-rise
for the farthest bin, beyond the 80-450 ms fitting window. The V4 and IT
fits do not use that V1 point.
