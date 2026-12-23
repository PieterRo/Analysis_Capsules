# GridHalf versus CompHalf attention latency

The two datasets were analysed separately. No joint slope, pooling across monkeys,
or statistical test of the difference between datasets was computed.

- Grid: `back_grid_half_NEW1`; 104 distinct layouts per monkey, each with a
  matched pair of target roles. Minimum two trials per role. Nilson: 103 eligible
  pairs and 4,647 trials (intact-only: 59 and 2,669). Figaro: 102 pairs and 3,350
  trials (intact-only: 59 and 1,840). Trials were combined across recording days
  within each layout; all 103 Nilson pairs and 65/102 Figaro pairs had both roles
  recorded on at least one common day. The remaining Figaro pairs rely on
  across-day comparisons.
- The stimulus-code masks were checked against the original bitmaps. Fixed
  THINGS RF centres, not newly fitted RFs, were used. A site-layout was assigned
  only if the RF centre fell on exactly one animal. The Figaro V4/IT site map and
  existing Figaro V1 quality exclusions were applied. Visual thresholds were
  0.7 in Nilson and 0.5 in Figaro. Grid RF-site counts for V1/V4/IT were
  190/74/60 in Nilson and 106/84/66 in Figaro; Nilson IT had 95 responsive sites
  eligible for fitting weights, of which 60 contributed RF-localized scores.
- Weight estimation used 300-499 ms (the last recorded sample was 499 ms). The
  in-sample elastic-net and site-d-prime analyses kept the CompHalf conventions
  as far as the two-role grid design allowed. Nilson used pooled distance
  hextiles; Figaro used within-layout distance ranks. The intact-only version
  re-estimated weights on intact layouts, keeping the visual selection and
  distance assignments. Time courses use 10-ms bins.
- A shared-slope sigmoid was fitted to the six curves over 80-450 ms.
  Latency t50 is the half-rise time. Regressions use the actual median
  growth-cone distance for each group, not the ordinal bin number. IT bin 1
  was excluded from the primary slope, but all six estimates and the all-six
  slope are included. Intervals are percentile 95% site-bootstrap intervals,
  based on 300 draws with fixed weights for Grid. They do not correct for
  multiple comparisons and do not rescue t50 estimates outside the fit window.
- Grid used the THINGS calibration (28.9 and 26.9 px/degree). CompHalf values
  were kept exactly as archived (Nilson: CompHalf grid latency checkpoint;
  Figaro: Figaro CompHalf area correction). The slope CSV includes the Grid
  slope obtained using distances under the older CompHalf calibration with
  grid-bin membership and t50 values unchanged. It is a scale check, not a
  new fit. Distance coverage and bin placement differ between experiments.

`Grid_vs_CompHalf_slopes.csv` includes the primary and all-six slopes, bootstrap
intervals, site counts, sampled distance ranges and counts of t50s outside
the fit window (among all six bins and among those used for the primary slope).
`Grid_vs_CompHalf_six_bins.csv` includes the individual group medians and t50s.
Open markers in the slope plots indicate that at least one primary t50 lies
outside 80-450 ms. Fit diagnostic plots show measured curves (solid), fitted
curves (dashed), the fit interval (grey), and in-window fitted t50s (vertical).

MATLAB entry points: `Build_GridHalf_Growth_Cone_Predictors` and
`Fit_GridHalf_Attention_Latency` (all/all and intact/intact for N and F).
Python: `cache_grid_half_responses.py` and
`export_grid_half_latency_comparison.py`. The time/bin cache was validated
against server raw data, including an independent trial-mean spot check.
The export independently checks the primary regression against the six-bin
tables. No original figures or source data were overwritten.
