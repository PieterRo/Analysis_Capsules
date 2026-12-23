# CompHalf and grid attention latency checkpoint

The original CompHalf analysis is reproducible on this Mac. The extra
back_grid_half_NEW1 dataset has local normalized trial responses, trial
metadata, stimulus logs and bitmaps, but the original-method grid fits are
blocked by missing inputs. No grid latency, grid slope, common slope or
cross-dataset bootstrap is reported.

## What is available

| Animal | Grid recording dates | Trials in local table | Intact | Chimera | Same-day layout match |
|---|---|---:|---:|---:|---:|
| Nilson | 2025-02-11 and 2025-02-12 | 4,671 | 2,693 | 1,978 | 4,671 |
| Figaro | 2025-02-11 to 2025-02-14 | 3,394 | 1,862 | 1,532 | 3,343 |

The local trial tables contain only correct trials. Layouts are matched on
the recorded design fields and registered cue coordinates. The 51 Figaro
trials without a same-day log match had a unique same-design match in
another day's log; these have not been treated as independently confirmed
same-day layouts. Both recorded channel axes contain 1,024 entries. Equal
channel numbers alone do not verify a usable shared recording site across
CompHalf and grid sessions.

## What is still needed

- The raw grid trial file for each monkey, with ALLMUA, ALLMAT and tb,
  or a lossless inverse of the grid normalization by site and day. The
  local grid files contain normMUA, SNR and lats, not ALLMUA.
  The CompHalf methods use raw trial amplitudes and pooled spontaneous
  moments. A normalized trace and an SNR ratio do not determine the
  relative original amplitude scale across recording days. An analysis
  using day-standardized grid responses would be a different analysis.
- The validated grid RF frame referred to in the SameObj documentation
  (grid_rf_frame.mat or equivalent), its array exclusions, and verified
  RF/site mapping for the comparison. The logs supply stimulus geometry
  and display calibration but do not validate the grid RF centers. Without
  that mapping, both distance eligibility and shared-site resampling are
  unverified.

Once these inputs are in place, the common slope should be fitted within each
monkey, area and weighting method against actual growth-cone distances,
with dataset-specific intercepts. For IT, show all six points but omit bin 1
from the primary slope, and report the all-six slope separately. Use the same
bootstrap draw for a shared site only after its identity is verified.

## CompHalf baseline exports

The tables retain the historical area and site rules. Nilson uses absolute
pooled distance bins, while Figaro uses within-quartet hextiles. The predictor
in the CSV is the median actual distance in growth cones, not the ordinal
bin number. All six points are plotted; open IT points identify the bin
omitted from the primary fit. The slope table contains both versions.

All 12 all/all slopes and the three intact-only Nilson d-prime slopes
matched the archives to better than 1e-6 ms per growth cone when rerun
with the original local MATLAB entrypoints (bootstrap iterations set to zero).
Confidence intervals in the companion table are from explicitly identified
archived runs, not newly computed intervals. They are descriptive and the
decoder weights were fitted in sample. The intact-sensitivity panels use
intact-trained baselines for Nilson. For Figaro, the archived elastic-net
curves were trained on all trials and evaluated on intact trials; the
earlier six-choice report is a separate reference for intact-trained
Figaro values without locally verified per-bin outputs in this checkpoint.
