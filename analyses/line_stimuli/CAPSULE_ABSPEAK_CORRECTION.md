# Capsule MUA absolute-peak correction

`Build_Capsule_AbsPeak_Correction('Nilson')` and the equivalent Figaro call
write small `ObjAtt_lines_abspeak_factors_*.mat` files. They do not alter or
copy the large `ObjAtt_lines_normMUA.mat` files.

The original normalization subtracts a site/day-specific baseline and divides
by `max(signal)`, where `signal` is the 25-point LOWESS-smoothed trial mean
after stimulus onset. The corrected divisor is `max(abs(signal))`. Thus a
legacy normalized trial is corrected by `C.factor(site,day)`, equal to the
old divisor divided by the corrected divisor. The saved original SNR is
reproduced from the raw data before a correction table is accepted.

Use `read_capsule_normMUA_abspeak` for trial data. For cached response
summaries, pass `'AbsPeakCorrection', C` to
`load_capsules_struct_exclusion_aware`; it corrects each day-specific mean and
second moment before pooling and applies the existing session exclusions.
Neither entry point changes the original files or the existing site-selection
criteria for normalization. Separately, the summary loader applies the
project-wide channel exclusions in `core/decoding/analysis_site_exclusions.csv`
without renumbering channels. It clears the excluded response rows and sets
their trial counts to zero. This whole-site exclusion is distinct from the
session-specific exclusions.

Analyses that directly read legacy trial data or pooled summaries
remain **uncorrected** until explicitly updated. Do not combine corrected and
legacy responses in one analysis.

Validate each table with `Validate_Capsule_AbsPeak_Correction`. This compares
sampled corrected trials to direct renormalization of the raw trials. The
correction table is a data artifact and is not committed to git.
