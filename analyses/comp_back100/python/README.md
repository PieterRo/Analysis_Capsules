# CompBack100 Python replay

This directory records the analysis and figure entry points used for the
December 21-23 CompBack100 work. The original, dated figure handoffs are
preserved under [reports](reports). They describe the original archive
layout, not paths or outputs that are included in Git.

Use the existing project Python environment (tested with Python 3.12,
NumPy, SciPy, h5py, scikit-learn, statsmodels, Pillow and Matplotlib).
The CompBack100 geometry and trial readers default to the project Dropbox
layout; use `PAOLO_PAPER_ROOT` and `PAOLO_DATA_ROOT` to override those roots.
The city-cache builder also accepts `SAMEOBJ_CITY_CACHE`. The two four-dataset
map implementations are kept in separate animal directories because their
input logs and pose corrections are different.

## Decode attended identity

Run from the repository root with a local cache directory and a fresh output
directory. The cache root must contain the audited `compback100_pose_verified.csv`,
`compback100_prf/CompBack100_pRF_mask_audit.csv`, matched trial caches under
`rf_attention_noise/` and the native IT caches named by
`test_it_background_preference.py`. Use the verified archived artifacts, not
an unverified grid geometry or a substitute trial set. The raw recordings,
verified manifests, fitted outputs and caches are deliberately not committed.

```sh
python analyses/comp_back100/python/decode_site_balanced_identity.py \
  "$CACHE_ROOT" core/decoding/analysis_site_exclusions.csv "$BALANCED_OUTPUT"
python analyses/comp_back100/python/decode_distant_background_attended_identity.py \
  "$CACHE_ROOT" core/decoding/analysis_site_exclusions.csv "$BACKGROUND_OUTPUT"
python analyses/comp_back100/python/decode_distance_binned_attended_identity.py \
  "$CACHE_ROOT" core/decoding/analysis_site_exclusions.csv "$BALANCED_OUTPUT" "$DISTANCE_OUTPUT"
python analyses/comp_back100/python/render_distance_binned_attention.py \
  "$DISTANCE_OUTPUT" --font-file "$CALIBRI_TTF"
```

Both distance entry points accept a geometry-only preflight
(`--coverage-only` for the single cutoff and `--geometry-only` for the binned
analysis). The analyses retain their respective pooling and coverage rules.
The figure-only `render_attended_identity_fig2a_panel.py` combines existing
balanced V1/V4 estimates with the original unmasked IT Fig. 2a-style scores.

## Other archived workflows

- `decode_pooled_attention_hybrid.py` supports both layout and repeat CV;
  pass `--repeat-cv` only for the latter.
- `analyze_same_animal_attention_pairs.py` defaults to lower-area pairs; pass
  `--it` for IT pairs. The bundled crossed-site REML helper contains the
  same sufficient-statistic and precision calculations as the figure replay.
- For the RF-animal noise time course, run `time_it_rf_animal_noise.py` with
  `--window-ms 50` for sliding 50 ms windows, or the default 20 ms windows.
  `render_time_it_rf_animal_noise.py --bootstrap-sd` switches from percentile
  intervals to bootstrap SD. These are the compatible versions of the
  separately named scripts in the original reports.
- The orientation, pRF, noise-PC and decoder-correlation folders in the archive
  preserve their own validation conditions and cached inputs. Read the
  corresponding report before replay; this source inventory does not imply
  that provisional grid calibrations or analyses were validated.
