# Capsule IT attended-color replay

The global yellow-versus-purple target decoder is distinct from the IT
physical color-configuration decoder. Its labels and normalization are
exported by `export_capsule_attended_color_inputs(OUTPUT_DIR)` from MATLAB
using the repository configuration and established IT site QC. Run
`decode_capsule_attended_color.py OUTPUT_DIR` then
`render_capsule_attended_color.py OUTPUT_DIR --font-file FONT_FILE`.
The renderer accepts `--trial-bootstrap`; the per-bin accuracy plot is
produced by `plot_capsule_attended_color_accuracy.py`.

The RF-color correlations use the separate full-repeat model in
`capsule_color_noise.py ATTENDED_COLOR_INPUT_DIR OUTPUT_DIR`. Export V1/V4
assignments with `export_capsule_lower_roles(OUTPUT_DIR, STRATA_DIR)`, using
the archived `nilson_attention_strata_inputs.mat` and
`figaro_attention_strata_inputs.mat` files in `STRATA_DIR`. The exporter
cross-checks the current geometry against those assignments. Render with
`render_capsule_color_noise.py OUTPUT_DIR --font-file FONT_FILE`.

See [reports](reports) for the frozen figure and method descriptions.
Recordings, derived trial arrays and figure outputs remain in the data
archive, not in Git.
