# Comp_back100: A–A versus N–N in area pairs involving IT

The analysis uses 300–499 ms single-trial MUA and the corrected native
channel assignments. RF membership uses finite, in-bounds THINGS RF
centres and the bitmap-verified intact animal outlines. A site may enter
only in layouts where its centre is on exactly one animal: background
and both-animal overlap are excluded. The V1/V4 visual gates are unchanged;
IT uses its established best-quartet early/late response criterion, with
the same 0.7 (Nilson) or 0.5 (Figaro) threshold in prestimulus SD units.

Site labels use a two-sided paired t-test on the late target-minus-distractor
contrast in at least five eligible quartets, with city and forest averaged
equally. A means p < .05 and target enhancement, N means p >= .05. Sites
with significant suppression or without a valid test enter neither group.
The target animal is also the foreground animal.

For noise correlations, subtract the mean activity within each exact
stimulus and recording block and omit singleton cells. Calculate Pearson
r for each pair separately for same-animal and different-animal layouts.
The same physical pair must have at least 20 usable trials in each
condition; a sensitivity run raises that minimum to 50.

The figure displays tanh(mean same-condition Fisher z) minus tanh(mean
different-condition Fisher z), pooled by pair count, with site-bootstrap
SEMs (10,000 resamples). The mixed model uses each pair's Fisher-z
difference, monkey-by-area-pair fixed intercepts and crossed site-membership
random intercepts. Its pooled within-group contrasts use the same
monkey-by-area distribution for both groups. The mixed table also gives
group contrasts by monkey and the direct difference between monkeys.
Area-specific contrasts are crossed-site bootstrap-Wald tests. Reported
p-values are two-sided and unadjusted. This is a fixed-layout analysis.

## Rerun

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/same_animal_it_attention_pairs/rerun"
mkdir -p "$out"
OPENBLAS_NUM_THREADS=3 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/analyze_same_animal_attention_pairs.py "$w" "$out" \
  source/analysis_site_exclusions.csv source/capsule --it
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/render_same_animal_attention_pairs.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```

Large recording and trial-response files remain on the analysis machine.
