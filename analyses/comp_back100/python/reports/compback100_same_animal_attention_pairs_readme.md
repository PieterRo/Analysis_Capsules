# Comp_back100: same-animal noise correlations for A–A and N–N pairs

The analysis uses single-trial 300–499 ms raw MUA in the existing native-area
data, with global site QC applied. As in the preceding analysis, THINGS RF
centers were assigned to the bitmap-verified intact animal geometry. Background
and overlap were excluded. V1/V4 sites first pass the established visual
response threshold (0.7 in Nilson, 0.5 in Figaro, in prestimulus SD units).

The site labels follow the Comp_back100 attention analysis: compute the target
minus distractor contrast for each usable quartet, averaging jungle and city
equally and keeping the RF on the same physical animal for the comparison.
Use a two-sided paired t-test over at least five quartets. A denotes p < 0.05
and target enhancement, N denotes p >= 0.05. Significantly suppressed or
untestable sites are in neither group. Foreground and attention remain
confounded.

Within exact stimulus and recording block, subtract each site's trial mean.
Exclude singleton stimulus/block cells. Compute each pair's Pearson r
separately on layouts in which its RF centers are on the same animal versus
on different animals, with both RFs on an unambiguous animal and at least 20
valid trials in both conditions. This compares the same physical pair across
conditions; it does not take a difference between two groups of pairs.

Bars are tanh(mean same-condition Fisher z) minus tanh(mean different-condition
Fisher z), with 10,000 site-bootstrap SEMs. Pooling is over pairs, without
equal weighting of monkeys. Sites are resampled within area, monkey and A/N
class, using the same draw for both endpoints in within-area pairs and for
all conditions. The area-specific contrast CSV tests the difference in
Fisher-z deltas with crossed-site bootstrap-Wald tests. The main mixed model
uses the original crossed site-membership REML code: outcome is each pair's
Fisher z(same) minus Fisher z(different), with fixed effects for monkey-by-area
pair and crossed random intercepts for both sites. Pooled within-group contrasts
are standardized to the same monkey-by-area-pair distribution. Wald p-values
are two-sided and unadjusted. The min50 output is a stricter minimum-count
sensitivity check, not an equal-trial-count resampling.

The paired attention t-test, full pair table, estimates, and model outputs
are supplied as separate CSVs. Source recordings and large caches remain
on the analysis machine.

To rerun from this folder, use a fresh output directory and the existing
Comp_back100 response caches:

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/same_animal_attention_pairs/rerun"
mkdir -p "$out"
OPENBLAS_NUM_THREADS=3 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/analyze_same_animal_attention_pairs.py "$w" "$out" \
  source/analysis_site_exclusions.csv source/capsule
MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/render_same_animal_attention_pairs.py "$out" \
  --font-file '/Applications/Microsoft Word.app/Contents/Resources/DFonts/Calibri.ttf'
```
