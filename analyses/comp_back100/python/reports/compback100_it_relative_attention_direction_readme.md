# Comp_back100: IT tuning to relative target direction

The angle runs from the centre of the distractor to the centre of the target.
Centres are the mapped full-silhouette centroids from the bitmap-verified
pose reconstruction. Zero is rightward; 90 degrees is upward.
We encode each layout with its crocodile-to-monkey unit vector, and the
response contrast is attend-monkey minus attend-crocodile. This encodes both
directions without counting the reversed contrast as a second observation.

The primary 300–499 ms response is the contrast between target identities
within recording block and background. Block weights are proportional to
the smaller repeat count of the two target identities within that block and
background. Forest and city are equally weighted. The contrast is computed
in 78 Nilson and 30 Figaro layouts with a within-block match on both
backgrounds. All native IT sites enter, without selecting on responsiveness
or an RF location. The existing responsiveness definition is flagged in
the site table for descriptive purposes only.

The model adds sine and cosine of target direction to a constant
monkey-versus-crocodile preference. A two-sided directional alternative
(an unrestricted first harmonic) is tested by a two-degree-of-freedom nested
OLS F-test over layouts, with Benjamini–Hochberg correction across sites
within monkey and model. The same test is applied to prestimulus activity.
Sensitivity models additionally include RF proximity advantage (difference
between distances to the two full silhouettes, for mapped IT sites) or the
unnormalized horizontal and vertical differences of the two centroids
(equivalent to a linear absolute target-position contrast). The latter
predictors are highly correlated with the unit direction components.
The estimated held-out partial R² compares the leave-one-layout-out errors
of the full and reduced models. Reported values for example or significant
sites are descriptive, since the sites are selected using the dataset.
Attention and foreground/occlusion are not independently manipulated.

To rerun on this machine, use a new output directory and the original caches:

```sh
w=/private/tmp/compback100-it.DlC6E1
out="$w/it_relative_attention/rerun"
mkdir -p "$out"
OPENBLAS_NUM_THREADS=3 MPLCONFIGDIR="$w/mpl" /opt/anaconda3/bin/python3 \
  source/analyze_it_relative_attention.py "$w" "$out"
```
