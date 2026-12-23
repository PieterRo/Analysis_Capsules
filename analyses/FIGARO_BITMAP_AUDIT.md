# Figaro bitmap audit (30 September 2026)

The copied bitmap folders are under
`Extras/MonkeyF/{comp_back100,comp_half,comp4,comp_nat}`. This audit was
read-only with respect to neural data and existing analysis outputs. The
one-off audit script, per-quartet CSV files, RF-center comparisons, and
example overlays are in `results/FigaroBitmapAudit/` (ignored by Git).

## Inputs and identity checks

| Set | Neural trials | Logged stimulus IDs used | Bitmap files | Log matched to every trial row |
| --- | ---: | ---: | ---: | --- |
| `comp_back100` | 2,880 | 1-120 | 1-120 | 2024-04-29 B1, exact |
| `comp_half` | 3,394 | 1-228 | 1-228 | 2024-05-01 B1, exact |
| `comp4` | 1,440 | 1-120 | 1-144 | 2024-04-19 B1, exact |
| `comp_nat` | not present locally | not established | 1-58 | unavailable |

The Figaro run scripts load `%03d.bmp` directly using the logged stimulus
number. The 24 extra `comp4` BMPs are **not** used by the currently available
1,440-trial neural file. A March 21 `comp4` log also has 144 conditions, but
its coordinates do not match the first 120 copied BMPs; do not pair that log
with these files without a separate provenance check. The April 19 log does
match both the available neural trial metadata and bitmaps 1-120.

## Geometry checks

For `comp_back100` and `comp_half`, each quartet has two versions on different
backgrounds. Pixels exactly unchanged across the two backgrounds provide a
bitmap-derived animal-union mask. For `comp4`, the animal union is all pixels
different from the uniform gray background. We compared those masks with the
union of the two transformed canonical polygons currently used by the MATLAB
analyses. Display coordinates were converted to bitmap coordinates with
`column = x + 512`, `row = 384 - y`.

| Set | Quartets checked | Median union-mask IoU (range) | Reflection disagreements | RF animal/background disagreements >2 px from inferred boundary |
| --- | ---: | ---: | ---: | ---: |
| `comp_back100` | 30 | 0.963 (0.946-0.974) | 0 | 0 / 15,295 RF-quartet centers |
| `comp_half` | 57 (30 intact, 27 chimera) | 0.966 (0.947-0.980) | 0 | 0 / 29,216 RF-quartet centers |
| `comp4` | 30 used by neural file | 0.973 (0.962-0.982) | 0 | 0 / 15,311 RF-quartet centers |

For `comp_back100` and `comp_half`, every pixel changed by swapping which
animal was in front fell inside the inferred overlap region (with a 3-pixel
allowance). The within-boundary mismatches in animal/background RF labels were
145/16,170, 285/30,723, and 149/16,170 for the three sets respectively;
all occurred within two pixels of the inferred outline. The example overlays
visually confirm close registration of the Figaro photos/silhouettes with the
transformed outlines.

The mask comparison checks the **animal union** and the reflection choice;
it does not independently certify every monkey-versus-crocodile pixel or
foreground ownership at the overlap. It samples RF centers, not full RF
extents. Exact equality across two photographic backgrounds is a practical
animal-mask proxy, not an alpha-mask ground truth. Do not silently revise
boundary RF classifications or downstream results on this basis alone.

For `comp_nat`, all 58 BMPs are present as 29 pairs. Both members of every
pair have exactly the same non-gray animal-union mask; the median number of
pixels changed between pair members is 3,718. Without the corresponding
Figaro session log or neural trial file, its stimulus-number/geometry/RF
checks remain open.

## Consequence

The previous blanket statement that Figaro bitmap geometry could not be
verified is obsolete for the three logged sets above. Their current
transformed outlines are supported by the available bitmap evidence away
from the outer two-pixel boundary. This does not address the independent
`comp_back100` block-specific spontaneous-activity correction, and it does
not establish `comp_nat` neural-data provenance.
