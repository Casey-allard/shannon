# Phase 90 / Pod S / c7-s-w2 — exhaustive probes + exact order DP on n9 Kopt A and tie B

**Write scope:** this directory only (`runs/phase90/pod_s_spectral/w2_n9_kopt_exhaustive/`).
Own full MITM split4+5 D rebuild + full hitting342 every structural candidate;
no D-slicing.

## Result: no genuine lower Rphi; identity is exact order optimum for A and B

Kopt A and known inequivalent tie B (rows in `01_exhaustive.json`); own full MITM:
both **D=47, rank3, hitting all342/0bad, Z=2.4159773526158603,
Rphi=.41896528721804116, R2=.14275656579234997** (B .3504),
RJ=.08720945371309319/.0965, Rfull=−.12452324283567884,
Ea=3.0431395869292004, target=1.7919911068556502,
Cfull=.18872433680952677.
(assignment Rphi .41896528721671098; ~1.33e−12 float/phi rounding.)
**No genuine Rphi lower; no Rphi≤0.**

## Exact order DP over all9!=362880 orders — A and B (0.06s each)
- **A min Rphi `.41896528721804116` at identity `[0..8]`**; EC
  `[.52671429,.73133062,.55989654,.76565211,.92479492,1,1,1,1]`.
- **B min Rphi `.41896528721804116` at identity `[0..8]`** (same optimum).
- **A min R2 `.032853768705292774`** at order `[0,1,5,3,2,4,6,7,8]`
  (Rphi .44260426789791363, RJ −.03597585987575003).
- **B min R2 `.03285376870529366`** at order `[0,1,7,3,2,4,5,6,8]`
  (Rphi .44260426789791407).
- **A min RJ `.040457... negative`** at `[0,1,3,5,2,4,6,7,8]`: Rphi
  .4593759791518808, R2 .04536844255082273, RJ −.04045772602630748.
- **B min RJ** at `[0,1,3,7,2,4,5,6,8]`: Rphi .4593759791518812, R2
  .04536844255082362, RJ −.04045772602630371.
Both exact DP optima identity for Rphi; secondary R2/RJ orders are tradeoffs
(higher Rphi).

## Exhaustive structural probes — 8678 tried; 2240 fully evaluated; 3.1s total
Every evaluated candidate: rank3+hitting342+full MITM D+stats. **D range
[37,51]; lower_count=0.**
| category (A and B as listed) | tried | rank3 | hitting/eval |
|---|---:|---:|---:|
|A_single_entry|162|162|46|
|B_single_entry|162|162|46|
|A_col_shear|432|432|130|
|B_col_shear|432|432|130|
|A_col_replace_allF7^3|3087|3087|**286**|
|B_col_replace_allF7^3|3087|3087|**286**|
|A_all512_signs|512|512|512|
|B_all512_signs|512|512|512|
|A_order_swap36/B_order_swap36|36/36|all|36/36|
|A_order_random100|100|100|100|
|A_order_SA100|100|100|100|
|A_rowGL_gauge/B_rowGL_gauge|10/10|all|10/10|

- **All single-column replacements exhaustively enumerate every F7^3 vector**
  for each of9 columns per A and B (3087 each); only286 per matrix preserve
  rank3+hitting342 (shears/scalings/unit vectors all included as subsets).
- **Best Rphi `.4189652872180405` (`A_all512_signs`, D47)** vs baseline
  .41896528721804116: −6.6e−16 pure rounding tie; **NOT genuine lower**.
- **Best R2 `.032853768705292774`** at A order swap perm
  `[0,1,5,3,4,2,6,7,8]`, Rphi `.44260426789791363`, RJ
  −.03597585987575003; **best empirical RJ −.04045772602630748** at A SA perm
  `[0,1,3,5,6,7,4,2,8]`, Rphi `.4593759791518808`, R2 `.04536844255082273`
  (both tradeoffs; exact DP secondary orders noted above).
- **All512 sign flips** and random rowGL gauges preserve rank/hitting/metrics.
- **Validated best tie:** D47, rank3, hitting342/0bad,
  Rphi .4189652872180405, R2 .14275656579234997,
  RJ .08720945371309519; full K rows/EC in `01_exhaustive.json`.

## Additive propagation (no change)
No genuine lower.  Thresholds unchanged: **n30=1.3658630973848302,
n48=2.186011801045, n51=2.312760907553**; any future genuine Δ>0 would lower
each byΔ.

## Caveats
Exact DP covers all9! orders for both A and B.  Structural exhaustive over
single-entry, shears, all single-column replacements, sign flips, swaps and
random/SA orders; not all 3×9 matrices (multi-entry/double edits not run);
all numeric double; no exact rational certificate; no global-min/all-n proof;
no finite-only Theta(C7) claim.

## Files
- `scripts/01_exhaustive.py`
- `outputs/01_exhaustive.json`, `02_summary.json`, `run.log`
