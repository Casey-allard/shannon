# Phase 88 / Pod S / c7-s-w2 — exhaustive order DP + structural probes on NEW n9new D41

**Write scope:** this directory only (`runs/phase88/pod_s_spectral/w2_n9new_exhaustive/`).
Own full MITM split4+5 D rebuild + full hitting342 every candidate; no D-slicing.

## Result: no genuine lower Rphi; identity exact order optimum

K9new exactly as assigned (`[[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]]`);
own full MITM:
**D=41, rank3, hitting all342/0bad, Z=2.4159773526158603,
Rphi=.42702612996198996, R2=.2494375174796326,
R_J=.19909195389280065, Rfull=−.026879713024961394,
Ea=2.8567641329192766, target=1.6822415713573504,
Cfull=.19102291996228102.**
(assignment Rphi .42702612995651834; ~5.5e−12 float/phi rounding.)
**No genuine Rphi lower; no Rphi≤0.**

## Exact order DP over ALL9!=362880 orders (0.06s)
Own subset DP over all512 subsets×9:
- **min ΣEφ / Rphi `.42702612996198996` at identity `[0,1,2,3,4,5,6,7,8]`**
  — exact global order optimum. EC `[.5468266563,.5881679157,.5656168142,
  .8376718336,1,1,1,1,1]`.
- **min R2:** order `[0,6,2,3,1,4,5,7,8]`, **R2=.030409570809671882**,
  Rphi=.4942524831146844, R_J=.0182442648989507.
- **min RJ:** order `[0,6,2,4,1,5,7,8,3]`, same R2/minRphi,
  R_J=.01824426489895048.
- Empirical orders (all36 swaps+100 random full9+100 SA) also evaluated; best
  Rphi `.4270261299619895` at order_SA perm `[0,1,2,5,3,8,4,6,7]` — −4.6e−16
  pure rounding tie with identity, **NOT genuine lower**.

## Exhaustive structural probes (2422 tried;1037 evaluated;0.8s total)
Every evaluated candidate: rank3+hitting342+full MITM D+stats. **D range
[33,51]; lower_count=0.**
| category | tried | rank3 | hitting/eval |
|---|---:|---:|---:|
|single_entry(162)|162|162|**65**|
|col_shear(432)|432|432|**186**|
|col_replace_2combo_pm1(1008)|1008|1008|**26**|
|col_replace_unit(27)|27|27|**3**|
|col_scale(45)|45|45|**9**|
|all512 column signs±1|512|512|**512**|
|order swaps36|36|36|36|
|order random100|100|100|100|
|order SA100|100|100|100|

- **Best Rphi `.4270261299619895`** vs baseline `.42702612996198996` (−4.6e−16
  pure rounding tie); no genuine improvement.
- **Best R2 `.030409570809671882`** at perm `[0,6,2,3,4,5,1,7,8]`
  (`order_swap36`), Rphi `.4942524831146844`, RJ `.018244264898950924`.
- **Best RJ `.0182442648989507`** at perm `[0,6,2,3,5,1,4,8,7]` (`order_SA100`),
  Rphi `.4942524831146844`, R2 `.030409570809671882`.  Both are secondary
  tradeoffs (Rphi higher ~.494).
- **All512 column sign flips** preserve rank3/hitting342; gauge invariance.
- **Validated best tie:** D41, rank3, hitting342/0bad,
  Rphi=.42702612996198996, R2=.24943751747963328,
  RJ=.19909195389280132; full rows/EC in `01_exhaustive.json`.

## Additive propagation (no change)
n30=n21(D7721)⊕n9 has M+C current **1.3739239401246374**; any genuine lower
would lower it by Δ.  To beat current n30 additive min B²=1.3749699121019736
requires Δ>.001046028976.  No genuine lower found; n30 unchanged.

## Caveats
Exact DP all9! orders; structural exhaustive over named classes (not all possible
3×9 matrices); no multi-entry greedy; all numeric double; no exact rational
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_exhaustive.py`
- `outputs/01_exhaustive.json`, `02_summary.json`, `run.log`
