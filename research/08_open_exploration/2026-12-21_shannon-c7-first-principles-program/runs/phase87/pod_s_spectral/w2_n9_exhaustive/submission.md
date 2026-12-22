# Phase 87 submission — n9C1 D41 exhaustive order DP + structural probes: no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase87).

## Baseline full MITM
K9 exact: **D41,rank3,hitting342/0bad,Z2.4159773526158603,
Rphi.42968279113892316,R2.26145148765148085,RJ.20262957313766927,
Rfull−.047144442520557606,Ea2.9012878582537067,target1.7084599282760002,
Cfull.18988901942754208** (assignment .429682791149131;1e−11 float).
No genuine lower; no Rphi≤0.

## Exact order DP all9!=362880 (512 subsets,0.06s)
min Rphi `.42968279113892316` at identity [0..8]; minR2 order
[0,3,1,5,2,4,6,7,8] R2.09251592367447481,Rphi.5105623785027917,RJ
.061481852246131785; minRJ same order. Empirical swaps/random/SA also in JSON;
best empirical order R2/RJ .11362032469354011/.07918552876442697 at
[0,1,5,3,4,2,6,7,8],Rphi.4917514845191209 tradeoff.

## Structural probes2422 tried/1013 evaluated0.8s; D range33–43; lower0
single162→47 hit; shear432→184; 2combo_pm1 1008→22; unit27→3; scale45→9;
all512 signs→512 passing; orders swap36/random100/SA100 all passing.
Best Rphi .42968279113892294 col_shear tied baseline within2.2e−16 rounding
(NOT genuine). Validated D41,rank3,hitting342/0bad. No Rphi≤0.
Propagation unchanged; need Δ>.001610689215 to beat n30 B²1.3749699121019736.

## Caveats
Exact DP all orders; structural exhaustive over named classes, not all3×9
matrices; no multi-edit greedy; all numeric double; no exact certificate; no
global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_exhaustive.py`
- `outputs/01_exhaustive.json`, `02_summary.json`, `run.log`
