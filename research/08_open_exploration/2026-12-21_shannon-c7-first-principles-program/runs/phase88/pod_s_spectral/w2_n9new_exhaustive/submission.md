# Phase 88 submission — n9new D41 exhaustive order DP + structural probes: no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase88).

## Baseline full MITM
K9new exact: **D41,rank3,hitting342/0bad,Z2.4159773526158603,
Rphi.42702612996198996,R2.2494375174796326,RJ.19909195389280065,
Rfull−.026879713024961394,Ea2.8567641329192766,target1.6822415713573504,
Cfull.19102291996228102** (assignment .42702612995651834;5.5e−12 float).
No genuine lower; no Rphi≤0.

## Exact order DP all9!=362880 (512 subsets0.06s)
minRphi .42702612996198996 identity[0..8]; minR2 .030409570809671882 at
[0,6,2,3,1,4,5,7,8],Rphi.4942524831146844,RJ.0182442648989507; minRJ at
[0,6,2,4,1,5,7,8,3] same R2/Rphi,RJ.01824426489895048. Empirical best Rphi
.4270261299619895 at SA perm[0,1,2,5,3,8,4,6,7] (−4.6e−16 rounding tie, NOT
genuine).

## Structural probes2422 tried/1037 eval0.8s,D range33–51,lower0
single162→65 hit; shear432→186; 2combo_pm1 1008→26; unit27→3; scale45→9;
all512 signs→512; orders swap36/random100/SA100. BestRphi tie rounding; bestR2
.030409570809671882 perm[0,6,2,3,4,5,1,7,8],Rphi.4942524831146844; bestRJ
.0182442648989507 perm[0,6,2,3,5,1,4,8,7],Rphi.4942524831146844,R2 same
(tradeoffs). Validated D41,rank3,hitting342/0bad. No Rphi≤0.
Propagation n30 unchanged1.3739239401246374; need Δ>.001046028976 to beat B².

## Caveats
Exact DP all orders; structural exhaustive over named classes, not all3×9
matrices; no multi-edit greedy; all numeric double; no exact certificate; no
global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_exhaustive.py`
- `outputs/01_exhaustive.json`, `02_summary.json`, `run.log`
