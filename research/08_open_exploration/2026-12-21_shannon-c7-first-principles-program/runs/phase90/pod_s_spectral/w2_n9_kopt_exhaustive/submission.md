# Phase 90 submission — n9 Kopt A/B exhaustive probes + exact DP: no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase90).

## Baseline / exact DP
A and tie B own MITM: **D47,rank3,hitting342/0bad,Z2.4159773526158603,
Rphi.41896528721804116,R2.14275656579234997,RJ.08720945371309319,
Rfull−.12452324283567884,Ea3.0431395869292004,target1.7919911068556502,
Cfull.18872433680952677** (assignment .41896528721671098;1.33e−12 float).
Exact DP all9! on A and B: minRphi identity .41896528721804116 both; A minR2
.032853768705292774 order[0,1,5,3,2,4,6,7,8],Rphi.44260426789791363,RJ
−.03597585987575003; B [0,1,7,3,2,4,5,6,8] same; A minRJ −.04045772602630748
order[0,1,3,5,2,4,6,7,8],Rphi.4593759791518808,R2.04536844255082273; B
[0,1,3,7,2,4,5,6,8]. No Rphi≤0.

## Structural exhaustive probes8678 tried/2240 evaluated3.1s
D range37–51; lower0. A&B each: single162→46 hit; shear432→130; **all single-
column replacements any F7^3 vector3087→286 hit**; signs512→512; swaps36 all;
A random100/SA100; rowGL10 each. Best Rphi .4189652872180405 (A_all512_signs)
−6.6e−16 rounding tie, NOT genuine. BestR2 .032853768705292774; best empirical
RJ −.04045772602630748 (tradeoffs). Validated best tie D47,rank3,hitting342/0bad,
Rphi.4189652872180405,R2.14275656579234997,RJ.08720945371309519.

## Propagation/caveats
No genuine lower: n30 1.3658630973848302,n48 2.186011801045,n51 2.312760907553
unchanged. Structural exhaustive over named categories; not all3×9 matrices
(double/multi edits not run); all numeric double; no exact certificate; no
global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_exhaustive.py`
- `outputs/01_exhaustive.json`, `02_summary.json`, `run.log`
