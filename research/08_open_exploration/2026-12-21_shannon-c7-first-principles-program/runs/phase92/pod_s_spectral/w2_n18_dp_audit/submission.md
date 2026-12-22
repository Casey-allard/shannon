# Phase 92 submission — independent n18 exact all2^18 DP: no lower, identity optimal

**Worker:** c7-s-w2 (timeline solve-phase92).

## Result
Own full MITM n18 D2069,rank6,Z5.836946568352741,hit117648/0bad:
Rphi.8201487036631887,R2.5210083565050319,RJ.37155022607157306,
Rfull−.3661345472349442,Ea6.3598434241945165,target3.745073971007466,
Cfull.03408358381113028 (assignment .8201487036600299;3.2e−12 float).
**No genuine lower; no Rphi≤0; strict Δ=0; no propagation.**

## Independent exact DP all2^18=262144 subsets (C++ bottom-up26.6s)
Separate implementation from w1: level-by-level projection partitions of D2069,
parent refinement, exact costs all(S,j), forward/backward DP, optimal-path count.
**min ΣEφ=4.56522267466749 vs w1 4.56522267466744 (diff5e−14).**
implied Rphi .8201487036600241; Python direct identity .8201487036631887
(pure φ/rounding tie vs assignment). No lower.
**Optimal count362880=9!; one equivalence class:** first9 coords fixed [0..8],
last9 coords [9..17] any order; 200 sampled optimal orders confirm; direct eval
identical baseline metrics.

## Exact secondary minima (direct validation)
**minR2 order** [3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17]:
direct R2=.13508147348262112,Rphi1.033696683945112,RJ.0392961662479685
(matches DP implied .13508147348255983).
**minRJ order** [3,10,5,7,1,6,2,13,4,9,11,12,14,0,8,15,16,17]:
direct RJ=.03312855932843073,Rphi1.0329532997628075,R2.16295674200221155
(matches DP implied .0331285593284627).
Both have Rphi≈1.03>baseline .820 — secondary tradeoffs, NOT Rphi improvements.
Propagation:n27/n39/n48/n60/all N18-containing additive records unchanged;
n30/n51/n57 unaffected. Compiled dp18 binary removed; source retained; no
D-slicing.

## Caveats
φ closed-form active branch; agreement with Python direct/w1~5e−14; optimal
count/class from full subset DP and200 samples; all numeric double; no exact
rational certificate; no global-min/all-n proof beyond order; no finite-only
Theta(C7) claim.

## Files
- `scripts/00_prepare.py`, `scripts/dp18.cpp`, `scripts/01_validate.py`
- `outputs/dp18_raw.json`, `dp18.log`, `d18_meta.json`,
  `01_dp_validation.json`, `02_summary.json`
