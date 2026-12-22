# Phase 80 submission — n24 D23163 full-MITM order + structural edits: no Rphi lower

**Worker:** c7-s-w2 (timeline solve-phase80).

## Baseline own full MITM
K24=n21 D7721⊕line: **D23163,rank8,hitting all5764800/0bad,Z10.509473441956604,
Rphi1.0993884731206993,R2.6848302182848336,RJ.4974200783803946,
Rfull−.38692410805001476,Ea8.259498469962315,target4.863709791306615,
Cfull.011369900944571841** (assignment1.0993884731214152–.121775; float).
No genuine Rphi lower; no Rphi≤0.

## Order search337 unique evals41.9s
276 swaps+20 random full24+40 anneal. Best Rphi perm
[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20,21,22,23]
(block9↔11): validated D23163,rank8,hit0bad, Rphi1.09938847312067 vs base
1.0993884731206993 (−2.9e−14 pure rounding tie, NOT genuine),
**R2=.684473769297953** vs .6848302182848336 (**genuine lower by
.0003564489869**), RJ=.4990084230143452,Rfull same. BestR2
.4258326119194731/bestRJ .2728802519069724 at perm
[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20,21,22,23]
(swap5↔12),Rphi1.1940698233537965 tradeoff.

## Direct structural edits32 (full MITM+full hitting every candidate)
6 single-free,7 upper-right couplings,8 lower-left line shears (full cross-
cancellation included),6 row replacements,5 two-entry:32 rank8,20 hitting full
5764800; all D larger23691–38841, all Rphi worse. Best single_free D23691,
Rphi1.151550844049611,R2.7413677353100532,RJ.5426871753111415. No lower/
counterexample. RREF pivots[0,1,2,3,4,7,11,21],free16 cols.

## Caveats
Small structural sample32; no iterative hillclimb/crossover/repair/insertion/
reversal; no genuine Rphi lower, R2 order gain only; all numeric double; no exact
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.
Total68.5s.

## Files
- `scripts/01_structural.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
