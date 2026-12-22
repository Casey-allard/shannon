# Phase 71 submission — n18 D2069 order/edit/perturbation search: baseline holds

**Worker:** c7-s-w2 (timeline solve-phase71).

## Baseline verified
Own MITM D2069,rank6,hitting117648/0bad: **Rphi=.8201487036631887,
R2=.5210083565050319,RJ=.37155022607157306,Rfull−.3661345472349442,
Ea6.3598434241945165,target3.745073971007466,Cfull.03408358381113028.**
(assignment .8201487036600299;3.2e−12 rounding.) No Rphi<target or≤0.

## Orders (1922 unique evals47.5s)
All153 single swaps no improve;300 random full18 perms no improve;1500 anneal
no improve; best Rphi identity .8201487036631887. BestR2
.21300250132395782/bestRJ .1268714183589923 at perm
[0,3,2,1,10,5,6,7,17,13,8,12,15,4,9,14,16,11] with Rphi .908883715482
(tradeoff). Sign flip col0 invariant (diff0.0).

## Local edits
Free columns [4,6,7,8,10,11,12,13,14,15,16,17]:432 single entries tried,432
rank6,205 hitting MITM (26.3s); best tie baseline [0,8,3] (also [2,4,5],
[3,7,2]); no improve. Two-entry random58 rank6,12 hitting best
.8362582942142067 (worse). Row replacements30,1 hitting best1.0458346053990595
(worse). Pivot-column entries not scanned; no n18 block-shear/twist run.

## Caveats
No exact18! DP; pivot single entries/twists not searched; no global-min/all-n
proof; all numeric double; no exact rational certificate; no finite-only
Theta(C7) claim. Total76.9s.

## Files
- `scripts/01_n18_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
