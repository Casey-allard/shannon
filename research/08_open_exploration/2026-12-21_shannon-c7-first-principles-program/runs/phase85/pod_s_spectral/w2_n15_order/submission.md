# Phase 85 submission — n15 D563 order search: identity optimal, no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase85).

## Baseline full MITM
K15 exact; own split7+8 MITM: **D563,rank5,hitting all16806/0bad,
Z4.349988393135243,Rphi .687484956042697,R2 .4250354480634222,
RJ .3079638415747965,Rfull−.27497497505775,Ea5.228641366336081,
target3.078951379573974,Cfull.0605687373390242** (assignment .6874849560509868;
8.3e−12 float). No Rphi≤0/no lower found.

## Exhaustive 5!=120 blocks + search1.3s
Clarification: 5!=120 only permutes a five-coordinate slice, not15 coords.
- All120 perms each of contiguous blocks[0..4],[5..9],[10..14]: **identity best
  Rphi .687484956042697 in every block**. Block0 secondary bestR2
  .3039139398105508 at [0,4,2,1,3,5..14],Rphi.743876447356; bestRJ
  .2215746973337267 at [0,4,1,3,2,5..14],Rphi.743928174645. Blocks5_9 and10_14
  identity best all three.
- 105 swaps+100 random full15+150 SA(51 insertions,50 reversals):unique676 evals,
  1.3s. Best Rphi identity .687484956042697; bestR2 .17694674916724873 and
  bestRJ .09821118504815374 at perm[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14]
  (swap3↔13),Rphi.8142786866357441 tradeoff.
- Validated best order: D563,rank5,hitting16806/0bad,Rphi.687484956042697,
  R2.4250354480634222 (unchanged).
- Propagation unchanged: n30=1.374969912102,n36=1.6343827662191059.

## Caveats
Exhaustive only five-coordinate blocks/all swaps, not full15!; no edits/shears;
no lower Rphi/counterexample; all numeric double; no exact certificate; no
global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_order.py`
- `outputs/01_order.json`, `02_summary.json`, `run.log`
