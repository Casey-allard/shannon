# Phase 84 submission — n18 D2069 order search: identity optimal, no lower Rphi

**Worker:** c7-s-w2 (timeline solve-phase84).

## Baseline full MITM
K18 exact; own split9+9 MITM: **D2069,rank6,hitting all117648/0bad,
Z5.836946568352741,Rphi .8201487036631887,R2 .5210083565050319,
RJ .37155022607157306,Rfull−.3661345472349442,Ea6.3598434241945165,
target3.745073971007466,Cfull.03408358381113028** (assignment .8201487036600299;
3.2e−12 float). No Rphi≤0/no lower found.

## Exhaustive 6!=720 blocks + search26.6s
Clarification: 6!=720 only permutes a six-coordinate slice, not18 coords.
- **last6[12..17] all720:** identity best Rphi .8201487036631887,R2
  .5210083565050319,RJ .37155022607157306.
- **first6[0..5] all720:** identity best Rphi; bestR2 .5155842533348691 at
  perm[1,2,4,5,0,3,6..17],Rphi.87512019149; bestRJ .3653217026745912 at
  [2,4,1,0,3,5,6..17],Rphi.87836965080 (tradeoffs).
- **153 swaps+100 random full18+150 SA (59 insertions,40 reversals):unique1806
  evals,26.5s.** Best Rphi identity .8201487036631887; bestR2
  .23515981790812468/bestRJ .13951903089899753 at perm
  [0,1,2,3,10,5,6,7,8,9,4,11..17] (swap4↔10),Rphi.8976420007754093 tradeoff.
- **Validated best order:** D2069,rank6,hitting117648/0bad,Rphi
  .8201487036631887,R2 .5210083565050319 (unchanged).
- No additive propagation change (n39 remains1.7670465138314233).

## Caveats
Exhaustive only6-coordinate blocks/swaps, not full18!; no multi-entry edits/
shears; no lower Rphi/counterexample; all numeric double; no exact certificate;
no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_order.py`
- `outputs/01_order.json`, `02_summary.json`, `run.log`
