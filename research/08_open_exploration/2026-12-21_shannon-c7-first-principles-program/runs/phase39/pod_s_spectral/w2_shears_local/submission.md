# Phase 39 submission — broader n21 shears + local coordinate permutations

**Worker:** c7-s-w2 (task-186, tree-6be26c8968d658d3).

## Baselines validated
n12bestR2 reconstructed K* ordered [[0,2,3,1,1,0],[1,5,3,2,0,2]]² with order
[6,9,7,0,8,3,4,5,2,11,10,1]: D121,R2=.043910864451,Rphi=.654844100371,
RJ=.005354763912. Direct n21 n12bestR2⊕n9bestR2 D4719:
**R2=.050201623218155245,Rphi=1.171275675163,RJ=−.015467806187,Rfull=.099518007026,
Ea=6.342027071** (matches known direct best).

## Local permutation moves on direct best K
All210 single swaps + baseline (211 evals,15.6s): **no swap lowers R2**; best R2
baseline .050201623218.  Best Rphi seen **1.123714700** at swap coords4↔17
(perm [0,1,2,3,17,5,6,7,8,9,10,11,12,13,14,15,16,4,18,19,20]), but there R2 rises
to .267160045654 (tradeoff).  No drop below n9 .006290758767, no R2/Rphi≤0.

## New K18 keys sheared to n21 (131 evals each)
F=n12bestR2⊕n6bestR2; G=n6bestR2³.  Both baseline D3993,R2=.147117507765,
Rphi=1.134756813509,Rfull=.225764544324,Ea=6.075422636 (R_J .075037/F, .046544/G).
- **F best R2=.07763706859602282 at s=[0,0,0,0,6,2]**, D4719,Rphi=1.143765981936,
  RJ=−.014846196659,Rfull=.079237544359,Ea=6.386550796092.
- **G best R2=.07763706859602504 at s=[0,0,1,5,0,0]**, D4719,Rphi=1.143765981936,
  RJ=−.043338791258,Rfull=.079237544359,Ea=6.386550796092.
Best Rphi per key baseline1.134756813509; no R2/Rphi≤0; both best R2 > direct
.0502016 and far above n9 .00629076 (no drop).

## Witnesses
`outputs/03_witnesses.json`: full7×21 rows for direct baseline, best-Rphi perm,
F best R2, G best R2; all **rank7, hitting True over all823542 nonzero coeffs
(0 bad)**; full s/Φ/perm/D/values.

## Coverage/caveats
473 new evals total (211 direct perm +131+131 F/G).  Not exhaustive: single swaps
only of direct K (not multi-swap/GL7 general moves); only two new K18 keys; sparse
support≤1+35 random+short hillclimb only (no all117649 s/support≤2); w1/w4 general
hitting K not available to mutate.  No global minimum claim.  All double precision;
no exact certificate; no finite-only Theta(C7) claim; no all-n proof; accidental
pycache avoided.

## Files
- `scripts/01_newkeys_and_perms.py`, `02_witnesses.py`
- `outputs/01_perm_direct.json`, `02_newkeys.json`, `03_witnesses.json`,
  `04_summary.json`, `run.log`, `witnesses.log`
