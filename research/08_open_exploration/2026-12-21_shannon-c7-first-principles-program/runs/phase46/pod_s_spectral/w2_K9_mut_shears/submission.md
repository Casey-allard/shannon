# Phase 46 submission — NUMERICAL R2 NEGATIVE COUNTEREXAMPLE at n12

**Worker:** c7-s-w2 (task-207, tree-6be26c8968d658d3).

## Verified negative-R2 witness
K12 rows (4×12 overF7):
[[4,5,0,5,2,1,0,3,4,4,0,1],
 [5,3,4,5,5,6,0,3,1,2,0,5],
 [0,0,0,0,0,0,0,2,3,2,0,1],
 [0,0,0,0,0,0,3,0,0,1,2,5]]
rank4; hitting True all2400 nonzero combinations/0 bad; uniform K⊥ ∈P12;
D171; **R2=−0.09165432488814851 <0**, Rphi=.63118416676578,
R_J=−.15422032613440972, R_full=−.20070418698672654,
Ea=4.128111492897206, target=2.430890490582186, C_full=.1075083990686344.
**Independent direct 3^12 enumeration + trie_lib.eval_D** gives D171 and
R2=−.0916543248881605,Rphi=.6311841667657769,RJ=−.1542203261344235,
Rfull=−.20070418698672698 — matches.  Derived from Phase45 D171 record by
coordinate swap columns6↔11.

This refutes the R2≥0 relaxation at n12 (numerical double precision; no exact
rational certificate).  It does not refute actual H−L12≈1.332>0; R_J/Rfull
already had negative points.  No finite-only Theta claim.

## D171 local moves
Start Phase45 D171 R2=.0132830642853073,Rphi=.638258822403627.  Greedy coordinate
single swaps (132 evals) immediately produced R2 negative at swap6↔11.  Best
Rphi from swaps .5957880380859777 at K in outputs (R2 .08227631642326871,RJ
−.0030733814497159,Rfull−.20070418698672654,D171,rank4/hitting2400/0bad).
288 single-entry edits (82 hitting evaluated) did not lower R2 below negative
value; best edit Rphi .63118417.  All details `01_D171_local.json`.

## Coverage/caveats
**Other K9 bestgap mutations × all343 shears were NOT scanned** before wrap
(coverage gap).  No Rphi value below known n12 best .573899143626 found (best
ours .595788).  All numeric double; no exact rational certificate; no all-n
proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_D171_local.py`
- `outputs/01_D171_local.json`, `02_verified_negative.json`, `03_summary.json`,
  `run_D171.log`
