# w5_phase28_audit — Phase 28 submission to lead `c7-pod-s` (FINAL RE-AUDIT)

**Worker:** `c7-s-w5` · **task-153** · **tree-6be26c8968d658d3**
**Status:** final re-audit complete; **pass:true, audit_complete:true**, early audit superseded; discrepancies empty. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase28_audit.py`, outputs `phase28_audit.json`, `phase28_audit.log`, `verify_phase28_audit.json`.

## Independently recomputed n9 values
D-trie evaluator (D=K⊥∩{0,±1}⁹, translation-invariant W_d, prefix q, uniform K⊥ size7^6; H−L=.882103906111). All tested K have 343 elements, 0 hitting failures among342 nonzero.
- lead K6⊕L3: D39; R2=.271504684115,Rφ=.481310713513,RJ=.186899977988,Rfull=.015904210271.
- K*⊕L3: D33; R2=.111998319064,Rφ=.480685241426,RJ=.060853091129,Rfull=.129422322167.
- three lines: D27; R2=.243753633266,Rφ=.457471988861,RJ=Rfull=.243753633266.
- **w4 best R2 K** rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: D39,C=.191527553174,Ea=2.801243955546,target=1.649547815037; **R2=.006290758767**,Rφ=.516431574789,RJ=−.020822570100,Rfull=.003175784869. Matches w4 exactly.
- **w4 best Rφ K** rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]: D41,C=.189889019428,Ea=2.901287858254,target=1.708459928276; R2=.261451487651,Rφ=.429682791149,RJ=.202629573138,Rfull=−.047144442521. Matches w4.

## Audits
- **w1:** block-order values match ours; 593 permutations/family; orbit6 min R2=.140976276606,Rφ=.479817881888,RJ=.103382989704,Rfull .015904210271; orbit5 min R2=.103206643314,Rφ=.464653772400,RJ=.060853091129,Rfull .129422322167; all positive.
- **w2:** 19208 shears (8 K6 reps incl lead ×2401, L=(1,2,3), fixed order); min R2=.243753633266,Rφ=.457471988861,RJ=.160265520280; none nonpositive. Caveat fixed order/L not exhaustive; fixed-order minima above w1 permutation and w4 values.
- **w4:** 3125 shear+6000 local evals; best R2 +.006290759 (<n6 min .021955) but **positive**; best Rφ +.429682791 (below w2 .457472, above n6 min .296847) positive; 1874 evals had ≥1 negative metric, mostly R_J/R_full; **no R2/Rφ≤0**. Best R2 has RJ<0; best Rφ has Rfull<0 — those relaxations fail, R2/Rφ remain positive in tested set. Not exhaustive over all dim3 K9.
- **w3:** rank structure r∈{1,2,3}, weight-enumerator/product additivity; no general r2/r3 example; no impossibility proof.
- Float64 finite sums; hitting exact on enumerated342 K; no interval/rational certificate. No finite-only Θ claim.
