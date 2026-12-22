# w5_phase28_audit — Phase 28 final audit (n9 direct sums, shear, broad search)

**Worker:** `c7-s-w5` · **task-153** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase28/pod_s_spectral/w5_phase28_audit/`.
**Status:** re-audit complete; **`pass:true`, `audit_complete:true`**, early audit superseded; discrepancies empty.

## Files
- `scripts/phase28_audit.py` — independent D-trie evaluator; `outputs/phase28_audit.json`.
- `outputs/phase28_audit.log`, `outputs/verify_phase28_audit.json`.

## Independently recomputed n9 values
D=K⊥∩{0,±1}⁹, W_d=U1^wt/Z, trie prefix q; target=E[a]ln(1/u1); H−L=6ln7−9lnθ=.882103906111; uniform p on K⊥ size7^6=117649.
- lead K6⊕L3: D39,badhit0; Ea=2.776535152101,target=1.634997724655; R2=.271504684115,Rφ=.481310713513,RJ=.186899977988,Rfull=.015904210271.
- K*⊕L3: D33,badhit0; R2=.111998319064,Rφ=.480685241426,RJ=.060853091129,Rfull=.129422322167.
- three lines: D27; R2=.243753633266,Rφ=.457471988861,RJ=Rfull=.243753633266.
- **w4 best R2 K rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:** all342 nonzero hit, D39,C_full=.191527553174,Ea=2.801243955546,target=1.649547815037; **R2=.006290758767**, Rφ=.516431574789, RJ=−.020822570100, Rfull=.003175784869. Matches w4 exactly.
- **w4 best Rφ K rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]:** all342 hit,D41,C_full=.189889019428,Ea=2.901287858254,target=1.708459928276; R2=.261451487651, **Rφ=.429682791149**, RJ=.202629573138, Rfull=−.047144442521. Matches w4.

## Worker audits
- **w1:** block-order direct sums match ours; 593 permutations per family; orbit6 min R2=.140976276606,Rφ=.479817881888,RJ=.103382989704,Rfull invariant .015904210271; orbit5 min R2=.103206643314,Rφ=.464653772400,RJ=.060853091129,Rfull invariant .129422322167; all positive.
- **w2:** 19208 shears (8 K6 reps incl lead ×2401 shears, L=(1,2,3), fixed order); min R2=.243753633266,Rφ=.457471988861,RJ=.160265520280; none nonpositive. Fixed-order minima exceed w1 permutation minima and w4 best R2; caveats L/order not exhaustive.
- **w4:** 3125 shear +6000 local evals; best R2 +.006290759 (<n6 min .021955) but **positive**; best Rφ +.429682791 (below w2 .457472, above n6 min .296847) positive; 1874 evals had at least one negative metric, mostly R_J/R_full; **no R2/Rφ≤0**. Best R2 has RJ negative; best Rφ has Rfull negative — confirms those relaxations fail, R2/Rφ remain positive on tested set. Not exhaustive over all dim3 K9.
- **w3:** rank structure/weight-enumeration/product additivity recorded; no general r2/r3 example found; no impossibility proof.
- Float64 finite sums; hitting exact on enumerated342 nonzero K; no interval/rational certificate. No finite-only Θ claim.
