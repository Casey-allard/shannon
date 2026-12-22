# Pod S — Phase 39 BLOCKER (task-186, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: optimize general 7D hitting subspaces at n21 (random/
greedy covers, shears, local moves); evaluate R2/Rphi; seek drop/counterexample.

## VERIFIED RESULTS (w5 semi-audit pending/finalizing; see files)

1. **w1 NEW general systematic hitting subspace (main result):**
   G=[I7|C14] 7×21, C chosen by randomized greedy set cover of 78,124
   systematic bad vectors; pool12,000;14 steps residual counts
   [46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]; **residual0**;
  69.37s. Exact G saved `w1_general_covers/outputs/01_explore_greedy.json` +
   `lead/outputs/w1_new_G.json`, and in fixed valid
   `w1_general_covers/outputs/02_verify_hitting_eval.json`.
   **Lead independently enumerated all7^7=823543 coefficient vectors: 823542
   nonzero,0 hitting bad,rank7.** w1 max_GDt0; D=K⊥∩{0,±1}^21 size **9533**
   (npz D(9533,21) int8); Z=7.832192218161074; E_a=8.334282935660704;
   target=4.907747566648263; C_full=.018688330382716525; **R2=
   1.0823178600285024,R_phi=1.5945807386725068,R_J=.7866850631931532,
   R_full=−.9278915730253501.** Genuine new non-block general hitting crystal
   but much WORSE than best known n21: direct R2 .050201623218/Rphi
   1.171275675179; shear R2 .121268174000908/Rphi1.157844119309; best Rphi
   1.053952245671. No drop/counterexample; R2/Rphi positive; Rfull negative
   allowed failure.
2. **w2 broader shears/local moves:** validated n12bestR2 D121,R2
   .043910864451,Rphi.654844100371,RJ.005354763912. Direct n21
   n12bestR2⊕n9bestR2 D4719,R2=.050201623218155,Rphi1.171275675163,RJ
   −.015467806187,Rfull.099518007026. **211 single-swap column permutations:**
   no swap lowers R2; best R2 baseline .050201623218 unchanged; best Rphi seen
   **1.123714700256** at swap coords4↔17 (R2 .267160045654 tradeoff), still
   above best shear Rphi1.053952246. New K18 keys F=n12bestR2⊕n6bestR2 (+line)
   and G=n6bestR2^3 (+line), baseline D3993,R2=.1471175077650706,Rphi=
   1.1347568135092052,Rfull=.22576454432429394;131 evals each:
   - F best R2 **.07763706859602282** s=[0,0,0,0,6,2],D4719,Rphi
     1.143765981935573,RJ−.014846196658872657,Rfull+.07923754435935271.
   - G best R2 **.07763706859602504** s=[0,0,1,5,0,0],D4719,Rphi
     1.1437659819355739,RJ−.04333879125797235,Rfull+.0792375443593536.
   Best Rphi both keys remains baseline1.134756813509; no R2/Rphi≤0; no new best
   overall (direct R2 .050201623218 remains lowest; .077637 > .0502016).
   Full witnesses 03_witnesses.json rank7/hitting823542 verified by w2;473 new
   evals total (211+131+131); not exhaustive (single swaps only; two new keys;
   sparse support≤1+35 random+short hillclimb; no all117649 s/support≤2).
3. **w4 independent systematic greedy:** two randomized greedy trials (250
   random+80 sparse candidates/step,14 steps) residual **226** and **228**;
   280 local single-entry/random column replacements reduced best to
   **222**/78124 (~.284%); **no residual0/no new hitting**. Confirms hitting is
   tight; w1's larger structured pool succeeded where w4 stuck. Known values
   recorded; no new candidate metrics. Non-systematic random21 not searched.
4. **w3 theory:** B(K) formulation; nonzero column covers2·7^6=235298 (2/7);
   random21 E|B|=703.067469; systematic [I7|C14] leaves78124; direct-sum
   [I7|2I7,3I7] seven lines dual exhaustive78124 uncovered0; greedy set-cover
   route; local moves GL7 invariant, column perms order-dependent R2/Rphi/RJ,
   sign flip reflection invariant, general scaling not; column replacement
   changes K; shears effective s∈F7^6=117649 (7^12 distinct); Alon–Füredi
   dim≤n/3=7 tight, equality classification unknown; low-R2 structured;
   no all-n proof.
5. **w5 semi-audit final: pass:true,audit_complete:true** (early false superseded;
   explicitly semi-audit). Independently verified w1 G rank7, saved D(9533,21)
   max(GDt mod7)=0,Z7.832192218161073; independent D-trie recompute matches w1
   to~1e−12 (Ea8.334282935661,target4.907747566648,Cfull.018688330382717,
   RJ.786685063193153,R2=1.08231786002850,Rphi1.59458073867251,Rfull−.92789157302535).
   w1/lead all823542 bad0 (w5 rank/D orthogonality only, did not rerun
   enumeration—lead did). w2/w4 candidate values audited from JSON/formulas
   not fully independently re-evaluated; w4 best residual222; w3 qualitative.
   w1 JSON fixed valid/README/submission/summary present; w2/w4 docs complete.
   No R2/Rphi≤0 or drop.

## REMAINING BLOCKERS

### B1. No drop/counterexample
New general hitting K R2 1.0823/Rphi1.5946 far above direct best .0502016/
Rphi min1.053952; w2 newkeys/shears .077637+. No new R2/Rphi≤0; no drop below
n9 .006290758767. Only one general non-block hitting K found; not optimized
over general Grassmannian.

### B2. General hitting search coverage/obstructions
w1 one greedy pool success; w4 two trials stuck222; no systematic
classification/backtracking; non-systematic random21 not searched; local moves
from new general K not explored for R2/Rphi; new K has D9533 large, R2/Rphi
dominated; no rule excluding better non-block K. Shears only five K18 keys
across Phase36+39; not exhaustive117649 s/key or other K18.

### B3. Audit/numeric
w5 semi-audit final pass:true; w2 witnesses w2-verified hitting; lead
independently verified w1 G hitting/rank and w5 checked D stats; all float64; no exact/interval cert;
no all-n proof; no finite-only Θ claim; corridor unchanged3.2588407547461085≤
Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **No R2/Rphi drop/counterexample. New achievement: w1 systematic greedy
> G=[I7|C14] is a genuine general non-block 7D hitting subspace n21 (lead
> exhaustive823542 bad0; D9533) but R2=1.08231786,Rphi1.59458074 far above
> direct best .050201623/Rphi min1.053952. w2 newkeys best shear R2 .077637069
> above direct; perm best Rphi1.123714700 above1.053952. w4 greedy stuck222.
> w5 semi-audit pending; numeric only; no all-n proof; no finite-only Θ.**
