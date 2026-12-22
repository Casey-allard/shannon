# Pod S — Phase 35 (`c7-pod-s`, task-174, tree-6be26c8968d658d3)

Focus: conditional supports/collisions at n9 shear; sharp support-type
envelopes; n12/n15 product type comparison; finite-state/KKT route. No
finite-only Θ claim.

**FINDINGS:** n9 baseline D39 trie has **185 nodes**, counts
[1,3,7,11,23,23,39,39,39], masses sum1, supports size≤3 subsets of {0,1,6}.
Only **four normalized types**: singleton{0}156 nodes/mass4.200412080;
adjacent pair{0,1}12/.616243729; gap2 pair{−1,1}8/.371690065; contiguous
triple{−1,0,1}9/3.811654127. **C constant within each of 20 (level,type)
groups (w5 verified), conditional variance0, same probability pattern;
exact subsets pure.** Size envelope ΣbarG_size=.027110716433221993
(RJ+Σ=.006288146333489786>0), residual2.6124336e−6 from level i3 size2
mixing s2_d1 C.780326806 and s2_d2 C.795573430. **Type envelope
ΣbarG_type=.027113328866836095 equals actual gap .027113328866836428 to
3.3e−16; RJ+Σ=.006290758767103888 equals R2 .006290758767103055 to 8.3e−16;
c_type=.000698973196344876≈c0=.000698973196344784.** This is a numerical/
tautological identity E[e^{−Y}]=e^{−μ} within pure conditional classes at
finite n9, not a new inequality/rigorous certificate (w5 discrepancy).
Products n12/n15/n18 (six crystals): only same four types; distance3 size2
impossible; no new types; barG_type=actual gap ≤1e−12 all; RJ+barG_type=R2>0.
Finite-state/KKT: state needs probability vector/sibling weight ratios;
weight polynomials finite per fixed n but unbounded across n; products
multiply states, 15+3 shears add7^10 φ-dependent states; KKT strata
exponential and do not fix probabilities/C (deterministic C=1 gap0 vs
uniform3 C=1/3 gap ln3). **Support-type/KKT stratification alone is a barrier,
not all-n proof.** w5 final audit pass:true,audit_complete:true (early false
superseded); only w2 wording discrepancy. Numeric double precision; no
rational/interval cert for type envelope; no counterexample; no all-n proof;
corridor unchanged.

Read: PHASE35_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_n9_support_states/, w2_type_envelope/,
w3_finite_state_theory/, w4_products_types/, w5_phase35_audit/.
