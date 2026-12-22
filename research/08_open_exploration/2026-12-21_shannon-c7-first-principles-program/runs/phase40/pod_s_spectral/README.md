# Pod S — Phase 40 (`c7-pod-s`, task-189, tree-6be26c8968d658d3)

Focus: more general 7D n21 hitting covers (larger pools/different greedy) and
R2/Rphi optimization; seek lower values. No finite-only Θ claim.

**FINAL: no drop below best known n21 .050201623218 R2 /1.053952245671 Rphi and
no counterexample; more general covers and lower general-cover metrics found.**
w4 second general hitting cover G=[I7|C14] seed20261240 pool16000 residual0:
**D8609,R2 1.035291962244,Rphi1.555506545093,RJ.794299507409,Rfull−.829200746572,
Ea8.181779370661,target4.817943919975,Cfull.018522979670** (w4 hitting823542
bad0/rank7; vs Phase39 G D9533 R2 1.0823/Rphi1.5946). w2 order-optimized
Phase39 G: **best R2 .8406751346764949** perm[0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20];
**best Rphi1.3957174116133215** perm[0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20];
witnesses rank7/hitting823542. w1 fourth cover pool20000 residual0/hit true14
cols130.89s, metrics/D pending running at wrap. w4 fifth cover seed20261242
pool14000 residual0 in24.8s saved unevaluated. All evaluated covers far above
direct .050201623218/Rphi1.053952245671/n9 .006290758767. w3 strategy
structured pools≥12k/pairs increments; generic covers high D/R2. w5 semi-audit
final pass:true,audit_complete:true (semi-audit only; w1 metrics pending not
audited; w4 hitting not independently re-enumerated). w2/w3/w4 docs present;
w1 fallback. Numeric float64; no exact cert; no all-n proof; corridor unchanged.

Read: PHASE40_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_more_covers/, w2_optimize_general/, w3_cover_strategy/,
w4_alt_greedy/, w5_phase40_audit/.
