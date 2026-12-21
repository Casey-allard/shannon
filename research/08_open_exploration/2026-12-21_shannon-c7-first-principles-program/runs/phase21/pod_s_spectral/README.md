# Pod S — Phase 21 (`c7-pod-s`, task-132, tree-6be26c8968d658d3)

Focus: actually assemble/solve the 586-orbit degree-3 Handelman LP (or sparse
Gram SDP) for Q_C0*≥0 on P3; verify exact/rational certificate or extract
rigorous dual/separation; if infeasible report max feasible/dual. No finite-
only Θ claim.

Read: PHASE21_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_handelman_assemble/, w2_gram_or_dual/,
w3_counterexample_check/, w4_orbit_assembly/, w5_phase21_audit/.

Headline: **full 586-orbit degree-3 orbit-sum Handelman LP is numerically
INFEASIBLE** on sampled P3 points, independently w1/w2; rank of 586 orbit
sums on P3 =137 (449 dependencies). w1 Farkas b·y=−.00283555,minAᵀy≈−1.7e−18;
w2 rounded y/1000 q·y=−.001223984<0,minAᵀy=+1.184e−9>0 with interval tolerance
eps_q<1.13e−5,eps_A<1.09e−11. Max uniform slack t*=−.3614981; minimax
residual s*=2.181555e−5. w5 re-audit pass true empty discrepancies
(numerical-only caveat; no exact rational/interval proof yet). No Q<0
counterexample: w3 min +.002224761133 H/p_outer; H first-order min +2.5146267;
SLSQP ≥H partial. Degree≤3 orbit-sum Handelman cert ruled out numerically;
higher degree/other cert or point counterexample open; no R_full≥0 proof;
corridor unchanged.
