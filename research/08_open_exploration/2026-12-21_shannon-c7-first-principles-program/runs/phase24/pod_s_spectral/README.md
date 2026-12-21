# Pod S — Phase 24 (`c7-pod-s`, task-140, tree-6be26c8968d658d3)

Focus: fix target scaling (Tcoef missing1/u1) in n=2 SOS SDP, actually solve,
verify rational PSD reconstruction or rigorous dual gap; if no cert report
status. No finite-only Θ claim.

Read: PHASE24_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_corrected_sdp/, w2_independent_sos/,
w3_corrected_validation/, w4_cert_theory/, w5_phase24_audit/.

Headline: **Corrected level-1 n=2 SOS SDP actually ran in w1: CLARABEL
infeasible (145.6s), SCS infeasible (25.3s); NO certificate/Gram/rational
PSD/rigorous dual gap.** w2 independent A,L match but SCS timed out/failed
(failure JSON only; no status/Gram/cert). w5 re-audit pass true with
corrected values verified, numeric-only caveat, no actual P2 certificate.
Face correction: uniform u=1/49 DOES satisfy W2u=θ^-2 1; Phase23 lead
wrong-face claim RETRACTED; old w2 error only target scaling (A1=M7−I=u1 A_ind;
L_old=L_true+(1−u1)T_true). Correct values p2 .161684456,p1² .384305579,
uniform .959181065,w4 support23 vertex .159996678 (sampled min; Rfull
.226431399>0); all sampled P2 values positive no Q<0. SOS infeasibility is
failure of this ansatz, not Q<0; higher module degree/exact dual open. Lift
only products P2⊗P1, not nonproduct H/P3/P6. Corridor unchanged.
