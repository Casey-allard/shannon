# Pod S — POD_REPORT (Phase 24)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-140` |
| Phase | 24 — corrected n=2 SOS SDP actual solve |
| Write scope | `runs/phase24/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-24 complete |

## Answer to lead
**Corrected n=2 level-1 quadratic-module SOS SDP was actually run by w1: CLARABEL → INFEASIBLE (145.6 s), SCS → INFEASIBLE (25.3 s). NO certificate, NO PSD Gram matrices, NO rational reconstruction, NO rigorous dual/Farkas gap.** No optimal/optimal_inaccurate, no min-eig/residual. w2 independently built matching corrected A,L but its SCS attempts timed out/failed to return (failure JSON only, no solver status/Gram/cert). w5 re-audit pass true,audit_complete true: corrected values verified, w1 infeasibility JSON numerical only, w5 did not rerun SDP; **no actual P2 certificate exists**. P2 sampled values all positive (min w4 support23 vertex .159996678; R_full=.226431399>0); no Q<0. No lift to nonproduct P3/P6. No finite-only Θ claim.

## Corrections
- **Phase23 lead "w2 invalid face" retracted:** uniform u=1/49 DOES satisfy W2u=θ^-2 1 (row sum M7=1+2u1=7/θ; residual2.78e−17); B=nullspace(W2) valid. Old w2 error ONLY target scaling: A1=M7−I=u1 A_ind ⇒ T_old=u1 T_true; L_old=L_true+(1−u1)T_true. Old values p2 .263384916,p1² .507012966,uniform1.234902060,w4vertex .308676071; correct values p2 .161684456312,p1² .384305579362,uniform .959181065323,w4vertex .159996678354.
- w1/w2/w3/w4/w5 agree corrected values ≤1e−12; w1 poly error9.3e−16; w4/w5 random errors≤1.8e−13.

## Key results
- w1: fixed A1 indicator/Tcoef; face residual2.78e−17; 50 PSD blocks25×25,16250 Gram vars,2925 constraints,A nnz391950; CLARABEL infeasible145.6s,SCS infeasible25.3s; no Gram/dual/cert.
- w2: independent corrected A,L match; SCS timeouts/failure JSON; no status/Gram/cert.
- w3: true values; old values reproduce missing1/u1; 300 true vertices min .159996678,max .482186946; 300 mixtures .250209–.959055; no Q<0.
- w4: corrected polynomial/A/L; face valid; old values due target only; rational reconstruction theory not applicable without feasible Gram; no cert.
- w5: re-audit pass true,audit_complete true; corrected values/arrays verified; w1 infeasibility numeric only; no actual P2 cert; w2 no solver output; no overclaim.
- Lead: transmitted w1 actual infeasible status to lead; corrected Phase23 wrong-face claim.

## Blockers
No certificate/PSD reconstruction (level1 SOS infeasible in w1); no rigorous dual extracted; w2 no independent solver result; P2 global Q≥0 unproved though sampled all positive; higher module degree/other ansatz not done; lift fails nonproduct P3/P6; no finite-only Θ claim; corridor unchanged.

Files: PHASE24_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_corrected_sdp/, w2_independent_sos/,
w3_corrected_validation/, w4_cert_theory/, w5_phase24_audit/.
