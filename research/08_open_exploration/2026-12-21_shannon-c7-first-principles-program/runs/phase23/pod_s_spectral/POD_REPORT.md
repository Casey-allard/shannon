# Pod S — POD_REPORT (Phase 23)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-137` |
| Phase | 23 — SOS/Handelman certificate for Q_C0*≥0 on P2 (dim24,49 vars) |
| Write scope | `runs/phase23/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-23 complete |

## Verdict
**No certificate obtained.** P2 orbit-sum Handelman LP is **infeasible at degree3 and degree4** (w1): d3 rank12,Farkas b·y=−.1651191083,max slack−.2008263638; d4 rank81,Farkas b·y=−.001371775247,max slack−.0128443783, with rational y/1000 strict b·y=−.000182585974<0,minAᵀy=+1.25660713e−8>0 on stored floating A,b (A,b saved; no exact interval cert). d5+ not attempted. **w2 quadratic-module SOS SDP is INVALID for P2**: it used u=uniform with B=null_space(W₂), giving W₂p=θ²/49·1=.224629·1 instead of θ^-2·1=.090852·1; its numeric values differ (uniform L1.2349 vs true .95918; p1² .5070 vs .38431; p2 .2634 vs .16168) and its A_sos is for the wrong affine subspace; no solver result (CLARABEL/SCS stopped after ~45s; no status/objective/gap/Gram/eig/residual/cert/dual). **P2 sampled min is NOT p2:** w4/w5 support23 LP vertex has Q=.159996678354 (w4 C0; .159996699828 w3), R_full=.226431399>0, below p2 .161684456/.161684483. p2 is strict first-order local min on boundary (feasible tangent LP min∇Q·d=+1.697155891>0), unrestricted Hessian 24 negative eigenvalues (infeasible directions). No Q<0/R_full≤0 point. w5 audit pass true,audit_complete true with baseline correction/numerical-only gaps (audit predates w2 final JSON; w2 invalid-face flagged here). **Lift:** P2 proof extends only to products P2⊗P1 (dim26) within P3 and tensor powers, not nonproduct H/p1⊗p2/p1³/p_outer; P2 margins large vs active .0022247. No finite-only Θ claim.

## Key results
- w1: orbit counts [1,1,10,73,808] cumulative d3=85,d4=893; d3 rank12 Farkas b·y−.165119,minAᵀy−3.64e−17,||y||2=17.153,max_t−.200826; d4 rank81 Farkas b·y−.00137178,minAᵀy−1.084e−18,||y||2=15.920,max_t−.0128444, rational y/1000 b·y−.000182586,minAᵀy+1.2566e−8 on stored A,b.
- w2: SDP assembled50 blocks25×25,16250 Gram vars,2925 constraints,A2925×16250,nnz391950; not solved; wrong face B=null_space(W2) around uniform; invalid values; no cert/dual.
- w3: p2 .161684483,p1² .384305592,uniform .959181030; 300 vertices .18145–.44119,300 mixtures .19556–.95916,9 SLSQP .18468–.34637; p2 tangent cone min+1.697155891; Hessian unrestricted24 neg; no Q<0.
- w4: P2 geometry N49 rank W²25 dim24 G2 order392 orbits[1,1,10,73,808]; 300 vertices supports23:14,24:47,25:239 minL .159996678 support23,max .482186946; lift only products.
- w5: pass true audit_complete true; reproduced w4 support23 vertex Q .159996678354/.159996699828,C .570917272561,T .334079562499,Rfull .226431399003>0,residual1.25e−16; baseline corrected; w1 d3/d4 infeasible; w2 prep only at audit; no cert.
- Lead: detected w2 wrong-face discrepancy; synthesis.

## Blockers
No actual P2 cert (Handelman d≤4 infeasible; valid SOS SDP not solved; w2 invalid face); P2 sampled min w4 vertex .159996678 below p2, all positive but no global proof; w1 rational Farkas on floating A,b no exact interval/algebraic cert; no lift to nonproduct P3/P6; no finite-only Θ claim; corridor unchanged.

Files: PHASE23_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_p2_handelman/, w2_p2_sos_sdp/,
w3_p2_global/, w4_p2_lift_theory/, w5_phase23_audit/.
