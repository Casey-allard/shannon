# Pod S — Phase 23 (`c7-pod-s`, task-137, tree-6be26c8968d658d3)

Focus: exact/rational SOS/Handelman/SDP certificate for Q_C0*≥0 on n=2 u1
face P2 (dim24,49 vars); verify; examine lift P3; if not extract dual/
separation. No finite-only Θ claim.

Read: PHASE23_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_p2_handelman/, w2_p2_sos_sdp/,
w3_p2_global/, w4_p2_lift_theory/, w5_phase23_audit/.

Headline: NO certificate obtained. P2 orbit-sum Handelman LP infeasible at
degree3 (85 cols,rank12,Farkas b·y−.1651,max slack−.2008) and degree4
(893 cols,rank81,Farkas b·y−.001372,max slack−.012844,rational y/1000 strict
b·y−.0001826,minAᵀy+1.257e−8 on stored floating A,b; A,b saved; no exact
interval cert). d5+ not attempted. w2 SOS SDP invalid face: B=nullspace(W2)
around uniform gives W2p=θ²/49·1 not P2 θ^-2·1; values inconsistent; not
solved/no cert. P2 sampled min is w4/w5 support23 vertex Q=.159996678354
(w4 C0)/.159996699828(w3), Rfull=.226431399>0, below p2 .161684456/.161684483;
p2 strict first-order local min +1.6971559 but unrestricted Hessian24 neg.
No Q<0/R_full≤0. w5 audit pass true audit_complete true with baseline
correction/numerical-only gaps (audit predates w2 JSON; invalid face flagged).
Lift only products P2⊗P1 dim26, not active nonproduct H/P3/P6. No finite-only
Θ claim; corridor unchanged.
