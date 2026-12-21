# Pod S — Phase 5 (`c7-pod-s`, task-74, tree-6be26c8968d658d3)

Focus: attack H3 for rho_2: rho_2(G⊠H) ≤ C rho_2(G)rho_2(H); prove finite C
or find exact unbounded-ratio falsifier; especially C≤5/4 / ≤1.3041887 for Q_H.
No finite-only C7 claim.

Read: PHASE5_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/(H3_STATUS_NOTES.md,scripts/verify_h3_bounds.py,
outputs/h3_c_bounds.json) -> w1_h3_theory/, w2_unbounded_search/,
w3_h3_upper/, w4_h3_cert/, w5_h3_verify/.

Headline: H3 universal constant remains OPEN. PROVED general size-dependent
bound R(G,H)≤min(|G|/rho_2(G),|H|/rho_2(H))≤min(|G|,|H|) via slice marginal
pseudoexpectations. Q² 21-set (independently verified 210 pairs 0 conflicts)
forces C≥21/rho_2(Q)²: numerical rho_2(Q)≤4.00657 gives C≥1.3082 (exact
21/16=1.3125 if rho_2(Q)=4), numerically killing Phase-4 C≤5/4 route (with
rigor caveat: rho_2(Q) upper is rounded-dual residual not exact rational PSD;
exact disjunction [rho_2(Q)≥4.0987803] or [H3 C≤5/4 fails]). w2 reports
Paley13 R=13/9≈1.4444 (not independently re-certified). No unbounded family;
Mycielski complements R=5/4 constant; small census max R=1.25. Necessary
condition constant H3 ⇒ Θ(G)≤C rho_2(G) all G ⇒ C≥sup Θ/rho_2. Corridor
unchanged; no finite-level Θ claim. Pinned Python, no git/installs/pycache.
