# Pod S — POD_REPORT (Phase 9)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-93` |
| Phase | 9 — nonlinear u1-face collision bound |
| Write scope | `runs/phase9/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-9 complete |

## Verdict
Collision bound `||p||²≤7^{-2n/3}` for p∈P_n=ker R_n∩Δ at u1 remains
**OPEN**. No proof and **no certified counterexample n≤4**; n=3 hyperplane
attains exact equality `||p_H||²=1/49=7^{-2}`, `H=2ln7`. Stronger n=2
relaxations remain too weak: level-1 moment SDP `.0908520`, PD autocorrelation
LP `.09085197`, pair majorization `.0907953`, all > target `.0746797`;
exhaustive Qhull vertex enumeration incomplete. No nonuniform p above target
or H below floor found; s>u1 not attempted.

## Key results
- w2: no counterexample n2/n3/n4; sparse support random search negative;
  collision ascent n3 best stays p_H equality; structured products pass;
  n4 target 7^{-8/3}=.00557705884 corrected.
- w3: n2 1500 vertices min H2.846534, max ||p||².063173156; exact vertex
  criterion verified; level-1 moment SDP/autocorrelation LP/majorization all
  ~.09085 too weak; Qhull halfspace intersection not finished.
- w5: audit pass, discrepancies empty; n3 hyperplane exact equality/vertex;
  lead n3 point face residuals 1e-14; 100 coset mixtures pass; independent
  250 random n2 vertices max collision .061363 minH2.9121; no valid SOS/dual
  proof found.
- w1/w4: no proof/counterexample; null-result theory/SOS reports.
- Lead: n3 sparse-objective LP (60 trials) support125 min H4.452426 max
  collision .014151<1/49; synthesis.

## Blockers
B1 collision/entropy bound all P_n; B2 n=2 global cert; B3 n=3 sparse/
nonuniform support classification; B4 higher-order SOS/branch-and-bound;
B5 s>u1 extension; B6 no Θ claim.

Files: PHASE9_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_collision_theory/,
w2_counterexample_search/, w3_n2_global/, w4_sos_polynomial/,
w5_phase9_audit/.
