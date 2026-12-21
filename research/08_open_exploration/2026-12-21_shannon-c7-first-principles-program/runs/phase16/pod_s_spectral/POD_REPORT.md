# Pod S — POD_REPORT (Phase 16)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-118` |
| Phase | 16 — optimize R_phi/R2 over P_n=kerR_n∩Δ at u1 (H n3, H×H n6) |
| Write scope | `runs/phase16/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-16 complete |

## Verdict
**No p with Rφ≤0 or R2≤0 found; no tested point below H n3** (Rφ=.152490662954,
R2=.081251211089) **or H×H n6** (Rφ=.304981325907=.2×, R2=.162502422177=2×).
Every random LP vertex, convex mixture, local ray, SLSQP start, product/P2/P3/
hyperplane/n6 sparse point tested is positive and above H/H×H. **No global
positivity/minimality proof; no counterexample.** H is a singular boundary
vertex: φ(C) not C² at C=1 (φ(1−ε)≈ε|logε|), ordinary Hessian at H does not
exist. Interior mixture pδ=.99H+.01uniform Rφ=.211106/R2=.106894 >H; Hessian
there strongly indefinite (Rφ all218 eig negative, R2 217 negative+98.61),
ruling out naive convexity/positive-Hessian proof. Non-product n6 mixtures and
full P6 optimization unexplored. Known caps c≤.0508302209845985 (φ),
c2≤.0270837370295508 (R2). Sequential bound remains unrefuted/unproved.

## Key results
- w1: P3 rank125/dim218, exact gradients; 25 vertices Rφ .777–.888; mixtures
  >.316; SLSQP interior starts return H; slopes toward uniform +12.66/+2.56,
  toward25 vertices min +7.9768/+1.7854.
- w2: H×H additive; P3 80 vertices min .798/.623;134 mixtures .432/.268;8
  hyperplanes equal H; mixtures high; P2 best .4795/.368; product best H×H;
  exact sparse n6 evaluator validated; non-product n6 sweep not done.
- w3: 12 vertices Rφ .812–.915;60 mixtures min .887/.703; earlier100 mixture
  .739/.539; H→12 vertices min slopes ≥8.887/1.997; coset lines equal H
  endpoints barrier .2–.98; n2 p2 .4317/.3115 all above.
- w4: boundary tangent cone; φ singular at1; interior Hessian all Rφ negative
  [−54638.9,−3261.3], R2 217 neg one+98.61; not Hessian at H, not
  counterexample; naive convexity ruled out.
- w5: audit pass true discrepancies empty; base values/chain/H×H additive/
  local perturbations verified; raw zero-mode d at H invalid.
- Lead: coordination/synthesis.

## Blockers
No counterexample; global positivity/minimality unproved; singular boundary
no ordinary Hessian; non-product n6/global P6/far-start/global P3/n≥7 untested;
no uniform lower bound on Rφ/R2/Λ; no finite-only Θ claim.

Files: PHASE16_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n3_optim/, w2_n6_optim/,
w3_mixtures_global/, w4_theory_deriv/, w5_phase16_audit/.
