# Pod S — POD_REPORT (Phase 17)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-121` |
| Phase | 17 — optimize n=6 non-product u1 face R_phi/R2 |
| Write scope | `runs/phase17/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-17 complete |

## Verdict
**No n=6 non-product point with Rφ below H×H (Rφ=.304981325907, R2=.162502422177) or Rφ≤0 found.** H×H remains best known. Explicit exact non-product P6 point `p_outer=uniform on H6=ker(1,2,3,1,2,3)` support16807 gives **Rφ=2.460887309354, R2=2.301911489432**; feasible mixture ray p_t=(1−t)H×H+t p_outer increases monotonically: t=.001 .312993/.165283, .01 .365360/.190331, .1 .710510/.442205, .5 1.776282/1.511383, 1 2.460887/2.301911. Initial slopes Rφ≈+8.011768, R2≈+2.78069. Hyperplane-product mixtures, Q×H/Q×Q mixtures, n3 tangent directions, H×H+coset mixtures all above H×H. Theory: H×H vertex P6 dim102024; generic non-product Rφ first variation +∞ barrier from φ(1−ε)≈(ε/2)(1+ln(2/ε)); R2 deterministic-level derivatives nonnegative, nondeterministic levels0,3 sign unproved. **No global proof; sample bounds only; no counterexample.** w5 audit pass true, discrepancies empty.

## Key results
- w1: exact evaluator; p_t full table; mixtures/tangents above; slopes positive.
- w2: baseline/p_outer/Q×H t.1 .570842/.353864, t.5 .955650/.781306; Q×Q t.5 1.086573/.916790; all above.
- w3: final full p_t ray t=.001–1 matching w1; earlier nonproduct .5 mixtures Rφ1.08657–1.20125 (support4753–4802); all above H×H; sample only, no below.
- w4: P6 dim102024/support2401/H×H vertex; product tangent436, nonproduct101588; explicit p_outer P6; Rφ +∞ first variation generic; R2 deterministic levels nonneg; signs open.
- w5: audit pass true; own evaluator H×H Rφ.3049813259074/R2.1625024221775, p1^6=1.967741593173/1.583778157244; H×H+coset mixtures increase.
- Lead: independent sparse p_outer 2.460887309353969/2.3019114894321; synthesis.

## Blockers
No below/≤0 candidate; global positivity/minimality unproved; R2 nondeterministic signs open; far non-product directions/finite-t dips unexplored; sample only; no finite-only Θ claim.

Files: PHASE17_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n6_eval_face/, w2_mixture_optim/,
w3_sample_bounds/, w4_n6_tangent_theory/, w5_phase17_audit/.
