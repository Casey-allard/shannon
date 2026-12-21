# c7-pod-e — Phase 11 lead (Gibbs-coupling entropy bound refuted; true entropy gap open)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-100` · **Phase:** 11 (goal round 10)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-100; read PHASE10_SYNTHESIS; created phase-11 dir +
   `PHASE11_BRIEF.md`; reactivated same five workers on the Gibbs-coupling
   target `Σp_x h_bin(p_x/m_n) ≥ nΛ_n ln(1/s)+c n`.
2. Independently verified w2's refutation: at exact uniform global minimizers
   at s=u1, `M_bin` = n2 `−.086832451`, n3 `−.590250355`, n4 `−1.039214211`,
   n5..n8 more negative, c→−.3097697262; so target false for every c>0
   (already c=0). Recorded K^perp, H×H, p1^4 and vertex family H^{⊗m}
   (m≥2) negatives; h1 alternative fails too.
3. Developed/tested new cap-aware row entropy bound φ_s (proved
   `H(Y|X)≥Σpφ_s(r)≥Σp h_bin(r)`), then found it also insufficient: uniform
   u1 `Psi` n1 +.382020, n2 +.376014, n3 +.002639, n4 −.394651, n5 −.768574,
   n6 −1.118733, →−∞; H×H n6 −.213078. Recorded exact slack explanation
   `M_bin=H−L−Δ`, Δ=Σp(1−r)H(w)≥0; must use full off-diagonal row entropy.
4. Synthesized `PHASE11_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase11_summary.json`.

## Outcome

- **Target refuted for every c>0 at uniform global minimizers u1 n≥2 and vertex
  family H^{⊗m} m≥2; cap-aware φ_s also insufficient.** True entropy gap
  `H−L>0` and weak TRMI unrefuted but unproved; no certified-global
  counterexample; no solution. w5 PTC PASS 7/7.
- Remaining open: full off-diagonal row entropy `H(K_x)` lower bound (using
  multiplicity `C(n,a)2^a`, weights `r_ys^a`, KKT/coverage/support), or any
  weak gap/collision/PZ proof, or certified counterexample.

## Files

`README.md`, `submission.json`, `outputs/lead_phase11_summary.json`.
Root deliverables: `PHASE11_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `PHASE11_BRIEF.md`.
