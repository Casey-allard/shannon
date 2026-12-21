# Pod S — POD_REPORT (Phase 4)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-68` |
| Phase | 4 — new spectral upper bounds on Q_H |
| Write scope | `runs/phase4/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no unproved all-n claim |
| Status | Phase-4 complete after harness restart recovery |

## Target and verdict
`Q=Q_H=Q_{<(1,2,3)>}` (49 vertices, 637 edges, 26-regular, Aut 294, rank-11
scheme; α=4, ω=8, θ(Q)=θ(C7)^3/7=5.216754752740535, θ′=Delsarte=θ on Q/powers).
No new admissible all-graph monotone multiplicative functional/closure below
θ(Q) was found. But standard local relaxations **do** separate Q at the finite
level: Lasserre-2 `ρ₂(Q)=4=α(Q)` and `VSC(Q)=5.07863647`. Conditional on the
open H3 constant `C≤5/4` (observed sup ratio 1.25; C5² forces C≥5/4),
`Θ(Q)≤F₂(Q)≤4C≤5<θ(Q)` is an all-n separation of Q (not C7).

## Key results
- **w1:** `rho_2(Q)=4=alpha(Q)` (translation-Fourier reduced 55 orbit vars, 25
  PSD blocks; CLARABEL 3.9999999895/SCS 4.0000001627; reconstructed min eig
  −1.8e-8; dual rounded bound ρ₂(Q)≤4.00657<θ). Finite-level separation gap
  1.21675. θ′(Q)=θ via nonnegative optimal circulant X; Delsarte=θ; α/ω
  exact; inertia 21; calibration C5/G27.
- **w2:** reflexive hom-density monomial LP with Q constraints: optimum
  f(Q)=√21=4.5825757<θ(Q) for all F sets; all candidates invalid (28–31
  connected violations, 19–24 disconnected violations, nonmonotone; exact
  examples K2+K1 f=0.3506<2, c2→c5 f=4.2993>2.0). Weighted-type/Vrana: uniform
  type maximizes concave Aut-invariant refinement; nonuniform weighted theta
  values all below uniform; no improvement. Closures/quotient not all-graph
  functionals.
- **w3:** VSC(Q)=5.07863647 (CLARABEL)/5.07863466 (SCS) <θ(Q) by 2.65%,
  finite-level only (VSC non-submultiplicative). PSD box no rank-4/5 negative
  Gram witness (best +0.00964/+0.00556); rank-6 witness ⇒ Φ_box(Q)≤7>θ.
  Haemers minrank 7>θ (no rank≤6); inertia 21; other nonconic bounds ≥θ.
- **w4:** K̄2 forcing; wrong-side corners fail on Q̄ (α(Q̄)=8); C_λ exact
  conflict (Q λ_Q=2.3482>1; Q̄ λ0=0.6520943 vs K̄2 λ≤0.5; product ≥49);
  tensor-root values θ; quotient π:C7³→Q 7-fold covering gives
  Θ(C7)³≥7Θ(Q) (wrong direction to upper-bound Q); no H-invariant all-graph
  functional.
- **w5:** independent Q cert (exact Q(cosπ/7) spectrum, α=4, ω=8, θ exact,
  θ′=θ, Aut 294, anchors C5/G27) and audit pass=True; rho₂ orbit counts
  reproduced; discrepancies only solver tolerances.
- **Lead:** Q spectrum/character orbits/translation-invariant rank≤4 PSD-box
  LP ruled out all Aut-invariant supports; QH_PROBE_NOTES.md; conditional
  H3→F₂(Q)≤5 theorem; synthesis/reports.

## Blockers
H3 constant C≤5/4 for ρ₂ (exact missing law for conditional all-n Q
separation); VSC exponential absolute deficit; new global monotone
multiplicative functional/corner with f(Q)<θ(Q); PSD box r_+(Q)≥5 lower bound;
ESH/Terwilliger on Q not computed; finite-level values never promoted to Θ
bounds.

## Files
Top: PHASE4_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json,
README.md. Lead: QH_PROBE_NOTES.md, README.md, submission.md,
scripts/qh_spectrum_box.py, outputs/qh_spectrum_box.json. Workers:
w1_spectral_relaxations/, w2_graphlimit_qh/, w3_nonconic_qh/,
w4_quotient_corners/, w5_qh_cert/ (each scripts/outputs; README/submission).
