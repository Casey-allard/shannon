# Phase 17 synthesis — valid R_J/R_full bounds; n=6 non-product search

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-17 ledger: 32 entries, **0 solution claims**.

## Valid entropy lower bounds now

Four valid bounds below `H−L` are in play:

- `R_phi = Σ_i E φ(C_i) − nΛ_n ln(1/s)`,
- `R2 = Σ_i E[−ln C_i] − nΛ_n ln(1/s)`,
- `R_J = Σ_i −ln(E C_i) − nΛ_n ln(1/s)` (new; per-level Jensen),
- `R_full = −ln C_full − nΛ_n ln(1/s)`, where
  `C_full=Σ_x p_x C_x`, `C_x=Σ_y K_x(y)²`
  (new valid full-row Rényi-2 + Jensen bound).

Proved hierarchy: `R_rep≤R2≤R_phi≤H−L`, `R_J≤R2≤H−L`, and
`R_full≤H−L`.  `R_full` and `R2` are not ordered in general; the earlier
claim that an arbitrary-joint example refuted `R_full≤R2` had the sign
reversed.

All bounds are positive at every tested point.  Minimum `R_J/R2` is
`.0812512111` at H u1; H×H gives exactly twice: `.16250242`.  `R_phi`
minimum `.15249066`; `R_rep` minimum `.08125121`; `R_full` minimum
`.08125121`.  All are tensor-additive.

No uniform proof of `≥c n` exists.  Per-coordinate positivity fails at H
(levels 2,3 have deterministic `C_i=1`); all prefix sums were positive on
known rows but only empirically.  No uniform lower bound on Λ is known.

## n=6 non-product face — no lower point

- `H×H` remains the best known point:
  `R_phi=.304981325907`, `R2=.162502422177`, `m=θ^{-6}`.
- An explicit non-product P6 point (uniform on a 16807-point hyperplane)
  has `R_phi=2.460887309`, much larger; the mixture ray from H×H increases
  monotonically (initial slopes `R_phi≈+8.0118`, `R2≈+2.7807`).
- Mixtures with other hyperplanes/cosets/Q×H/Q×Q all exceed H×H.
- At H×H, `R_phi` has a `+∞` right derivative in generic non-product
  directions from the C=1 boundary kink; the ordinary Hessian does not
  exist.  Complete n=6 face optimization is still open.

No `R_phi≤0`, `R2≤0`, `R_J≤0`, or `R_full≤0` counterexample was found and
no global proof exists.
