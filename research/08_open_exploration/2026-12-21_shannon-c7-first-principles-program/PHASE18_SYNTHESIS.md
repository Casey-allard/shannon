# Phase 18 synthesis — direct optimization of R_J and R_full

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-18 ledger: 26 entries, **0 solution claims**.

## Direct optimization/search

`R_J=Σ_i −ln(E C_i)−target` and
`R_full=−ln C_full−target` are both valid lower bounds on `H−L`.
No point with `R_J≤0`, `R_full≤0`, or below H was found.

- H (n=3,u1) remains the sampled minimum for both:
  `R_J=R_full=R2=.08125121108865`.
- H×H (n=6) gives exactly 2×: `.162502422177`.
- n=1 p1 gives `.2049999034`; n=2 p2 gives
  `R_J=.2346965315`, `R_full=.2609146756`.
- Random P3 vertices give R_J ≥.4849 and R_full ≥.4124;
  all rays and mixtures from H increase (finite positive first slopes:
  R_J≈1.82–2.19, R_full≈1.09–1.23).
- n=6 non-product points and mixtures all lie above H×H.

No uniform proof was obtained. H is a boundary point with deterministic rows
(`C_i=1`), so ordinary Hessian/convexity arguments do not apply;
per-coordinate positivity fails there. All searches are finite and
non-exhaustive.

## Corrections

- `R_full` is valid; it is not ordered with `R2`/`R_J` in general.
  The Phase-17 “arbitrary-joint counterexample” had the inequality sign
  reversed and is retracted.
- The Phase-18 abstract witness `R_full=4.4394>R2=.0173` was found to use
  unnormalized q entries (`ΣZ=.02360`), so it was invalid.  Non-ordering is
  true; a valid normalized example exists (e.g. a 2×2×2 Dirichlet sample
  with `R_full=1.01614>R2=.93996`).
- The `p_min≈−2e−13` SLSQP point slightly below H is optimizer tolerance and
  infeasible, not a counterexample.

The live missing lemma remains: prove a uniform positive `c n` lower bound
for `R_J`, `R_full`, `R2`, or `R_phi` for all window global minimizers; any
one gives the strict upper-bound route.
