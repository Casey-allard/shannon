# Phase 21 synthesis — Handelman LP numerically infeasible, not certified

**Date:** 2026-12-21. **Team:** Pod S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-21 ledger: 20 entries, **0 solution claims**.

## Actual Handelman LP attempt

The full 586-orbit degree≤3 orbit-sum Handelman LP at `C0*≈.40488175`
was finally assembled (140 sampled positive P3 face points, rank 137).
It returned **HiGHS infeasible numerically**, with a Farkas separator:

- raw `q·y≈−.00130788<0`, `min Aᵀy≈0`;
- rounded y/1000: `q·y≈−.00122398<0`, `min Aᵀy≈+1.18e−9`.

An independent 180-point assembly also gave infeasible with a separator, and
the 586-column rank was 137 with 449 dependencies.

**However this is not an exact certificate.** The worst-case float error
bounds (`ε_q≈1.13e−5`, `ε_A≈1.09e−11`, `||y||₁≈108`) are comparable to the
two strict margins.  The signs are not rigorously preserved.  So:

- the degree≤3 nonnegative orbit-sum Handelman ansatz is strongly
  numerically obstructed at sampled points;
- no exact/invariant pointwise impossible proof is established;
- no global `Q_C0*≥0` proof exists;
- no `Q_C0*<0` counterexample exists.

Other partial tests are not evidence: a 41-variable restricted LP used
points not in P3 (`p≥0` failed), and a 300-point HiGHS run hit solver
unknown/timeout without a dual.

## Independent search

Known normalized Q values remain positive: min `.002224761133` at H and
p_outer; H×H .1505917, uniform n3 .856718, p1 .01335, p2 .16168.
H first-order tangent minimum is `+2.5146267`.
SLSQP from H stays at H; random-vertex start descends to
`.270833` but not near H; no `Q<0` or below-H point was found.
Global proof/counterexample remains open.

## Carried

R_phi/R2/R_J/R_full positive at all tested points.  No uniform proof;
no Θ(C7) bound or finite-only promotion.
