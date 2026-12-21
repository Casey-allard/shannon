# Phase 20 synthesis — Bellman equivalence and SOS-certificate attempt

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-20 ledger: 29 entries, **0 solution claims**.

## Retraction: false lower-cap on R_full

The Phase-19 reported mixture value `R_full=.11489899` was wrong (a
double-`p_y` bug).  The corrected value for
`0.8H×H+0.2H2×H2` is:

`C_full=.19988563949`, `target=1.20680825827`, `R_full=.40320162027`,
`R_full/6=.06720027 > c_H=.02708374`.

So the `c_cap=.01915` is retracted.  H remains the tightest tested
per-coordinate R_full point, and H×H saturates at `c_H`.

## Bellman potential

- `W_A` (remaining C-collision product) and `W_B` (remaining path
  probabilities) are harmonic eigenvalue-1 under their respective operators.
- Scaling by `ρ^{-(n-i)}` gives exact `TV=ρ³V`; the root is
  `exp(−R+nc)`.
- A nonnegative super-solution with terminal≥1 and root≤1 exists only if
  the averaged inequality is already true.  Thus the arbitrary-V Bellman LP
  is equivalent to the target, not an independent proof shortcut.
- At `c_H`, all exact harmonic roots tested are ≤1.  H and H×H have root1
  (saturation); Hdef .91817, uniform .13140, p1 .83701, p2 .81923/.81323,
  p1³ .58640, p1⊗p2 .68571/.68068, S62 .85917/.85187, p* .86332/.85462.

No strict global potential/ρ certificate and no positive-probability cycle
were found.

## SOS/Handelman for the tangent cubic

The tangent reduction `Q_C0/m²≤R_full` is correct; its known-benchmark
maximin is C0*≈.40488175, positive on all six known benchmarks (minimum
+.00222474 at H/p_outer).  H is first-order optimal: minimum tangent
derivative over the feasible tangent cone is +2.51462666.

No actual SOS/Handelman SDP was assembled or solved:

- Handelman degree-3 has 586 orbit variables after symmetry, but the
  invariant equality constraints/Gram were not built;
- dense degree-2 Gram has 59,340 monomials / ≈1.76e9 entries; translation
  blocks still leave ≈5.16e6 invariant variables;
- positivity multipliers are missing and a degree-3 nonhomogeneous cubic
  needs homogenization.

No rigorous dual gap, interval B&B bound, or separating direction with
`Q<0` was found.  The route remains open.

## Carried

R_phi, R2, R_J, R_full remain positive at all tested points; no uniform
proof exists.  No Θ(C7) bound or finite-only promotion.
