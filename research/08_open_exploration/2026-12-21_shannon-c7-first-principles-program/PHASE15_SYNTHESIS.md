# Phase 15 synthesis — support-size route refuted; R_phi still open

**Date:** 2026-12-21. **Team:** Pods E,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-15 ledger: 25 entries, **0 solution claims**.

## Support-size lower bound is invalid

The attempt to lower-bound `H(Y|X)` by
`E[L(a)]`, `L(a)=log C(n,a)+a ln2` (the log number of `Y`-states for given
`a` adjacent coordinates), has the wrong direction:

- `H(Y|X)≥H(Y|X,a)` is true,
- but fixed `(X,a)` support size gives only the upper bound
  `H(Y|X,a)≤E[L(a)]`.

An explicit general counterexample exists (X constant, a uniform on
{0,1,2}, Y deterministic given a: `H(Y|X)=ln3=1.0986 < E[L]=1.4256`).
More importantly, the exact global `u1` minimizer `H×H` at n=6 refutes
`H(Y|X)≥E[L]`: its `a`-distribution gives `E[L]=2.19696479` while
`H(Y|X)=1.48814336`; `H−L=.58806927` is also smaller than
`Sgap=E[L]−μln(1/s)=1.29689070`.

So the support-size `Sgap` is an empirical diagnostic only, not a lower
bound.  All claims transferring it to the entropy gap are retracted.

## What remains valid

- The chain rule `H(Y|X)=Σ_i E H(q_i)` and
  `H(p)−L_n=Σ_i E H(q_i)−nΛ_n ln(1/s)` are exact.
- `H(q_i)≥φ(C_i)` gives the valid lower bound
  `R_phi=Σ_i E φ(C_i)−nΛ_n ln(1/s)≤H−L`.
  `R2=Σ_i E[−ln C_i]−nΛ_n ln(1/s)` is also valid.
- Both are positive at every tested exact minimizer:
  `R_phi≥.15249066` (at H u1) and `R2≥.08125121`.  Neither is proved
  uniformly.
- `R_phi` is additive on tensor products; H^{⊗m} gives `m*.15249066`.
- The weaker `1−C` bound fails at H (`R1=−.037884`), so a proof cannot be
  pointwise/per-coordinate; some conditional rows are deterministic with
  `C_i=1, φ(C_i)=0`.

No uniform lower bound `Λ_n≥Λ0>0` was proved.  Known minimum is
`Λ≈.129620` at p* n=3 s=.6; at s=1 crystals have Λ=0 and are global.
Even such a bound would not repair the invalid support-size step.

## Carried

`α(Q_H²)=21` remains exact finite; no θ-tightness proof; no all-n
theta-rate or other strict upper bound below θ.  True entropy gap,
weak-TRMI, collision/PZ remain open and unrefuted.
