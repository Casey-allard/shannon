# Phase 16 synthesis — two-replica overlap and R_phi face optimization

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-16 ledger: 30 entries, **0 solution claims**.

## Two-replica collision target

For `Z(x)=∏_i C_i(x)` the Jensen collapse is valid:

`R_rep := −ln E_q[Z] − nΛ_n ln(1/s) ≤ R2 ≤ R_phi ≤ H−L`.

The proposed closed form
`E_q[Z]=m^{-2}Σ_{x,y}p_xp_y²W_xy²` is **false in general**.  The right-hand
side is the expected **full-row** collision `E_q[Σ_y K_x(y)²]`, not the
product of sequential conditional collisions.  At p2 n=2 the actual
`E[Z]=.6174995000` versus candidate `.6129735246`; differences can have
either sign.

Using the correct sequential `E[Z]`:

- `R_rep` is positive at every tested point; minimum `.08125121` at H u1,
  then `.16250242` at H×H (exactly 2×), `.16662106` at Hdef s=.6,
  `.20374654` at S20, `.20499990` at p1, `.25355816` at p2,
  `.23303594` at S62, `.22822529` at p*.
- `R_rep` and `R2` are exactly tensor-additive; H^{⊗m} gives
  `m*.08125121`.
- No `R_rep≤0` or `R2≤0` point was found.  A proof needs an upper bound
  `E[Z]≤exp(−target−cn)`; no such bound is known.  A negative `R_rep` would
  kill only this Jensen relaxation, not R2/R_phi/TRMI.

## R_phi optimization over the u1 face

At n=3 `P_3` has affine dimension 218; starting at H, direct optimization
and random/ray tests found no point with smaller R_phi or R2:

- H remains best at `R_phi=.152490662954`, `R2=.081251211089`.
- 25 random LP vertices give R_phi .777–.888; random mixtures min .316;
  SLSQP from interior starts returns to H; directional slopes from H all
  positive.
- n=6: H×H is best product with 2× values; n3/P3/n2 random products are
  larger; non-product n6 mixtures not exhaustively tested.
- Ordinary Hessian at H does not exist: deterministic boundary rows have
  C=1 where φ is not C².  An interior `.99H+.01 uniform` Hessian is strongly
  indefinite, so naive convexity/positive-Hessian proofs fail.

No uniform lower bound `R_phi≥c n`, `R2≥c n`, or `Λ_n≥Λ0` is proved.
No certified-global counterexample exists.

## Carried

`α(Q_H²)=21` exact finite; no theta-tightness; no new strict bound.
