# Phase 26 synthesis — universal superadditivity of R_J is false

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-26 ledger: 31 entries, **0 solution claims**.

## Main refutation

The attempted universal inequality
`R_J(p) ≥ Σ_a w_a R_J(p_a)` (first-coordinate X-slices) is **false** for
arbitrary probability p, using the correctly normalized conditional q.
An independently reproduced n=2 witness has

- `R_J=.2305515243`, `R2=.3208106962`, target .2179547182;
- weighted slice R_J `.3107921780`;
- surplus `Δ=−.0802406537`.

Random search also found arbitrary n=2 points with negative `R_J` itself
(e.g. `R_J≈−.00153230`).  Their saved `H−L` is positive (`.03783` / `.03395`),
so the negativity is a failure of the `R_J` relaxation, not negative `H−L`;
`R_J≤R2≤H−L` remains valid.  n=1 arbitrary R_J≥0 held in >30k samples but
is unproved.

**Further evaluator correction:** Pod V w2's arbitrary-p numbers are also
invalid from the same missing row-mass factor.  The cited counts/values
`361/4000`, `minΔ−.1209108`, `n3 45/740`, `83/4000 R_J<0`, `minR_J−.0074103`
must not be used; the universal refutation and negative-R_J findings stand
via w1/w3/w4/w5 only.

## Pod S witness correction

Pod S’s own negative-surplus and negative-R_J witnesses were produced by a
slice evaluator missing the q row-marginal weight on nonstationary rows
(e.g. its n2 point actually has `R_J=.2642812408`, weighted slice
`.2301143989`, surplus `+.0341668419`).  Its specific negative-D numerical
witnesses and the claim that the weight convention was “corrected” must not
be cited.  The qualitative equality/crystal analysis and rigorous crystal
exclusion bounds are usable; the universal refutation stands independently
through Pod E’s normalized evaluator and Pod V’s recomputation.

## What survives

All tested face/global points remain positive and satisfy the inequality
with positive surplus:
H `.08125121`, p2/p2² `.11421466`, p1 products `.20499990`,
uniform `.70359941`, S62 `.05198555`, S65 `.06106059`, p* `.06817007`,
S20/S20² `.07237349`, Hdef `.08125121`, H×H `.08125121`.
No face counterexample exists.  But there is no face-only proof.

Iteration cannot give a linear gap even if the universal inequality were
true: leaves contribute only `R_J≥0`; linear growth needs a per-level
quantitative surplus.  Crystals have R_J=0 and equality; products
`w⊗r` with w on an independent set also have Δ=0.  Support/ℓ1 residual
exclusion is rigorous for independent-set crystals, but nonzero equality
families remain far from P_n with no quantitative gap proved.

P_26 PTC and Pod V accept the corrected refutation; no Θ(C7) bound moved.
