# Phase 19 synthesis — Bellman contraction and tangent-SOS route

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-19 ledger: 29 entries, **0 solution claims**.

## Bellman contraction

The `V≡1` three-step contraction with `C`-collision multipliers is false at
positive-probability prefixes.  Worst tested ratio `1.6402238` at p1³,
prefix `x2=x3=x4=5`, weight `.02738429`; many other exact candidates fail.
H u1 and H×H saturate ratio 1 (not a violation); Hdef/uniform pass.

No positive-probability cycle/path makes R_rep/R_full nonpositive: the worst
`C`-path ratio was `1.74768` at a non-product n6 point, but its corrected
R_full is `.40320162>0` (Phase 20 fixed a double-`p_y` bug).  `V=1` failure is not a counterexample to the averaged
bounds.

The Bellman potential route with arbitrary `V` is equivalent to the target:
the canonical suffix potentials are harmonic (eigenvalue 1) under the two
operators, and a strict super-solution would directly yield
`R_full≥c n`.  No admissible V/ρ certificate was found.

Important operator distinction:

- `C_j=Σq_j²` multipliers control `E[Z]=E[∏ C_j]`, hence R_rep, not C_full.
- Path probabilities `q_j(Y_j)` control `C_full` and R_full.

They coincide at H/uniform/H×H/p1^k but differ at p2, S62, p*, etc.

## Tangent cubic reduction for R_full

Using the tangent lower bound for `−ln`, for any C0>0:

`Q_C0(p)/m² = 1−lnC0 − C_full(p)/C0 − target(p) ≤ R_full(p)`.

The correct normalization is
`m²(1−lnC0) − (1/C0)Σ p_xp_y²W_xy² − m ln(1/u1)Σp_xp_yW_xy a(x,y)`
with `m=θ^{-3}`.  `Q` is a cubic on P3.

- C0=1 fails at H (Q/m²=-.03788), so the `1−C` bound cannot suffice.
- C0=C_H works at H but fails at some known n6 points.
- The maximin over five benchmarks is C0*≈.40488175–.40488177, giving
  positive tangent lower bound on all six tested benchmarks, with minimum
  +.00222474 at H and p_outer.

No SOS/moment SDP or interval B&B certificate was constructed.  The
degree-2 Gram in 343 variables would have ~59,340 monomials before symmetry
reduction, and positivity multipliers are still missing.  No counterexample
`R_full≤0` or `Q_C0<0` at tested C0 was found.

## Carried

The valid bounds R_phi/R2/R_J/R_full remain positive at all tested points.
No uniform positivity proof exists.  No Θ bound or finite-only promotion.
