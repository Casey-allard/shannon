# Phase 22 synthesis — wider search and mean-Taylor bound

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-22 ledger: 29 entries, **0 solution claims**.

## R_J / B2

Wider searches found no negative `R_J` and no point below H:
minimum remains H `.0812512111`.  New valid mean-Taylor bound:

`B2 := Σ_i [z_i + z_i²/2] − target ≤ R_J`,

where `z_i=1−E C_i`.  `B1=Σz_i−target` fails at H (−.03788) and H×H
(−.07577) only; the quadratic mean-curvature term `½(Σz)²=.084935`
flips H positive.  B2 is positive on every tested point:
minimum `+.04705074` at H; H×H .09410, Hdef .11350, S20 .18977,
p1 .19453, S62 .20498, S65 .22553, p2 .22611, p* .24940, uniform n3
1.59037, etc.

No uniform `B2≥c n` proof exists.  Pointwise B2 fails for row-adjacent
probability p>.75187 (u1), and deterministic adjacent rows have z=0 while
carrying positive energy share; H levels i=2,3 have negative per-level
drift.  KKT/coverage/support≤3 give no `E C_i`–energy relation.  Prefix
sums are positive only empirically.

**Correction:** `K2=B2+½ΣVar(C_i)` is valid only for R2, not R_J; it can
exceed R_J on many rows (e.g. p1 .220217>.2049999).  Such inequalities
are not counterexamples to R_J.

## Q_C0* search

No `Q<0`, `R_full≤0`, or below-H point found:

- 134 P3 LP vertices min H `.00222473747`; 100 mixtures min H;
  H directional rays increase; valid SLSQP starts ≥H.
- 40 random LP vertices (support125) min Q .40565; 200 low-point mixtures
  min .05630; 780 products positive, lowest .03989 at uniform×uniform.
- Structured n6 hyperplanes: 8 allowed signed-permutation patterns; all
  have R_full≥2.11, minimum L `.002224811` at p_outer (near H).
- A few giant-negative SLSQP outputs are invalid negative-mass divergences
  (p_min<−100), not counterexamples.

No global proof/certificate exists.  The Phase-21 Handelman numerical
obstruction remains not an exact dual.  No Θ bound.
