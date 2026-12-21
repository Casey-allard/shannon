# Phase 14 synthesis — sequential row entropy positive; m=4 square codes stuck

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-14 ledger: 37 entries, **0 solution claims**.

## New entropy candidate: sequential full-row collision bound

Wildcard proposal, rigorously defined and tested:

`q_i(·)=Pr_q(Y_i=· | X=x, Y_<i=y_<i)` are 7-symbol conditional rows,
`H(p)−L_n = Σ_i E H(q_i) − nΛ_n ln(1/s)` (chain rule, residual ≤2e−15),
`C_i=Σ q_i²`, and `φ(C)` is the minimum Shannon entropy of a 7-symbol
distribution with collision C.  The relaxation is

`R_phi = Σ_i E φ(C_i) − nΛ_n ln(1/s)`.

**R_phi is positive at every tested point.**  Minimum is `+.15249066` at the
n=3 hyperplane `H` (u1); other values include `.32795693` at p1,
`.43168535` at p2, `.98387080` at p1³, `.75964228` at p1⊗p2,
`+.40748063` at S62, `+.43965000` at S65, `+.48309750` at p*, and
`2.21979867` at uniform n=3.  Tensor additivity was verified:
`R_phi(p⊗r)=R_phi(p)+R_phi(r)`; H^{⊗m} gives `m*.15249066`.

No uniform proof was found.  The Rényi-2 variant
`R2=Σ_i E[−ln C_i]−nΛ_n ln(1/s)` is also positive at all tested points
(minimum `+.08125121` at H u1), but unproved.  The simpler `1−C` bound fails
at H (giving −.037884 even though true R_phi is +.152491).  No per-coordinate
proof is possible: conditional rows have support≤3 and some rows are
deterministic (C_i=1, φ=0); the positive cost is carried by other positions.
A proof must use global cross-coordinate/prefix/KKT structure.

If `R_phi≥c n` uniformly, then `H−L_n≥c n`, giving positive weak-TRMI with
β=c/lnθ and hence conditional `Θ(C7)<θ`; no all-n proof exists.

## m=4 quotient square codes

For `G=Q_(1,1,2,3)` (343 vertices, θ=17.307456…, α=15 exact):

- `G²` has 117,649 vertices, degree 6400, θ(G²)=θ(G)²=299.548039…
  (θ′=θ; no Schrijver improvement).
- Best verified independent set remains the product 15×15=225.
  It lifts to an 11,025-word code in C7^8 (rate 3.201085873, unchanged).
- No code of size ≥226 was found by row-fibre ILS, destroy-repair, or
  structural single-row trades.  All sampled maximum independent sets
  appear saturated; no proof product-optimality.
- θ upper gives α(G²)≤299; row-fibre clique relaxation is weaker
  (LP 321.5625, 120 s MILP dual 320).  Exact α(G²)∈[225,299] open.

No θ-tightness or new lower record.  Carried exact α(Q_H²)=21 (old Q3)
remains finite only.
