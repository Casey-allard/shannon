# Phase 8 synthesis — entropy-gap lemma and Q_H histogram progress

**Date:** 2026-12-21. **Team:** Pods E,S,L,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-8 ledger: 32 entries, **0 solution claims**.

## Entropy-gap target (unproved, no counterexample)

It remains enough to prove, for every global minimizer on `[u1,3/5]`,

`H(p) ≥ (17/16)L_n`, where `L_n=−ln m_n`,

or the stronger `H≥(2/3)n ln7`.  No certified-global violation was found.
Every known window candidate passes; the tightest is the exact `u1`
hyperplane global minimizer, where `H=H2=ln49`, `L_3=3lnθ`, and
`H−(17/16)L=+.069173`.

Exact reductions:

- `I_q=L_n−nΛ ln(1/s)≤L_n`, so `H≥(17/16)L_n` gives
  `nΔ≥L_n/16≥I_q/16`, i.e. TRMI(1/16).
- Since `H≥H2=L_n+ln(1/q_x)`, `H2≥(17/16)L_n` is equivalent to
  `q_x≤m_n^{1/16}`, equivalently `||p||²≤m_n^{17/16}`.
- A uniform constant `H≥L_n+c n` yields TRMI with a positive uniform β;
  `β=1/16` needs `c≥lnθ/16=.074953868`.
- `H≥(17/16)n lnθ=1.27421576n` suffices; `H≥(2/3)n ln7=1.29727343n` is
  stronger.  Outside-window `s=.7` crystals violate the floor.

The lemma was not proved.  The best known universal bound is only
`p_x≤θ^{-n}` (`H≥n lnθ`), and the linear/collision/majorization relaxations
give `max p_x` or `max ||p||²` strictly above the needed collision target.
A proof must use entropy or quadratic factorization beyond linear
relaxations.

## The u1 face

At `s=u1`, `P_n=ker R_n∩Δ` is the set of global minimizers.  It is
equivalent to Fourier support in `{0}∪Z^n` (or zero on the 5-symbol box
`B^n`), with rank `5^n−1`, kernel dimension `7^n−5^n+1`, affine dimension
`7^n−5^n`.

- Exact vertex characterization: a vertex is supported on a set of size
  ≤`5^n` on which the box characters are independent, with the unique
  positive solution.  Entropy is concave, so its minimum is at a vertex.
- Proposal: prove `||p||²≤7^{-2n/3}` for all `p∈P_n`.  This would imply
  `H≥H2≥(2/3)n ln7`, hence the full `u1`-face weak-TRMI(1/16) (and exact
  ratio ≥.0817265571).  It holds in all samples for n=1,2,3 and is tight at
  the n=3 hyperplane.  No proof or counterexample.
- Nonlinear vertices exist already at n=2 (support 21, nonuniform weights),
  so the Alon–Füredi linear-code proof is not exhaustive.

## Q_H: α(Q_H²) remains {21,22}, with new histogram reduction

The exact value is still open.  A new exact decomposition by
`a=#{x:m_x=2}` eliminates all nonbinary row-fibre orbits:

- known 90 orbits: a=0:84, a=1:3, a=2:1, a=3:2;
- fixing the doubled rows up to stabilizer, all a=1 (1 rep), a=2 (10 reps),
  a=3 (198 reps) cases are HiGHS infeasible.

So remaining unknown patterns are only:

1. `a=0` binary size-22 patterns (84 known orbits; MILP with 1379 clique rows
   and 10,142 sparse cuts still timed out);
2. `a≥4` (no known feasible pattern; fixed-histogram SA found none, no proof).

Any new 22-set would still need a lift; all known 90 orbits lift UNSAT.

## Other carried status

- H3 route dead for every constant; universal finite H3 open.
- `G_p(C7)≥θ` for `p≥0.12381820485…`; `p<p*`/G_p≥H_f/top-k product open.
- Tensor Q~ still has five certificate-less hard candidates
  (E77_6,13,16,28,F567_O34_allones); no Q=3 or Q~<θ.
- Pod V recorded all retractions and the numerical/heuristic status of
  searches.  No finite-only number is promoted to a Θ bound.
