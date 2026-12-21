# Phase 11 synthesis — Gibbs-coupling target refuted; true gap still open

**Date:** 2026-12-21. **Team:** Pods E,S,A,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-11 ledger: 37 entries, **0 solution claims**.

## CE/Gibbs target refuted

The valid pointwise inequality

`H(p)−L_n ≥ Σ_x p_x h_bin(p_x/m_n) − nΛ_n ln(1/s)`

cannot be made uniformly positive.

- At `s=u1`, the uniform distribution `p=1/7^n` is an exact global minimizer
  for every n.  With `Λ=2u1/(1+2u1)=.52604754…` and
  `nΛln(1/u1)=.3097697262n`, the RHS is
  n=1 `+.382019891`, n=2 `−.086832451`, n=3 `−.590250355`, n=4
  `−1.039214211`, and tends to `−∞`.
- The same failure occurs at `H^{⊗m}` global vertices for m≥2
  (m=2: `.2130775` negative), at a K⊥ n=4 global point, and at `p1^4`.
- This does **not** refute the true entropy gap: at uniform n=3,
  `H−L=2.239944784>0`; the CE lower bound drops almost all off-diagonal
  conditional entropy.  For example, the lost slack at uniform n=3 is
  `2.830194`.

A cap-aware row bound using diag `r_x` and off-diagonal atoms ≤s also fails
uniformly at n≥4.  Quadratic `h_bin` lower bounds fail at uniform too.
A proof must control the full conditional entropy/off-diagonal row
structure, not just diagonal atoms.

## True open targets

No proof and no certified-global counterexample for any of:

- the true entropy gap `H(p)−L_n ≥ c n` with c>0;
- any positive uniform weak-TRMI constant;
- `H≥(17/16)L_n`, `H≥(2/3)n ln7`;
- collision `||p||²≤m_n^{17/16}` / `q_x≤m_n^{1/16}`;
- the Paley–Zygmund second-moment condition.

All known window candidates pass; the minimum `c=(H−L)/n` is
`.0980115451` at the u1 hyperplane.  A sufficient missing lemma is exponential
collision decay `q_x≤e^{-cn}`.

## n=2 global certification

Global optimality for n=2 is still not certified, but the gap was reduced.

- Exact rational KKT candidates for s=.56,.58,.60 are strict second-order
  local minimizers; all three beat the product `m1²`.
- K1 copositive lower bounds are `.09108036` (float .56), `.09195460`
  (float .58), `.092765173` (exact .60), closing about 73% of the DNN gap
  at .56.  DNN values remain floating, not rigorous.
- A rigorous rational weak lower bound for all s in the window:
  `m2(s) ≥ .0908519569864053` (1.5e−8 below θ^{-2}); far below the
  candidates, so global optimality remains open.
- `t_x=θ²p_x≤1` and max-atom plus filler gives n=2 u1 entropy
  `H≥2.40164894>L2` but far below `(17/16)L2=2.54843151`.

## Carried exact result

`α(Q_H²)=21` remains exact and independently validated (four genuine
`kInfeasible` runs); theta-tightness of Q_H is still open.  No finite-only
or conditional value was promoted to a Θ(C7) bound.
