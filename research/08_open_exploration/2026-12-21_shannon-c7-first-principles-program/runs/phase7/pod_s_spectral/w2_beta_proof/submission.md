# Phase 7 submission — weak TRMI(beta) on [u1,3/5]

**Worker:** c7-s-w2 (task-85, tree-6be26c8968d658d3).

## Setup and notation

`W_s=I+sA(C7)`; `m=m_n(s)=min_p p^T W_s^{tensor n} p`; at a global minimizer
`L=-log m`, `nDelta=H(p)-L`, `I_q=n Lambda log s - log m` where
`Lambda=E_q[A]/n`, `q(x,y)=p_xp_yW_xy/m`.  TRMI(beta): `nDelta >= beta I_q`.

## Proven reductions

For a global minimizer `p` and `s in [u1,3/5]`:

1. `m_n(s) >= m_n(u1) = theta^{-n}` (monotonicity in `s` plus the u1 theta bound), so
   `L <= n log theta`.
2. KKT `Wp >= m 1`, equality on `supp p`; since `W_xx=1`, `W_xy>=0`, `p_x <= m` for all
   `x` (`p_max <= m`).
3. `m = sum p_x^2 + 2 sum_{x<y} W_xy p_xp_y >= sum p_x^2`; hence
   `H(p) >= H_2(p) = -log sum p_x^2 >= L`.
4. `I_q = n Lambda log s - log m <= L` because `s<=1, Lambda>=0`; also `I_q<=H(p)`.
5. Hence `R:=nDelta/I_q >= (H-L)/L = H/L - 1`.
6. Sufficient entropy-gap lemma: `H(p) >= (1+beta)L` ⇒ `R >= beta` (TRMI(beta)).
   Equivalently `p_max <= m^{1+beta}` also suffices.

These are exact, elementary inequalities; checked on candidates in
`outputs/01_candidates.json`.

## Known candidates (all pass beta=1/16)

| candidate | ratio `nDelta/I_q` | H/L-1 | passes 1/16? |
|---|---|---|---|
| p_H, n=3, s=u1 (global; exact) | .09341109195 | .0817 | yes (<1/8) |
| p_H, n=3, s=3/5 (KKT, not global) | .11694495 | ~.12 | yes (<1/8) |
| p*, n=3, s=3/5 (global candidate, exact record) | .14528833 | .1371 | yes |
| uniform n=1, s=u1 | .83940960 | — | yes |
| outside-window n=2 crystals s=.70-.95 | .0607-.0616 | — | below 1/16 but outside [u1,3/5] |

## Proved subcase: u1 uniform-subgroup-code minimizers

For `p` uniform on `H=K^perp` at u1, the lead/w1 Alon–Füredi argument (polynomial
`P(m)=prod_j((m·g_j)^2-9)`, degree `2n`, vanishing on `F7^k\\{0}`, `P(0)!=0 ⇒ 2n>=6k`)
gives `dim K <= n/3`, i.e. `|H|>=7^{2n/3}`.  Hence `H=log|H| >= (2/3)n log7`, and with
`L<=n log theta`:

```
R >= [(2/3) ln7 - ln theta]/ln theta = 0.0817265570919... > 1/16 = 0.0625.
```

Direct sums `K=span(1,2,3)` have actual ratio `.09341109195`.  Thus **TRMI(1/16) holds
for the whole u1 uniform-domain-code class** (conditionally on that class covering the
uniform u1 minimizers; the non-uniform u1 face points remain).

## Exact missing lemma / blocker

> **Entropy gap lemma (open).**  ∃ uniform `c>0` such that for every `n`, every
> `s in [u1,3/5]`, and every global minimizer `p` of `p^T W_s^{tensor n} p`,
> `H(p) >= (1+c) L(p)`.  For beta=1/16, `c=1/16` suffices.  Equivalent sufficient
> forms: `p_max <= m^{1+c}`, or `nDelta >= c L`.

Why it is delicate: for a uniform distribution on an independent set `S` of size `k`,
`p_max=1/k=m` (equality in step 2), `H=L=log k`, `nDelta=0`, `I_q=log k>0`; such points
are KKT/coverage candidates but not global minimizers on the window.  Any proof of the
entropy gap must use **global minimality** (strictly smaller value at the true minimizer)
beyond KKT/SOSC, exactly as the Phase-6 KKT refutation showed.  Non-uniform u1 face
points and s>u1 minimizers are not covered by the Alon–Füredi rate bound.

No global-minimizer counterexample to beta=1/16 (or to any beta>0.093411) is known.
No finite-only Theta(C7) claim; the conditional corollary `Theta(C7)<theta` holds only
if a uniform beta>0 on the window is proved.
