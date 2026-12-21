# Phase 10 synthesis — grand entropy-gap proof sprint

**Date:** 2026-12-21. **Team:** Pods E,S,A,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-10 ledger: 38 entries, **0 solution claims**.

## Outcome

No proof was found for any positive uniform weak-TRMI constant, any positive
linear entropy gap `H(p)≥L_n+c n`, the collision floor
`||p||²≤m_n^{17/16}`, or the stronger u1-face bound
`||p||²≤7^{-2n/3}`.  No certified-global counterexample was found either.
All known window candidates pass the tested floors.

The exact finite theorem `α(Q_H²)=21` remains valid (four independent
`kInfeasible` confirmations); theta-tightness of Q_H is still open.

## New bounds and structural obstructions

- **Gibbs-coupling conditional-entropy bound (proved):** for a global
  minimizer p, using the coupling `q_xy=p_xp_yW_xy/m`,
  `H(p)−L_n = H(Y|X)−nΛ_n ln(1/s) ≥ Σ_x p_x h(p_x/m_n)−nΛ_n ln(1/s)`.
  It is positive at all known candidates (e.g. +.11746 at the n=3
  hyperplane), but uniform positivity remains open.
- **Paley–Zygmund sufficient condition:** `q_x≤1−μ²/E2`; proving
  `E2≤(nΛ)²/(1−m_n^{1/16})` would imply the collision floor and TRMI(1/16).
  All 28 known window candidates pass the PZ/LP bound (mean-only passes only
  11/28).  The condition is unproved.
- **Extremal obstruction:** `H` and the s=.6 hyperplane KKT point have
  `a∈{0,n}`, so `E2=nE` and `D=nE−E2=0`; no universal `E2≤c nE` with c<1
  follows from range/mean alone.  Pure two-moment bounds cannot prove the
  PZ condition; global-minimality structure is required.
- **Envelope derivative warning:** for the total envelope
  `m_n=min_p m_p`, only `E_q[a]=s m_n'/m_n` survives; the second derivative
  formula `E2=E+s²m_n''/m_n` is false (exact n=1 counterexample).
  Numerically `log m_n` is concave in `log s`; this is not yet a theorem.
- **Linear relaxations insufficient:** level-1 moment SDP, autocorrelation LP,
  pair majorization and max-atom LP all give only `≈θ^{-n}` bounds above
  target.  The normalized degree-2 S+N copositive SDP has minimum
  `≈.090851972 = θ^{-2}` at n=2, far above the target `.074679708`.
  Naive degree-2 PSD-multiplier SOS is impossible on `ker A`
  (dimension `7^n−5^n`): the defect form equals `−||v||²<0`.
- **LSI/SDPI obstruction:** the equilibrium kernel K has eigenvalue 1 with
  multiplicity 2,3,2,3,6 on n1,n2,p*,S62,S65; spectral gap 0, so standard
  log-Sobolev/LSI entropy-gap arguments are unavailable.

## Small-n exact structure

- **n=1 global minimizer solved:** support `{0,1,2,3,5}`, closed form
  `m1(s)=(1+s−s²)/(5−s−s²)`; exact rational/Fraction certificates prove
  all entropy floors on the whole window.
- **n=2 non-product minimizers beat product:** exact rational KKT candidates
  have `m_2(s)<m_1(s)²` for s>u1; global optimality of n=2 is not certified
  (DNN SDP gap ~3e−4).
- **u1 face:** exactly 8 allowed Fourier lines in F7³ and no allowed planes;
  uniform subgroup-code minimizers are 56 affine hyperplane cosets, all with
  H=ln49, `||p||²=1/49` equality.  The hyperplane point is isolated under all
  14,406 single swaps.  Nonlinear n=2 vertices exist and pass all floors.
- Max-atom LP plus cap alone cannot prove the entropy gap; support/cap
  counting alone cannot either.

The only viable strict-upper route remains an all-`n` entropy/positivity
theorem of genuinely nonlinear type.  No finite or conditional number has
been promoted to a Θ(C7) bound.
