# PHASE11_BLOCKER.md — Pod A Round 11

## A. n=2 global certification: remaining gap

Goal: certify `m_2(s)=min_{p∈Δ49} p^T(W_s⊗W_s)p` equals the exact rational
KKT candidates for all s∈[u1,3/5] (or find lower minimizer).

Known exact candidates (strict local minima, exact dual feasible, w1/w2/w4):
- s=14/25=.56: support21, `.0911629981345412` =
  13190812676266797/144694809804295625; tangent λmin .12427; orbit size98.
- s=29/50=.58: support20, `.0922653877108960` =
  60526034141811/655999347571844; tangent λmin .10974; orbit98.
- s=3/5=.60: support20, `.09325707016762995` = 143104/1534511; tangent
  λmin .09626; orbit98 (same orbit as .58).
- u1: `.0908519722822266`=θ^{-2}; product p1⊗p1 and nonproduct p2 tie.

Lower bounds / gaps:
| s | DNN | K1 | candidate | K1 gap |
|---|---:|---:|---:|---:|
| .56 | .090852073974 | .091080363083 | .091162998135 | **8.2635e−5** |
| .58 | .090852205887 | .091954596054 | .092265387711 | **3.1079e−4** |
| .60 | .090851152034 | .092765173 (exact rational) | .093257070168 | **4.9190e−4** |
DNN at .56/.58/.60 and K1 at .56/.58 are floating SDP values, not
interval-certified. **w5 exact rational all-window lower bound:** exact rational PSD+nonnegative certificate proves `m_2(s) >= 0.0908519569864053` for all s in the window (1.53e−8 below θ^{-2}; u1 bracket [.0908519569864,.0908519722822]); rigorous but far below candidates .09116–.09326, so global optimality remains open. w5 single add/remove/swap support search found no better valid KKT.

**Missing:** close remaining gaps rigorously, e.g.
- level-2 copositive/Parrilo hierarchy (K2) or refined SOS/PPSD+nonnegative
  decomposition for 49×49 `M−m*J`, exploiting order-392 symmetry;
- exact rational/interval PSD certificate for K1 at .56/.58 (and DNN);
- exhaustive support-orbit exclusion / rigorous interval branch-and-bound in
  49D exploiting KKT support/sparsity;
- or a lower local/global minimizer (none found: 260 starts + grid in w1).

Obstruction: `M=W_s⊗W_s` has 20 negative eigenvalues for s>u1
(λ₃=λ₄<0), so pure PSD bounds are loose; K1 closes ~73% of DNN gap at .56
but leaves ~8e−5. Coordinatewise monotonicity B&B weak in 49D; exhaustive
2^49 supports (order392 symmetry, orbit98) not done.

## B. Entropy gap / weak TRMI: no proof, no counterexample

CE bound from Phase10 is NOT uniformly positive (w3): uniform p=7^{-n} at
u1 is a global minimizer; CE RHS n=1 +.382020, n=2 **−.08683245**, n=3
**−.59025036** (actual H−L positive, so not a gap violation). Therefore CE
positivity cannot prove a uniform c.

Open sufficient targets:
1. **Exponential collision decay** `q_x=‖p‖²/m_n ≤ e^{−c n}` for some c>0,
   all n,s,global minimizers. Since H≥H2=L_n+ln(1/q_x), this proves
   `H≥L_n+c n` ⇒ TRMI(β=c/lnθ) ⇒ conditional Θ<θ. Stronger target
   `q_x≤m_n^{1/16}` (⇒H≥(17/16)L_n) also open. Max-atom p_x≤m gives only
   q_x≤1. Uniform values qx=.2246309(n2), .1064644(n3); hyperplane .74525.
2. Any positive linear gap `H≥L_n+c n` directly; or `H≥(17/16)L_n`.
3. u1-face norm floor `‖p‖²≤7^{-2n/3}` (equiv H≥H2≥(2/3)n ln7) for all
   p∈P_n; nonlinear vertices exist; linear/tensor LP insufficient.
4. All-n/s>u1 proof; n≥2 global certification; certified global
   counterexample (none found).
Rényi α family gives only ≤L_n; Rényi-2 row bound dominated by H2; no new
nonlinear inequality beyond CE (and CE itself is not uniformly positive).
Corridor unchanged `3.2588407547461085..3.3176672073940954`; no finite-level
Θ claim.

## C. Falsifiers / settled facts (do not repeat)

- Phase10 CE positivity at hyperplane n3 (+.11745586) is correct but not a
  uniform mechanism (uniform u1 minimizers negative).
- n=2 product ansatz fails for s>u1; exact non-product KKT candidates are
  strict local minima, exact dual feasible; global optimality open.
- K1 lower bounds at .56/.58/.60 above DNN; K1 at .60 exact rational
  .092765173; no better minimizer found.
- Exact rationals for candidates and orbit data in w1/w2/w4 outputs.
