# BLOCKER — the single missing lemma / falsifier (Pod E)

## The one missing all-`n` lemma (primary object)

**Lemma (all-`n` entropy–overlap floor on global minimizers of `m_n`).**
There exist an interval `[s_1,s_2] subset (u1,1)` (for concreteness `s_1=14/25`,
`s_2=3/5`, or `[u1,3/5]`), constants `c>0` (or a function `x0(s)>0` bounded below on
the interval), and `N_0 >= 1`, such that for every `n >= N_0`, every
`s in [s_1,s_2]`, and every **global minimizer** `p in Argmin_n(s)` of
`m_n(s) = min_{q in Delta(V_n)} q^T W_s^{otimes n} q`:

```
either   p is the exact-crystal minimizer (uniform on a maximum independent set,
         m_n(s)=1/alpha_n, Lambda_n(s;p)=Delta_n(s;p)=0),
or       Lambda_n(s;p) >= x0(s) > 0        (equivalently Delta_n(s;p) >= c_s > 0).
```

Equivalently, prove one explicit nonlinear **entropy–overlap certificate** at all
global minimizers on the interval, e.g. either of the two concrete candidates:

- **M-TRMI(1/8)** (w1): `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` for all `n>=1`,
  `s in [u1,3/5]`, all global minimizers `p`, where `q(x,y)=p_xp_y W_s^{otimes n}(x,y)/m_n(s)`
  and `I_q=2H(p)-H(q)`. With the proved `I_q/n >= log(vartheta u1)=0.6103992818`, this
  gives `Delta_n(s) >= 0.0762999102 > 0` on the whole window, hence via R30-1
  `Theta(C7) <= 3.3140073572 < vartheta = 3.3176672074`.
- **M-EOH(9/20,1/2)** (w4): `Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2}` for all
  `n>=1`, `s in [14/25,3/5]`, all global minimizers `p`. Combined with the proved
  reverse entropy–slope bound `Delta_n <= F_s(Lambda_n)=h_2(Lambda_n)+Lambda_n log(2s)`
  this forces `Lambda_n(s;p) >= x0(s)` with `x0 in [0.004749439,0.004898177]`, hence
  via R30-1 `Theta(C7) <= 3.3165802608 < vartheta`.

Both candidates are calibrated only at finite `n` (`n=1,2,3`, exact/KTT rational and
saved n=3 `p*`, plus dense grids). Neither is proved for all `n`; proving either
closes the strict branch through the recorded R30-1 identity
`(1/n) log alpha_n = log vartheta - int_{u1}^{1} Lambda_n(s) ds/s` **without**
C1, LC, or G2.

### Least falsifier

A sequence `(n_j,s_j,p_{n_j})` with `s_j in [s_1,s_2] -> s_0 in (u1,1)`,
`p_{n_j} in Argmin_{n_j}(s_j)`, and `Lambda_{n_j}(s_j;p) -> 0` (a sequence of
**near-crystal global minimizers**, or an exact uniform-on-code global minimizer at
any `s_0 in (u1,1)`): by the proved reverse envelope `Delta <= F_s(Lambda)`, any such
sequence also has `Delta -> 0`, killing the floor. In particular:
- a proof that at some `s_0 in (u1,1)` the uniform law on a maximum independent set
  is a **global** minimizer with `m_n(s_0)=1/alpha_n` (falsifies the
  non-crystallinity clause), or
- a verified global minimizer at any tested finite point with
  `Lambda>0` and `Delta < 0.45 sqrt(Lambda)` (falsifies EOH), or
  `Delta < (1/8) I_q/n` (falsifies TRMI).

Also recorded (necessary conditions any proof must satisfy):
- **cannot use local KKT only**: exact strict local KKT minima at n=3,s=3/5
  (`S62`, `S65`, W6_C1) violate EOH (`Delta/sqrt(Lambda)=0.340542, 0.358362<0.45`);
  `S62` also has `C1=-0.00204904<0`; arbitrary delta-neighbour mixtures have
  `Delta/sqrt(Lambda)->0`. A proof must use global minimality (outside-support
  copositivity or an equivalent global exchange/duality argument).
- **cannot use the unscaled form** `Delta_n >= beta I_q` with constant `beta>0`
  for all `n`: proved `Delta_n <= log 3` and `I_q/n >= log(vartheta u1)=0.6103992818`,
  so it fails for all `n > log3/(beta*0.6104)` (for `beta=1/8`, `n>=15`). Any
  `beta`-form on `(u1,1]` fails at `s=1` crystals (`Delta_n(1)=0`, `I_q=log alpha_n>0`).
- **tensorization is not enough**: products preserve TRMI (additivity of `nDelta`
  and `I_q`) but are not global at `n=3,s=3/5` (`m_3=0.0284379907 < m_1m_2=0.0286234572`)
  and at `n=3,s=.58`.

### What one small test exists for this lemma

Exact `n=1` phase diagram / interval certificate (w1: `[277479/500000,3/5]`, 100
rational cells, beta=1/8 and 1/7 certified), exact `n=2` rational KKT points
(`s=14/25,29/50,3/5,5/8,13/20` for TRMI; EOH at `s=3/5,14/25,57/100,23/40,29/50`),
saved exact `n=3` `p*` at `s=3/5` (`m*=2218112/77998197`, support 87), and exact
`n=1` C7/C5 tables. All pass EOH and TRMI on their stated windows. The smallest open
tests: `n=3` at `s in [14/25,3/5)` (only `s=3/5` done), and `n=4` at `s=3/5`.

---

## Secondary blockers (for the parallel objects; detail in OBJECT.md/LEDGER.md)

- **Parallel B (weighted-C5 / convex-corner):** the single missing object is an
  admissible convex-corner functor `C_f` (axioms C1-C4 with complement convention)
  with `m(C5)=1/sqrt5`, `m(C7) in (1/vartheta, 1/sqrt(10)]` (tighter
  `<=0.3068575838` using certified `Theta_lo`), `m(G27) in [1/7,1/6]`; equivalently a
  spectral point with `f(C5)=sqrt5`, `f(C7)<vartheta` in the W32.3 window,
  `f(G27)<=7`. Natural corner families and the collective-handle theta entropy
  (`Lambda_coll=lambda`, exact collapse) are refuted; the asymmetric symmetrization
  lemma **SL** (`M_n(U,P)=||m_{P,n}||`, tested n<=4) is the one isolated open lemma
  for the asymmetric collective handle. A rigorous `F_{H_f}(C5,P0)<lambda(C5,P0)`
  at a non-uniform type remains an open weighted-C5 question; W-01's kill covers
  only the uniform calibration requirement. **Correction (2026-12-21, Pod S w1
  audit verified against primary Step-19 synthesis): a strict weighted-C5 gap
  `C(C5,P)<lambda(C5,P)` does NOT by itself imply `Theta(C7)<vartheta` as written.**
  The letter inequality is `Theta(C7)^5 >= Theta_w(H6)` and `Thm D2` is
  `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)`; both put `Theta_w(P*)` on the
  lower-bound side, so weighted-C5 is an open separate question / possibly
  lower-bound-side, not a proven strict-branch route without a new reduction. The
  primary TRMI/EOH candidates and other results are unaffected.
- **Parallel C (mixed LM proportional rank):** the single missing all-`d` lemma
  **M2** is a genuinely coupled non-DNN inequality: exists `theta_0 in (0,1)`, `c>0`
  such that `min_{p in Delta} p^T M_{d,floor(theta_0 d)} p >= (vartheta+c)^{-d}` for
  all large `d` (equivalently `g(theta_0)<=log vartheta - c'`). Least falsifiers:
  explicit `(d,k)` with feasible `p` beating `(vartheta+c)^{-d}`; proof of discrete
  convexity **(L)** for all `d` (which makes `Theta_mix(theta)=vartheta^{1-theta}Theta^theta`,
  an exact obstruction); or a proof `Theta=vartheta`. **(L)** at `d=6` alone forces
  `alpha(C7^6)>=1121` (K2 cover UB; `>=1112` trivial UB), a falsifiable prediction
  above the 1109 record; a proof `alpha_6<=1120` would refute (L). DNN
  (`<X_Lov^{otimes d},M>=1`), decoupled translation-invariant block covers
  (`beta_r>=vartheta^r`) and the K2-parity `O(1/alpha_k)` surplus are already
  refuted as sub-`vartheta` mechanisms.

## Bottom line

No proved `Theta(C7)` bound is claimed. The primary blocker is one all-`n`
global-minimizer entropy–overlap floor (with two concrete sharp forms); the
secondary blockers are one missing admissible corner functor (plus asymmetric SL
lemma) and one missing coupled non-DNN all-`d` inequality (plus the conditional
affineness obstruction (L)).
