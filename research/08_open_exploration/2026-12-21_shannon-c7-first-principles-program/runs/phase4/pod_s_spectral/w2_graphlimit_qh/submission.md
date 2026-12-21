# Phase 4 submission — c7-s-w2: graph-limit / weighted-type functionals on Q_H

**Worker:** `c7-s-w2` (Pod S, task-68, tree-6be26c8968d658d3).
**Scope:** test whether new graph-limit / weighted-type multiplicative functionals can
separate `Q=Q_H` from `theta(Q)` while passing C5/G27 calibration.  All exact/numeric
results are labelled; no finite-level Theta claim.

---

## 0. Target Q verified from its definition

Vertices `Z7^2`, `S_H=pi({-1,0,1}^3\\{0})`, `pi(x1,x2,x3)=(x2-2x1 mod7,x3-3x1 mod7)`
(`scripts/qh_lib.py`, `outputs/01_qh_build.json`):

- `|S_H|=26`, `0 notin S_H`, symmetric; Cayley adjacency `A` is `26`-regular on `49`
  vertices, `637` edges, connected.
- multiplications by `a in Z7*` preserving `S_H`: only `a=1,6`; enumerating all 2016
  matrices in `GL(2,7)` gives stabilizer of `S_H` order 6, so the affine automorphism
  group `Z7^2 : C6` has order `49*6=294` (matches the stated Aut order).
- number of distinct eigenvalues of `A` = 11 (adjacency algebra rank 11):
  eigenvalues `[-6.40581321, -2.3351256, -2.0, -1.51572947, -1.2469796, -0.82908481,
  0.44504187, 1.80193774, 2.74093881, 10.34481428, 26.0]` with multiplicities
  `[6,6,6,2,6,2,6,6,6,2,1]`; min `-6.405813`, max 26; Hoffman bound
  `49*(-lmin)/(26-lmin)=9.686066 > theta(Q)`.
- exact `alpha(Q)=4` (MILP optimum, witness size 4); `omega(Q)=8` (MILP on complement,
  witness size 8).
- `theta(Q)` via 49x49 SDP (CLARABEL) = `5.216754757`, closed form
  `theta(C7)^3/7=5.216754752740535`.  Delsarte LP = theta' = theta on Q and all powers
  (Phase 2/3 record).  `alpha(Q^2) in [21,23]` from Phase 3; we use only the exact
  lower bound `21`.
- `chi_bar_f(Q)=49/8=6.125`; all known spectral points on Q are `>=theta(Q)`.

## 1. (a) Reflexive hom-density monomials on Q — falsified

The Phase-2 family: `M_G=I+A_G`, `t_F(G)=hom(F,G^refl)/n^{|V(F)|}` is exactly
strong-product multiplicative; monomials `f(G)=prod_F t_F(G)^{e_F}` are exactly
multiplicative and normalized on complete graphs; edgeless growth is
`-sum_F e_F d_F >=1` (`d_F=|V(F)|-c(F)`).  Add the Q constraints to the LP:

```
f(Q)>=alpha(Q)=4,     f(Q^2)=f(Q)^2>=21  ==>  f(Q)>=sqrt21=4.582575695<theta(Q)=5.216754753.
```

F-sets: lead F set `{K2,P3,K3,P4,K1,3,C4,P5,C5,K1,4}`; all 31 connected F with `<=5`
vertices; extended = those + `{C6,C7,C8,C9,P6,P7,P8}`.  Testbed: all connected `<=5`,
`C6..C10,P6..P8,Petersen,G27,C5^2,C7^2,C5xC7,K2,2..K2,5,K3,3,K4,4,Q`, and random
connected graphs on 6..8 vertices; exact alphas.

**LP results (`outputs/02_qh_monomial_lp.json`).**

| F set | min `f(Q)` | value on C5 | value on G27 | value on C7 | value on C7² |
|---|---|---|---|---|---|
| lead F | `sqrt21=4.582575695` | 2.628249 | 15.732365 | 3.5 | 12.25 |
| connected `<=5` | `sqrt21` | `sqrt5=2.236068` | 6.0 | 3.5 | 12.25 |
| extended 38 F | `sqrt21` | `sqrt5` | 6.0 | 5.142759 | 26.447968 |

All variants with the known all-n constraint `f(C7)>=Theta_lo` give the same `f(Q)=sqrt21`.
Thus on the finite testbed there ARE monomials passing `C5>=sqrt5`, `G27<=7`,
`Theta_lo<=f(C7)` and with `f(Q)=sqrt21<theta(Q)`.

**Falsification on global validity and monotonicity
(`outputs/03_validate_qh_candidates.json`).**  Every LP extremal candidate fails:

- random connected graphs not in the testbed (125 random graphs n=6..10, new RNG):
  `lead_F` 1 violation, `small_F` 31, `extended_F` 28 (e.g. `extended_F` worst
  `rand_n8_8`: `f=0.4774<alpha=5`; `small_F` worst `rand_n10_18`: `f=1.9604<4`).
- **disconnected graphs** (alpha additive, but reflexive densities are not
  multiplicative across disjoint union): `lead_F` 20 violations, `small_F` 24,
  `extended_F` 19; examples `K2+K1`: lead `f=0.3506<2`; `drand_2`: small
  `f=1.9881<5`; `drand_7`: extended `f=0.0369<6`.
- **cohomomorphism monotonicity** fails on small connected <=5-vertex pairs for every
  candidate: e.g. `extended_F` `c2 -> c5` with `f=4.2993>2.0`; `small_F` `c4 -> c12`
  with `3.6393>3.0`; `lead_F` `c2 -> c5` with `12.105>7.606`.
- also the single density monotonicity failure from Phase 2 persists:
  `t_{K2}(C5)=3/5>3/7=t_{K2}(C7)` with `C5<=_c C7`.

**Verdict (a).**  No tested reflexive monomial is a valid global upper bound; the
sub-theta `f(Q)=sqrt21` values are finite-testbed artifacts, refuted by explicit
connected and disconnected graph counterexamples and by non-monotonicity.  The exact
Phase-2 identity still forces `f(C7)>=3.5` for F≤5 (lead/small F candidates indeed have
`f(C7)=3.5`), so those cannot enter the Q window; extended F candidates reach
`f(Q)<theta(Q)` only by becoming invalid.

## 2. (b) Weighted-type / Vrana refinements on Q — no improvement by symmetry

Let `f` be any spectral point and `F(Q,P)=log f(Q,P)`.  By Vrana,
`P |-> F(Q,P)` is concave and Aut(Q)-invariant.  Since Q is vertex-transitive
(translations `Z7^2` act transitively), averaging `P` over Aut(Q) gives the uniform `U`,
and concavity yields

```
F(Q,P) <= F(Q,U)  for every P,       f(Q) = F(Q,U).
```

Thus type-adaptive refinements and Vrana probabilistic refinements cannot exceed the
uniform value at Q; `theta(Q,P)<=theta(Q,U)=theta(Q)`.  Also
`Theta(Q,P)<=theta(Q,P)<=theta(Q)`.

Numerical check by Marton's weighted-theta SDP (`scripts/04_qh_weighted_type.py`,
SCS): maximize `2 sum_i P_i log g_i` subject to
`[[X,g],[g^T,1]]>=0`, `X_ii=1`, `X_ij=0` on non-edges of Q; value `exp(-max)`:
- uniform `P=U`: `5.216754422` (closed form 5.216754753),
- spike 50% on one vertex + uniform remainder: `3.096196`,
- random Dirichlet: `4.562305`,
- 7-vertex line weighted 3x: `4.995716`.
All nonuniform values are strictly below uniform, as predicted.

**Association scheme / Fourier / character attempts.**  Q has rank-11 adjacency algebra;
the spectrum gives only the Hoffman bound `9.686>theta`; Delsarte LP and Schrijver
`theta'` equal `theta(Q)` on Q and all powers (recorded Phase 2/3 results).  Any
higher-order character sum built from the translation scheme is a linear combination of
the same character eigenvalues; no new invariant beyond the Delsarte LP is currently
known, and the Delsarte LP is theta-tight.  Weighted blow-ups `Q[q]` via Vrana's G-join
formula give `log Theta(Q[q])=max_p[C(Q,p)+sum p_i log q_i]`; since
`C(Q,p)<=theta(Q,p)<=theta(Q,U)`, any gap below `theta(Q[q])` requires a new spectral
point below `theta(Q)` at the base graph — circular.  No weighted-type value below
`theta(Q)` at uniform was found or is implied by concavity/symmetry.

## 3. (c) Quotient/catalytic/target-cover closures on Q

- **Quotient spectral point is not well-defined.**  A spectral point is a function on
  all finite graphs satisfying S1-S4; prescribing values on Q, its powers, or
  H-invariant/typed coset codes does not define values on `K1, K_n, Kbar_m` or general
  graphs and does not supply S1 (additivity) or S2 (multiplicativity) across arbitrary
  strong products.  A typed capacity `C(Q,P)` is a refinement of a spectral point at the
  fixed graph Q, not a spectral point on the graph semiring, and obeys
  `C(Q,P)<=theta(Q,P)<=theta(Q)`.
- **Catalysis/target-cover.**  Phase-2 theorems apply to any base bound `F`:
  multiplicative `theta/H_f/chibar_f` are fixed; supermultiplicative `rho_2` has
  inf-catalysis `rho_2`; target closure is trivial for cohom-monotone bounds and not
  submultiplicative for `Phi_box`.  Nothing on Q gives a new monotone multiplicative
  parameter: a Q-specific base bound below theta would be needed first (circular).
- **Coset-typed/weighted constructions** (e.g. weighting cosets of H in C7^3, or weighted
  blow-ups of Q) are only refinements of the uniform spectral point at Q (see §2); they do
  not produce a new monotone multiplicative function of an arbitrary input graph.

## 4. Calibration and blockers

- C5: `small_F`/`extended_F` candidates `f(C5)=sqrt5` (pass); `lead_F` 2.628 (pass).
- G27 quality: `small_F`/`extended_F` `f(G27)=6<=7` (pass); `lead_F` 15.732 (fails
  quality, still >=alpha=6).
- C7 ladder: `small_F` `f(C7)=3.5`, `extended_F` `f(C7)=5.142759`; thetaLo variants
  have `f(C7)>=Theta_lo=3.2588407547`.
- Q: all candidates `f(Q)=sqrt21=4.582575695<theta(Q)=5.216754753`, `f(Q^2)=21`; but
  all fail global validity on connected/disconnected random graphs and fail
  monotonicity — no candidate is promoted.
- No finite-level number is a `Theta(C7)` or `Theta(Q)` bound.  Most important blocker:
  a genuinely new monotone multiplicative functional below theta on Q (or a proof that
  reflexive monomials/higher-order scheme invariants cannot be globally valid).  Q's
  rank-11 scheme and theta-tight Delsarte LP leave no known spectral/LP handle.
