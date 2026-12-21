# OBJECT — Pod E: entropy / global optimization and proportional-rank mechanisms

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-49` · **Lead:** `c7-pod-e`
**Members:** `c7-pod-e` (lead), `c7-e-w1..c7-e-w5` (5 direct workers, 6 total).
**Status:** phase-0 definition sheet + exact small calibration + isolated missing lemma.
No claim here moves the certified corridor
`3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
All finite-level numbers are laboratory data unless an all-`n` proof is explicitly cited.

We state **one primary new object** (the entropy–overlap certificate pair on global
minimizers of the Motzkin–Straus family), and two parallel objects in the pod's charter
(type-adaptive weighted-C5 / convex-corner entropy; mixed Lovász–Motzkin
proportional-rank kernel). For each: formal definition first, normalization, laws,
exact target, and exactly why it is not a closed relaxation.

---

## 0. Ground symbols (all objects)

- `C7` has vertex set `Z_7 = {0,...,6}`, edges `{x, x±1}`; `C7^{boxtimes n}` has vertex
  set `Z_7^n`, with `x ~ y` iff `x != y` and for every coordinate `i`,
  `x_i = y_i` or `x_i ~_{C7} y_i`.
- `s7 = 2 cos(pi/7) = 1.801937735804838...` (root of `s^3 - s^2 - 2s + 1 = 0`),
  `u1 = 1/s7 = 1/(2 cos(pi/7)) = 0.5549581320873712`,
  `vartheta = vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) = 7 s7/(s7+2) = 7/(1+2u1) = 3.3176672073940954`,
  `1/vartheta = 0.3014166091678203`.
- `alpha_n := alpha(C7^{boxtimes n})`: `alpha_1=3`, `alpha_2=10`, `alpha_3=33`,
  `alpha_4=108` (certified exact); `alpha_5 >= 367`, `alpha_6 >= 1109` (certified
  lower records only). `Theta(C7) = lim_n alpha_n^{1/n} = sup_n alpha_n^{1/n}`.
- Natural logarithms throughout. `H(p) = -sum_x p_x log p_x`,
  `h_2(t) = -t log t - (1-t) log(1-t)`.

---

## 1. PRIMARY OBJECT — Entropy–overlap certificates on global minimizers of `m_n(s)`

### 1.1 Definition first

For `n >= 1` and real `s in (0, 1]` define the `7^n x 7^n` **s-parametrized
Motzkin–Straus kernel**

```
W_s = I + s A(C7)                       (7 x 7, entries 1 on diagonal, s on edges, 0 else)
W_s^{otimes n}                          (on V_n = Z_7^n)
W_s^{otimes n}(x,y) = s^{a(x,y)} if every coordinate is equal or C7-adjacent,
                      0 otherwise,
a(x,y) = #{ i in [n] : x_i ~_{C7} y_i }      (adjacent coordinates only; equal gives 0)
```

and the **Motzkin–Straus variational value**

```
m_n(s) := min_{p in Delta(V_n)} p^T W_s^{otimes n} p .
```

We use the standard facts (see CALIBRATION for exact checks):

- `m_n(s)` is nondecreasing in `s`; `m_n(u1) = vartheta^{-n}` for all `n` (PSD split
  `W_{u1} = vartheta^{-1} J + R`, `R >= 0`); `m_n(1) = 1/alpha_n`.
- `Lambda_n(s) = s m_n'(s)/(n m_n(s))` (a.e.) and the exact identity R30-1:
  `(1/n) log alpha_n = log vartheta - int_{u1}^{1} Lambda_n(s) ds/s`.
- For `p in Argmin_n(s)` (`Argmin_n(s)` = set of global minimizers), the **planted /
  Gibbs pair law** is

```
q_p(x,y) := p_x p_y W_s^{otimes n}(x,y) / m_n(s) ,     (x,y) in V_n x V_n .
```

  It has both marginals equal to `p` (since `(W_s^{otimes n} p)_x = m_n(s)` on
  `supp p`), is `p`-reversible, and its diagonal probability is
  `q_x := sum_x p_x^2 / m_n(s) = Pr_q[X=Y]`.

Define, for `p in Argmin_n(s)`:

```
Delta_n(s;p) := ( H(p) + log m_n(s) ) / n           excess entropy  (>= 0)
Lambda_n(s;p) := E_q[a] / n                         overlap slope density
I_q(X;Y)      := 2 H(p) - H(q_p) = H(p) - H(Y|X)    replica mutual information
iota_n(s;p)   := I_q(X;Y) / n                       replica information density
v_n(s;p)      := Var_q(a) / n                       overlap-variance density
F_s(x)        := h_2(x) + x log(2s)                 proved reverse entropy-slope envelope
```

Exact identities (proved in w1/w4 README):
`n Delta_n(s;p) = E_p[-log a_x]` with `a_x = 1 - p_x/m_n(s) in [0,1]`;
`n Delta_n = H(Y|X) + E_q[a] log s`; `Delta_n(s;p) <= F_s(Lambda_n(s;p))` (all `n, s, p`);
`Delta_n = (H(p)-H_2(p))/n + log(1/q_x)/n` with `H_2(p) = -log ||p||_2^2`.

### 1.2 The new all-`n` inequality candidate family

**Entropy–overlap certificate (EOC).** A pair of explicit nonnegative functions
`Psi_1, Psi_2` (or one bivariate inequality `G_s(Delta_n, Lambda_n, iota_n, ...) >= 0`)
such that, for every `n >= N_0`, every `s` in a fixed interval `[s_1,s_2] subset (u1,1)`
and every **global minimizer** `p in Argmin_n(s)`:

```
(EOC)      Delta_n(s;p) >= Psi_1( Lambda_n(s;p), iota_n(s;p), ... )
```

with `Psi_1(x) > 0` for `x > 0` and `Psi_1(x) >> F_s(x)` as `x -> 0^+` (so EOC forces a
positive lower bound on `Lambda_n` or `iota_n`, hence on `Delta_n`).

Two concrete candidates delivered by this pod (both **unproved for all n**):

1. **TRMI(1/8)** (w1) — *two-replica mutual-information floor*:
   ```
   Delta_n(s;p) >= (1/8) * I_q(X;Y)/n       for all global minimizers,
   n >= 1, s in [u1, 3/5].
   ```
   Equivalently `H(p)+log m_n(s) >= (1/8)(2H(p)-H(q))`. The constant `1/8` is chosen
   with margin over the observed minimum ratio `Delta_n/(I_q/n) = 0.145288` at the
   saved n=3 p*. Together with the proved universal lower bound
   `I_q(X;Y)/n >= log(vartheta u1) = 0.6103992818183785` (w1) this yields the
   **interval entropy floor** `D_n(s) >= (1/8) log(vartheta u1) = 0.0762999102` for all
   `s in [u1, 3/5]`, hence (conditional on TRMI)
   `Theta(C7) <= 3.3140073572 < vartheta` via R30-1.
2. **EOH(9/20,1/2)** (w4) — *excess-entropy / overlap Hölder floor*:
   ```
   Delta_n(s;p) >= (9/20) * Lambda_n(s;p)^{1/2}     for all global minimizers,
   n >= 1, s in [14/25, 3/5].
   ```
   With the proved reverse bound `Delta_n <= F_s(Lambda_n)` and
   `F_s(x) ~ x log(1/x) << (9/20) x^{1/2}` as `x -> 0^+`, EOH forces
   `Lambda_n(s;p) >= x_0(s) > 0` for every non-crystal minimizer; on the window
   `x_0 in [0.004749439, 0.004898177]`, and conditional on EOH
   `Theta(C7) <= 3.3165802608 < vartheta`. At `Lambda=0` (exact-crystal branch:
   `p` uniform on a maximum independent set, `m_n(s)=1/alpha_n`) EOH reads `0>=0`.

**Exact target (primary).** Prove one interval entropy–overlap certificate, e.g. TRMI(1/8)
on `[u1,3/5]` or EOH(9/20,1/2) on `[14/25,3/5]`, or any other
`Delta_n(s;p) >= c > 0` / `Lambda_n(s;p) >= c' > 0` valid at **all** global minimizers
for all `n >= N_0` on a fixed interval `[s_1,s_2] subset (u1,1)`. Such a certificate
gives `Theta(C7) < vartheta` by R30-1 without any C1/LC/G2 premise.

**Single missing all-`n` lemma / falsifier:** see `BLOCKER.md` (the all-`n`
entropy–overlap floor; concrete sufficient forms TRMI/EOH). A falsifier is a sequence
`p_n in Argmin_n(s_0)` (fixed `s_0 in (u1,1)`) with `Lambda_n(s_0;p_n) -> 0` (near-crystal
global minimizers) or `Delta_n(s_0;p_n) -> 0`; in particular an exact uniform-on-code
global minimizer at any `s_0 in (u1,1)`.

### 1.3 Laws required of a candidate (and status)

| Law | Statement | Status / calibration |
| :--- | :--- | :--- |
| L1 normalization | `Delta_n(s;p) >= 0`; `Delta_n=0` iff `p` uniform on a maximum independent set with `m_n(s)=1/alpha_n` (crystal equivalence); `Lambda_n=0` iff same | proved all `n` (w4 Lemma B) |
| L2 C5 calibration | `Theta(C5)=vartheta(C5)=sqrt5`; `m_n(u1)=5^{-n/2}`; for even `n`, uniform code minimizers have `Delta_n=Lambda_n=0` for all `s in [u1,1]`, so EOC reads `0>=0`; C5 must NOT produce a strict gap | exact checks (w4, w5, lead) |
| L3 exact global-minimizer identities | `W_{u1}-vartheta^{-1}J >= 0`, `m_n(u1)=vartheta^{-n}`, R30-1, `Delta<=F_s(Lambda)`, marginals of `q` equal `p` | proved/checked (w1, w4, lead) |
| L4 small-C7 calibration | exact `n=1` phase diagram; exact/KTT `n=2`; saved exact `n=3` `p*` (support 87, `m*=2218112/77998197`); all EOC instances hold at computed global minimizers | exact (w1, w4; tables in CALIBRATION) |
| L5 non-conic / global-only | EOC is not implied by local KKT: the exact strict local KKT minima `S62`/`S65` of W6_C1 violate EOH (`0.340542`, `0.358362`) and arbitrary delta-neighbour mixtures fail `Delta/sqrt(Lambda)->0`; not C1/LC/SP/ED | exact/numeric (w4; w1 local scan) |

### 1.4 Why this is NOT a closed relaxation

- It is **not a conic/SDP/SOS/DNN/fixed-level Lasserre bound**: EOC is a nonlinear
  inequality between entropy and an overlap observable at the **global minimizer**
  of a nonconvex quadratic program on the simplex; it is not a relaxation of
  `alpha(C7^n)` at a fixed degree.
- It is **not C1, LC, SP, or ED**: C1/LC are curvature/sign statements about
  `s -> log m_n(s)` and `Phi_n`; SP is a pure entropy floor; ED is a diagonal/collision
  floor. EOC relates `Delta` to `Lambda` or `I_q`; combined with the proved reverse
  bound it produces an overlap floor, independently of C1/LC/G2. It is neither implied
  by nor implies those (w4 §2.4, w1 README).
- It is **not an all-KKT statement**: the recorded exact rational strict local KKT
  minimizers `S62` (`C1=-0.00204904`) and `S65` (`C1=+0.01993388, Theta=-0.0768085`)
  show local second-order conditions do not imply C1; and w4 checked `S62`/`S65`
  violate EOH. Any proof must use global minimality (outside-support copositivity or
  an equivalent global argument).
- **The unscaled form is impossible by scaling**: `Delta_n <= log 3` (since
  `m_n(s)<=m_1(s)^n` and `H(p)<=log 3^n` on any global minimizer? precisely w1 proves
  `Delta_n <= log 3`) while `I_q/n >= log(vartheta u1) = 0.610399`, so
  `Delta_n >= beta I_q` with constant `beta>0` fails for all `n > log3/(beta*0.6104)`
  (for `beta=1/8`, `n >= 15`). The correct normalization is per-coordinate
  `I_q/n` (TRMI) or a nonlinear power law (EOH). Also any beta-form on `(u1,1]`
  fails exactly at `s=1` crystals (`Delta_n(1)=0`, `I_q=log alpha_n>0`).
- **Finite-level numerics are lab data only**: exact `n=1,2,3` checks and KKT points
  do not prove the all-`n` statement; conditional Θ numbers are labelled
  conditional.

---

## 2. PARALLEL OBJECT B — Weighted-C5 type-adaptive spectral point / convex-corner entropy

### 2.1 Definitions

For `P in Delta(V(C5))` and `eps -> 0`:

```
C(C5,P)      := lim_{eps->0} lim_{n->infty} (1/n) log alpha( C5^{boxtimes n}[T^n_eps(P)] )
lambda(C5,P) := min_{(u,c) orthonormal rep of C5} sum_i P_i log(1/<u_i,c>^2)
              = min_{x in TH(bar C5)} -sum_i P_i log x_i     (C5 self-complementary; w2/w5 orientation)
```

Known: `C(C5,P) <= lambda(C5,P)`, `max_P lambda(C5,P) = log sqrt(5)`,
`C(C5,U)=lambda(C5,U)=log sqrt(5)` (the only known equality case); the weighted
pentagon `C5[q]`, `q=(359,19,8,8,348)`, has `alpha_w=367`, `alpha_w^2=134753`,
`vartheta_w=367.5885577389`, `lambda(C5,p*)=0.141752247105`.
A **spectral point** is equivalently (Vrana) a convex-corner functor
`G -> C_f(G)` on `R_+^{V(G)}` satisfying (C1)-(C4); its type-adaptive value is
`f(G,P)=exp(H_{C_f(G)}(P))` with CKLMS entropy
`H_C(P) = min_{x in C, x>0} -sum_i P_i log x_i`, and `f(G)=max_P f(G,P)`.

**Collective-handle theta entropy** (w2's new object). For an orthonormal
representation `U=(u_i)` of the complement pentagon (`u_i ⟂ u_j` when
`i-j=±2 mod 5`), rational type `P`, `nP_i in Z`, `v_x = otimes_t u_{x_t}` for
`x in T_P^n`, let `m_{P,n}=P_sym^n v_x` be the orthogonal projection to `Sym^n`.
Then every independent code `C subset T_P^n` obeys `|C| <= ||m_{P,n}||^{-2}`, and

```
Lambda_coll(U,P) := -lim_n (1/n) log ||m_{P,n}||^2,   Lambda_coll(G,P):=inf_U Lambda_coll(U,P).
```

Coupling form: `lambda_U(P) = min_{pi: marginals P} [ I(pi) - sum_{ij} pi_ij log G_ij ]`
with `G_ij=<u_i,u_j>` and `pi_ij=0` if `G_ij=0`.

### 2.2 Exact target

Find a **new admissible convex-corner functor** `C_f` (axioms (C1)-(C4), with the
complement convention resolved; see w5's warning) such that

```
f(C5)=sqrt(5),   f(C7) in (Theta_lo, vartheta(C7))  i.e. in the W32.3 window
(equiv. f(C7)<vartheta(C7), f(C5)=sqrt5),   f(G27)<=7.
```

Equivalently (type-adaptive form): find one full-support rational `P` on `C5` with
`C(C5,P) < lambda(C5,P)`. **CORRECTION (2026-12-21, Pod S w1 audit verified against
primary Step-19 synthesis): this strict weighted-C5 gap does NOT by itself imply
`Theta(C7) < vartheta` as written.** Primary lines: the letter inequality is
`Theta(C7)^5 >= Theta_w(H6)`, and `Thm D2` is
`Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)`; both put `Theta_w(P*)` on the
lower-bound side of `Theta(C7)^5`. Without a new reduction, weighted-C5 is an open
separate question (possibly lower-bound-side), not a proven strict-branch route.
The strict-branch target is rather a genuine admissible convex-corner functor /
spectral point with `f(C7)<vartheta` (which upper-bounds `Theta` by definition), or
a new reduction. In corner language (w5): if
`f_C(G)=max_P exp H_C(P)=1/m(C)` with `m(C)=max_{a in C} min_v a_v`, one needs
`m(C5)=1/sqrt5`, `m(C7) in (1/vartheta, 1/sqrt(10)] = (0.3014166092, 0.3162277660]`
(tighter using certified `Theta_lo`: `<=0.3068575838`), `m(G27) in [1/7, 1/6]`.

### 2.3 Laws and obstructions

- **Laws:** CKLMS entropy with respect to a convex corner; (C1) `C_f(K1)=[0,1]`;
  (C2) tensor inclusion `C_f(G) otimes C_f(H) ⊆ C_f(G⊠H) ⊆ (C_f(G)^* otimes C_f(H)^*)^*`;
  (C3) disjoint union -> direct sum; (C4) homomorphism pullback (with complement
  overlines). Calibration: `f(G)>=alpha(G)`, `f(G)<=vartheta(G)`, `f(G)f(bar G)>=|V|`
  for vertex-transitive `G`, `f(C5)=sqrt5`, `f(G27)<=7`.
- **Why not a closed relaxation:** not fractional-Haemers type refinement (W-01
  calibration failure `H_f(C5)=5/2 != sqrt5`; note that failure is a calibration
  requirement, not a proof that `F_{H_f}(C5,P)` cannot be `<lambda(C5,P)` at a
  non-uniform type — that remains open as a weighted-C5 question and, per the
  correction above, would not by itself imply `Theta(C7)<vartheta`); not
  HTS/`theta*`/minrank*/ordinary Delsarte type-LP (all `vartheta_w`-tight); not
  DNN/PSD+nonneg; not a fixed-level SDP; a genuinely larger-than-theta corner on C7
  is required.
- **Exact obstruction for the collective-handle object (w2):**
  `Lambda_coll(U,P) = lambda_U(P) = min_{||c||=1} -sum_i P_i log |<u_i,c>|^2`
  for every orthonormal representation `U` and type `P` (Bombieri–Fock norm +
  Laplace on the sphere). Hence `Lambda_coll(G,P)=lambda(G,P)`,
  `f_coll(G)=vartheta(G)`: at C7 it gives `vartheta`, not a strict gap; at G27 it
  gives 9, failing the `<=7` control. The coupling formula is a new variational
  characterization of Marton's theta entropy, not a new point.
- **Isolated lemma for the asymmetric extension (w2):** with
  `M_n(U,P) := max_{||w||=1} min_{x in T_P^n} |<w,v_x>|` one has
  `|C| <= M_n(U,P)^{-2}`. The symmetrization lemma **SL** is
  `M_n(U,P) = ||m_{P,n}||` for all `n,U,P`; if SL holds, the direct-handle class also
  collapses to `lambda`; if SL fails exponentially (`M_n/||m|| -> infinity`), then
  `Lambda_dir(C5,P)<lambda(C5,P)` opens a genuine route. Tested n<=4 exact types
  (11 types, up to 6 words, all sign patterns): equality to `<1.2e-9`; open.
- **Natural-corner no-go (w5, exact/numeric checks):** any corner containing
  `VP(C7)` has `f(C7)<=7/3<alpha(C7)=3` (and the literal `VP⊆C⊆TH` sandwich gives
  `f(C7) in [7/vartheta, 7/3]`), so no such corner is spectral; `VP(C7)` is not
  contained in `C_theta(C7)=TH(bar C7)`; restricting `C_theta` can only increase
  `f(C7)>=vartheta`; `TH(G)` (as opposed to `C_theta=TH(bar G)`) gives
  `f(C7)=7/vartheta=2.1099<alpha`; `QSTAB`/`FRAC` give `f(C7)=2<3`; blends/caps fail
  C3/C4 or conflict between the C7 window and G27 (`C_lambda=(1-lambda)C_theta+lambda TH`:
  C7 window needs `lambda<=0.031535`, G27 needs `lambda>=1/7`; at `lambda=1/7`
  `f(C7)=3.0669<Theta_lo`). `VP` fails C2 at `C5^2` (`5/4>1`); `VP,TH,QSTAB` fail C3
  at `K1⊔K1`; `FRAC` fails C1 at `K1`.
- **Convention warning (w5):** under the literal plain-homomorphism C4 wording even
  `C_theta` fails at the fold `C7 -> C5`; the extracted Vrana statement drops
  complement overlines. This does not affect the main VP-sandwich obstruction.

---

## 3. PARALLEL OBJECT C — Mixed Lovász–Motzkin proportional-rank kernel

### 3.1 Definitions

```
L_{u1} := I + u1 A(C7)          (diag 1, neighbour u1; PSD rank 5, eigenvalues
                                  {7/vartheta=2.109916, 1.692021(x2), 0.554958(x2), 0(x2)})
Q      := W_1 = I + A(C7)       (indefinite; eigenvalues 3, 1.246980(x2), -0.445042(x2), -1.801938(x2))
M_{d,k} := L_{u1}^{otimes(d-k)} otimes Q^{otimes k}
Psi_{d,k} := 1 / min_{p in Delta(V_d)} p^T M_{d,k} p
Theta_mix(theta) := lim_{k/d -> theta} Psi_{d,k}^{1/d},   g(theta):=log Theta_mix(theta)
```

More generally `M_{d,k}(beta)` with `W_beta=I+beta A(C7)`, `beta>=1`.

### 3.2 Proven laws (exact, w3)

- **Soundness:** `alpha(C7^{⊠d}) <= Psi_{d,k} <= vartheta^d`
  (`L_{u1} - (1/vartheta)J >= 0` gives `L^{otimes d} >= vartheta^{-d} J^{otimes d}`;
  `min_p p^T W_1^{otimes d}p = 1/alpha_d` by Motzkin–Straus).
- **Monotonicity in `k` / `beta`; endpoints:** `Psi_{d,0}=vartheta^d`, `Psi_{d,d}=alpha_d`.
- **Supermultiplicativity:** `Psi_{d1+d2,k1+k2} >= Psi_{d1,k1} Psi_{d2,k2}` (test on
  product distributions `q otimes r`). Hence `f(theta)=g(theta)` is **concave**,
  continuous, nonincreasing on `[0,1]`, `g(0)=log vartheta`, `g(1)=log Theta(C7)`,
  and for rational `theta`
  `Theta_mix(theta)=sup_{d: theta d in Z} Psi_{d,theta d}^{1/d}` (Fekete).
- **Tensor/chord sandwich:**
  `(1-theta) log vartheta + theta log Theta <= g(theta) <= min(log vartheta, (1-theta) log(7/2) + theta log Theta)`.
  In particular `Theta_mix(0)=vartheta`, `Theta_mix(1)=Theta`, and
  `Theta(C7) < vartheta  <=>  exists theta in (0,1): Theta_mix(theta) < vartheta`.
- **Exact target:** exhibit `theta_0 in (0,1)` and `c>0` with
  `Psi_{d, floor(theta_0 d)} <= (vartheta - c)^d` for all large `d`
  (equivalently `g(theta_0) <= log vartheta - c'`).
- **Why not a closed relaxation:** the DNN (PSD+nonneg) dual is `vartheta^d`-tight
  for all `d,k` because `<X_Lov^{otimes d}, M_{d,k}> = 1`; it is a nonconic
  proportional-rank family (not fixed-order conic/rank/tensor-rank). Fixed-`k` seals
  do not apply because only the proportional regime `k/d -> theta` is live.
- **Refuted subclasses (w3, using prior U21-2b/U22-1):** decoupled
  translation-invariant block covers need `beta_r >= vartheta^r`; the `K_2^{otimes 2}`
  cover ceiling at `(4,2)` is `121.22367 > vartheta^4=121.15219`; the `r=1` König
  parity surplus `10.5 -> 10.434196` (and `115.5 -> 3811/33=115.484848` at
  `alpha_3=33`) collapses as `O(1/alpha_k)` along proportional rank. DNN is tight.
- **Conditional affineness obstruction (w3 + lead).** Suppose discrete convexity
  **(L)**: `k -> log Psi_{d,k}` is convex on `{0,...,d}` for every `d` (with the
  canonical `beta=1` kernel). Then
  `log Psi_{d,k} <= (d-k) log vartheta + (k/d) log alpha_d`; dividing by `d` and
  taking `d -> infinity` along `k/d -> theta` gives `g(theta) <= chord`; combined
  with the proved tensor-floor chord lower bound, `g(theta)=chord`, i.e.
  `Theta_mix(theta)=vartheta^{1-theta}Theta(C7)^theta`. Track M is then an exact
  reformulation with no strict-gap lever. At `d=2`, (L) is **rigorous** from
  U21-2b: `10.4341959791 < sqrt(10)*vartheta = 10.4913848938`; at `d=3,4,5` it
  holds for the beta=1 proxies; at `d=6` the proxies fail only at the endpoint
  `k=5->6`, and (L) at `d=6` rigorously forces a new record:
  `alpha(C7^6)=Psi_{6,6} >= Psi_{6,5}^2/Psi_{6,4}` with
  `Psi_{6,5} >= 367 vartheta = 1217.583865` and
  `Psi_{6,4} <= vartheta^6 = 1333.511977` (or `<=1323` via K2 cover), giving
  `alpha(C7^6) >= 1112` (trivial UB) or `>= 1121` (K2 UB) — both strictly above the
  certified record 1109. Least falsifier of (L): a proof `alpha(C7^6) <= 1120`
  (or exact `alpha_6=1109`).
- **Missing all-`d` lemma M2 (w3):** exists `theta_0 in (0,1)`, `c>0` such that for
  all large `d` with `k=floor(theta_0 d)`,
  `min_p p^T M_{d,k} p >= (vartheta+c)^{-d}`; it must be a genuinely coupled
  non-DNN all-`d` inequality, at least as strong as `Theta<vartheta`. Falsifiers:
  explicit `(d,k)` with feasible `p` beating `(vartheta+c)^{-d}`; proof of (L)
  all `d`; or proof `Theta=vartheta`.
- **Honesty note:** all finite-d `Psi` rows not squeezed between a rigorous upper
  bound and a witness are **lower bounds on `Psi`** (upper bounds on the minimum
  energy) — laboratory data, never an upper bound on `Theta`.

---

## 4. Exact success criteria (what would count as solving a branch)

- **Primary (EOC/TRMI/EOH):** prove the inequality at all `n>=N_0` and all global
  minimizers on a fixed interval `[s_1,s_2] subset (u1,1)`; then R30-1 gives
  `Theta(C7)<=vartheta exp(-int_{s_1}^{s_2} x0(s) ds/s) < vartheta` with explicit
  `x0` from the reverse envelope `F_s`. Not a finite-level check, not a local KKT
  computation, not a conditional corollary.
- **Parallel B (corner):** exhibit an admissible convex-corner functor / spectral
  point with `f(C5)=sqrt5`, `f(C7)<vartheta`, `f(G27)<=7`, or prove none exists
  (which by `f>=Theta` and `f<=vartheta` forces `Theta=vartheta`). Note: a genuine
  spectral point directly upper-bounds `Theta` by definition, but a strict
  fixed-type weighted-C5 gap `C(C5,P)<lambda(C5,P)` is NOT by itself such an upper
  bound (see the correction above); it is an open separate question.
- **Parallel C (mixed LM):** prove M2 for one `theta_0`, or prove affineness via (L)
  (obstruction), or prove `Theta=vartheta`.

## 5. Status summary

| Object | New definition | Exact calibration | Missing lemma / obstruction | Status |
| :--- | :--- | :--- | :--- | :--- |
| Primary EOC (TRMI, EOH) | entropy–overlap certificate pair on global minimizers | n=1,2,3 exact minimizers; C5 even-power degeneracy; G27 control | all-`n` entropy–overlap floor (BLOCKER) | candidate, unproved; conditional Theta gap numbers only |
| B1 weighted-C5 strict gap / new corner functor | `C(C5,P)<lambda(C5,P)` / admissible corner functor with `f(C7)<vartheta` | uniform C5 `log sqrt5`; P* constants; G27 | weighted-C5 gap is an open separate question, NOT a proven strict-branch route (Step-19 lines put `Theta_w(P*)` on the lower-bound side; correction 2026-12-21); missing admissible corner / `F_{H_f}` gap; asymmetric SL lemma | open; natural corner families refuted |
| B2 collective-handle theta entropy | `Lambda_coll(U,P)` via symmetrized Bessel / Bombieri–Fock | uniform C5 exact `log sqrt5`; P*; C7/G27 | collapses exactly to `lambda` | obstruction (proved) |
| C mixed-LM kernel | `Psi_{d,k}`, `Theta_mix(theta)`, `g` | C5 all-d `5^{d/2}`; G27 endpoints; d<=6 beta=1 lab | M2 non-DNN all-d lemma; (L) all-d convexity | partial; conditional affineness obstruction, no strict gap |
