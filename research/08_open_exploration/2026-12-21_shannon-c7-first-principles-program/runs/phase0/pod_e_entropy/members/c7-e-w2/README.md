# c7-e-w2 — Collective-handle theta entropy on the weighted pentagon

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`) |
| Track | weighted-C5 type-adaptive spectral points / entropy functors |
| Status | **obstruction** (new object defined; proved to collapse exactly to Marton's theta entropy; an asymmetric extension is stated as a conditional candidate with one isolated all-`n` lemma) |
| Candidate name | **Collective-handle (symmetrized-Bessel) theta entropy** `Lambda_coll`; asymmetric extension `Lambda_dir` via `M_n(U,P)` |
| One-line verdict | The new collective/symmetric handle entropy is a valid all-`n` type-adaptive bound and calibrates to `log sqrt(5)`, but its exact rate equals Marton's single-letter theta entropy `lambda(C5,P)` for every orthonormal representation and type; hence it gives no strict gap and no new spectral point. |
| Artifacts | `scripts/01_collective_theta_collapse.py`, `02_exact_qsqrt5_calibration.py`, `03_asymmetric_handle_tests.py`, `04_scalar_calibration.py`; outputs in `outputs/` |
| Corridor | unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954` |

Labels: **[Proved]** rigorous argument; **[Exact]** exact/rational/algebraic arithmetic script;
**[Numerical]** solver laboratory data; **[Open]** unproved; **[Record]** cited recorded constant.

---

## 0. Bottom line

1. **The new object.** For an orthonormal representation `U=(u_i)` of the
   complement pentagon (so `u_i ⟂ u_j` for `i-j = ±2 mod 5`), a type `P` with
   `nP_i` integral, and a type-`P` word `x`, let
   `v_x = u_{x_1} ⊗ ... ⊗ u_{x_n}` and let
   `m_{P,n} = P_sym^n v_x` be its orthogonal projection onto the symmetric
   tensor power `Sym^n`. Define the **collective-handle bound**
   `|C| <= ||m_{P,n}||^{-2}` for every independent code `C ⊂ T_P^n`, and the
   type-adaptive entropy
   `Lambda_coll(U,P) := -lim_n (1/n) log ||m_{P,n}||^2`.
   Define `Lambda_coll(G,P) := inf_U Lambda_coll(U,P)`.
   It is a genuinely nonlinear, coupling-constrained type functional; it is not
   fractional Haemers, not a Delsarte/theta-tight scalar LP, not a DNN/PSD+nonneg
   dual, and not a fixed-level SDP.

2. **Exact obstruction [Proved].** For every real/complex orthonormal
   representation `U` and every type `P`,
   ```
   Lambda_coll(U,P) = min_{||c||=1} -sum_i P_i log |<u_i,c>|^2 = lambda_U(P),
   ```
   and hence `Lambda_coll(G,P) = lambda(G,P)`, Marton's theta entropy. (Proof in
   §5 using the Bombieri–Fock norm of the product polynomial
   `prod_i <z,u_i>^{nP_i}` and Laplace's method on the unit sphere.) Consequently
   the global envelope is `f_coll(G) = max_P exp(Lambda_coll(G,P)) = vartheta(G)`;
   the object does **not** produce a spectral point below `vartheta` and gives
   `f_coll(C5)=sqrt(5)`, `f_coll(C7)=vartheta(C7)`, `f_coll(G27)=9`.

3. **Coupling variational form [Proved for real `G_ij = <u_i,u_j> >= 0`].**
   ```
   lambda_U(P) = min_{pi: marginals P} [ I(pi) - sum_{ij} pi_ij log G_ij ],
   ```
   `I(pi)=sum pi log(pi/(P P))` is mutual information; couplings with `G_ij=0`
   must put zero mass there. This is the explicit coupling-constrained entropy
   form of the same object.

4. **Calibration [Exact + Numerical].** Uniform C5 gives exactly `log sqrt(5)`
   (hence `f(C5)=sqrt(5)`) by exact `Q(sqrt5)` arithmetic. At the recorded
   weighted-pentagon type `p*`, our SDP gives
   `lambda(C5,p*) = 0.141752251876` vs record `0.141752247105`; the extracted
   optimal representation satisfies the collapse identity: direct handle value
   `0.141752252923`, coupling value `0.141752239975`. `theta_w = 367.5885577395`
   (SCS) / `367.5885577389` (record), `alpha_w=367`, `alpha_w^2=134753` exact.
   `C7`: `f_coll=vartheta_7=3.317667207394096 >= sqrt(10)`, not `< vartheta`;
   `C7bar`: `2.109916264174742`, product `7`. `G27`: `9` (the `<=7` control is
   failed, as expected for the projection `f_coll=vartheta`).

5. **The one isolated missing all-`n` lemma (for the asymmetric extension).**
   Define `M_n(U,P) := max_{||w||=1} min_{x∈T_P^n} |<w,v_x>|`. It gives the valid
   bound `|C| <= M_n(U,P)^{-2}`. The **symmetrization lemma (SL)** is
   `M_n(U,P) = ||m_{P,n}||` for all `n,U,P`. If SL holds, the asymmetric
   extension also collapses to `lambda`; if SL fails exponentially it opens a
   genuine route to `Lambda_dir(C5,p*) < lambda(C5,p*)`. All tested exact-type
   configurations at `n<=4` (11 representative types, up to 6 words, all sign
   patterns) satisfy SL to `~1e-9`; SL is open for all `n`.

6. **W-01 logical distinction (as requested by the lead).** W-01 recorded a
   failure of the campaign's uniform-C5 **calibration requirement**
   (`H_f(C5)=5/2 != sqrt(5)`), not a proof that the type-refined fractional-Haemers
   refinement cannot lie below `lambda(C5,P)` at a non-uniform type. Since
   `F_{H_f}(C5,P)` is a valid type-adaptive upper bound at each `P`, a rigorous
   `F_{H_f}(C5,P0) < lambda(C5,P0)` would still imply `Theta(C7)<vartheta` via
   Step-19 Thm D2. Our object is **not** that relaxation; the distinction is
   recorded in §7 and in `outputs/02_exact_calibration.json`.

---

## 1. Formal definition first

### 1.1 Fixed-type capacity and Marton's bound (orientation fixed)

Let `G=C5` with vertices `Z/5Z` and edges `i~j` iff `j-i = ±1 mod 5`.
For a rational type `P∈Δ(V)` with `nP_i∈Z`, let
`T_P^n={x∈V^n: |{t:x_t=i}|=nP_i}` and
`C(C5,P)=lim_{eps↓0} lim_{n→∞} (1/n) log alpha(C5^n[T_eps^n(P)])`.
Write `AG` for the complement (edges `i-j=±2 mod 5`). The theta corner of the
spectral point `vartheta` on `G` is `TH(AG)`; an orthonormal representation of
`AG` is a family of unit vectors `U=(u_i)` with `u_i ⟂ u_j` whenever
`i-j = ±2 mod 5`. Marton's bound is
```
lambda(C5,P) = lambda_U-min := min_{U orthonormal rep. of AG} min_{||c||=1}
               -sum_i P_i log <u_i,c>^2 .
```
With this orientation the recorded weighted-theta SDP
`theta_w = max{(sqrt q)^T X (sqrt q): X psd, tr X=1, X_ij=0 for adjacent pairs}`
and the normalized SDP for `H_{TH(AG)}(P)` are Legendre duals; at
`p*=p*(q)` they give `lambda(C5,p*)=0.141752247105` (record; our value
`0.141752251876`). (The opposite orientation `X_ij=0` on distance-2 pairs would
compute `H_{TH(C5)}`, not the valid Marton bound `H_{TH(AG)}`; it is not used.)

### 1.2 The new object: collective-handle theta entropy

Fix `U`, an orthonormal representation of `AG`, and a rational type `P` with
`nP_i∈Z`. For any word `x∈T_P^n` put
```
v_x := u_{x_1} ⊗ ... ⊗ u_{x_n} ∈ (C^d)^{⊗ n},
m_{P,n} := P_sym^n v_x = (1/n!) sum_{sigma∈S_n} sigma(v_x),
```
where `sigma` permutes the tensor factors and `P_sym^n` is the orthogonal
projection onto `Sym^n(C^d)`. Because `S_n` acts transitively on words of a
fixed type, `m_{P,n}` is **independent of the choice of `x∈T_P^n`**.

Define the finite-`n` **collective-handle entropy bound**
```
Lambda_n(U,P) := -(1/n) log ||m_{P,n}||^2 ,
B_n^{coll}(U,P) := exp(n Lambda_n(U,P)) = ||m_{P,n}||^{-2},
Lambda_coll(U,P) := liminf_{n: nP∈Z} Lambda_n(U,P),
Lambda_coll(G,P) := inf_{U orthonormal rep. of AG} Lambda_coll(U,P).
```
(The limit exists and equals `lambda_U(P)` by §5.) The associated global
function is `f_coll(G):=max_P exp(Lambda_coll(G,P))`.

### 1.3 Coupling-constrained variational form

For a real representation with Gram entries `G_ij=<u_i,u_j> >= 0` (for instance
the uniform-optimal circulant representation or the optimal representation of
`p*`, whose entries are nonnegative), let `Pi(P,P)` be the set of `5×5`
probability couplings with row and column marginals `P`. Then
```
Lambda_coll(U,P) = lambda_U(P)
 = min_{pi∈Pi(P,P)} [ 2H(P) - H(pi) - sum_{ij} pi_ij log G_ij ]
 = min_{pi∈Pi(P,P)} [ I(pi) - sum_{ij} pi_ij log G_ij ],
```
with the convention that `pi_ij=0` whenever `G_ij=0` (otherwise `-log G_ij=+∞`).
This is the explicit coupling constraint: `pi` is a joint law of two copies of
`P`; the cost is mutual information minus the expected log-Gram weight.

### 1.4 The exact target

If for one full-support rational `P` one proves
`Lambda_coll(C5,P) < lambda(C5,P)`, then `C(C5,P) < lambda(C5,P)` and the
Step-19/Vrana reduction (Thm D2) gives `Theta(C7)<vartheta(C7)`; equivalently
the weighted point satisfies `Theta_w(P*)<vartheta_w(P*)`. Our theorem proves
the opposite equality for `Lambda_coll`; the asymmetric extension of §6 is the
only version for which the target inequality is still open.

---

## 2. Laws satisfied by the object

- **L1 (all-`n` validity) [Proved].** For every `n,U,P`, every independent code
  `C ⊂ C5^n[T_P^n]` satisfies `|C| <= ||m_{P,n}||^{-2}`. In particular
  `C(C5,P) <= Lambda_coll(U,P)` for every `U`, hence
  `C(C5,P) <= Lambda_coll(C5,P)`.
- **L2 (normalization/perfect graphs) [Proved].** After the collapse theorem,
  `Lambda_coll(U,P)=lambda_U(P)` and `Lambda_coll(G,P)=lambda(G,P)`; the global
  `f_coll= vartheta` is the Lovasz spectral point. On perfect graphs all
  spectral points agree, and `f_coll(K1)=1`.
- **L3 (corner axioms) [Proved].** `lambda(G,·)` is the CKLMS entropy of the
  convex corner `TH(AG)`, hence satisfies Vrana's (P1)–(P4) (and the corner
  functor `C_f(G)=TH(AG)` satisfies (C1)–(C4)); `P↦Lambda_coll(G,P)` is
  concave and satisfies the same axioms because it equals `lambda(G,·)`.
- **L4 (strong product / monotonicity) [Proved].** `f_coll=vartheta` is
  multiplicative and monotone under cohomomorphisms; equivalently
  `Lambda_coll` is the type refinement of `vartheta`.
- **L5 (symmetry / perfect-graph consistency) [Exact check].** For uniform C5,
  `Lambda_coll(C5,U)=log sqrt(5)` exactly (`Q(sqrt5)` arithmetic, §4).

The laws are listed first because the object was designed in the convex-corner
entropy grammar; the exact collapse in §5 shows which of its potential strengths
are vacuous.

---

## 3. Why this is not a closed relaxation already on the excluded list

- **Not type-refined fractional Haemers.** There is no fitting matrix, no rank
  over a field, no `H_f` or `H^F`; the definition uses the symmetric tensor
  projection of product vectors and the Bombieri–Fock norm. In particular it
  does not inherit the uniform-C5 calibration failure `H_f(C5)=5/2`; it
  calibrates to `log sqrt(5)` exactly. (The W-01 distinction is recorded in
  §7.)
- **Not HTS / `theta*` / `minrk*` / ordinary Delsarte type-LP.** No linear
  program on difference types, no rank bound; the finite-`n` inequality is a
  Bessel inequality for a non-product (collective) handle and the asymptotic
  formula is a coupling-constrained mutual-information variational principle.
- **Not a DNN / PSD+nonneg dual and not a fixed-level SDP.** The object is
  defined for every `n` by an exponential-size symmetric tensor norm; the
  coupling optimization in §1.3 is an asymptotic closed form, not a finite-level
  scalar relaxation bounding `Theta`. It is a genuinely different mechanism
  (collective handle vs. scalar/LP/SDP certificates).
- **Not the previously killed convex-corner candidates.** It is neither the
  complement-reflection mixture `(1-t)F_theta+tF_theta^c` nor the local
  perfect-subgraph saturation corner of the 2026-12-20 curvature-asymmetry note;
  it is a single-representation symmetric-tensor entropy, not a mixture of known
  refinements and not an intersection of local C4 constraints.

The honest novelty is therefore not "a new point below `vartheta`" (the theorem
kills that for this object) but a **new all-`n` type-adaptive entropy family,
a new coupling variational characterization of Marton's theta entropy, and an
exact obstruction to the collective-handle route**.

---

## 4. Calibration

### 4.1 Exact uniform-C5 calibration [Exact; `scripts/02_exact_qsqrt5_calibration.py`]

Work in `Q(sqrt5)` with pairs `(a,b)=a+b sqrt(5)`, `a,b∈Q`. Take the circulant
Gram matrix `G` with `G_ii=1`, `G_{i,i±1}=a=(sqrt5-1)/2=(-1/2)+(1/2)sqrt5`,
`G_{i,i±2}=0`. Exact eigenvalues (verified by exact circulant arithmetic):
```
k=0:  sqrt5                         (mult. 1)
k=1:  (5 - sqrt5)/2                 (mult. 2)
k=2:  0                             (mult. 2)
```
so `G` is PSD of rank 3 and defines an orthonormal representation of `AG`.
With `w=sum_i u_i`, `<u_i,w>=1+2a=sqrt5` and `||w||^2=5 sqrt5`, so the unit
handle `c=w/||w||` satisfies `<u_i,c>^2 = sqrt5/(5 sqrt5) = 1/sqrt5` exactly.
Hence `-sum_i (1/5) log <u_i,c>^2 = log sqrt(5)` and `f_coll(C5)=sqrt(5)`.
Numerically the coupling formula gives `0.804718946724` vs `log sqrt(5)=
0.804718956217` (CLARABEL tolerance ~`1e-8`).

### 4.2 Weighted-pentagon constants and `p*` [Record + Numerics; `scripts/01_collective_theta_collapse.py`]

`q=(359,19,8,8,348)`, `alpha_w=367` (exact independent-set enumeration),
`alpha_w^2 = sum_i q_i q_{2i}=134753` (exact diagonal-code arithmetic),
`alpha_w^3=49475407` (record), `theta_w=367.5885577389` (record); our SDPs:
SCS `367.588557739465`, CLARABEL `367.588557793704` (feasibility tolerance
`1e-10`). SCS gives
`p*=(0.70090333,0.01318373,0.01022755,0.00845038,0.26723501)`, matching the
record type. `lambda(C5,p*)=0.141752247105` (record); our complement-theta SDP
gives `0.141752251876`; the optimal representation extracted from its Gram
matrix gives direct handle value `0.141752252923` and coupling value
`0.141752239975`. The identity
`theta_w = exp(lambda(p*)+sum p*_i log q_i)` holds to solver precision.

### 4.3 Scalar controls [Record/Exact formulas; `scripts/04_scalar_calibration.py`]

| Graph/quantity | Value | Status / note |
| :--- | :--- | :--- |
| `C5` uniform | `f_coll=sqrt(5)=2.23606797749979`, `lambda=log sqrt5=0.804718956217` | exact (Q(sqrt5)); matches the target calibration |
| `C7` | `f_coll(C7)=vartheta(C7)=7cos(pi/7)/(1+cos(pi/7))=3.317667207394096` | equals theta; `>=3`, `>=sqrt(10)=3.162277660`; **not** `<vartheta` |
| `C7bar` | `vartheta(C7bar)=7/vartheta_7=2.109916264174742` | product with `C7` is exactly `7` |
| W32.3 window for any new point | `(7/vartheta_7, sqrt(5)]=(2.109916264174742,2.23606797749979]` | our point sits at the lower endpoint (theta), not in the open window |
| G27 | `f_coll(G27)=vartheta(G27)=9` (record) | `Theta(G27)<=7`; the `f(G27)<=7` control fails because the object is theta, not a new point |
| W-01 calibration | `H_f(C5)=5/2=2.5 != sqrt(5)` | exact rational vs irrational; calibration failure, not a nonuniform gap refutation |

No finite numerical improvement is claimed as a Theta bound; the corridor is
unchanged.

---

## 5. The collapse theorem (exact obstruction)

**Theorem (collective-handle collapse).** Let `U=(u_i)` be a real or complex
orthonormal representation of `AG`, and let `P` be a rational type with
`nP_i∈Z`. Then
```
lim_{n→∞} -(1/n) log ||m_{P,n}||^2 = min_{||c||=1} -sum_i P_i log |<u_i,c>|^2.
```
Consequently, taking the infimum over orthonormal representations,
`Lambda_coll(G,P)=lambda(G,P)` (Marton's theta entropy), and
`f_coll(G)=max_P exp(Lambda_coll(G,P))=vartheta(G)` for every graph `G`.

**Proof.**

1. *Finite-`n` validity (Bessel).* If `C⊂T_P^n` is an independent set in
   `C5^n`, distinct `x,y∈C` differ in some coordinate `t` with
   `x_t-y_t=±2 mod 5` (nonadjacent in `C5`), whence
   `<u_{x_t},u_{y_t}>=0` and `<v_x,v_y>=0`. Thus `{v_x:x∈C}` are orthonormal.
   For `m=m_{P,n}`, `S_n`-invariance gives `<m,v_x>=||m||^2` for all `x∈T_P^n`.
   With `w=m/||m||`, Bessel gives
   `|C| ||m||^2 = sum_{x∈C}|<w,v_x>|^2 <= ||w||^2=1`. **[Proved]**

2. *Bombieri–Fock norm.* Choose an orthonormal basis of the span of the `u_i`
   and let `l_i(z)=<u_i,z>`. Under `Sym^n(C^d) ≅ homogeneous polynomials of
   degree n`, the vector `m_{P,n}` corresponds to the polynomial
   `F_{P,n}(z)=prod_i l_i(z)^{nP_i}` with
   `||m_{P,n}||^2 = ||F_{P,n}||_B^2`, where the Bombieri–Fock norm is
   `||F||_B^2 = sum_{|alpha|=n}|c_alpha|^2 alpha!/n!`
   `=(1/n!)(1/pi^d) int_{C^d}|F(z)|^2 e^{-|z|^2} dz`.
   Splitting `z=r theta` (`r>0`, `theta∈S^{2d-1}`) gives
   `||F_{P,n}||_B^2 = [Gamma(n+d)/n!] * (1/pi^d) int_S |F_{P,n}(theta)|^2 dsigma`.
   The radial factor has `(1/n)log(...) →0`. On the sphere,
   `|F_{P,n}(theta)|^2 = prod_i |l_i(theta)|^{2nP_i}`, a continuous positive
   function of `theta`; its `2n`-th-root exponent is
   `2 sum_i P_i log |l_i(theta)|`. Laplace's method on the compact sphere
   (upper bound by max² times volume, lower bound by a Gaussian neighborhood
   of a maximizer, both with subexponential prefactors) gives
   ```
   lim (1/n) log ||m_{P,n}||^2
      = max_{||theta||=1} 2 sum_i P_i log |<u_i,theta>|
      = -2 min_{||c||=1} -sum_i P_i log |<u_i,c>| .
   ```
   Hence `-lim (1/n) log ||m||^2 = min_{||c||=1} -sum_i P_i log |<u_i,c>|^2`.
   **[Proved, modulo standard Laplace bounds; no computer algebra used]**

3. *Infimum over representations.* By definition
   `lambda(G,P)=min_U min_c -sum_i P_i log |<u_i,c>|^2 = inf_U Lambda_coll(U,P)`,
   and `f_coll(G)=max_P exp(lambda(G,P))=vartheta(G)` (Marton/Vrana). ∎

**Coupling form.** For real `G_ij=<u_i,u_j> >=0`, expanding
`||m_{P,n}||^2 = perm(G_x)/n!` (permanent of the word Gram matrix) and counting
pairs of type-`P` words by their joint empirical distribution `pi∈Pi(P,P)` gives
`||W_P||^2 = sum_{x,y} prod_t G_{x_t,y_t}`
`= sum_pi exp(n[H(pi)+sum pi_ij log G_ij])` up to subexponential factors, and
`||W_P||^2=N_P^2||m||^2` with `(1/n)log N_P→H(P)`. Laplace/Stirling gives
`lim (1/n)log||m||^2 = max_pi [H(pi)+sum pi log G_ij]-2H(P)`, i.e.
`Lambda_coll(U,P)=min_pi [2H(P)-H(pi)-sum pi log G_ij]`
`=min_pi [I(pi)-sum pi log G_ij]`. For the uniform-optimal circulant
representation this gives `log sqrt(5)`; for `p*`'s optimal representation it
gives `0.141752239975` vs SDP `0.141752251876` (solver tolerance).

**Numerical verification at `p*` (`outputs/01_collective_collapse.json`).** The
SDP optimal representation has Gram matrix with diagonal `1`, distance-2 zeros
and adjacent entries `[0.19029837, 0.49636842, 0.86276324, 0.11083402,
0.97567781]` (cyclic), rank 4 (eigenvalues
`[0, 0, 1.01811626, 1.89577150, 2.08611203]` up to `1e-8` solver noise). For
this representation:
`Lambda_coll(U,p*)=0.141752252923` by direct handle minimization,
`=0.141752239975` by the coupling formula, and `lambda_SDP=0.141752251876`;
`|diff|<1.3e-8`. This is numerical confirmation of the exact theorem, not a
new bound.

---

## 6. Asymmetric-handle extension and the single missing all-`n` lemma

For fixed `n,U,P`, define the **direct (non-symmetrized) handle quality**
```
M_n(U,P) := max_{||w||=1} min_{x∈T_P^n} |<w,v_x>|,
Lambda_n^{dir}(U,P) := -(2/n) log M_n(U,P).
```
For any independent type-`P` code `C`, Bessel with an optimal `w` gives
`|C| M_n(U,P)^2 <= 1`, so `C(C5,P) <= liminf_n Lambda_n^{dir}(U,P)`.
Since `w=m/||m||` is admissible, `M_n(U,P) >= ||m_{P,n}||`, hence
`Lambda_n^{dir}(U,P) <= Lambda_n^{coll}(U,P)`. The target strict gap
`Lambda_dir(G,P) := inf_U liminf_n Lambda_n^{dir}(U,P) < lambda(G,P)` is
therefore possible only if the following holds at an exponential scale.

> **Symmetrization lemma (SL), the one missing all-`n` lemma.**
> For every orthonormal representation `U` of `AG`, every `n` and every type
> `P` with `nP_i∈Z`,
> `M_n(U,P) = max_{||w||=1} min_{x∈T_P^n} |<w,v_x>| = ||m_{P,n}||`.

If SL holds, the asymmetric extension collapses to `Lambda_coll=lambda` as
well. If SL fails with `M_n/||m_{P,n}||` exponentially large along a sequence,
the direct bound is strictly stronger and the weighted-pentagon target is
open again. **[Open]**.

**Finite tests (`scripts/03_asymmetric_handle_tests.py`,
`outputs/03_asymmetric_handle_tests.json`).** For every type word set with at
most 6 words (so all sign patterns can be enumerated exactly; the minimax over
absolute values splits into `2^{N-1}` sign patterns, each a small SOCP), the
direct value equals the symmetric norm:

| type counts `(n_0..n_4)` | `n` | `N_words` | `||m||` | `M_n` | `M_n/||m|| - 1` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `(2,0,0,0,0)` | 2 | 1 | 1.000000000000 | 0.999999999914 | `-8.6e-11` |
| `(1,1,0,0,0)` | 2 | 2 | 0.831253875555 | 0.831253875370 | `-2.2e-10` |
| `(1,0,1,0,0)` | 2 | 2 | 0.707106781187 | 0.707106781058 | `-1.8e-10` |
| `(3,0,0,0,0)` | 3 | 1 | 1.000000000000 | 0.999999999914 | `-8.6e-11` |
| `(2,1,0,0,0)` | 3 | 3 | 0.766796805440 | 0.766796805203 | `-3.1e-10` |
| `(1,1,1,0,0)` | 3 | 6 | 0.542207220919 | 0.542207220877 | `-7.7e-11` |
| `(1,0,1,0,1)` | 3 | 6 | 0.479924648817 | 0.479924648617 | `-4.2e-10` |
| `(0,1,1,1,0)` | 3 | 6 | 0.542207220919 | 0.542207220877 | `-7.7e-11` |
| `(4,0,0,0,0)` | 4 | 1 | 1.000000000000 | 0.999999999914 | `-8.6e-11` |
| `(3,1,0,0,0)` | 4 | 4 | 0.732444201586 | 0.732444201378 | `-2.8e-10` |
| `(2,2,0,0,0)` | 4 | 6 | 0.667553003982 | 0.667553004057 | `+1.1e-10` |

All deviations are solver tolerance (`max |ratio-1| < 1.2e-9`); no counterexample
to SL was found. Concrete plan:
(i) extend the sign-pattern SOCP to `n=5,6` using the `S_5`/`S_6` symmetry or a
branch-and-bound over signs; (ii) try to prove SL by a Perron–Frobenius/sign
symmetrization argument for the type-class Gram matrix `G_P` (nonnegative,
constant row sums); (iii) if a strict failure is found, compute the exponential
growth rate of `M_n/||m||` by a transfer matrix/representation-theoretic
recurrence and test at `p*`.

---

## 7. The walls: what this object aims at, and why it does not cross them

The lead's nesting observation is used explicitly: for convex corners
`A⊆B`, CKLMS entropy is monotone **decreasing** in the corner
(`H_A(P) >= H_B(P)`), because `H_A(P)=min_{a∈A} -sum P_i log a_i`. Therefore:

- any valid corner functor with `C(G) ⊆ TH(Gbar)` for all `G` gives
  `H_{C(G)}(P) >= H_{TH(Gbar)}(P)=lambda(G,P)` and **cannot** beat Marton's
  bound on any type;
- to beat `vartheta` a valid corner must be **strictly larger than
  `TH(Gbar)` on `C7`** while still giving `sqrt(5)` on `C5`, and must satisfy
  Vrana's `C1–C4` (including the tensor inclusion `C2`). This is exactly the
  obstruction met by the known failed convex-corner candidates (radial/geometric
  TH–VP interpolations, local saturation, complement-reflection mixture).

Our new object is **not** a larger corner on `C7`; it starts as a type-adaptive
entropy strengthening at a non-uniform type via a collective handle, and the
collapse theorem places its global envelope exactly on `TH(Gbar)` (`f_coll=
vartheta`). So it aims at the "type-adaptive refinement of theta at non-uniform
`P`" wall and proves that this particular collective-handle route cannot cross
the wall. The only escape left in this family is a failure of SL in §6.

**W-01 distinction [Record/Report].** The W-01 kill of the type-refined
fractional-Haemers relaxation was a failure of the uniform-C5 calibration
requirement `H_f(C5)=5/2 != sqrt(5)`; it did not prove
`F_{H_f}(C5,P) >= lambda(C5,P)` for non-uniform `P`. Since `F_{H_f}(C5,P)` is a
valid upper bound on `C(C5,P)` at each `P`, a rigorous non-uniform
`F_{H_f}(C5,P0)<lambda(C5,P0)` in the `n→∞` limit would still imply
`Theta(C7)<vartheta` via Step-19 Thm D2. We did not pursue that relaxation
(it is outside this member's assignment), and our new object is not it.

**W32.3 screen.** Any new spectral point with `phi(C5)=sqrt(5)` and
`phi(C7)<vartheta(C7)` must have
`phi(C7bar) ∈ (7/vartheta_7, sqrt(5)] = (2.109916264174742, 2.23606797749979]`.
Our collapsed point has `phi(C7bar)=7/vartheta_7` (the theta boundary), so it is
not in the open window; no W32.3 candidate is produced.

---

## 8. Proved vs numeric vs open

**Proved.**
- Finite-`n` Bessel bound `|C| <= ||m_{P,n}||^{-2}` for all `n,U,P`.
- Collapse theorem `Lambda_coll(U,P)=lambda_U(P)` and
  `Lambda_coll(G,P)=lambda(G,P)`, hence `f_coll=vartheta`.
- Coupling variational identity for real representations with nonnegative Gram
  entries.
- Uniform-C5 exact calibration `lambda_U(U)=log sqrt(5)` via `Q(sqrt5)`
  arithmetic (rank-3 PSD Gram, exact handle `<u_i,c>^2=1/sqrt5`).
- The nesting no-go and W32.3 boundary statements.

**Numerical (laboratory data only).**
- `theta_w`, `p*`, `lambda(C5,p*)` SDP values and residuals; optimal
  representation Gram eigenvalues; direct handle and coupling values at `p*`;
  finite sign-pattern tests of SL for 11 types (`n<=4`); uniform coupling
  value.

**Open / speculation.**
- Symmetrization lemma SL for all `n`; whether asymmetric handles can improve
  the rate exponentially (this is the only concrete opening of this member).
- The non-uniform gap `C(C5,P0)<lambda(C5,P0)` itself remains open.
- The W-01 non-uniform fractional-Haemers question remains logically open
  despite the calibration failure.

---

## 9. Prior art check (diagnostic)

Archive FTS queries (read-only `memory/ARCHIVE_INDEX.sqlite` on this macOS copy;
`archive_search.py` is broken here) included `"convex corner" entropy`,
`CKLMS entropy`, `Vrana corner`, `weighted theta`, `type-adaptive`,
`type-LP`, `fixed-type`, `weighted pentagon corner`, `Schrijver theta`.
Relevant prior items: Step-21 spectral_synth S1/S4; Step-19 Thm D1/D2;
W-01 weighted-C5 type-adaptive; `2026-12-18_trackw-smalltype-lp` (fixed-type
theta vs naive type-LP); `2026-12-20_curvature-asymmetry/notes/theory_convex_corner.md`
(two refuted convex-corner candidates); `field-information.md` FI-3/FI-4 and
K-11 (weighted-theta Shearer false); cycle8 banach (Schrijver collapse,
TH–VP interpolation failures); founding-lab entropy seat (Körner/SDPI/Rényi
collapse). No prior hit found for the collective symmetric-tensor handle
`m_{P,n}=P_sym^n v_x`, its Bombieri–Fock/permanent asymptotics, or the coupling
formula `min_pi[I(pi)-E log G]`. The object is new; its exact collapse is the
main negative result.

---

## 10. Files and reproduction

Run from this member directory, with the required isolated Python:

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_collective_theta_collapse.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_exact_qsqrt5_calibration.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_asymmetric_handle_tests.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_scalar_calibration.py
```

| File | Purpose |
| :--- | :--- |
| `scripts/01_collective_theta_collapse.py` | weighted constants, weighted-theta SDP, `p*`, complement-theta SDP, extracted optimal rep, handle/coupling checks, uniform calibration; writes `outputs/01_collective_collapse.json` |
| `scripts/02_exact_qsqrt5_calibration.py` | exact `Q(sqrt5)` rank-3 Gram/eigenvalue/handle certificate; W-01 constant distinction; writes `outputs/02_exact_calibration.json` |
| `scripts/03_asymmetric_handle_tests.py` | finite sign-pattern SOCP tests of `M_n(U,P)=||m_{P,n}||`; writes `outputs/03_asymmetric_handle_tests.json` |
| `scripts/04_scalar_calibration.py` | C5/C7/C7bar/G27/W32.3 scalar checks; writes `outputs/04_scalar_calibration.json` |

All scripts are CPU-only, no network, no installs, no `__pycache__`.

---

## 11. Handoff to `c7-pod-e` (what to put in OBJECT / CALIBRATION / BLOCKER / LEDGER)

- **OBJECT.md.** State the new candidate definition (collective symmetric
  handle `m_{P,n}=P_sym^n v_x`, `B_n^{coll}=||m_{P,n}||^{-2}`, type-adaptive
  entropy `Lambda_coll`; coupling variational form `min_pi[I(pi)-E log G]` for
  `G>=0`; asymmetric extension `M_n`). State the exact obstruction theorem:
  `Lambda_coll(U,P)=lambda_U(P)`, `f_coll=vartheta`, so this new object is
  **not** a strict gap and not a new spectral point.
- **CALIBRATION.md.** `f_coll(C5)=sqrt(5)`, `lambda(uniform)=log sqrt(5)`
  exactly; `alpha_w=367`, `alpha_w^2=134753`, `theta_w=367.5885577389`,
  `lambda(C5,p*)=0.141752247105` (record; our SDP `0.141752251876`, handle
  `0.141752252923`, coupling `0.141752239975`); `f_coll(C7)=vartheta_7=
  3.317667207394096` (not strict; `>=sqrt(10)`), `f_coll(C7bar)=
  7/vartheta_7=2.109916264174742`; `f_coll(G27)=9` (theta, so fails the `<=7`
  control as expected). No W32.3 window point.
- **BLOCKER.md.** One isolated all-`n` lemma: the **symmetrization lemma**
  `M_n(U,P)=||m_{P,n}||` for all `n,U,P` (asymmetric collective handle). All
  tried exact-type configurations `n<=4` (11 types) satisfy it to `1e-9`;
  either prove it (then the whole collective-handle class collapses) or find an
  exponential failure (then `Lambda_dir<lambda` is a genuine weighted-pentagon
  gap route). Secondary logical note: W-01 calibration failure is not a
  non-uniform gap refutation for type-refined fractional Haemers.
- **LEDGER.md.** Record: method-level obstruction (collective/symmetric handle
  = Marton theta); finite tests of SL; W-01 distinction; nesting no-go
  `C⊆TH => H_C>=lambda`; no corridor movement.
