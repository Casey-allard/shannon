# c7-t-w1 — Arithmetic-tensor-geometry transfer to sound C7-fitting tensors

Worker: `c7-t-w1` (direct worker of `c7-pod-t`). All writes are confined to this directory.
Status: **no corridor move; no positive object found.** What is delivered is (a) a complete
formalisation of the paper's spectral-point / geometric-functional machinery, (b) exact
proofs of what it yields on **sound pattern-fitting** tensors (the corrected frontier class of
`ADDENDUM_T_FITTING.md`, e.g. `P3`-star 63-support and `P4`-path 189-support), and (c) a
ledger of non-cut geometric candidates that were defined, tested against (M1)–(M3), and
evaluated on explicit non-product sound tensors, with exact reasons each fails to reach the
window `(3.2588407547, 3.3176672074)`.

Exact scripts: `scripts/lib_exact.py`, `scripts/verify_core.py`, `scripts/candidates.py`,
`scripts/exterior_probe.py`. Captured outputs: `outputs/*.json`, `outputs/*.log`.
Run with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

---

## 1. The paper's objects, in rigorous notation

Source: OpenAI, *Arithmetic tensor geometry* (Dec 9 2026), §§1–4, App. A, App. B.
All logarithms are base 2 unless stated. `N = 7`, `V = Z/7`, `C7` has edges `v ~ v±1`.
Write `T ∈ F^{V^s}` (order `s`, each leg dimension 7) for a C7 tensor.

### 1.1 Restriction semiring
A **placement** is a finite set of points `X = {x_1,…,x_s}` in a Euclidean space (the paper:
`R^2`), with one finite-dimensional space `F^{n_i}` at each point. For tensors on the same
placed spaces, `A ≤ B` iff there are linear maps `M_i : F^{n_i}→F^{m_i}` (one per point,
acting jointly on all tensor factors grouped at that point) with
`A = (⊗_i M_i) B`. Put `A ⊕ B` on disjoint local blocks at every point and `A ⊗ B` by
grouping factors at each point. Up to mutual restriction `(≤,⊕,⊗)` is a commutative semiring
preorder (paper §3.1); `0` is the zero tensor, `1` the rank-one unit tensor.

### 1.2 Shared labels `D_I(q)` and `Δ(I)`
For `∅ ≠ I ⊆ X` and `q ≥ 1`,
```
D_I(q) = Σ_{j=1}^q  ⊗_{x∈I} e_j        (unit factors at points outside I),
```
the “shared label of size q on I” (paper calls it `D_I(q)`; a **wire** if `|I|=2`). Then
`D_I(q)⊗D_I(q') = D_I(qq')` after the basis identification `e_j⊗e_k = e_{(j,k)}`, and
`D_I(1) = 1`. For `I={x,y}`, `D_I(q)` is the `q×q` identity matrix. For `I=X, |X|=s`,
`D_X(q) = ⟨q⟩_s = Σ_{j=1}^q e_j^{⊗s}` (the `s`-order diagonal/unit tensor).
```
Δ(I) := ½ · perimeter(conv(I))     (length for a segment, 0 for a point),
      = √(2π) · E_g max_{x∈I} g·x  (g ~ N(0,I)),  = normalised mean width W(I).
```
`Δ(I) = W(I)` is the paper's flat diagonal law (Theorem 4.2: on a whole Euclidean flat
`δ(V)=Δ(V)=W(V)` for every finite `V`).

### 1.3 Spectral point, `H = a log φ`, `δ`, `d`
A **spectral point** (paper §3.1, after Strassen) on a fixed placement `X` is a map
`φ : tensors → R_{≥0}` with
- (S0) `φ(0)=0`, `φ(1)=1`;
- (S1) `A ≤ B ⇒ φ(A) ≤ φ(B)` (restriction-monotone);
- (S2) `φ(A ⊕ B) = φ(A) + φ(B)` (additive on direct sums with disjoint local blocks);
- (S3) `φ(A ⊗ B) = φ(A) φ(B)` (multiplicative).

Consequences used below: `φ(cA)=φ(A)` (scalar rescaling is an invertible local map),
`φ(A+B) ≤ φ(A)+φ(B)` (subadditivity, since `A+B ≤ A⊕B`), `φ(⟨m⟩)=m` is the normalisation
of the asymptotic spectrum, and on nonzero tensors `1 ≤ φ(A) ≤ R_F(A)`, where `R_F(A)` is
the tensor rank (least `r` with `A ≤ ⟨r⟩_s`). The **logarithmic functional** of scale `a>0`
is `H = a log_2 φ` (and `H(0) = −∞`, `H(T)=0` for `T≠0` at a single point). For a fixed
placement of `s` legs, `φ_x(T) := 2^{H(T;x)/Δ(X)}` is the normalised spectral point
(`φ_x(D_X(q))=q`).

Paper §3.2:
```
δ(I) := H(D_I(2); X),          d(x,y) := δ({x,y}).
```
Comparison of powers gives `H(D_I(q)) = δ(I) log_2 q`, and `φ(D_I(q)) = q^{δ(I)/a}`. On a
Euclidean flat one has `δ(I)=Δ(I)`; hence `φ_x(D_I(q)) = q^{Δ(I)/Δ(X)}`, in particular
`φ_x(⟨m⟩) = φ_x(D_X(m)) = m`.

### 1.4 Compatible ordinary systems on a flat; placements and `P`
The paper's **compatible ordinary spectral functionals** are systems `(H(T;x))` assigning a
value to every nonzero tensor at every finite placement `x` in a Euclidean flat such that
(i) for every finite `X`, `T ↦ 2^{H(T;x)/Δ(X)}` is a spectral point on `X`;
(ii) inserting trivial one-dimensional factors does not change the value;
(iii) binary wires have value equal to distance: `H(D_{\{x,y\}}(2);x,y)=|x−y|`;
(iv) on diagonal products `H(⊗_ν D_{I_ν}(q_ν);x) = Σ_ν Δ(I_ν) log_2 q_ν =: w(Y)`.
Such systems exist (Theorem 1.1; Corollary 5.9 gives modular/invariant ones).
`P := P_2` is the pointwise **supremum** of `H` over all such systems on the whole plane.
The paper uses `P` only to dominate `Z` in the two-error inequality (1.1); it is not a
spectral point and is not the capacity-relevant direction.

### 1.5 Inequalities and evaluation theorems
- **Movement bound (3.1).** For a spectral functional `H` and a tensor `T` with leg `i` of
  local dimension `q_i`, and placements `x=(x_i)`, `y=(y_i)`:
  `|H(T;x) − H(T;y)| ≤ Σ_i d(x_i,y_i) log_2 q_i`.
  (Moving leg `i` is done by contracting it against a wire of size `q_i`.)
- **Joint convexity (Lemma 3.2).** If `z_i` is at distance `t d(x_i,y_i)` from `x_i` and
  `(1−t)d(x_i,y_i)` from `y_i`, then
  `H(T;z) ≤ (1−t)H(T;x) + t H(T;y)`.
- **Copying / readable label (Cor. 4.1).** If `T` has a readable `q`-valued label on `A`,
  `H(T+B) ≤ H(T;x) + (δ(A∪B)−δ(A)) log_2 q`; and for probability `p` on the blocks,
  `H(T) ≥ δ(A) h(p) + Σ p_j H(T_j)`.
- **Flat diagonal law (Thm 4.2).** on a convex flat `δ(V)=Δ(V)=W(V)`.
- **Gaussian cut formula (Thm A.1).** For an abelian code tensor
  `T_C = Σ_{c∈C} ⊗_j e_{c_j}` over `C ≤ ∏_j A_j`, on every whole Euclidean flat and every
  compatible system, with `r_T(S)` the `S | S^c` flattening rank,
  ```
  H(T_C;x) = (√(2π)/2) · E_g ∫_R log_2 r_{T_C}( {j : g·x_j > t} ) dt ,   g ~ N(0,I),
  ```
  where `r_{T_C}(S)=|π_S C| |π_{S^c} C| / |C|`. For fixed `g`, sorting `u_j=g·x_j`
  decreasingly, the inner integral is the Lovász extension
  `Σ_{k=1}^{s−1}(u_{π(k)}−u_{π(k+1)}) log_2 r_{T_C}({π(1),…,π(k)}),` and for a general
  tensor `T` the same expression defines the **cut-integral functional** `I(T;x)`.
- **Scored exterior powers (Thm B.1).** For columns `v_1,…,v_s` spanning `V=K^r`, colors
  `[n]`, scores `t_i` and positions `x_i`, let `T_n(k)` be the exterior-power (determinant)
  tensor sectors (`∧^{k_i}K^n`), and `M_n = max_{k:T_n(k)≠0}(P_x(T_n(k))+Σ t_i k_i)`.
  Then for every whole Euclidean spectral flat over `K`
  ```
  lim_{n→∞} M_n/n = F = E max_{B column basis} Σ_{i∈B}(t_i + x_i·Z),
  0 ≤ nF − M_n ≤ s Δ_x ln(n+1),
  ```
  where `Z` is the rotationally invariant random vector in `R^d` whose projection onto any
  unit vector has logistic tail `Pr(Z·v > u)=(1+e^u)^{-1}`.
  In particular every scored exterior-power value is **system-independent** (a second,
  non-cut class of universal tensors besides abelian codes).

### 1.6 Degeneration preorder
`A ≤_deg B` iff `A` is a limit of `(⊗ M_i(t))B` with `M_i(t)` invertible for `t≠0` (equivalently
a leading coefficient of a polynomial family of local restrictions). Write `Q~(T)` for the
asymptotic subrank, `Θ(C7) ≤ Q~(T) ≤ φ(T)` for every spectral point `φ`.

---

## 2. Capacity implication (exact)

Let `T ∈ F^{V^s}` be **sound** for `C7` (`ADDENDUM_T_FITTING.md`): for every `n` and every
independent set `S ⊆ V(C7^{⊠n})`, `T^{⊗n}|_{S^s}` is diagonal with nonzero diagonal.
(Every connected-pattern `T`-fitting tensor is sound; diagonals nonzero plus zero at every
tuple not closed-adjacent along every edge of `T`.) Let `H` satisfy

- (M1) `X ≤ Y ⇒ H(X) ≤ H(Y)`;
- (M2) `H(X ⊗ Y) ≤ H(X) H(Y)` (or `H = log φ` with `φ` multiplicative);
- (M3) `H(⟨m⟩_s) ≥ m` for every `m ≥ 1`.

Then for every independent set `S`,
`Λ_S^{⊗s}(T^{⊗n}) = Σ_{t∈S} T(t,…,t)^n e_t^{⊗s}` restricts to and from `⟨|S|⟩_s` (diagonal
scalars are invertible local maps), so by (M1)+(M3) `|S| ≤ H(T^{⊗n}) ≤ H(T)^n`; hence
```
Θ(C7) = lim_n α(C7^{⊠n})^{1/n} ≤ H(T).
```
For the paper's geometric normalisation, `H(T;x)=Δ(X) log_2 φ_x(T)` and
`φ_x(⟨m⟩)=m`, so (M3) holds for `φ_x`; the bound is `Θ(C7) ≤ φ_x(T) = 2^{H(T;x)/Δ(X)}` for
every placement `x` and every compatible system. A functional that is monotone and
multiplicative but fails additivity on direct sums (like the cut integral below) still gives
a valid capacity bound; additivity is only needed to be a “spectral point” in Strassen's
sense. Conversely every true spectral point is automatically subadditive on tensor sums.

`outputs/verify_core.json` contains exact checks of `D_I(q)` products, the normalisations
`I(D_I(q))=Δ(I) log_2 q` for `q=2,3,5,7`, and the rank invariants.

---

## 3. Sound tensors: the cut-rank floor and the cut-integral floor (exact)

### 3.1 Flattening ranks are ≥ 4 on every sound tensor
For `∅≠S⊊[s]` let `r_S(T)` be the `S | S^c` flattening rank. `r_S` is a spectral point
(rank across a bipartition is monotone and multiplicative and `r_S(⟨m⟩)=m`).
For a sound `T`, restricting to any independent triple `I⊂V(C7)` (`|I|=3`, e.g. `{0,2,4}`)
gives `⟨3⟩ ≤ T` (diagonal of `T|_I` is nonzero and all off-diagonal entries vanish because
`I` is independent), hence `⟨3⟩ ≤ T ⇒ r_S(T) ≥ r_S(⟨3⟩) = 3`.
Since `r_S(T)` is an integer and `Θ(C7) > 3` (indeed the certified lower bound is
`3.2588407547 > 3`; or the elementary `α(C7^{⊠2})=10>3²`), the capacity implication gives
`r_S(T) ≥ 4`. This is also the prior Stage-34 `Thm 34-T2.3` (`rank ≥ minrank_F(C7)=4`); the
argument above is a self-contained proof using only soundness.

### 3.2 The Gaussian cut-integral functional: definition and (M1)–(M3)
For any order-`s` tensor `T` and placement `x=(x_1,…,x_s)` in a flat define
```
I(T;x) := (√(2π)/2) E_g ∫_R log_2 r_T({j : g·x_j > t}) dt ,        g ~ N(0,I),
Φ_cut(T;x) := 2^{I(T;x)/Δ({x_1,…,x_s})}.
```
(For `T=T_C` an abelian code tensor, Theorem A.1 says `Φ_cut(T_C;x)=φ_x(T_C)` for every
compatible system; for general tensors `I` is simply the above functional.)

**Proposition A (axioms).**
1. *Monotone:* `X ≤ Y ⇒ r_S(X) ≤ r_S(Y)` for every cut `S ⇒ I(X;x) ≤ I(Y;x)`.
2. *Multiplicative:* `r_S(X⊗Y)=r_S(X) r_S(Y) ⇒ I(X⊗Y;x)=I(X;x)+I(Y;x) ⇒
   Φ_cut(X⊗Y;x)=Φ_cut(X;x) Φ_cut(Y;x)`.
3. *Normalised on shared labels:* `I(D_I(q);x) = Δ(I) log_2 q` for `∅≠I⊆[s]`. Indeed for a
   fixed direction `g` the cut separates `I` exactly for `t` in an interval of length
   `max_{i∈I}g·x_i − min_{i∈I}g·x_i`; integrating gives `width_g(I) log_2 q`; averaging with
   the Gaussian gives `(√(2π)/2) E width_g(I) log_2 q = Δ(I) log_2 q`. In particular
   `Φ_cut(⟨m⟩;x) = m` for `m=q` and `I=X`.
4. *Fails the sum rule:* `I(X⊕Y;x) ≠ I(X;x)+I(Y;x)` in general. Explicit exact instance
   (`outputs/verify_core.json`): points `0,1,2` on a line, `X=D_{\{0,1\}}(3)`,
   `Y=D_{\{1,2\}}(3)`; `I(X)=I(Y)=log_2 3`, `I(X⊕Y)=4` bits, so
   `I(X⊕Y)−I(X)−I(Y)=0.830075…>0`. Hence `I` is **not a spectral point** in the semiring
   sense, but `Φ_cut` still satisfies (M1)–(M3) and gives a valid capacity upper bound.
5. *System-independence only on abelian codes:* by Thm A.1 `I(T_C;x)` equals the common
   value of all compatible systems on `T_C`.

**Theorem B (cut-integral floor; exact).** For every sound C7-fitting tensor `T` (any order
`s≥2`, any connected pattern, any field; `T≠0`) and every placement `x` with
`Δ(x)>0`,
```
I(T;x) ≥ 2 Δ(x)          (bits;  equivalently Φ_cut(T;x) ≥ 4 > θ(C7)=3.3176672074).
```
*Proof.* Fix `g`; sort `u_i=g·x_i` as `u_{π(1)}≥…≥u_{π(s)}`. The inner integral equals
`Σ_{k=1}^{s−1}(u_{π(k)}−u_{π(k+1)}) log_2 r_T({π(1),…,π(k)})`. For `t∈(min u, max u)` the
cut is nonempty and proper; by §3.1 its rank is `≥4`, so the integrand is `≥ log_2 4=2` on
an interval of length `max u−min u = width_g(x)`. Averaging:
`I≥(√(2π)/2) E_g[2 width_g(x)] = √(2π) E_g max_x g·x = 2Δ(x)` (using symmetry
`E[max]=½E[width]`). ∎

Consequences: every convex combination/geometric mean of cut ranks of the form
`∫ w(θ) Σ gaps log r` with nonnegative normalised weights, any directional chain (below), the
Gaussian cut integral, and every placement-dependent average of them is `≥4` on every sound
tensor. No such “geometric-cut valuation” can beat θ. This holds for the clique-fitting
sub-case, the `P3`-star (63-support), `P4`-path (189-support), and any graph-universal
`⊠`-sound family.

**Scope caveat (important).** Theorem B floors the *cut-integral functional* `I` (and cut
diversity averages). It does **not** by itself floor the value of an *individual arbitrary
compatible geometric system* `H(T;x)` on a general sound tensor: the paper's axioms only
give `H(T;x)≤U(T;x)` etc. and do not identify `H(T;x)` with `I(T;x)` outside abelian code
tensors. What is proved for an arbitrary compatible system is only `φ_x(T) ≥ Q~(T) ≥ Θ(C7)`
(§4). Whether a single geometric system can take a value `<4` (necessarily `≥Θ(C7)`) on a
sound tensor is **open**; no such system or value is constructed here. The paper's cut
formula is not a tool for that because it only applies as an equality on abelian codes.

### 3.3 Degenerate placements: two-point rank collapse
If the placement has only two distinct points `A,B` with the legs split into blocks
`S | S^c` (all legs of `S` at `A`, all legs of `S^c` at `B`), then the only spectral point
on bipartite tensors is rank, so every compatible system satisfies
```
H(T; A…A,B…B) = |A−B| log_2 r_S(T),        φ(T;x) = r_S(T) ∈ Z_{≥4}.
```
Integer and floored by 4 on sound tensors. This is the “two-point rank collapse”.

### 3.4 Movement / corner / copying bounds
- Movement (3.1) from a collapsed placement: with `q_i=7` (leg dimension 7), moving leg `i`
  adds at most `|x_i−y_i| log_2 7`; in normalised units this only increases the rank bound
  (`r_S·7^{...}≥r_S≥4`). It does not give a `<4` upper bound.
- The movement bound can be used in the other direction to lower-bound variation, not to
  upper-bound `φ` below the degenerate values.
- Copying bounds (4.1), (4.2) do not evaluate a general `H(T)`; (4.2) is a lower bound on `H`.
- For **every** compatible system, if one uses its values at degenerate placements and
  convexity (joint convexity 3.2) to define the convex-envelope interpolant `U(T;x)` (below),
  one gets `φ_x(T) ≤ 2^{U(T;x)/Δ(x)}`; and `U≥2Δ(x)` so the resulting upper bound is `≥4`.

---

## 4. Degeneration monotonicity; scope vs Stage-34

**Proposition C.** Every spectral point `φ` on fixed placed spaces (restriction-monotone,
subadditive on sums, multiplicative) is **degeneration-monotone**: `A ≤_deg B ⇒ φ(A) ≤ φ(B)`.
*Proof.* Write `A` as the coefficient of `t^m` (after clearing a common power) in
`(⊗ M_i(t))B` with `M_i(t)` polynomial and `M_i(t)` invertible for generic `t`. Then
`A = Σ_{j=0}^m c_j (⊗ M_i(t_j))B` for `m+1` distinct generic `t_j` (Lagrange interpolation
of the coefficient). Each summand has `φ = φ(B)` (invertibility at every leg). Subadditivity
gives `φ(A) ≤ (m+1) φ(B)`. Applying the same to `A^{⊗N}` and `B^{⊗N}` (the coefficient of
`t^{mN}` in `(⊗ M_i(t)^{⊗N})B^{⊗N}`, interpolated at `O(N)` points) gives
`φ(A)^N ≤ O(N) φ(B)^N`; taking `N`-th roots and `N→∞` gives `φ(A) ≤ φ(B)`. ∎

Consequences:
- The paper's `φ_x(T) = 2^{H(T;x)/Δ(x)}` are spectral points, hence degeneration-monotone and
  `φ_x(T) ≥ Q~(T) ≥ Θ(C7)` for every sound `T`.
- On **generic `P3`-star tensors** the lead's adapted explicit monomial degeneration
  `⟨4⟩ ≤_deg T` (diag tuples `[(2,2,1),(3,4,2),(6,6,0),(4,5,5)]`, `A=[2,3,6,4]`,
  `B=[2,4,6,5]`, `C=[1,2,0,5]`, exponents `α=(0,-60,60,0)`, `β=(60,59,-60,-59)`,
  `γ=(-60,1,0,59)`; all non-diagonal P3-allowed selected triples have exponent `≥1`) gives
  `Q~(T)≥4` and hence `φ_x(T)≥4` for **all** spectral points (including every paper
  compatible system), without needing the cut-integral formula. `T_clique` (and the clique
  sub-case) is sealed by the prior `S30-3C.1` degeneration.
- **Stage-34 scope.** Prior `Thm 34-T2.2` proves lower bounds only for the named functionals:
  slice rank, partition rank (where sealed), Strassen support `ρ^θ`, and CVZ quantum
  functionals `F_θ` — `≥ H_f(C7)=3.5`. It does not claim this for arbitrary spectral points.
  Hence paper geometric systems are *not* covered by the `≥3.5` seal in general; they are
  covered by `≥4` only when (i) they are cut-diversity/cut-integral functionals (Thm B),
  (ii) they are evaluated at generic `P3`/clique tensors admitting the `⟨4⟩` degeneration
  (Prop. C), or (iii) their tensor is a `P3`-fitting tensor carrying such a degeneration.
  On special sparse `P3`-fitting tensors that hit all known certificates, an ordinary
  geometric system is only known to be `≥Q~(T)≥Θ(C7)`; the open frontier is exactly whether
  its value (or the asymptotic subrank) can fall below θ.

---

## 5. Candidate non-cut geometric functionals: definitions, axiom status, evaluations

All evaluated tensors are explicit sound C7-fitting tensors (exact rational entries; scripts
construct them):
- `T_clique` = all-ones on the 49 clique-supported triples (clique-fitting, hence P3/P4-fits);
- `T_cover` = `Σ_{C∈{{0,1},{2,3},{4,5},{6}}} (Σ_{v∈C}e_v)^{⊗3}` (clique-fitting, 25 nnz);
- `T_star_allones` = all-ones on the 63 `P3`-star-fitting triples (non-clique: 14 extra
  `(u,u−1,u+1)/(u,u+1,u−1)` entries are nonzero);
- `T_star_677` = `T_cover` + deterministic rational extra-star entries, a `P3`-star-fitting
  non-clique tensor with exact flattening ranks `(6,7,7)`;
- `T_path4_allones` = all-ones on the 189 `P4`-path-fitting quadruples (order 4).

Exact flattening ranks (cut-order independent; `outputs/verify_core.json`,
`outputs/candidates.json`):
```
T_diag_3/T_clique/T_star_allones/T_star_677:  (7,7,7), (7,7,7), (7,7,7), (6,7,7)
T_cover: (4,4,4);  T_path4_allones: (7,7,7,7,21,7,21).
```
**Correction to the prior Pod-4 reading.** `T_cover` is GL-equivalent to `⟨4⟩` exactly: the
four vectors `u_C = Σ_{v∈C}e_v` (`C` the four cover parts) have disjoint supports and are
independent; the local map `M` with `M e_v = (1/|C|) e_C` (`v∈C`) sends `T_cover` to
`⟨4⟩=Σ_{j=1}^4 e_j^{⊗3}` (verified exactly in `verify_core.py`). Hence **every** spectral
point gives `φ(T_cover)=4`; the prior `F_θ∈[3.396,4]` interval has true value exactly `4`
(the `3.396` was only the identity-filter lower bound `2^{H(ρ_i)}`). Not a sub-4 object.

### 5.1 Cut-integral `Φ_cut` (including directional chain `H_u`)
`H_u(T;x) := Σ_{k=1}^{s−1}(u·x_{π(k)}−u·x_{π(k+1)}) log_2 r_T({π(1),…,π(k)})` for
`u=(cosθ,sinθ)`; `Φ_u := 2^{H_u/width_u(x)}`. Both are monotone, multiplicative
(`Φ(X⊗Y)=Φ(X)Φ(Y)`), normalised on `⟨m⟩`, fail additivity on direct sums.
Evaluated on equilateral placement (side 1, `Δ=3/2`), Gaussian cut integral:
```
T_cover 4.000000;  T_clique 7.000000;  T_star_allones 7.000000;
T_star_677 6.649399761;  T_path4_allones (square placement) 8.788466211
```
— all `≥4`; Theorem B proves this for every sound `T` and every placement. The Gaussian
cut functional is a weighted geometric average of cut ranks; the directional chain is the
single-direction version. Both are cut-type, not genuinely non-cut.

### 5.2 Movement–convexity envelope `U` (a non-cut *use* of cut data)
For order 3 define `U(T;x)` as the largest convex homogeneous extension of the exact
two-cluster values `f(p)=|a−b| log_2 r_S(T)` (`p` with legs grouped into two clusters).
It is computable by the SOCP (in `candidates.py`)
```
min Σ_{c∈{01|2,02|1,12|0}} w_c ||c_c−d_c||
s.t. c_0+c_1+d_2=x_0,  c_0+d_1+c_2=x_1,  d_0+c_1+c_2=x_2,   w_c=log_2 r_c.
```
It satisfies: monotone in `T`; normalised `U(⟨m⟩;x)=Δ(x) log_2 m`; and by joint convexity
`H(T;x)≤U(T;x)` for every compatible geometric system (`φ_x(T)≤2^{U/Δ}`). Moreover
`U(T;x)≥2Δ(x)` (since `W` is convex: `Δ(x)≤Σλ|a−b|`; each `f(p)≥2|a−b|`), so its bound is
`≥4` on every sound `T`. It fails (M2): for tensor products the decomposition projections
give `U(T⊗S;x⊕y) ≥ U(T;x)+U(S;y)` (supermultiplicative, whereas capacity needs
submultiplicative); a rank-profile SOCP surrogate shows strictness:
`U((2,2,1))+U((2,2,2))=2.73205 < U((2,2,1)·(2,2,2))=2.80252`. It is not a spectral point
and does not yield a capacity bound. Evaluated at equilateral placement:
```
T_cover: U=3.464102 bits, U/Δ=2.309401 bits, 2^{U/Δ}=4.956773
T_clique/T_star_allones: U=4.862481, U/Δ=3.241654, 2^{U/Δ}=9.458781
T_star_677: U=4.730778, U/Δ=3.153852, 2^{U/Δ}=8.900286
```
— all `>4`; no window value.

### 5.3 Supremum `P` over compatible systems
`P` is monotone, submultiplicative (`P(X⊗Y)≤P(X)+P(Y)` in log form), and normalised
(`P(D_I(q))=Δ(I)log q`). So `2^{P/Δ}` is a valid capacity upper bound, but it is the
**largest** value over systems, whereas capacity needs the **smallest**
(`Θ(C7) ≤ inf_{φ} φ(T) = Q~(T)`). `P(T)<θ` would imply *every* compatible system has
value `<θ` (stronger than needed), and no evaluation theorem for `P` on sound tensors is
available. On abelian codes all systems agree so `P` equals the cut-integral value; on
scored exterior powers the limit value is also system-independent. On general sound tensors
`P` is unusable for an upper bound below 4; it is not a candidate for beating θ.

### 5.4 Scored exterior powers (Appendix B) as a non-cut geometric point
Theorem B.1 gives exact system-independent values `F=E max_{basis B} Σ_{i∈B}(t_i+x_i·Z)`
(asymptotically) and `P_x(T_n(k))≤nF(t,x)−t·k`. We tested whether an exterior-power tensor
could dominate a sound 7-dimensional tensor.
Exact rank formula for rank-1 exterior (partition) tensors `T_n(k)` (`Σk_i=n`, `s=3`,
`T∈⊗_i ∧^{k_i}K^n`):
`r_S(T_n(k)) = n! / ((n−K_S)! ∏_{i∈S} k_i!)` (`K_S=Σ_{i∈S}k_i`), so for a singleton leg `i`
`r_i=binom(n,k_i)`. Verified exactly for
`(n,k)=(4;(2,1,1)),(5;(2,2,1)),(5;(3,1,1)),(6;(2,2,2)),(6;(3,2,1)),(6;(4,1,1))`
(`outputs/exterior_probe.json`).
- **GL-equivalence obstruction:** no order-3 exterior power sector has all legs of dimension
  7: `binom(n,k)=7` only for `(n,k)=(7,1),(7,6)`, and for `s=3` a sum of three elements of
  `{1,6}` lies in `{3,8,13,18}`, never divisible by `n=7`, whereas `Σ_i k_i=r n` must be.
- **Domination necessary conditions:** e.g. `T_cover (4,4,4)` and `P3` profiles up to
  `(6,7,7)` (after leg permutation) satisfy the cut-rank inequalities for
  `T_4(2,1,1)` / `T_5(3,1,1)` etc.; exact tensor restriction was not solved.
- **Value diagnostic:** the Theorem B.1 dual upper bound (Monte-Carlo, binary64,
  `N=30000`, `J=300`, 3 shapes; **not** a certified interval) gives
  `2^{bound} = 12.24 – 64.85` for the six sectors: e.g. `T_4(2,1,1)` equilateral
  `13.907`, collinear `12.404`, right `12.240`; `T_6(2,2,2)` equilateral `64.85`.
  These are upper bounds on the sector values from Thm B.1, far above 4; they give no
  sub-θ certificate, and the exact values were not certified. No domination by a small
  exterior tensor was found.

### 5.5 Entropy / CVZ identity-filter point
`E_θ(T)=2^{Σ_i θ_i H(ρ_i(T))}` (single-leg reduced-state entropies; the prior pod's
`F_θ` lower bound). It is multiplicative under tensor product for a pure tensor's reduced
states and normalised on `⟨m⟩`, but **fails restriction monotonicity (M1)**: with
`Y=Σ_i s_i e_i⊗u_i⊗v_i`, `s=(0.9,0.3,0.3)`, and `X=(diag(1,3,3)⊗1⊗1)Y` (a restriction of
`Y`), leg-0 entropy rises from `0.865857` to `1.584963` bits (`E: 1.8224 → 3.0000`).
So `E` is not a valid capacity functional. (This also explains how `T_cover`'s filter gave
`3.396<θ` while the true spectral value is `4`.)

### 5.6 Valuation / arithmetic aspects
Paper Prop. 3.1: scalar extension does not change the set of possible joint spectral values
of tensors defined over the ground field; modular spectral points are a closed subset of
ordinary spectral points, monotone for the two-error comparison `⪯_M`, and include all
flattening ranks. The paper gives no evaluation formula for modular points on non-code
tensors; the two-evaluation theorems (A.1, B.1) yield ordinary spectral values that are
already covered by Thm B / Prop C / Stage-34. A p-adic valuation is not a semiring
homomorphism on the restriction preorder (restriction maps have arbitrary field entries, so
`v_p` is neither additive nor multiplicative on direct sums/tensor products), so it does
not define a new spectral point. Arithmetic/field-trace content of the paper is a tool for
two-error *lower bounds*, not a new multiplicative upper-bound functional.

### 5.7 Prefix/support / submodular-closure cut diversity (dead end)
Replacing `log r_S` by its submodular (Dilworth) closure and taking a Lovász extension keeps
monotonicity but loses multiplicativity because the closure of a sum `log r_S(X⊗Y)=f_X+f_Y`
is not the sum of closures; already the unprotected rank function `S↦log r_S(T)` is not
submodular for general tensors. Not a spectral point; and any weighted-average cut chain
built from ranks is floored by Theorem B.

---

## 6. Calibration summary (`outputs/candidates.json`)
- `D_I(q)`: `I(D_I(q))=Δ(I)log_2 q` verified to `1e-11` for `I` pairs and triple, `q∈{2,3,5,7}`.
- `C5`: clique all-ones fitting 3-tensor (`35` nonzeros, 5-dim legs) has flattening rank `5`
  and cut-integral value `5.0 ≥ √5=2.236068`; diagonal `⟨5⟩` gives `5`.
- `K2`: `⟨2⟩` gives `I`-value `2` (`Θ(K2)=1`; no over-kill below 1).
- edgeless `m∈{2,3,4}`: only diagonal tensors are fitting, cut integral gives `m` exactly.
- `G27`: not evaluated as a fitting-tensor test (the `≤7<9=θ` positive control is a
  graph-level asymptotic-spectrum test, not a 3-tensor fitting-tensor calibration; a
  `G27`-fitting tensor of order 3 on 27 vertices would have dimension `27^3` and is outside
  what was computed here). No claim about `G27` from this worker.

---

## 7. Honest status and the precise missing lemma

**Proved (exact):**
1. Axioms and capacity implication for sound tensors; paper spectral points are
   restriction-monotone multiplicative (and additive on direct sums) and yield
   `Θ(C7)≤φ_x(T)`.
2. Every flattening rank of every sound tensor is `≥4`; the Gaussian cut-integral
   `Φ_cut` and every directional chain/cut-diversity average are monotone, multiplicative,
   normalised on shared labels, fail additivity on sums, and satisfy `≥4` on every sound
   tensor and every placement (Theorem B).
3. Every spectral point, including every compatible geometric system, is
   degeneration-monotone (Prop. C), hence `≥Q~(T)≥Θ(C7)`. Generic `P3`-star tensors and the
   clique tensor are sealed at `≥4` by explicit degenerations (lead's adapted certificate /
   prior `S30-3C.1`). Stage-34's `≥3.5` seal applies only to the named slice/partition/
   support/CVZ functionals, not to arbitrary spectral points.
4. Candidate non-cut geometric constructions all fail or are floored:
   - `sup P`: wrong direction (largest, not smallest), not evaluable; not a route.
   - `U` (movement/convexity envelope): monotone/normalised but supermultiplicative (fails
     M2); values at equilateral placement `4.96` (`T_cover`), `9.46` (`T_clique`/star),
     `8.90` (`T_star_677`), all `>4`.
   - scored exterior powers: system-independent but no small dominating sector found;
     exact GL-equivalence obstruction; Thm B.1 dual diagnostics `12–65`, no sub-θ
     certificate; exact domination problem open.
   - entropy/filter point: fails (M1) explicitly; valuation: not a semiring homomorphism; both
     dead ends.
5. `T_cover ≅ ⟨4⟩` exactly (true value `4`, not `3.396`).

**Not proved / precise missing lemma.** Let `T` range over sound C7-fitting tensors (the
only unsealed cases are special sparse `P3`-star/other connected-pattern tensors that evade
every `⟨4⟩` monomial-degeneration certificate). Then neither of the following is known:
```
(ML1)  ∃ explicit sound T and an explicit compatible geometric spectral system (or any
       spectral point φ) with φ(T) < θ(C7) = 3.3176672073940954;  [equivalently, by the
       asymptotic-spectrum theorem, Q~(T) < θ(C7), or some ordinary spectral point on T
       < θ]
(ML2)  ∀ sound T and every ordinary/compatible geometric spectral point φ,  φ(T) ≥ θ(C7)
       (a proof that the paper's geometric systems are floored on the sparse P3 frontier).
```
The paper supplies evaluation theorems only for abelian code tensors (Thm A.1, values =
cut integral) and scored exterior-power tensors (Thm B.1, values = expected max-weight
basis); it gives no evaluation/certificate for `P3`-star pattern-fitting tensors. All values
we can force on sound tensors are integers `≥4`, cut-diversity averages `≥4`, or
degeneration lower bounds `≥4`; the window `(3.2588407547, 3.3176672074)` remains empty.
In particular I found **no** genuinely new restriction-monotone multiplicative functional
from the paper that is non-cut and takes a value `<θ` (or even `<4`) on an explicit sound
tensor; the only open theoretical escape remains a non-additive degeneration-monotone
`Q~`-type point on special sparse `P3`-fitting tensors.

---

## 8. Files
- `scripts/lib_exact.py` — exact rational tensors, flattening rank over Q, C7 fitting constructors.
- `scripts/verify_core.py` — definitions/normalisations, ranks, cut integral, non-additivity,
  strictness `F_θ≠geometric`, entropy monotonicity counterexample, `T_cover≅⟨4⟩`.
- `scripts/candidates.py` — cut integral/directional chain, `U` SOCP, entropy filter,
  calibration (`C5`, `K2`, edgeless), named sound tensors (incl. deterministic `T_star_677`).
- `scripts/exterior_probe.py` — partition-tensor ranks, GL obstruction, Theorem B.1 dual MC.
- `outputs/verify_core.{json,log}`, `outputs/candidates.{json,log}`,
  `outputs/exterior_probe.{json,log}`.
- `submission.json` — structured claims/status/evidence.
