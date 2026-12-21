# Obstruction theory for C7-fitting tensor spectral points (w5, `c7-t-w5`)

**Scope.** This document proves/records the obstruction side of Pod T, for the corrected
*sound pattern-fitting* class (`ADDENDUM_T_FITTING.md`).  It supersedes nothing in the pod
deliverables; it is an independent derivation/audit by `c7-t-w5`.

**Exact references.** All numbers below are exact integers/rationals unless explicitly marked
`[numerical]`.  Evidence files (relative to this directory):

- `outputs/verify_obstruction.json` / `.log` — Facts A/B verification, Λ_S identity, T_cover GL
  equivalence, S30 certificate, subrank certificates, CVZ entropy audit [numerical], G27,
  alpha(C7^2), ranks (run `scripts/verify_obstruction.py`).
- `outputs/verify_adapted_certificates.json` / `.log` — adapted P3 / K3 monomial certificates and
  true-diagonal no-go counts (run `scripts/verify_adapted_certificates.py`).
- `outputs/audit_w4_escapes.json` / `.log` — audit of w4's 8470 matchings, minimum hitting set
  (36), weight certificate, D7-circulant escape supports (run `scripts/audit_w4_escapes.py`).
- `outputs/calibration.json` / `.log` — C5, K2, edgeless-2, G27 calibration
  (run `scripts/calibration.py`).
- `outputs/certificate_supports_audit.json` — minimum hitting-set witness Z and complement O20.

---

## 0. Conventions

For a field `F`, a `d`-tensor over `F` is an element of a tensor product of finite-dimensional
`F`-vector spaces.  Restriction: `X <= Y` if `X = (A_1 ⊗ ... ⊗ A_d) Y` for `F`-linear maps `A_i`.
The **unit tensor** is `⟨m⟩ = Σ_{i=1}^m e_i^{⊗ d}` (of any order `d >= 2`; its value is independent
of the ambient dimension and of the order as long as `d >= 2`?  In our arguments each tensor has a
fixed order `d`; `⟨m⟩` always has that order).

A tensor functional `H : {tensors over F} -> R_{>=0}` is called **(M1)–(M3)** if

- (M1) `X <= Y ⇒ H(X) <= H(Y)` (restriction-monotone);
- (M2) `H(X ⊗ Y) <= H(X) H(Y)` (submultiplicative; equality is multiplicativity);
- (M3) `H(⟨m⟩) >= m` for every `m >= 1` (normalized; the paper's spectral points satisfy
  `H(⟨m⟩) = m`).

The paper's *spectral point* is a semiring homomorphism `φ` with `φ(X⊕Y)=φ(X)+φ(Y)`,
`φ(X⊗Y)=φ(X)φ(Y)`, `φ(1)=1`, monotone under restriction; its logarithmic form is
`H = log_2 φ`.  Additivity on direct sums is **not** used in the capacity implication.

**Fitting classes.** For a connected pattern graph `T=([s],E(T))`, a `T`-fitting tensor for `G`
satisfies `T(u,...,u) ≠ 0` for all `u ∈ V(G)` and `T(u_1,...,u_s) ≠ 0 ⇒ u_i = u_j or u_i ~_G u_j`
for every `{i,j} ∈ E(T)`.  On `C7` (`s=3`) the two maximal connected patterns are:

- `K3` (clique-fitting, 49 support triples), and
- `P3` star with centre mode 1 (edges `{1,2},{1,3}`, 63 support triples = 49 clique + 14 extras
  `(u,u±1,u∓1)`).

`P4`-fitting `s=4` has 189 support triples.  "Sound" (graph-universal `⊠`-sound) means: for every
`n` and every independent `S ⊆ V(G^{⊠n})`, `U^{⊗n}|_{S^s}` is diagonal with nonzero diagonal; every
connected-pattern fitting tensor is sound (if `U^{⊗n}(x_1,...,x_s)≠0` then along every edge of the
connected pattern `x_i` and `x_j` are equal or adjacent in `G^{⊠n}`; two vertices of an independent
set cannot be adjacent, hence all `x_i` are equal).

Let `Θ(C7) = 3.2588407547461085...` (certified lower ladder, `<=` true value) and
`θ(C7) = 7cos(π/7)/(1+cos(π/7)) = 3.3176672073940954...`.

---

## 1. Fact A — the universal lower bound `H(T) >= Θ(C7)`

> **Theorem A (Fact A, sharpened to sound pattern-fitting tensors).**
> Let `T` be any sound `C7`-fitting tensor over any field `F`, of any order `s >= 2` and any
> connected pattern.  Let `H` satisfy (M1)–(M3).  Then
> `H(T) >= Θ(C7)`.
> In particular, if `H` is integer-valued then `H(T) >= ceil(Θ(C7)) = 4`.

**Proof.**  For `n >= 1` and an independent set `S ⊆ V(C7^{⊠n})`, let
`Λ_S : (F^V)^{⊗ n} -> F^S` be the linear map `e_{v_1}⊗...⊗e_{v_n} |-> e_{(v_1,...,v_n)}` if
`(v_1,...,v_n) ∈ S`, else `0`.  Regroup `T^{⊗ n}` as an order-`s` tensor over `(F^V)^{⊗n}`.  For
`s`-tuples `x_1,...,x_s ∈ S` (each `x_a` an `n`-tuple of vertices of `C7`),
`T^{⊗n}(x_1,...,x_s) = ∏_{i=1}^n T(x_{1,i},...,x_{s,i})`.  If `x_1,...,x_s` are not all equal,
then because `S` is independent, for some pair `a ≠ b` there is a coordinate `i` at which
`x_{a,i} ≠ x_{b,i}` are not adjacent.  Then the tuple `(x_{1,i},...,x_{s,i})` violates the
soundness/fitting condition on the pattern edge path joining `a` and `b`, so the factor is `0`.
Hence

```
(Λ_S)^{⊗ s}(T^{⊗ n}) = Σ_{x ∈ S} ( ∏_{i=1}^n T(x_i,...,x_i) ) e_x^{⊗ s} =: D(c),
c_x = T(x_1,...,x_1) ⋯ T(x_n,...,x_n) ≠ 0.
```

(For a connected pattern this is exactly the statement that `T^{⊗n}|_{S^s}` is diagonal with
nonzero diagonal.)  `D(c)` is obtained from `⟨|S|⟩` by a diagonal invertible map on one factor
(`⟨|S|⟩ <= D(c)`), and `D(c)` is a restriction of `T^{⊗n}`.  By (M1) and (M3),

```
|S| <= H(⟨|S|⟩) <= H(D(c)) <= H(T^{⊗ n}) <= H(T)^n.
```

Taking `n`-th roots and the supremum over `n`: `H(T) >= limsup_n α(C7^{⊠ n})^{1/n} = Θ(C7)`.  ∎

**Audit of possible loopholes (all checked).**

1. *Additivity on direct sums is not used.*  Only (M1)–(M3) are used; a multiplicative monotone
   functional that fails the sum rule (e.g. a cut integral) still obeys Theorem A.
2. *Submultiplicativity suffices.*  Only `H(T^{⊗n}) <= H(T)^n` is used; no equality needed.
3. *Normalization matters.*  If (M3) is weakened to `H(⟨m⟩) >= c m`, the conclusion is
   `H(T) >= c Θ(C7)`; if `H(⟨m⟩) = m^p`, the conclusion is `H(T) >= Θ(C7)^p`.  Subnormalized
   functionals (e.g. an unnormalized scale-`a` geometric functional) only give the scaled bound.
4. *Domain / closure.*  `H` must be defined on diagonal tensors `D(c)` (arbitrary nonzero weights)
   and on `⟨m⟩` for all `m` arising as independent-set sizes, and on `T^{⊗n}`.  A functional
   defined only on a fixed space `(F^7)^{⊗s}` or only on `C7`-fitting tensors is not covered.
5. *Field dependence.*  The proof is `F`-linear and uses only `c_x ≠ 0`; it works over every field
   and every extension.  No rank or characteristic enters.
6. *No symmetry / no permutation invariance is assumed.*
7. *Order.*  Works for every order `s >= 2`; the same argument works for any graph-universal
   sound support family `S`, not only connected patterns (the restriction identity is the
   definition of soundness).

**Consequences (new, exact).**

- **Integer-valued & rank-like.**  Every integer-valued (M1)–(M3) invariant satisfies
  `H(T) >= 4` on every sound `C7`-fitting tensor.  Instances: every cut-flattening rank `R_S`,
  tensor rank `R`, border rank `R_border`, slice rank `sr`, partition rank `pr` (over any field,
  every order).  (For each of these: monotone under restriction, submultiplicative, `H(⟨m⟩)=m`.)
- **Asymptotic forms.**  `R~(T)`, `sr~(T)`, `pr~(T)` as limits of the corresponding normalized
  submultiplicative invariants are (M1)–(M3) and hence `>= Θ(C7)`.
- **No finite-level-only escape**: the bound uses all `n` through `Θ(C7)`.

---

## 2. Fact B — cut-flattening floor `4` and the Gaussian cut integral

> **Theorem B (cut-flattening floor).**  Let `S` be a graph-universal `⊠`-sound support family,
> `T` an `S`-fitting `s`-tensor of `C7` over `F` (`s >= 2`), and `(S_- | S_+)` any nontrivial
> bipartition of the `s` modes.  Then
> `rank_F( Flatten_{S_-|S_+}(T) ) >= minrank_F(C7) = 4`.
> In fact `>= H_f^F(C7) = 7/2`.

**Proof.**  Restrict the flattening matrix to the block-diagonal tuples:
`D(u,v) = T( u on S_- , v on S_+ )`.  `D` is a submatrix of the `S_-|S_+`-flattening, so
`rank(Flatten) >= rank(D)`.  By the twin-partition criterion (Stage-34 Thm 34-T2.1) applied to the
two-block partition `{S_-,S_+}`, the intersection of the masks in `S` compatible with this
partition contains a cross-block edge, so when `u ≠ v` are non-adjacent the patched pattern
`pat(u_{S_-}, v_{S_+})` does not belong to `S`; hence `D(u,v)=0`.  Diagonal `D(u,u)=T(u,...,u)≠0`.
Thus `D` is a Haemers fitting matrix of `C7`, and
`rank(D) >= minrank_F(C7) >= H_f^F(C7) = 7/2`.  Since `rank(D)` is an integer, `>=4`.  ∎

The two inequalities `minrank_F(C7) <= R_S(T)` are also obtained from the diagonal-slice matrix
directly; `minrank_F(C7) = 4` exactly: lower bound `H_f=7/2` (`integer`), and upper bound from the
explicit rank-4 fitting matrix `M = U U^T` (`U` = 7×4 matrix with columns `1_{C_i}` for the cover
`{0,1},{2,3},{4,5},{6}`), which is the `(S_-|S_+)` flattening of `T_cover`; see calibration data
(`T_cover` flattening rank = 4 over `Q` and every tested `F_p`).

> **Corollary B1 (functionals of the cut ranks).**  On every sound `C7`-fitting `T`:
> 1. `∏_{S} R_S(T)^{w_S} >= 4` for any weights `w_S >= 0` with `∑ w_S = 1` (geometric mean);
> 2. `∑_S w_S R_S(T) >= 4` for any convex weights `∑ w_S = 1`;
> 3. if `Φ` is coordinatewise nondecreasing and `Φ(m,...,m) = m`, then `Φ((R_S(T))_S) >= 4`.
> The same holds for any monotone function of the multiset of cut ranks normalized on unit
> tensors.  In particular no function of the cut-flattening ranks can be `< θ`.

> **Corollary B2 (cut ranks of tensor powers, limits of convex/geometric combinations).**
> For every `n >= 1`, `T^{⊗n}` is `S`-fitting for `C7^{⊠n}`, so every cut-flattening rank of
> `T^{⊗n}` is `>= minrank_F(C7^{⊠n}) >= (7/2)^n` (using `H_f^F(C7^{⊠n}) = (7/2)^n`, local prior
> theorem).  Consequently for any `Φ_n` coordinatewise nondecreasing with `Φ_n(m,...,m)=m` and
> `H_n(T) = Φ_n((R_S(T^{⊗n}))_S)` we have
> `H_n(T)^{1/n} >= 3.5`.
> Thus any `lim_n (∑_S w_S R_S(T^{⊗n}))^{1/n}` or `lim_n (∏_S R_S(T^{⊗n})^{w_S})^{1/n}` with
> weights normalized is `>= 3.5 > θ`.  (Single-copy `n=1` gives `>=4`.)

> **Corollary B3 (Gaussian cut integral, normalized).**  Fix a placement `x_1,...,x_s ∈ R^D` of
> the `s` modes.  Let `P = {x_i}` and let
> `W(P) = (√(2π)/2) E_g [max_i g·x_i − min_i g·x_i]`, `g ~ N(0,I_D)`,
> be the normalized mean width.  For a fixed generic `g`, let `S_t = {i : g·x_i > t}`.  Then
> `∫_R log_2 R_{S_t}(T) dt = Σ_{nontrivial S} w_S(g) log_2 R_S(T)` with `w_S(g) >= 0` and
> `∑_S w_S(g) = max_i g·x_i − min_i g·x_i` (because `S_t` runs through the top sets of the
> projected points as `t` decreases, and the interval lengths telescope).  Therefore
> ```
> H_cut(T;x) = (√(2π)/2) E_g ∫_R log_2 R_{S_t}(T) dt = Σ_S \tilde w_S log_2 R_S(T),
> \tilde w_S = (√(2π)/2) E_g[w_S(g)] >= 0,   ∑_S \tilde w_S = W(P).
> ```
> Hence
> `2^{H_cut(T;x)} = ∏_S R_S(T)^{\tilde w_S}`.
> - If `W(P) = 1` (the normalization `H(⟨m⟩)=log_2 m` required by the paper's axiom `δ(I)=a=1`;
>   `W(P) >= 1` also suffices), then the weights sum to `1` and
>   `2^{H_cut(T;x)} >= 4` for every sound `C7`-fitting `T`.
> - For an arbitrary scale `a = 1/W(P)`, the normalized functional `a H_cut` is the weighted
>   geometric mean with weights summing to `1`, hence `>= 4`.
> - Without normalization `2^{H_cut} >= 4^{W(P)}`; if `W(P) < 1` the functional is
>   subnormalized (`H_cut(⟨m⟩)=W(P) log_2 m < log_2 m`), and Fact A only gives
>   `H_cut(T) >= W(P) Θ(C7)`; the normalized value `2^{H_cut(T)/W(P)} >= 4` still holds.
>   So there is **no normalization loophole**: every normalized/valid cut-integral functional is
>   `>= 4 > θ`.  (No use of Theorem A.1's code-tensor identity is needed; for a general tensor
>   `H_cut` is monotone and multiplicative in the log scale but need not be additive on sums.
>   The proof above uses only the cut-rank floor `R_S(T) >= 4`.)

**Exact check of the telescoping identity.**  For each `g`, as `t` decreases the sets `{i:g·x_i>t}`
add one point at a time; the interval of `t` for a top set `S` has length
`min_{i∈S} g·x_i − max_{j∉S} g·x_j` (positive only for top sets); summing over all subsets
gives `max_i g·x_i − min_i g·x_i = W(P)` in expectation.

---

## 3. Known-family barriers, quantified

### 3.1 Fractional Haemers / minrank and the `7/2` floor

Local prior theorems (not re-proved here; audited for consistency): for every field `F`,
`minrank_F(C7) = 4` and `H_f^F(C7) = inf_k minrank_F(C7^{⊠k})^{1/k} = 7/2`.  Exact floors:
`minrank_F(C7^{⊠k}) >= ceil((7/2)^k) = 4, 13, 43, 151` (`k=1..4`).  The upper bound `H_f <= 7/2`
is the explicit fractional clique cover: give each of the 7 edges of `C7` weight `1/2`; this
covers every vertex exactly once and has total weight `7/2`.  The lower bound `H_f >= 7/2` is the
prior all-characteristic odd-cycle/submodularity theorem (`cycle21 A21.1`, Stage-34).
`T_cover = Σ_{C ∈ {{0,1},{2,3},{4,5},{6}}} u_C^{⊗3}`, `u_C = Σ_{v∈C} e_v`, has all flattening
ranks `4` and is GL-equivalent to `⟨4⟩` (see §4.2).

### 3.2 Stage-34 `⊠`-sound seals (all orders, all fields, all blowups)

**Theorem 34-T2.2** (prior, local `[PROVED]`, proof audited in §7): for every `s >= 2`, every
graph-universal `⊠`-sound support family `S`, every field `F`, every `S`-fitting `s`-tensor `T`
of `G[K̄_b]` (blowup) and every `θ ∈ Δ_s`:
```
minrk_F(G) <= sr_F(T),   H_f^{F̄}(G) <= (1/b) sr~_{F̄}(T) <= (1/b) ρ^θ_F(T),
H_f^C(G) <= (1/b) F_θ(T)  (over C),
```
with `sr_F(T) >= sr_{F̄}(T)`.  On `C7`: `H_f^C(C7)=H_f^F(C7)=7/2`.  Hence, in particular for
`b=1`, every sound `C7`-fitting tensor satisfies
```
sr(T) >= 3.5,  sr~(T) >= 3.5,  ρ^θ(T) >= 3.5 (all θ),  F_θ(T) >= 3.5 (over C, all θ).
```
So slice rank, asymptotic slice rank, Strassen support functionals, CVZ quantum functionals and
asymptotic partition rank (for 3-tensors = slice rank; Class #2 all orders) are all `>= 3.5 > θ`
on every sound family.  The only unsealed asymptotic point is the asymptotic subrank `Q~`
(and, for Class #1 order 4, `pr` in a residual `m_01>=2` case).

**Theorem 34-T2.3(1)** (prior, local): every nontrivial bipartition flattening rank is
`>= minrk_F(G)`.  For `C7` this is `>=4`; this is a second route to Fact B (and extends it to all
disconnected graph-universal sound families).

**Conditional Mergen inference (CVZ `F_θ`).**  Mergen's external preprint (author-site, Dec 2026;
not peer-reviewed, not locally replayed) states
`lim_{k→∞} min_{T clique-d-fits C7^{⊠k}} F_θ(T)^{1/k} = H^∞_F(C7) = 7/2` for all fields, orders
`d>=2` and `θ`.  Logical audit of the inference "hence `F_θ(T) >= 7/2` for every fitting `T` on
`C7`": it is valid **provided** (i) the class in the theorem contains every `C7`-fitting
`d`-tensor `T` and its powers `T^{⊗k}` (this holds if "clique-`d`-fits" is the weak fitting
condition: nonzero diagonal and zero outside cliques; `T` fitting ⇒ `T^{⊗k}` fitting for
`C7^{⊠k}`), and (ii) `F_θ(T^{⊗k}) = F_θ(T)^k` (multiplicativity of CVZ quantum functionals,
standard).  Then `m_k^{1/k} <= F_θ(T)` and `lim m_k^{1/k}=7/2` gives `F_θ(T) >= 7/2`.  There is
no analytic gap under (i)–(ii); if the theorem's class is stronger than weak fitting (e.g.
requires nonzero on all cliques) then `T^{⊗k}` need not be in it and the inference fails.
Status today: **unnecessary** — the local Stage-34 theorem already yields `F_θ(T)>=3.5`
unconditionally for every sound `C7`-fitting tensor and every order.  We therefore keep this as
a consistency/conditional cross-check only.

**Analytic rank / bias.**  `[Prior local W2-13]`: the finite-field analytic rank (normalized
bias) fails `G3` (tensor submultiplicativity) on an explicit family `T_r=(I_r⊗e_1)⊕(e_1⊗I_r)`.
It is therefore not an (M1)–(M3) functional; its low numerical values are not capacity bounds.
We did not re-verify W2-13 numerically; label: prior local result, not used in any positive claim.

### 3.3 Clique-fitting sub-case, and `T_cover`

- **`T_clique` (all-ones on the 49 clique triples).**  Stage-30 `Thm S30-3C.1` gives the monomial
  degeneration `⟨4⟩ <=_deg T_clique^{(k)}` for every `k >= 3`, with explicit data
  `A=[1,6,3,4]`, `B=[2,6,3,5]`, `C=[2,5,3,4]`, `α=(0,4,3,4)`, `β=(0,-4,-1,-3)`,
  `γ=(0,0,-2,-1)`.  Independently verified here: diagonal exponent sums `0`; every non-diagonal
  selected triple that is a clique has exponent `>=1`; minimum over off-diagonal clique triples
  `= +1`; hence `(D_1(ε)⊗D_2(ε)⊗D_3(ε)) T_clique → diag(T_clique(d_i))` with four nonzero
  diagonal entries, so `T_clique` is `>=4` for every degeneration-monotone spectral point
  (prior Stage-30 corollary).  For merely (M1)–(M3) monotone functionals Theorem A gives only
  `>=Θ`; the stronger `>=4` follows for all *spectral points* if one knows `Q(T_clique)>=4`
  (checked numerically over C and exactly over F_2 below; not a general proof).
- **`T_cover` is GL-equivalent to `⟨4⟩`.**  Verified exactly: the four vectors
  `u_C = 1_C` are linearly independent (`rank_Q U = 4`); the linear functionals `x_k` with
  `x_k·u_j = δ_{kj}` extend with the annihilator of `span{u_C}` to an invertible 7×7 matrix `A`,
  and `(A⊗A⊗A) T_cover = den^3 ⟨4⟩` (true over `Q`; verified modulo `p=1000003`, with `A`
  invertible mod `p`).  Therefore:
  - for every semiring spectral point `φ` (additive on direct sums): `φ(T_cover)=φ(⟨4⟩)=4`;
  - for every (M1)–(M3) `H`: mutual restriction gives `H(T_cover)=H(⟨4⟩) >= 4`.
  In particular the prior w06 certified interval `F_θ(T_cover) ∈ [3.3960464, 4]` is **pinned to
  exactly 4** (its entropy identity-filter lower bound `3.3960464...` is not tight); we
  independently recomputed that entropy bound [numerical] as 3.39604645.
- **CVZ entropy audit [numerical].**  Recomputing the identity-filter bound
  `2^{max_θ Σ θ_i H(ρ_i)}` at uniform `θ` gives `T_clique 4.87122263`, `T_cover 3.39604645`,
  `T_P3_ones 4.49459399`, `T_E12+ 3.43926539`, matching the quoted w06/w19 values.  Only the
  `T_cover` value is provably non-tight (additivity/GL pins it to `4`).

---

## 4. New obstruction theorems for natural classes of `H`

The following are regroupings/consequences of Theorem A/B, stated as theorem templates so that
future candidates can be checked against them.  All are for sound `C7`-fitting `T`.

### 4.1 Classes excluded (`>= 4` or `>= 3.5`)

1. **Integer-valued / "rank-like" (M1)–(M3) functionals:** `H(T) >= 4` (Theorem A).  Includes
   `R_S`, tensor rank, border rank, slice rank, partition rank, minrank (viewed on the fitting
   slice), geometric/analytic-rank variants *if* they are (M1)–(M3) and integer-valued.
2. **Functions of the multiset of cut ranks** (monotone, normalized): `>=4` (Corollary B1).
   Any weighted geometric mean of cut ranks `∏ R_S^{w_S}` with `∑w=1`: `>=4`; any convex
   combination: `>=4`.
3. **Limits of convex/geometric combinations of cut ranks of powers:** `>=3.5` (Corollary B2).
4. **Asymptotic rank/flattening/support/slice/partition-type spectral points:** `R~(T) >= R_S(T) >=4`;
   `sr~(T)>=3.5`, `pr~(T)>=3.5` (where Stage-34 applies), `ζ^θ(T) >= F_θ(T) >=3.5` over C.
5. **CVZ quantum functionals `F_θ`, Strassen support `ρ^θ`/`ζ^θ`:** `>=3.5` on every sound
   family (Stage-34 Thm 34-T2.2; for `d=3` also W2-12).
6. **Any `H` dominating fractional Haemers on the ambient graph powers**, i.e.
   `H(T^{⊗k}) >= H_f^F(C7^{⊠k})` or `H(T) >= H_f^F(C7)` for fitting `T`: `>=3.5>θ`.
   Conversely, an `H` that is only *bounded above* by `H_f` (e.g. `H(G) <= H_f(G)`) is not
   obstructed by this argument; such an `H` could lie in the window and is not excluded.
7. **Direct sums (spectral points only).**  If `T = T_1 ⊕ ... ⊕ T_r` is a direct sum of `r`
   nonzero tensors in disjoint blocks (so `φ(T)=Σ φ(T_i)` for a semiring spectral point `φ`),
   then `φ(T) >= r` (every nonzero tensor has `φ >= 1`).  Hence a spectral point with
   `φ(T)<θ` forces `r <= 3`.  In particular `T_cover` (a direct sum of 4 nonzero rank-one
   tensors) is pinned to `φ(T_cover)=4`, and any fitting tensor that splits into `>=4` nonzero
   direct summands is excluded.
8. **Monotone functions of the moment polytope bounded below by some `F_θ`** (or by
   `min_θ F_θ`) are `>=3.5`.  Any "entanglement/moment-polytope" spectral point that is one of
   the CVZ `F_θ` is excluded.  (A general monotone function of the moment polytope that is
   neither bounded below by `F_θ` nor normalized is not automatically excluded; we make no claim
   beyond the `F_θ` family.)

### 4.2 What a winning pair `(H,T)` must look like

Suppose `H` satisfies (M1)–(M3) and `T` is sound `C7`-fitting with `H(T) < θ`.  Then:

- **Window:** `Θ(C7) <= Q~(T) <= H(T) < θ(C7)`, so `H(T)` is a real non-integer value; any
  integer-valued `H` is impossible.  In particular `Θ(C7) < θ(C7)` would follow.
- **`H` cannot be any of:** a cut-rank function (§4.1), integer-valued/rank-like, `F_θ`,
  `ζ^θ`/`ρ^θ`, asymptotic slice/partition rank, any `H >= H_f`, or a direct-sum-additive point
  on a `>=4`-summand tensor.
- **`T` cannot be** `T_cover`, `T_clique` (for degeneration-monotone/spectral points),
  generic `P3` tensors, or any monomial-degenerate tensor.  For `P3`, by the hitting-set theorem
  (§5), the off-diagonal support of `T` must have **at most 20 nonzero off-diagonal triples**
  (equivalently at least 36 zero off-diagonal entries among the 56 allowed).
- **Subrank constraints (exact):** `3 <= Q(T) < θ` and `Q(T)` integer, hence **`Q(T)=3`**.
  More generally `α(C7^{⊠k}) <= Q(T^{⊗k}) < θ^k` for every `k` (since `Q~(T) >= Q(T^{⊗k})^{1/k}`):
  `Q(T^{⊗2}) ∈ {10,11}` (assuming `α(C7^2)=10`, verified by MILP/witness), and
  `Q(T^{⊗3}) ∈ {33,34,35,36}` (using known `α(C7^3)=33`), etc.  These are strong finite-copy
  necessary tests: any proposed `T` with `Q(T)>=4` or `Q(T^{⊗2})>=12` or `Q(T^{⊗3})>=37` is
  immediately excluded (the last would already contradict `Θ<θ` if it meant `Q` of a fitting
  tensor: in fact `Q(T^{⊗k}) < θ^k` must hold).
- **Spectrum interval:** for every tensor spectral point `φ`, `Q~(T) <= φ(T) <= R~(T)`; in
  particular `R~(T) >= R_S(T) >= 4` for every cut `S`.  A winning `H` must be strictly below
  `R~(T)` (and in fact `H(T) < θ < 4 <= R~(T)`).
- **Degeneration-monotone `H`:** `T` must avoid all monomial `⟨4⟩`-degeneration certificates
  (for `P3`: sparse escape supports, §5).  If `H` is merely (M1)–(M3), the monomial degeneration
  gives only a statement about degeneration-monotone points; the `Q~` lower bound is the sharp
  universal obstruction.
- **Equivalence (the real missing lemma).**  For a fixed sound fitting `T`:
  ```
  ∃ spectral point φ with φ(T)<θ   ⇔   ∃ (M1)–(M3) H with H(T)<θ   ⇔   Q~(T)<θ.
  ```
  Proof: `(⇐)` take `H=Q~` (asymptotic subrank is a restriction-monotone, multiplicative,
  normalized tensor spectral point; `Q~(⟨m⟩)=m`).  `(⇒)` for any (M1)–(M3) `H`,
  `Q(T^{⊗k}) <= H(T^{⊗k}) <= H(T)^k` since `⟨Q(T^{⊗k})⟩ <= T^{⊗k}`; taking `k`-th roots and
  `sup_k` gives `Q~(T) <= H(T)`.  For the first equivalence, `log φ` is (M1)–(M3); and Strassen's
  asymptotic spectrum theorem gives `Q~(T) = min_{φ∈Δ} φ(T)` (compactness gives attainment; the
  spectrum Δ is compact and connected per Vrana–Zuiddam 2026, though connectedness is not
  needed for this equivalence).  Thus *the missing lemma is exactly*: exhibit a sound
  `C7`-fitting `T` with `Q~(T)<θ`.
- **Consequences if `Θ(C7)=θ`:** then `Q~(T)>=Θ=θ` for every fitting `T` (Theorem A), so no such
  pair exists; conversely the existence of one `T` with `Q~(T)<θ` proves the strict branch
  `Θ(C7)<θ`.  No known theorem forces `Q~(T)>=3.5` or `>=θ` for all fitting `T`; such a
  theorem would be a major new obstruction (and `Q~(T)>=θ` for all `T` implies `Θ>=θ`, i.e.
  the equality branch).

---

## 5. The `P3`-star frontier: monomial degenerations, hitting set, escapes

### 5.1 The adapted generic-`P3` certificate (verified)

`D = {(2,2,1),(3,4,2),(6,6,0),(4,5,5)}`, `A=[2,3,6,4]`, `B=[2,4,6,5]`, `C=[1,2,0,5]`,
`α=(0,-60,60,0)`, `β=(60,59,-60,-59)`, `γ=(-60,1,0,59)`.  Exact check over all 64 selected
triples (`outputs/verify_adapted_certificates.json`):
- all four diagonal triples are `P3`-allowed; `α_i+β_i+γ_i = 0` for all `i`;
- the non-diagonal selected `P3`-allowed triples have exponents with per-`i` minima
  `[61, 1, 1, 118]` (six such triples; no exponent `<=0`).
Therefore for every `P3`-fitting `T` with `T(2,2,1), T(3,4,2), T(6,6,0), T(4,5,5)` all nonzero,
`(D_1(ε)⊗D_2(ε)⊗D_3(ε))T → Σ_i T(d_i) e_i^{⊗3}`, a diagonal tensor with 4 nonzero diagonal
entries, hence GL-equivalent to `⟨4⟩` after diagonal rescaling.  Thus every degeneration-monotone
spectral point satisfies `φ(T) >= 4` (in particular the all-ones `P3` tensor and every generic
`P3`-fitting tensor, all 56 off-diagonal entries nonzero, are sealed at `>=4`).  The same
certificate is also valid for `K3`-fitting tensors (clique support ⊂ P3 support).

**`K3` adapted certificate (verified):** `D={(0,0,0),(4,5,4),(1,1,2),(5,6,5)}`, with
`α=(0,0,1,1)`, `β=(-60,60,59,58)`, `γ=(60,-60,-60,-59)`; clique-allowed non-diagonal selected
triples: per-`i` minima `[118,1,1,1]`, no violations.  Under `P3` it has two violations
`(1,0,2)` exp `-119` and `(5,6,4)` exp `-1`, so it is not a `P3` certificate (as expected).

### 5.2 No universal monomial degeneration from the seven true diagonals

> **Theorem C (no universal true-diagonal monomial certificate).**  There is no choice of four
> true-diagonal triples `(u_i,u_i,u_i)` (`u_i ∈ V(C7)`, repetitions allowed) and exponents
> `(α_i,β_i,γ_i)` such that a monomial degeneration with those leading diagonal triples works for
> every `P3`-fitting tensor.  Equivalently all `7^4 = 2401` choices are infeasible.

**Proof.**  A universal certificate must work for the diagonal-only tensor `T_diag` (which is
`P3`-fitting), whose only nonzero entries are `(u,u,u)`.  Hence its four leading diagonal
triples must be true diagonal `(u_i,u_i,u_i)`, and `α_i+β_i+γ_i=0` for `i=0..3` (after common
rescaling; `u_i` must be distinct for four nonzero diagonal entries, but the argument below
also handles repeats).

- *Repeats.*  Suppose a vertex `u` occurs with multiplicity `m >= 2` among `u_0,...,u_3`.
  Consider the `m^3` index triples `(i,j,l)` with `u_i=u_j=u_l=u`.  All selected tuples are
  `(u,u,u)` (hence `P3`-allowed and nonzero in the all-ones `P3` tensor `T_{P3}`).  The sum of
  exponents over this class is `m^2(Σ_{k∈class}(α_k+β_k+γ_k)) = 0`, while the `m` diagonal
  terms are `0` and the remaining `m^3−m` terms must each be `>=1` for a universal certificate
  (they are non-diagonal index triples with nonzero entry `(u,u,u)` in `T_{P3}`, and also nonzero
  in `T_diag`).  Contradiction `0 >= m^3−m > 0`.
- *All distinct.*  Any 4 distinct vertices of `C7` contain an edge (`α(C7)=3`).  Let
  `u_i ~ u_j`, `i ≠ j`.  In `T_{P3}` the entries `(u_i,u_j,u_j)` (P3: `u_i` closed-adjacent to
  `u_j` both times) and `(u_j,u_i,u_i)` are nonzero.  Their exponents are
  `e_1 = α_i+β_j+γ_j = α_i−α_j` and `e_2 = α_j+β_i+γ_i = α_j−α_i` (using the diagonal sum
  relations).  `e_1+e_2=0`, so they cannot both be `>=1`; at least one is `<=0`.  If it is `0`
  the limit retains a nonzero off-diagonal entry of `T_{P3}`; if `<0` it blows up.  Either way the
  degeneration does not vanish to a diagonal `⟨4⟩` tensor.  Contradiction.  ∎

Exact counts: `2401 = 1561` (with a repeated vertex) `+ 840` (distinct ordered 4-tuples);
all `840` distinct tuples contain an edge; `0` independent 4-sets.  The lead's exhaustive
`2401/2401` infeasibility is thus proved analytically.

### 5.3 w4's `8470` coordinate-weight degenerations; the `36` hitting-set bound

Independently audited from `agents/c7-t-w4/outputs/p3_degeneration_matchings.json`:

- `8470` distinct 4-tuples `D` of `P3`-allowed triples, each a 3-partite matching (four distinct
  vertices in each mode); `0` structural defects.  Histogram of true-diagonal count:
  `{0:5278, 1:2800, 2:378, 3:14}`.  The lead certificates are in this list.
- **Weight certificate:** `α = (0,-2,-4,-6,2,10,10)` (vertices `0..6`),
  `β = γ`, with `β(6,0,1,2,3,4,5) = (0,1,2,3,4,4,5)`, i.e.
  `β=(β_0,...,β_6) = (1,2,3,4,4,5,0)`.  Exact check: exponent
  `α_u+β_v+β_w >= 0` over all 63 `P3` support triples; the zero set is exactly
  `D* = {(0,6,6),(1,0,0),(2,1,1),(3,2,2)}` (4 triples, each a clique triple; all coordinates in
  each mode are distinct).  Therefore for every `P3`-fitting `T` with `T(d)≠0` on `D*`, the
  diagonal weight scaling `diag(ε^{α})⊗diag(ε^{β})⊗diag(ε^{β})` sends `T` to a diagonal tensor
  with 4 nonzero diagonal entries (GL-equivalent to `⟨4⟩`).  So `φ(T)>=4` for every
  degeneration-monotone spectral point.
- **Hyperedges:** for `D` let `E_D = D \ {true diagonal triples}` (the off-diagonal entries that
  must be nonzero in the support).  There are `7952` distinct nonempty hyperedges on the 56
  off-diagonal triples, with sizes `{1:14, 2:322, 3:2338, 4:5278}`.  A support `O ⊆ {56 off-diag}`
  admits such a degeneration iff `E_D ⊆ O` for some `D`.
- **Minimum hitting set:** independently solved by MILP (HiGHS, `status 0`):
  minimum `|Z| = 36` where `Z` is a set of off-diagonal entries hitting every `E_D`.
  LP relaxation value `35.0` (so the integer gap is genuine, no fractional-only proof).
  We saved a minimum `Z` of size 36 and the complement `O20` of 20 off-diagonal triples in
  `outputs/audit_w4_escapes.json` / `certificate_supports_audit.json`.  Consequences:
  - If `T` has at most `35` zero off-diagonal entries, i.e. **at least `21` nonzero off-diagonal
    allowed triples**, then `∃D` with `E_D ⊆ O`, so `⟨4⟩ <=_deg T`; every degeneration-monotone
    spectral point gives `>=4`.
  - A degeneration-free support has **at least 36 zero off-diagonal entries** and **at most 20
    nonzero off-diagonal triples** (support size `<= 27 = 7 + 20`).
  - Caveat: the hitting-set theorem only covers *coordinate-weight* monomial degenerations
    (`D` listed in the 8470).  Other (non-monomial) degenerations/restrictions are not excluded.

**Audit discrepancies found in w4's files (reported to lead):**

1. `agents/c7-t-w4/outputs/p3_hitting_set.json` currently contains `Z` of length `56` and
   `O = []` (`forced_size 14`) — a stale/greedy superset, not the asserted minimum hitting set.
   The relayed bound `36` is nevertheless **correct** (independently re-solved above).
2. `agents/c7-t-w4/outputs/p3_universal_witness.json` and the docstring of
   `scripts/p3_universal_witness.py` claim certificates `D_e = {e} ∪ {three diagonal triples}`
   for every off-diagonal triple `e`.  The actual `56` certificates have `47` with **zero**
   true-diagonal triples and `9` with one (`hist {0:47,1:9}`); the other three triples of `D_e`
   are off-diagonal.  Hence that file does **not** prove "every non-diagonal P3-fitting tensor
   degenerates"; its correct content is only "every off-diagonal triple lies in some feasible
   matching", which is weaker and is superseded by the 36-hitting-set statement.

### 5.4 Symmetric (`D7`-circulant) escape supports

For the translation-invariant ansatz `T(x,y,z)=f(y−x,z−x)` with `f(0,0)=1` and off-diagonal
relative positions `O ⊆ {−1,0,1}^2 \ {(0,0)}` (8 bits, 256 supports; `P3`-allowed all 9 positions),
exactly **9** supports contain no feasible coordinate-weight matching `D`, hence admit no monomial
`⟨4⟩`-degeneration of the w4 type:

- `O = ∅` (only true diagonals; `T = ⟨7⟩`, flattening ranks 7, `Q~=7`);
- four size-7 supports `{O={(1,0)}}, {(0,1)}, {(0,−1)}, {(−1,0)}`;
- four size-14 supports `{(0,1),(1,0)}, {(0,−1),(0,1)}, {(−1,0),(1,0)}, {(−1,0),(0,−1)}`.

All these escape-but-generic? tensors have flattening ranks `[7,7,7]` over `Q` (and over all
tested `F_p`, including `p=3`); for the size-7 supports an exact argument gives `⟨7⟩ <= T`
over every field of characteristic `≠ 2` (solve `(I+S)c = e_k`, `det(I+S)=2`), so plain subrank
`Q(T)=7` (and `Q~>=7`), i.e. **they are not low-subrank candidates**.  For the size-14 supports
we did not compute `Q` exactly; the `[numerical]` hill-climb over `F_2,F_3` found `⟨4⟩`
certificates over `F_2` for three of them and none for the others in limited trials (inconclusive,
not evidence of small subrank).  So the symmetric escape supports are sparse but not obviously
winning; whether some sparse `P3`-fitting tensor has `Q~(T)<4` (or `<θ`) remains open.

### 5.5 Non-monomial / general obstruction status

- Covering number `>=4` (Theorem B) and `minrank/hf` floors are unaffected by monomial
  degenerations and hold for all sound tensors.
- No general (non-monomial) `⟨4⟩ <=_deg T` theorem for all `P3`-fitting `T` is currently known.
  The monomial route stops at sparse escape supports (`<=20` nonzero off-diagonal entries).
- A positive answer to `Q(T)>=4 for all P3-fitting T` would exclude every spectral point (and
  every (M1)–(M3) `H`) from values `<4`, since `Q~ >= Q`; a weaker `Q~(T)>=4` for all `P3`-fitting
  `T` would suffice.  Neither is proved.  Our `F_2` exact search found `⟨4⟩ <= T` for `T_clique`
  and for `T_{P3,ones}` (so plain subrank `>=4` there), but random `P3` tensors over `F_2` were
  not found despite the generic monomial degeneration (degeneration is not restriction).
- All evidence so far is consistent with `Q~>=4` possibly holding for all `P3` tensors, but the
  sparse escape supports (e.g. `T=⟨7⟩` has `Q=7`; size-7 supports have `Q=7`; size-14 unknown)
  remain the only untested place for a counterexample.

---

## 6. Calibration and sanity checks (exact)

- `α(C7)=3` (7 independent triples); support sizes `s=2..5`: `21,49,105,217`.
- `α(C7^{⊠2})=10`: HiGHS MILP optimum 10 with explicit 10-point independent witness
  `{(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)}`; first-hand MILP status
  optimal; matches prior independent audit.
- `C5`: `α=2`, `θ=√5=2.2360679...`; `T_clique` (35 clique triples) has all flattening ranks `5`
  (exact over `Q` and `F_p`); random `C5`-fitting tensors also have min ranks `5`; `ceil(√5)=3`,
  so Theorem A/B do not over-kill.  (`C5` has triangles, so its support has 35 triples, not 15.)
- `K2`: `α=Θ=1`; `T=all-ones` is `K2`-fitting of rank 1 (`ceil(1)=1`), consistent with the
  floor `H(T)>=1`.
- edgeless-2: `α=Θ=2`; only diagonal-supported tensors fit; `⟨2⟩` has rank 2.
- `G27` positive control: `SRG(27,10,1,5)` verified exactly; `M=I−A` is a fitting matrix with
  `rank_Q(M)=rank_{F_1000003}(M)=7 < θ(G27)=9`; matches prior.
- `T_cover = ⟨4⟩` exact (see §3.3).  `T_cover` ranks all 4 over `Q` and every tested `F_p`.
- `T_P3_ones` flattening ranks: `7` over `Q`, but `6` over `F_3` for modes `1|02, 2|01` (a genuine
  characteristic-3 drop; still `>=4`).  This is an independent check of w4's `p3_scan` mod-3 rank
  drop and a reminder that rank floors are field-dependent while `>=4` is not.
- `G27` verify `rank_Q` 7 by exact Fraction Gaussian elimination (not only modular).
- `Λ_S` identity verified exactly for `s=3`, `n=1` (`S` an independent triple in `C7`) and `n=2`
  (`S` a 10-set in `C7^{⊠2}`), for both `K3`-random and `P3`-random tensors over `F_2,F_3,F_5`:
  `Λ_S^{⊗3}(T^{⊗2})` equals the predicted diagonal tensor in all 12 checks; `T^{⊗2}` is
  `P3`/`K3`-fitting for `C7^{⊠2}`.
- Stage-34 proof audit: the induction in Thm 34-T2.2 was checked step by step (base `s=2`;
  universal edge from the singleton partition via Thm 34-T2.1; multilinear contraction outside
  the bad set `B`; reduced sound family `S_red` via `dup_*` and the twin-partition criterion;
  slice-rank telescoping on `B`; block-diagonal `M_1⊕M_2`).  No gap found; it matches the
  independent `Thm 34-T2.3(1)` bipartition argument.  Residual scope caveats stated by the
  source (Class #1 `m_01>=2` partition-rank case; `Q~` not sealed).

---

## 7. Claim ledger (short; full table in `CLAIM_LEDGER.md`)

| # | Claim | Status | Evidence |
|---|---|---|---|
| 1 | Fact A: any (M1)–(M3) `H` has `H(T)>=Θ(C7)` on every sound fitting `T` | proved (self-contained proof) | §1; `outputs/verify_obstruction.json` |
| 2 | Fact B: every cut rank `>=minrank_F(C7)=4`; `>=H_f=7/2`; cut integral/corollary floors | proved (uses prior `H_f=7/2`, `minrank_F(C7)=4`; proof self-contained) | §2; `outputs/verify_obstruction.json` |
| 3 | `T_cover` is GL-equivalent to `⟨4⟩`; every spectral point gives 4, every (M1)–(M3) `H` gives `>=4`; w06 `[3.396,4]` pinned to 4 | proved + exact verification | §3.3; `outputs/verify_obstruction.json` |
| 4 | Stage-34 Thm 34-T2.2/T2.3 seals (`sr,sr~,ρ^θ,F_θ >=3.5`; cut ranks `>=4`) | prior local proof audited; used as input | §3.2, §6 |
| 5 | Mergen inference `F_θ(T)>=3.5` | conditional; no analytic gap under weak-fitting class; superseded by local Stage-34 | §3.2 |
| 6 | Adapted P3 certificate / generic P3 seal; K3 certificate; S30 clique certificate | verified exactly | §5.1; `outputs/verify_adapted_certificates.json`, `outputs/verify_obstruction.json` |
| 7 | No universal true-diagonal monomial certificate (`2401/2401` infeasible) | proved (analytic) + exact counts | §5.2; `outputs/verify_adapted_certificates.json` |
| 8 | w4: 8470 matchings, weight certificate, hyperedges, minimum hitting set 36; supports with `>=21` nonzero off-diag degenerate; escapes have `<=20` | verified independently | §5.3; `outputs/audit_w4_escapes.json` |
| 9 | w4 hitting-set JSON stale (len 56) and universal-witness docstring overclaim | audit finding | §5.3; `outputs/audit_w4_escapes.json` |
| 10 | Symmetric P3 escapes: 9 D7-circulant supports; ranks 7; size-7 have `Q=7` for char≠2 | exact + partial | §5.4; `outputs/audit_w4_escapes.json` |
| 11 | Equivalence `∃φ:φ(T)<θ ⇔ ∃(M1)–(M3)H:H(T)<θ ⇔ Q~(T)<θ` | proved | §4.2 |
| 12 | Necessary conditions `Q(T)=3`, `Q(T^{⊗k})<θ^k`, direct-sum budget `r<=3`, spectrum interval | proved/conditional as stated | §4.2 |
| 13 | No theorem known forces `Q~(T)>=3.5` or `>=θ` for all fitting `T`; `Q~(T)>=θ` all `T` ⇒ equality branch | status statement | §4.2 |
| 14 | Calibration C5/G27/K2/edgeless; α(C7^2)=10; T_P3 mod-3 rank drop | exact/numerical labelled | §6; `outputs/calibration.json` |
