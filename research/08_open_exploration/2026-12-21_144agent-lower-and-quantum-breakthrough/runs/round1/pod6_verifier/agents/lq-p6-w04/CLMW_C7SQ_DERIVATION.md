# The exact CLMW condition for `C7 ⊠ C7` and the w04 witness formats

Author: `lq-pod6/lq-p6-w04` (Pod 6, Round 1). Scope: standalone derivation and
schema/verifier documentation; no search for an `m=11` witness is claimed here.

This note derives the exact Cubitt–Leung–Matthews–Winter (CLMW) zero-error
condition specialized to `G = C7 ⊠ C7`, lists every equivalent form accepted
by `verify_povm_code.py`, and records the exact counts checked for `m=11`.
It follows the operator formulation already used in the prior campaign note
`research/08_open_exploration/2026-12-20_alpha-star-c7-sq/notes/povm_search.md`
and `checks/povm_search.py` (CLMW 2010; Li–Zuiddam, arXiv:1810.00744).

---

## 1. The graph `G = C7 ⊠ C7` and its confusability relation

Vertices are pairs `u = (a,b) ∈ Z7 × Z7`, indexed `u = 7a + b` (lexicographic;
index `0..48`). Define the cyclic distance

```
δ7(x,y) = min( (x-y) mod 7, (y-x) mod 7 ) ∈ {0,1,2,3}.
```

Two vertices `u=(a,b)` and `v=(c,d)` are **confusable** iff they are equal or
adjacent in the strong product `C7 ⊠ C7`:

```
u ~_conf v   ⇔   δ7(a,c) ≤ 1  and  δ7(b,d) ≤ 1.        (C7⊠²)
```

Equivalently `G = Cay(Z7², S)` with connection set
`S = {-1,0,1}² \ {(0,0)}` (mod 7), and confusability includes `0 ∈ S`:

```
u confusable v  ⇔  v - u ∈ {-1,0,1}²  (mod 7).
```

Counts (`verify_povm_code.py` constructs this mask itself; never trusts the
manifest):

| quantity | value |
|---|---:|
| vertices | 49 |
| closed confusable neighbourhood per vertex | 9 = 3×3 |
| ordered confusable pairs (reflexive, includes `u=v`) | 49·9 = **441** |
| undirected edges | (441 − 49)/2 = **196** |
| degree | 8 |
| 2×2 clique windows (each a K4) | 49 (each vertex in 4) |
| `α(C7⊠²)` | 10 (prior campaign exact MILP + explicit independent set) |
| `θ(C7⊠²) = θ(C7)²` | 11.006915699… (closed form; `floor = 11`) |

The pinned canonical mask hashes (see `verify_povm_code.py` for the exact
serialization) are

```
C7          : eb8b46370425bac884a9502ba7e566fcd9114b9ccafd0de1fc79b53c107a8e29
C7 ⊠ C7     : 72bdd7208210ff7132bd4b98ebfa19e5c9790257712d4365710b3814bf58d56b
```

The second graph is also exposed as `"C7"` (7 vertices, ordered confusable
pairs 21, edges 7, closed neighbourhood 3) in the manifest schema for toy
fixtures only.

---

## 2. Definition of `α*(G)` in the β-operator form (CLMW)

Let `G` be a finite graph with confusability relation `~_conf` (equality plus
adjacency). The entanglement-assisted zero-error capacity / independence
number is characterized as follows (this is the formulation of CLMW 2010 and
Li–Zuiddam 2018 used in the prior campaign).

> **Definition (β-operator form).** `α*(G) ≥ m` iff there exist `d ≥ 1`, a PSD
> operator `ρ ∈ M_d(C)` (with `Tr ρ = 1` after normalization) and PSD operators
> `β_i^u ∈ M_d(C)` for `i ∈ [m]`, `u ∈ V(G)`, such that
>
> ```
> (C1)  ∑_{u ∈ V(G)} β_i^u = ρ                for every i ∈ [m],
> (C2)  β_i^u β_j^v = 0                       for all i ≠ j and all
>                                             u, v with u ~_conf v.
> ```

Normalization: if `Tr ρ > 0`, replace `(ρ, β_i^u)` by
`(ρ/Trρ, β_i^u/Trρ)`; `Trρ = 0` gives the trivial zero solution. We always
require `Tr ρ = 1`. Note `β_i^u` are **sub-normalized Bob-side operators**, not
Alice's POVM effects; see §4 for the POVM/state form.

**Trace form is equivalent to the product form.** For PSD matrices `X,Y`,

```
Tr(XY) = Tr(X^{1/2} Y X^{1/2}) = || X^{1/2} Y^{1/2} ||_F² ≥ 0,
```

so `Tr(XY) = 0 ⇔ X^{1/2} Y X^{1/2} = 0 ⇔ X^{1/2} Y^{1/2} = 0 ⇔ XY = 0`.
Thus in (C2) one may equivalently require `Tr(β_i^u β_j^v) = 0`. This is the
Gram residual gated by the verifier.

---

## 3. Equivalent shared-state / POVM form, with the rank-deficient support subtlety

Let `|ψ> ∈ C^d ⊗ C^d` be a pure shared state with Schmidt rank `r ≤ d`:

```
|ψ> = ∑_{k=1}^r √λ_k |k>_A |k>_B,      λ_k > 0,  ∑_{k=1}^r λ_k = 1,
ρ = diag(λ_1,…,λ_r)                      (Schmidt basis on the support).
```

For each message `i ∈ [m]` let `{A_i^u}_u` be a POVM on Alice's support
`C^r` (`A_i^u ⪰ 0`, `∑_u A_i^u = I_r`). Bob's unnormalized residual operators
are

```
β_i^u := Tr_A[ (A_i^u ⊗ I) |ψ><ψ| ].
```

A direct computation in the Schmidt basis gives

```
(β_i^u)_{ab} = √(λ_a λ_b) (A_i^u)_{ba}
             = ( ρ^{1/2} (A_i^u)^T ρ^{1/2} )_{ab}.
```

Hence `β_i^u ⪰ 0`, `∑_u β_i^u = ρ^{1/2} (∑_u A_i^u)^T ρ^{1/2} = ρ`, and
because `ρ ≻ 0` on the support,

```
β_i^u β_j^v = 0
  ⇔ ρ^{1/2} (A_i^u)^T ρ (A_j^v)^T ρ^{1/2} = 0
  ⇔ (A_i^u)^T ρ (A_j^v)^T = 0
  ⇔ A_j^v ρ A_i^u = 0
  ⇔ A_i^u ρ A_j^v = 0        for all ordered i ≠ j, confusable (u,v).   (Z')
```

Conversely, any β solution with `ρ ≻ 0` on `C^r` defines
`A_i^u := ρ^{-1/2} β_i^u ρ^{-1/2}`, which is a PSD POVM on the support with
`∑_u A_i^u = I_r` and satisfies (Z'); purifying `ρ` (HJW/Stinespring) gives a
pure state and the same `β_i^u`. Extending by zero on the kernel embeds the
POVM in any larger `C^D`, `D ≥ r`.

### 3.1 Rank-deficient ambient dimension (`D > r`)

This subtlety matters for verifiers. Suppose `A_i^u` live on `C^D` and `ρ` has
rank `r < D` with support projector `P`. Only the compressions `P A_i^u P`
enter `β_i^u`:

```
β_i^u = ρ^{1/2} (A_i^u)^T ρ^{1/2} = ρ^{1/2} (P A_i^u P)^T ρ^{1/2}.
```

The exact zero-error condition is therefore

```
P A_i^u P · ρ · P A_j^v P = 0     (equivalently β_i^u β_j^v = 0),     (Z'_supp)
```

or, for Hermitian `A_i^u, ρ`, equivalently the scalar Gram condition
`Tr(ρ A_i^u ρ A_j^v) = Tr(β_i^u β_j^v) = 0`. The stronger-looking ambient
statement `A_i^u ρ A_j^v = 0` is **not** implied by `β_i^u β_j^v = 0` when
`ρ` is rank deficient and `A_i^u` has components outside `supp ρ`. Explicit
counterexample:

```
ρ = diag(1,1,0),  A_i = |v><v|, v = e_1 + ε e_3,
                  A_j = |w><w|, w = e_2 + ε e_3.
```

Then `β_i = |e_1><e_1|`, `β_j = |e_2><e_2|`, so `β_i β_j = 0` and
`Tr(ρ A_i ρ A_j) = 0`, while `A_i ρ A_j = ε² |v><w| ≠ 0`. The verifier
`verify_povm_code.py` therefore works with `P` and the compressions
`C_i^u = P A_i^u P`, and gates on `C_i^u ρ C_j^v = 0` plus the Gram trace
`Tr(ρ C_i^u ρ C_j^v)`. When `ρ` is full rank (`D = r`), `P = I` and
`C_i^u = A_i^u`, recovering (Z'). For the exact-rational POVM path with
rank-deficient rational `ρ`, `P = B(B^T B)^{-1}B^T` is computed exactly over
`Fraction` from an independent-column basis `B` of `range(ρ)`.

### 3.2 Rank-one WLOG and frame form

Decompose each PSD `β_i^u` into rank-one PSD summands
`β_i^u = ∑_α w_{i,u,α} w_{i,u,α}^*`. If `β_i^u β_j^v = 0`, then for all
`α, γ`, `w_{i,u,α}^* w_{j,v,γ} = 0` (apply `β_i^u β_j^v` to `w_{j,v,γ}` and
take the inner product with `w_{i,u,α}`); conversely these scalar
orthogonalities imply the product condition for the sums. The frame sum
`∑_u β_i^u = ρ` is unchanged. Hence **without loss of generality every
`β_i^u` is zero or rank one**:

```
β_i^u = w_i^u (w_i^u)^*,       w_i^u ∈ C^r,
∑_{u ∈ V} w_i^u (w_i^u)^* = ρ         for every i,
(w_i^u)^* w_j^v = 0                   for all i ≠ j, u ~_conf v.       (F)
```

Stacking rows `(w_i^u)^*` into `W_i ∈ C^{V × r}` gives the frame form

```
W_i^* W_i = ρ  (all i),        M ⊙ (W_i W_j^*) = 0  (i ≠ j),
```

where `M_{uv} = 1` iff `u ~_conf v` is the 49×49 confusability mask and `⊙`
is entrywise (Hadamard) product. `(W_i W_j^*)_{uv} = (w_i^u)^* w_j^v`.

For rank-one β's the corresponding POVM effects are rank one:
`A_i^u = |v_i^u><v_i^u|` with `v_i^u = ρ^{-1/2} w_i^u`,
`∑_u |v_i^u><v_i^u| = I_r`, and `(v_i^u)^* ρ v_j^v = 0` on confusable pairs
`i ≠ j`.

If `rank ρ = r`, at least `r` of the vectors `w_i^u` must be nonzero for each
message `i` (a sum of `k` rank-one matrices has rank at most `k`). This is the
`rank_attainment` check.

---

## 4. The condition specialized to `G = C7 ⊠ C7`

Let `M` be the 49×49 0/1 matrix `M_{(a,b),(c,d)} = 1 ⇔ δ7(a,c) ≤ 1 and
δ7(b,d) ≤ 1` (441 ones, 9 per row). The exact condition is any of the
following equivalent statements.

### (β) PSD operator form

There exist `d ≥ 1`, PSD `ρ ∈ M_d(C)` with `Tr ρ = 1`, and PSD
`β_i^{(a,b)} ∈ M_d(C)` (`i ∈ [m]`, `(a,b) ∈ Z7²`) such that

```
∑_{(a,b) ∈ Z7²} β_i^{(a,b)} = ρ                  for all i ∈ [m],
β_i^{(a,b)} β_j^{(c,d)} = 0                      for all i ≠ j and all
   (c-a, d-b) ∈ {-1,0,1}² mod 7.              (C7⊠²-G)
```

There are no conditions between two `β`'s of the same message (a POVM may
have overlapping effects on different vertices).

### (F) Rank-one frame form

With `r = rank ρ` and `w_i^{(a,b)} ∈ C^r`:

```
∑_{(a,b)} w_i^{(a,b)} (w_i^{(a,b)})^* = ρ          for all i ∈ [m],
(w_i^{(a,b)})^* w_j^{(c,d)} = 0   whenever i ≠ j and
   (c-a, d-b) ∈ {-1,0,1}² mod 7.
```

Equivalently `W_i ∈ C^{49×r}`, `W_i^* W_i = ρ`, `M ⊙ (W_i W_j^*) = 0`.

### (P) State + POVM form

With `ρ` on `C^D` (`Tr ρ = 1`, `P` = projector onto `supp ρ`, `D = r` and
`ρ ≻ 0` in the canonical support form), PSD effects `A_i^{(a,b)}` on `C^D` with
`∑_{(a,b)} A_i^{(a,b)} = I_D`, and

```
P A_i^{(a,b)} P · ρ · P A_j^{(c,d)} P = 0         for all i ≠ j and
   (c-a, d-b) ∈ {-1,0,1}² mod 7.               (C7⊠²-P)
```

`β_i^u := ρ^{1/2}(A_i^u)^Tρ^{1/2}` converts (P) into (β); the scalar Gram
entry used by the verifier is
`Tr(β_i^u β_j^v) = Tr(ρ C_i^u ρ C_j^v)` with `C_i^u = P A_i^u P`.

### Counts for `m = 11`

* `m(m-1)/2 = 55` unordered distinct message pairs.
* For each such pair, all **441** ordered confusable vertex pairs `(u,v)`
  must be checked (the mask is symmetric and includes `u = v`). This is
  `55 · 441 = 24,255` independent operator/scalar zero conditions per
  representation; the reversed message ordering is the adjoint condition
  `(β_i^u β_j^v)^* = β_j^v β_i^u = 0` and is automatically verified by the
  same check.
* In the frame form this is `24,255` scalar Gram entries
  `(w_i^u)^* w_j^v` out of the `(11·49)² = 539² = 290,521` entries of the full
  Gram matrix of all `m·49 = 539` frame vectors.
* Each message has `49` confusable-outcome slots; `11·49 = 539` vectors /
  operators per message family.

---

## 5. What `verify_povm_code.py` checks

The verifier implements the three representations above against the same
canonically constructed mask `M` (or `C7` for toy fixtures).

| representation | arrays (float) | arrays (exact) | zero-error residual |
|---|---|---|---|
| `frame_rank1` | `vectors` (m,49,r) or sparse rows | `vectors_num/den` | `max_{i<j, (u,v)∈M} |(w_i^u)^* w_j^v|` (and Frobenius, Fo) |
| `psd_operators` | `operators` (m,49,D,D) | `operators_num/den` | `max |Tr(β_i^u β_j^v)|`, product `β_i^u β_j^v = 0` |
| `povm_effects` | `rho` (D,D), `effects` (m,49,D,D) | `rho_num/den`, `effects_num/den` | `max |Tr(ρ C_i^u ρ C_j^v)|`, `C_i^u ρ C_j^v = 0`, `C_i^u = P A_i^u P` |

Checks performed (names used in the JSON report):

* `manifest_structure`, `graph_spec`, `tolerances` — schema, canonical graph
  invariants (V, mask hash), tolerance hard cap.
* `arrays_files`, `arrays_load`, `arrays_shape`, `arrays_dtype`,
  `arrays_sha256` — per-file sha256, per-array sha256, declared shape/dtype.
* `structure` — representation-specific shapes, dtypes, sparse index ranges
  and duplicate-site rejection, `local_dimension` consistency.
* `hermitian`, `psd` — Hermiticity and PSD (eigenvalue) of `ρ`, effects,
  operators and frame sums.
* `completeness` — equal frame sums / operator sums `= ρ` per message
  (`frame_rank1`, `psd_operators`); `∑_u A_i^u = I_D` (`povm_effects`).
* `trace_normalization` — `|Tr ρ − 1|`.
* `rank_declared` — computed rank of `ρ` equals declared `rank`; declared
  `rank ≤ local_dimension`.
* `rank_one_consistency` — `effects_rank = "one"` enforces rank ≤ 1 for each
  nonzero effect/operator/compressed effect; `"general"` reports ranks and
  enforces `rank(β_i^u) ≤ rank(ρ)` for operators/compressed effects.
* `rank_attainment` — when rank-one is claimed, each message has at least
  `rank` nonzero sites.
* `gram_orthogonality` — the masked zero conditions above.

**Arithmetic.**

* `float64` / `complex128`: residuals are computed in double precision.
  The effective tolerance for every tolerance key is
  `min(manifest.tolerances[key], 1e-12)`; a manifest cannot loosen the
  verifier. `gram_orthogonality` requires the max-entry residual to be
  **strictly `< 1e-12`**; PSD requires `min_eig ≥ −1e-12`; Hermiticity,
  completeness and trace require residual `≤ 1e-12`. Rank uses a fixed
  relative cutoff `1e-9` of the largest eigenvalue/singular value. A float PASS
  is a numerical verification at these stated tolerances.
* `exact_rational`: all numerical witness arrays are stored as int64
  numerator/denominator pairs `*_num`, `*_den` (denominators positive).
  Symmetry/Hermiticity, PSD (exact symmetric congruence elimination), rank
  (Gaussian elimination over Q), completeness/trace, support projector via
  rational column basis, rank-one checks and Gram zero conditions are all
  decided with `fractions.Fraction`. Exact PASS means every required zero is
  exactly zero; no floating tolerance enters. In particular a nonzero rational
  Gram entry is rejected regardless of how small it is. (Exact mode is
  restricted to real rational arrays; complex witnesses use `complex128`.)

**Hashes.** Every `.npz`/`.npy` file is pinned by `sha256` of its raw bytes;
every array additionally by `sha256` of its C-contiguous raw bytes plus
declared `shape` and `dtype`. The verifier rejects mismatches before content
checks.

**What a PASS means for `α*`.** An exact PASS of an `m`-message manifest is an
explicit finite-dimensional rational CLMW witness satisfying §4(β), hence
`α*(C7⊠²) ≥ m`. For an `m=11` exact PASS one gets `α*(C7⊠²) = 11` together
with Beigi's upper bound `α*(G) ≤ floor(θ(G)) = 11`. A float PASS is numerical
evidence only up to the stated tolerance. A `povm_control` manifest with
`m ≤ 10` is a consistency baseline, not a new bound. No `m=11` witness is
constructed or claimed by this worker.

---

## 6. Relation to the prior campaign and non-claims

The prior `2026-12-20_alpha-star-c7-sq` campaign used the same β formulation:
frame-exact rank-one search with `W_i^*W_i = ρ`, `Fo = 2∑_{i<j}
||M⊙W_iW_j^*||_F²`, and showed that no `m=11` witness was found by local search
in ranks 3–6 (smallest `Fo = 0.312592`, negative numerical evidence only). Its
§1.2 rank-one reduction is the one re-derived in §3.2 above. The present
worker's job is verification infrastructure: an independent exact/float
checker, a manifest schema for future Pod-4 witnesses, passing toy/m10
fixtures and intentional bad fixtures. It neither proves `α* = 10` nor
constructs an `m=11` code; the decision remains with the Pod-4 artifacts the
shared verifier will audit.
