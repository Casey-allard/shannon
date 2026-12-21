# Exact ensemble constraints for an m-message EA zero-error code on C7⊠² — first principles

Author: `lq-pod4-lower` (lead), tree `tree-cf3b9aaf4be9b9c1`, task `task-26`.

## 1. The confusability graph

`G = C7 ⊠ C7` has vertex set `V = Z_7 × Z_7`, `|V| = 49`.  Two vertices `u=(a,b)`,
`v=(c,d)` are **confusable** iff `u = v` or they are adjacent, i.e.
`min(|a-c| mod 7, |c-a| mod 7) <= 1` and likewise in the second coordinate.
This is the king graph on the 7×7 torus: each closed neighbourhood has size 9, so
the 0/1 confusability mask `M` (49×49) has `49·9 = 441` ones and `196` unordered
edges.  `common/c7sq.py` fixes this convention and asserts all counts.

## 2. Unrestricted finite-dimensional variational form

A protocol is: a shared pure state `|ψ>_{AB}` on `C^D ⊗ C^D`, and for each
message `i in [m]` a POVM `{F_i^u}_{u in V}` on Alice's side.  We may compress
to the support of the reduced state (Schmidt rank `r <= D`), so
`|ψ> = Σ_{k=1}^r √λ_k |k>_A |k>_B`, `ρ = diag(λ_1,...,λ_r) ≻ 0`,
`Σ_k λ_k = 1`.  Using the square-root instrument `u -> √(F_i^u)` (a valid
instrument for the POVM `{F_i^u}`) the unnormalised Bob residual state is

```
β_i^u = Tr_A[(√F_i^u ⊗ I)|ψ><ψ|(√F_i^u ⊗ I)]
      = ρ^{1/2} (F_i^u)^T ρ^{1/2}                    (1)
```

This is linear in the POVM effect `F_i^u >= 0`.  The zero-error decoding
condition for confusable `(u,v)` across different messages is orthogonal
supports: `β_i^u β_j^v = 0`.  Also `Σ_u β_i^u = ρ` since `Σ_u F_i^u = I`.

**Equivalent `β` ensemble (the CLMW / Li–Zuiddam form actually searched):**

> Find finite `r >= 1`, PSD `ρ` (r×r, Tr ρ = 1), PSD `β_i^u` (i ∈ [m], u ∈ V)
> such that
> ```
> (S)  Σ_{u∈V} β_i^u = ρ                 for every i
> (Z)  β_i^u β_j^v = 0                     for every i ≠ j and u ≃ v
> ```
> (`u ≃ v` = `u=v` or `{u,v} ∈ E(G)`).

**Equivalence with the `A`-form.**  Put `A_i^u := ρ^{-1/2} β_i^u ρ^{-1/2}`.
Then `A_i^u >= 0`, `Σ_u A_i^u = I_r`, and `β_i^u β_j^v = 0` is equivalent to
`A_i^u ρ A_j^v = 0`.  Conversely if `A_i^u >= 0`, `Σ_u A_i^u = I_r`,
`A_i^u ρ A_j^v = 0`, then `β_i^u := ρ^{1/2} A_i^u ρ^{1/2}` is PSD (Hermitian:
`(A_i^u)^T` is PSD and `(ρ^{1/2} (A_i^u)^T ρ^{1/2})^T = ρ^{1/2} A_i^u ρ^{1/2}`?
both are Hermitian; `β` vs `A` is a transpose convention) and satisfies (S) and
(Z).  So both forms have exactly the same feasibility set.

**Consequences.**

- `0 <= β_i^u <= ρ` in Loewner order (since `Σ_v β_i^v = ρ`).
- `range(β_i^u) ⊆ range(ρ)`.
- For `i ≠ j` and `u ≃ v`, `range(β_i^u) ⟂ range(β_j^v)`.
- In particular at every vertex `u`, the subspaces `{range(β_i^u)}_{i=1..m}`
  are pairwise orthogonal inside `supp(ρ) ≅ C^r`, so
  `Σ_i rank(β_i^u) <= r` and at most `r` messages have a nonzero effect at `u`.

## 3. Square-root / rank-one decomposition (what is and is not WLOG)

Decompose every PSD `β_i^u = Σ_{k=1}^{d_i^u} w_{i,u,k} w_{i,u,k}^*` with
`w_{i,u,k} ∈ C^r` (`d_i^u = rank β_i^u`).  Then (S),(Z) become

```
Σ_{u,k} w_{i,u,k} w_{i,u,k}^* = ρ   for all i,
w_{i,u,k}^* w_{j,v,l} = 0           for i≠j, u≃v, all k,l.
```

Reason for (Z): `β_i^u β_j^v = 0` with both PSD is equivalent to
`range(β_j^v) ⊆ range(β_i^u)^⊥`, i.e. `span{w_i} ⟂ span{w_j}`.

**Important correction to the 2026-12-20 baseline wording.**  Decomposing into
rank-one summands gives *multiple* vectors per site in general (up to `r` per
`(i,u)`).  The baseline search `W_i = Q_i diag(lam)` (49×r, `Q_i^*Q_i=I_r`)
is the **one-vector-per-site** ansatz `d_i^u ∈ {0,1}`; it is a strict
restriction of the general ensemble.  Rank-one `β_i^u` is *not* WLOG for
arbitrary PSD `β_i^u`; what is WLOG is replacing every site by a PSD matrix /
an orthogonal family of vectors (its spectral decomposition).  Several workers
(W02, W05, W11) therefore search general PSD `β_i^u` directly.

The one-vector-per-site frame ansatz still has a clean form:
`W_i ∈ C^{49×r}` rows `(w_i^u)^*`, `ρ = W_i^* W_i` for all i, and
`M ∘ (W_i W_j^*) = 0` for `i≠j` (because `(W_i W_j^*)_{uv} = w_i^{u*} w_j^v`).
Writing `W_i = Q_i diag(lam)` with `Q_i^*Q_i=I_r`, `Σ_k lam_k^2 = 1` gives
`ρ = diag(lam^2)` and the baseline objective

```
Fo = 2 Σ_{i<j} ||M ∘ (W_i W_j^*)||_F^2
```

with `Fo = 0` equivalent to feasibility inside the ansatz.

## 4. Structural remarks (lead)

**R1 (class commuting strategies, exact).**  If all `β_i^u` are simultaneously
diagonal in one orthonormal basis of `C^r`, then for every basis coordinate `a`
with `ρ_aa > 0`, each message picks a vertex `u_i(a)` with `(β_i^{u_i(a)})_{aa}>0`.
Since `u_i(a)` and `u_j(a)` cannot be confusable for `i≠j` (their diagonal
entries would multiply to a positive diagonal entry of `β_i^{u_i} β_j^{u_j}=0`),
`{u_i(a)}_{i=1..m}` is an independent set of `C7⊠²`.  Hence
`m <= α(C7⊠²) = 10` for any dimension `r` (baseline observation, reproved here).

**R2 (`r=11`, one vector per site, full support rigidity).**  Suppose
`m=r=11`, `ρ = I/11` (or any positive diagonal in the common frame), all
`w_i^u ≠ 0` at every vertex, and all vectors are rank-one-per-site.  At a
vertex `u`, `{v_i^u}` (unit vectors `v_i^u = w_i^u/||w_i^u||`) are 11 mutually
orthogonal vectors in `C^11`, hence an orthonormal basis.  At a confusable
vertex `v`, `v_i^u ⟂ v_j^v` for all `i≠j`.  Therefore `v_j^v` lies in the
orthogonal complement of `span{v_i^u : i≠j}`, which is the 1-dimensional span
of `v_j^u` (because `{v_i^u}_{i≠j}` spans a 10-dim subspace of `C^11`).
So `v_j^v = e^{iθ_j} v_j^u`: the two bases are equal up to phases.  Since
`C7⊠²` is connected, all 49 vertices share the same basis `{v_i}` up to
phases.  Then `β_i^u = c_i^u |v_i><v_i|` for real `c_i^u ≥ 0` and
`Σ_u β_i^u = (Σ_u c_i^u)|v_i><v_i| = ρ`.  If `ρ = I/11` this requires
`|v_i><v_i|` proportional to `I`, impossible for `m=11>1`; more generally
`Σ_u c_i^u |v_i><v_i|` has rank 1 and would have to equal the same `ρ` for
all 11 orthogonal `|v_i>`, also impossible.  Hence **no full-support
rank-one-per-site m=11 solution exists at r=11**; any `r=11` witness must have
some site with a zero vector for some message (sparse support), or use
higher-rank `β_i^u`.

**R3 (`r>11`, two bases).**  For `r>11` the orthogonal-complement argument
leaves a `(r-10)`-dimensional freedom for each vector at a neighbour, so no
immediate contradiction; this is where W06/W07 search.

## 5. What counts as a witness

A float candidate is a witness only if `common.verify_ensemble` (and the
independent verifier W04 builds) gives all residuals `< 1e-12`, and then only a
numerical candidate; an exact algebraic/rational lift is required for an exact
claim.  We always report the metric
`max(sum residual, max_{i≠j,u≃v} ||β_i^u β_j^v||_F, Hermiticity, negative min eigenvalues)`.
No float-only claim is ever recorded as exact.
