# Supermultiplicativity of the level-2 Lasserre bound rho_2 (lead proof)

**Claim.** For all finite simple graphs `G,H`,

```
rho_2(G ⊠ H)  >=  rho_2(G) · rho_2(H).
```

Here `rho_2` is the level-2 Lasserre / degree-4 SOS bound on `alpha` (the
`las_2` of Laurent): variables `mu(U)` for independent `U ⊆ V(G)`, `|U| ≤ 4`,
`mu(∅)=1`; moment matrix indexed by independent `S ⊆ V(G)`, `|S| ≤ 2`,
`M_{S,T}=mu(S∪T)` with the convention `mu(U)=0` if `U` contains an edge;
`M ≽ 0`; `rho_2(G)=max Σ_v mu({v})`.

**Proof.**

1. *Extension by zero rows.* For a feasible moment vector `mu` on `G`, extend
   `mu` to **all** subsets `U ⊆ V(G)` with `|U| ≤ 4` by setting `mu(U)=0` when
   `U` contains an edge. Let `\tilde M^mu` be indexed by **all** subsets
   `S ⊆ V(G)`, `|S| ≤ 2`, with `\tilde M^mu_{S,T}=mu(S∪T)` (with the extended
   `mu`). Then `\tilde M^mu` is PSD: it is the original PSD moment matrix
   `M^mu` (on independent subsets) plus rows/columns for edge-containing `S`;
   for such `S`, every `S∪T` contains an edge, so the whole row and column are
   zero. The same holds for a feasible `nu` on `H`.

2. *Gram vectors.* Write `\tilde M^mu_{S,T}=⟨g_S,g_T⟩` and
   `\tilde M^nu_{A,B}=⟨h_A,h_B⟩` (PSD Gram factorizations); zero rows give
   `g_S=0` (resp. `h_A=0`) when `S` (resp. `A`) contains an edge. Note
   `g_∅, h_∅` are unit vectors and `⟨g_∅,g_S⟩=mu(S)`.

3. *Product moment vector on the strong product.* For `U ⊆ V(G)×V(H)`,
   `|U| ≤ 4`, write `π_G(U)`, `π_H(U)` for the coordinate projections (sets;
   repeated coordinates collapse because `x_i²=x_i`). Define
   ```
   rho(U) := mu(π_G(U)) · nu(π_H(U)).
   ```
   Then `rho(∅)=1`. If `U` is not independent in `G⊠H`, it contains two
   adjacent cells `(u,v),(u',v')`; strong-product adjacency means
   (`u~u'` or `u=u'`) and (`v~v'` or `v=v'`) and not both equal. If `u~u'`
   then `π_G(U)` contains an edge so `mu(π_G(U))=0`; if `u=u'` then `v~v'`
   and `π_H(U)` contains an edge so `nu(π_H(U))=0`. Hence `rho(U)=0` whenever
   `U` contains an edge.

4. *PSD moment matrix.* Index by independent subsets `S ⊆ V(G)×V(H)`,
   `|S|≤2`, and put
   ```
   z_S := g_{π_G(S)} ⊗ h_{π_H(S)}.
   ```
   Then
   ```
   ⟨z_S,z_T⟩ = mu(π_G(S)∪π_G(T)) · nu(π_H(S)∪π_H(T))
             = mu(π_G(S∪T)) · nu(π_H(S∪T))
             = rho(S∪T) ,
   ```
   because coordinate projection commutes with union. Thus the moment matrix
   of `rho` is the Gram matrix of `{z_S}`, hence PSD. (If `S` or `T` projects
   onto an edge-containing set, the corresponding `g`/`h` vector is zero and
   the identity still holds.)

5. *Objective.* `Σ_{(u,v)} rho({(u,v)}) = Σ_{u,v} mu({u}) nu({v})
   = rho_2(G)·rho_2(H)`. Since `rho` is feasible for `G⊠H`,
   `rho_2(G⊠H) ≥ rho_2(G)rho_2(H)`. ∎

**Status of the check.** Numerically verified by constructing the product
moment matrix from solved optimal `mu,nu` on `(P3,P4),(P4,P4),(C5,P3)`:
objective matches `rho_2(G)rho_2(H)` to `~1e-8` and minimum eigenvalue of the
product moment matrix is `≥ -2.1e-8` (solver accuracy), see
`lead/scripts/product_moments_check.py` and
`lead/outputs/products_supermult.json`. For `G=H=C5`: `rho_2(C5)=2` (Lasserre
level 2 is exact since `2=alpha(C5)`) and
`5=alpha(C5²) ≤ rho_2(C5²) ≤ theta(C5²)=5`, so `rho_2(C5²)=5 > 4`:
supermultiplicativity is **strict** and exact.

**Consequences.**

- `a_n(G)=rho_2(G^{⊠n})^{1/n}` is nondecreasing (supermultiplicative Fekete),
  so `F_2(G)=lim_n a_n = sup_n a_n ≥ Theta(G)` exists **without** H3.
- `F_2` is supermultiplicative, not submultiplicative; it is not a spectral point
  in Zuiddam's `Delta(G)` (which requires `f(G⊠H)=f(G)f(H)` and `f(G)≥α` is
  compatible with both directions, but spectral multiplicativity is exact;
  more importantly an upper bound needs a *finite-level* handle, which
  supermultiplicativity does not give).
- H3 (submultiplicativity up to a constant `C`) is the opposite inequality:
  together with the claim it is equivalent to boundedness of
  `R(G,H)=rho_2(G⊠H)/(rho_2(G)rho_2(H))`, with `C≥sup R`; C5² forces
  `C≥5/4=1.25`.
- For any relaxation `rho` with `rho(C7^n)≤theta^n` one can still define
  `F_rho(C7)=liminf rho(C7^n)^{1/n}` as a valid upper bound on `Theta(C7)`
  (`Θ = lim alpha^{1/n} ≤ liminf rho^{1/n}`), independently of H2/H3; strict
  improvement needs an exponential absolute deficit `rho(C7^n)≤(cθ)^n`
  infinitely often (`w4` relative-gap criterion).
