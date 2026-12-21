# p5_w19 — Bucket 26: Schur-Product Preserves Orthonormal Representations

Standalone pure Lean 4.32.2 formalization (`Init` only, zero external imports, zero `sorry`) plus numerical cross-check verifying Bucket 26 (`MASTER_OBSTRUCTION_MAP_2026-12-20.md`, line 45).

## Files

- `Bucket26SchurRep.lean` (identical copy staged at `../staging/Bucket26SchurRep.lean`)
- `compile_axiom.log` — exact `/opt/homebrew/bin/lean` stdout/stderr (exit code 0, zero warnings, 27 `#print axioms` checks)
- `script.py` — verifies SHA256 match, clean Lean compile, forbidden-token scan, and exact numerical checks on `C_5`, `C_7`, `C_7^{⊠2}`, `P_3`, `C_4`
- `output.json` — captured output from `script.py`
- `submission.json` — tournament submission manifest

## What Is Proved (Lean 4.32.2, zero `sorry`)

Over any linearly ordered commutative domain `OrdCommRing R` (instantiated concretely for both `Int` and `Rat`, and applicable to `Real`):

1. **Gram–PSD Factorization (`gram_isPSD`)**: `xᵀ G x = ‖∑_i x_i u_i‖² ≥ 0`.
2. **Algebraic Cauchy–Schwarz (`cauchy_schwarz`)**: `⟨u, v⟩² ≤ ⟨u, u⟩⟨v, v⟩` (division-free, zero `sqrt`).
3. **Kronecker Embedding & Inner Product (`dot_kronVec`, `dot_kronSq`)**: using the explicit flattening `idx ↦ (idx / s, idx % s)` from `Fin (r * s)` to `Fin r × Fin s`, `⟨u ⊗ u, v ⊗ v⟩ = ⟨u, v⟩²`.
4. **Schur Product & Square Theorems (`schurProd_gram_isPSD`, `schurSq_orthonormalRep`, `schurSq_preserves_orthonormalGram`, `schurSq_quadForm_eq_norm_sq`)**: the entrywise/Schur square `(G_{ij})²` of an orthonormal-representation Gram matrix preserves symmetry, diagonal `1`, zero on non-edges, and PSD-ness, explicitly certified by `q_v = u_v ⊗ u_v ∈ R^{r²}`.
5. **Generalizations (`schurPow_isOrthonormalGram`, `strongProd_orthonormalRep`, `schurSq_strongProd_comm`)**: arbitrary Schur powers `G^{∘ (k+1)}` and strong-product commutation `(G₁ ⊗ G₂)^{∘ 2} = G₁^{∘ 2} ⊗ G₂^{∘ 2}`.
6. **Degree-4 Frame Superoperator (`frameOp2_preserves_symm`, `frameOp_trace_unit`, `frameOp_bound_iff_gram_bound`, `frameOp_kronSq_bound_iff_schurSq_bound`, `frameOp_indep_bessel`, `frameOp_indep_idempotent`)**:
   - `ℱ_w(M) = ∑_v w_v ⟨u_v u_vᵀ, M⟩_F (u_v u_vᵀ)` preserves `Sym²(R^r)`, is self-adjoint, PSD, and has trace `∑_v w_v` for unit `q_v`.
   - For every independent set `S`, `ℱ_S` is an idempotent orthogonal projection with `ℱ_S ≼ I`.
   - Pure-algebra operator-norm duality: `ℱ_all ≼ L · I ↔ G^{∘ 2} ≼ L · I` for all `L ≥ 0` (zero spectral theorem).
7. **Lovász `ϑ` Lower-Bound Obstruction (`degree4_frame_gives_thetaUpper`, `schurSq_handle_gives_thetaUpper`, `schurSq_handle_strictly_weaker`, `frameOp_uniform_bound_ge_theta`, `schurSq_uniform_edge_weakening`)**: any valid unit handle `c` for `q_v = u_v ⊗ u_v` yields a valid orthonormal-rep upper bound `t₄ ≥ ϑ(G)`; handle squaring `c = h ⊗ h` strictly weakens every vertex with `0 < ⟨u_v, h⟩² < 1`, and for `0 < e < 1`, `1 + 2e² < 1 + 2e`.
8. **Exact `C_7` Cubic Transfer (`c7_lovasz_edge_sq_poly`)**: in any `OrdCommRing`, `e³ - 2e² - e + 1 = 0 ⇒ t = e²` satisfies `t³ - 6t² + 5t - 1 = 0`.
9. **Concrete Exact `Rat` & `Int` Witnesses (`p3Rep_schurSq_isOrthonormalGram`, `p3Rep_edge_weakening`, `c4Rep_schurSq_isOrthonormalGram`, `c4Rep_schurSq_entries`, `k3IntRep_schurSq_isOrthonormalGram`)**: exact rational `(3,4,5)`-triple witnesses on `P_3` (`3/5 → 9/25 < 3/5`) and `C_4` (`0, 0` on non-edges; `9/25, 16/25` on edges), plus `Int` witness on `K_3`.

All 27 audited theorems depend only on Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`); `frameOp2_preserves_symm` uses zero axioms.

## What Is Only Numerical (`script.py` / `output.json`)

- `C_7`: `e_Lov = 1/(2 cos(π/7)) = 0.5549581320873712`, `e_Lov² = 0.30797852836990414`, `ϑ(C_7) = 3.317667207394095`, `λ_max(ℱ_all) = 1.6159570567398076`, `λ_max(G^{∘ 2}) = 1.6159570567398078` (`|diff| = 2.22e-16`), `7/λ_max(G^{∘ 2}) = 4.331798280656353`, uniform `λ_max(ℱ_x) = 0.7658868193861056`, squared-handle value `11.006915699018144 = ϑ(C_7)²`.
- `C_5`: `e_Lov = 0.6180339887498948`, `e_Lov² = 0.3819660112501051`, `ϑ(C_5) = 2.2360679774997907`, `λ_max(ℱ_all) = 1.7639320225002089`, `λ_max(G^{∘ 2}) = 1.7639320225002098`, `5/λ_max(G^{∘ 2}) = 2.834576353408996`, uniform `λ_max(ℱ_x) = 0.7888543819998319`, squared-handle value `5.000000000000018 = ϑ(C_5)²`.
- Note: Bucket 26's printed `4.3318`, `2.8346`, and `0.7659` match these exact rounded values.

## What Was Killed (Bucket 26 Confirmation)

The degree-4 frame superoperator `ℱ_S = ∑_{v ∈ S} q_v q_vᵀ` built from `q_v = u_v ⊗ u_v` is confirmed dead as a way to beat `ϑ(C_7)`: `G^{∘ 2}` is itself a valid orthonormal representation of `G` (and strictly weakened vs. `G`), so any Lovász bound extracted from `(q_v, c)` is bounded below by `ϑ(G)`. This module is a pure Lean 4 obstruction proof, not a new capacity candidate (`is_candidate: false`).
