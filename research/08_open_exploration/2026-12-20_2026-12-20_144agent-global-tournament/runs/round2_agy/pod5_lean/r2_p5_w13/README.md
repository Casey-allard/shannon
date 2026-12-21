# `r2_p5_w13` — Bucket 29: Unital State Compression, Schur-Product Positivity, and `γ₂`-Gap Collapse (`Bucket29Gamma2.lean`)

**Pod:** `pod5_lean`  
**Status:** `proved (Lean)` (`is_candidate: false`, `gate_passed: false` — formal obstruction theorem, not a `Θ(C₇) < ϑ(C₇)` candidate)  
**Closest Buckets:** `[29, 3]`

## Files
- [Bucket29Gamma2.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/Bucket29Gamma2.lean) — standalone pure Lean 4.32.2 (`Init` only), `2,756` lines, `138,751` bytes.
- [axiom_audit.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w13/axiom_audit.log) — Lean version, forbidden-token scan, standalone compile receipt (`EXIT_CODE=0`), and `#print axioms` output for all `49` audited theorems.
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w13/submission.json) — tournament metadata.

## Verification Receipt
- **Compiler:** `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)`
- **Command:** `/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/Bucket29Gamma2.lean`
- **Result:** exit `0`, zero errors, zero warnings.
- **Forbidden tokens:** `0` code occurrences of `sorry`, `admit`, `native_decide`, `axiom`, `unsafe`, `partial` (only line 5 doc comment).
- **Axioms (`#print axioms` on 49 theorems):** strictly standard Lean axioms only (`propext`, `Quot.sound`, and `Classical.choice` where `by_cases` on arbitrary `G.Adj` or `Rat` is invoked; `ampVecOR_pureState_preserves_OR` uses only `[propext]`). Zero custom axioms.

## Proved (Lean 4.32.2, Pure Kernel)
1. **Self-contained ordered algebra & PSD foundation (`OrderedCommRing`, `OrderedField`, `Int`/`Rat` instances, `sumL`):**
   - `IsPosCombPSD A` (finite nonnegative linear combination of rank-1 outer products, avoiding square roots so all theorems hold over `ℤ`, `ℚ`, `ℤ[ρ]`, `ℝ`) implies symmetry, nonnegative diagonal, `IsQuadPSD`, entrywise Cauchy–Schwarz (`isPosCombPSD_entry_cs`), and Fejér self-duality (`isPosCombPSD_frobInner_nonneg`).
   - Exact algebraic **Schur Product Theorem** (`schur_product_isPosCombPSD`), arbitrary Schur powers (`schurPow_isPosCombPSD`), Kronecker positivity (`kron_isPosCombPSD`), blockwise scalar Schur positivity (`blockSchur_isPosCombPSD`), and congruence (`isPosCombPSD_congr`).
2. **Lovász `ϑ(G)` core:**
   - Weak duality (`lovasz_weak_duality`, `fitting_weak_duality`, `lovasz_ge_th_obj`), cleared-denominator `|I| ≤ t` (`lovasz_ge_indepSize`), and strong-product submultiplicativity (`orGram_kron`, `lovaszFeasible_kron`).
3. **Unital state compression & `M_k`-amplified Schur collapse (`ϑ^(k)(G) = ϑ(G)`):**
   - `stateCompress_preserves_isPosCombPSD` and `stateCompress_preserves_isQuadPSD` (direct quadratic-form proof without assuming a Gram factorization of `B`).
   - `stateCompress_preserves_ORGram` and operator-vector form `ampVecOR_pureState_preserves_OR`.
   - `stateCompress_commutes_blockSchur`: `Φ_ρ((C ⊗ J_K) ∘ B) = C ∘ Φ_ρ(B)`.
   - `stateCompress_collapses_amp_lovasz`, `lift_lovasz_to_amp_lovasz`, `stateCompress_collapses_amp_fitting`, and `amp_lovasz_ge_indepSize`.
4. **Schur-product OR-Gram preservation, Paulsen `2×2` dilation, and `γ₂`-gap collapse:**
   - `orGram_hadamard_corr`, `orGram_hadamard_orGram`, `orGram_schurPow`, `thPrimal_hadamard_corr`, `blockSchur_preserves_amp_ORGram`, and `lovasz_weak_duality_via_schur`.
   - `gamma2_schur_corr_le` (`γ₂(M ∘ C) ≤ γ₂(M)`), `orGram_gamma2_le_one` (`γ₂(B) ≤ 1` identically for every OR-Gram `B`), `gamma2_diag_bound` (`H1`: `M_{ii}=1 ⇒ γ₂(M) ≥ 1`), and `gamma2_allOnes_le_one` (`H6`: `γ₂(J) ≤ 1`).
   - `paulsen_symmetrization_ring`, `paulsen_symmetrization_field`, `lovasz_to_paulsen`, `paulsen_H2b_amgm_collapse` (`H2b ⊆ TH(Ḡ)` via cleared `2 b_i ≤ P_ii + Q_ii`), `gamma2_gap_via_schur_duality`.
   - Joint collapse `amp_paulsen_collapses_to_lovasz` and exact equivalence `amp_paulsen_equiv_lovasz` (`ϑ^(k)_Paulsen(G) = ϑ(G)` for all `t > 0` and nonempty finite `K`).
5. **Exact kernel-checked `Rat` witnesses & falsifiers:**
   - `mixedRho2_unital`: `ρ = diag(1/3, 2/3)`.
   - `ampK2Asym_is_ampORGram` & `compressed_ampK2Asym_val`: asymmetric non-scalar `M_2` OR-Gram of `K_2` with off-diagonal block `[[1/2, -1/3], [1/3, 1/2]]` (exact 4-factor Gram witness, remainder weight `23/36`) compressed by `mixedRho2` to `[[1, 1/2], [1/2, 1]]`, with `γ₂ ≤ 1` (`compressed_ampK2Asym_gamma2_le_one`).
   - `ampK2Diag_is_ampORGram` & `compressed_and_schur_sq_ampK2Diag`: `M_2` OR-Gram of `K_2` with off-diagonal block `diag(1/2, -1/2)` (remainder weight `3/4`) compressed to `[[1, -1/6], [-1/6, 1]]` and Schur-squared to `[[1, 1/36], [1/36, 1]]`.
   - `lovasz_Kbar2_eq_2`, falsifier `not_lovasz_Kbar2_one`, and universal `M_k`-amplified lower bounds `amp_lovasz_C5_ge_2` and `amp_lovasz_C7_ge_3`.

## Exact / Numerical / Killed
- **Exact:** none outside the Lean kernel.
- **Numerical:** none (pure symbolic/algebraic Lean 4.32.2).
- **Killed:** reinforces Bucket 29 — neither `M_k`-amplified Schur nor asymmetric `(P, Q)` Paulsen `γ₂` dilation nor `γ₂`-gap constraints can improve upon scalar Lovász `ϑ(G)` (and cannot break `ϑ(C₇)`).
