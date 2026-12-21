# `r2_p5_w16` — Bucket 33: Sign-Flip Pinching `α(I_n) ≤ α(A)`

Pure `Init`-only Lean 4.32.2 formalization (zero Mathlib, zero `sorry`, zero `admit`, zero `native_decide`, zero warnings, zero errors) of the Bucket 33 sign-flip pinching obstruction.

## Files
- [Bucket33Pinching.lean](../staging/Bucket33Pinching.lean) — standalone Lean 4.32.2 module
- [lean_compile_axioms.log](lean_compile_axioms.log) — full compiler and `#print axioms` output
- [output.json](output.json) — machine-readable theorem/axiom summary
- [submission.json](submission.json) — tournament submission record

## Status Breakdown
- **Proved (Lean 4.32.2, `Init`-only, 36 `#print axioms` theorems certified):**
  1. Exhaustive sign enumeration `allSigns n` (`length = 2^n`, `mem`, `Nodup`) and exact sign-pair orthogonality over `Int` and `Rat`: `∑_{σ ∈ {±1}^n} σ_i σ_j = 2^n · δ_{i,j}`.
  2. Diagonal sign matrices `D_σ` are symmetric involutions (`D_σ^T = D_σ`, `D_σ² = I_n`) and `(D_σ A D_σ)_{i,j} = σ_i A_{i,j} σ_j` via exact matrix multiplication (`conjSignInt_eq_mul`, `conjSignRat_eq_mul`).
  3. Exact pinching identities over `Int` and `Rat`:
     - `pinchSumInt_eq_diag`: `∑_σ D_σ A D_σ = 2^n · diag(A)` (`Int`)
     - `pinchSumInt_diagOne`: `∑_σ D_σ A D_σ = 2^n · I_n` (`Int`, diagonal-1 `A`)
     - `pinchRat_eq_diag`: `P(A) = (1/2^n) ∑_σ D_σ A D_σ = diag(A)` (`Rat`)
     - `pinchRat_diagOne`: `P(A) = I_n` (`Rat`, diagonal-1 `A`)
  4. Operator properties of `P`: idempotence, additivity, scaling, trace preservation, symmetry preservation, Frobenius self-adjointness, and `Int → Rat` compatibility.
  5. Norm-locking theorems:
     - `pinch_contractive`: `α(P(A)) ≤ α(A)` for every subadditive, positively homogeneous, `D_σ`-invariant (or `D_σ`-contractive) functional `α`.
     - `id_le_of_diagOne` / `seminorm_id_le_of_diagOne` / `lr_seminorm_id_le_of_diagOne` (`Rat`) and `id_le_of_diagOne_int` (`Int`): `α(I_n) ≤ α(A)` for every diagonal-1 matrix `A`.
     - `ge_n_of_diagOne`, `ge_n_of_trace_dom`, `ge_n_of_dual_id`: `α(A) ≥ n`.
     - `bucket33_haemers_lock`, `bucket33_C5_lock` (`≥ 5`), `bucket33_C7_lock` (`≥ 7`).
  6. Concrete unconditional instantiations over `Rat`:
     - Entrywise `ℓ_1` norm (`entryL1Rat_idMat = n`, `entryL1_ge_n_of_diagOne`).
     - Operator `ℓ_∞ → ℓ_1` norm (`infToOneRat_idMat = n`, `infToOne_ge_n_of_diagOne`).
  7. Concrete sanity checks: `exMat3_pinchSum_kernel` (`n = 3`, `2^3 = 8`, direct kernel `rfl`) and `exC7Mat` (`I_7 + A_{C_7}`, `pinchRat = I_7`, `infToOne ≥ 7`, `entryL1 ≥ 7`).
- **Exact:** None separate from the Lean proofs above.
- **Numerical:** None.
- **Killed:** No new candidate proposed; formalizes the closed Bucket 33 obstruction.
