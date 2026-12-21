import Mathlib.Analysis.Matrix.Order
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FinCases

/-!
# 2×2 Schur-product determinant refinement (barrier-infrastructure lemma)

Bucket 26 of the Master Obstruction Map uses the Schur Product Theorem in the following
form: if `G` has an orthonormal representation with Gram matrix `X`, then `X ⊙ X` (the
entrywise square) is again positive semidefinite with the same diagonal and the same zero
pattern on non-edges, so the Schur square `G^{∘2}` never beats the Lovász bound.  The
general Schur Product Theorem is already in Mathlib (`Matrix.PosSemidef.hadamard`), so the
2×2 PSD statement below is only a specialization and is *not* new content.

What is new here is the exact 2×2 determinant identity and its inequalities, which
quantify that the Schur square is *strictly weaker* whenever an off-diagonal entry is
nonzero:

* `det_hadamard_two`: for real symmetric 2×2 `A, B`,
  `det (A ⊙ B) = det A · det B + (B 0 1)^2 · det A + (A 0 1)^2 · det B`.
* `det_mul_le_det_hadamard_two`: if `A, B` are PSD then `det A · det B ≤ det (A ⊙ B)`.
* `det_mul_lt_det_hadamard_two`: strict when both determinants are positive and some
  off-diagonal entry is nonzero.
* `corr2`, `corr2_posSemidef`, `corr2_hadamard_self`: the 2×2 correlation model
  `C r = !![1, r; r, 1]` is PSD for `|r| ≤ 1`, and `C r ⊙ C r = C (r^2)`.
* `corr2_det_le_hadamard_self_det`, `corr2_det_lt_hadamard_self_det`: its determinant
  `1 - r^2` is increased to `1 - r^4` by Schur squaring, strictly for `0 < |r| < 1`.

Fully kernel-checked: all proofs are complete; no custom logical assumptions;
no compiled-code evaluation; no non-terminating definitions; no metaprogramming.
-/

open Matrix

namespace ShannonC7.Schur2x2

/-! ## 1. Exact 2×2 identity and monotonicity -/

/-- For real symmetric (`IsHermitian`) 2×2 matrices `A, B`, the determinant of their
Hadamard product satisfies the exact identity
`det (A ⊙ B) = det A · det B + (B 0 1)^2 · det A + (A 0 1)^2 · det B`. -/
theorem det_hadamard_two (A B : Matrix (Fin 2) (Fin 2) ℝ)
    (hA : A.IsHermitian) (hB : B.IsHermitian) :
    (A.hadamard B).det = A.det * B.det + (B 0 1)^2 * A.det + (A 0 1)^2 * B.det := by
  have hA10 : A 1 0 = A 0 1 := by simpa using hA.apply 0 1
  have hB10 : B 1 0 = B 0 1 := by simpa using hB.apply 0 1
  simp only [Matrix.det_fin_two, Matrix.hadamard_apply, hA10, hB10]
  ring

/-- If `A, B` are 2×2 positive-semidefinite real matrices, then
`det A · det B ≤ det (A ⊙ B)`. -/
theorem det_mul_le_det_hadamard_two (A B : Matrix (Fin 2) (Fin 2) ℝ)
    (hA : A.PosSemidef) (hB : B.PosSemidef) :
    A.det * B.det ≤ (A.hadamard B).det := by
  rw [det_hadamard_two A B hA.isHermitian hB.isHermitian]
  have hdA : 0 ≤ A.det := hA.det_nonneg
  have hdB : 0 ≤ B.det := hB.det_nonneg
  have h1 : 0 ≤ (B 0 1)^2 * A.det := mul_nonneg (sq_nonneg _) hdA
  have h2 : 0 ≤ (A 0 1)^2 * B.det := mul_nonneg (sq_nonneg _) hdB
  linarith

/-- If both 2×2 matrices are positive semidefinite with positive determinant and at least
one of them has a nonzero off-diagonal entry, then the determinant inequality is strict.
This is the quantitative form of "the Schur square of a non-diagonal 2×2 representation
is strictly weaker". -/
theorem det_mul_lt_det_hadamard_two (A B : Matrix (Fin 2) (Fin 2) ℝ)
    (hA : A.PosSemidef) (hB : B.PosSemidef) (hAd : 0 < A.det) (hBd : 0 < B.det)
    (hne : A 0 1 ≠ 0 ∨ B 0 1 ≠ 0) :
    A.det * B.det < (A.hadamard B).det := by
  rw [det_hadamard_two A B hA.isHermitian hB.isHermitian]
  have hterm : 0 < (B 0 1)^2 * A.det + (A 0 1)^2 * B.det := by
    rcases hne with h | h
    · have hpos : 0 < (A 0 1)^2 := by
        rw [sq]; exact mul_self_pos.mpr h
      have h1 : 0 < (A 0 1)^2 * B.det := mul_pos hpos hBd
      have h2 : 0 ≤ (B 0 1)^2 * A.det := mul_nonneg (sq_nonneg _) hAd.le
      linarith
    · have hpos : 0 < (B 0 1)^2 := by
        rw [sq]; exact mul_self_pos.mpr h
      have h1 : 0 < (B 0 1)^2 * A.det := mul_pos hpos hAd
      have h2 : 0 ≤ (A 0 1)^2 * B.det := mul_nonneg (sq_nonneg _) hBd.le
      linarith
  linarith

/-- Sanity anchor (specialization of Mathlib's general Schur Product Theorem
`Matrix.PosSemidef.hadamard`, not new content): the Hadamard product of two 2×2
positive-semidefinite real matrices is positive semidefinite. -/
theorem hadamard_posSemidef_two (A B : Matrix (Fin 2) (Fin 2) ℝ)
    (hA : A.PosSemidef) (hB : B.PosSemidef) : (A.hadamard B).PosSemidef :=
  hA.hadamard hB

/-! ## 2. The 2×2 correlation model of Bucket 26 -/

/-- The 2×2 correlation matrix with off-diagonal parameter `r`. -/
def corr2 (r : ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![1, r; r, 1]

/-- `corr2 r` is positive semidefinite for `-1 ≤ r ≤ 1`. -/
theorem corr2_posSemidef {r : ℝ} (hr1 : -1 ≤ r) (hr2 : r ≤ 1) :
    (corr2 r).PosSemidef := by
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  refine ⟨?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [corr2]
  · intro x
    have hform : star x ⬝ᵥ ((corr2 r) *ᵥ x) =
        (x 0 + r * x 1)^2 + (1 - r^2) * (x 1)^2 := by
      simp [corr2, dotProduct, Matrix.mulVec, Fin.sum_univ_two]
      ring
    rw [hform]
    have h1 : 0 ≤ (x 0 + r * x 1)^2 := sq_nonneg _
    have h2 : 0 ≤ 1 - r^2 := by nlinarith
    have h3 : 0 ≤ (x 1)^2 := sq_nonneg _
    exact add_nonneg h1 (mul_nonneg h2 h3)

/-- Schur squaring a 2×2 correlation matrix squares its off-diagonal parameter:
`(corr2 r) ⊙ (corr2 r) = corr2 (r^2)`. -/
theorem corr2_hadamard_self (r : ℝ) :
    (corr2 r).hadamard (corr2 r) = corr2 (r ^ 2) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [corr2, Matrix.hadamard_apply, sq]

/-- Determinant of the 2×2 correlation matrix: `det (corr2 r) = 1 - r^2`. -/
theorem corr2_det (r : ℝ) : (corr2 r).det = 1 - r ^ 2 := by
  simp [corr2, Matrix.det_fin_two]
  ring

/-- Determinant of the Schur square: `det ((corr2 r) ⊙ (corr2 r)) = 1 - r^4`. -/
theorem corr2_hadamard_self_det (r : ℝ) :
    ((corr2 r).hadamard (corr2 r)).det = 1 - r ^ 4 := by
  rw [corr2_hadamard_self, corr2_det]
  ring

/-- Schur squaring does not decrease the determinant of the 2×2 correlation model:
`1 - r^2 ≤ 1 - r^4` for `|r| ≤ 1`. -/
theorem corr2_det_le_hadamard_self_det {r : ℝ} (hr1 : -1 ≤ r) (hr2 : r ≤ 1) :
    (corr2 r).det ≤ ((corr2 r).hadamard (corr2 r)).det := by
  have hpsd : (corr2 r).PosSemidef := corr2_posSemidef hr1 hr2
  have h := det_mul_le_det_hadamard_two (corr2 r) (corr2 r) hpsd hpsd
  -- `h : det A * det A ≤ det (A ⊙ A)`; combine with the exact determinant formulas.
  rw [corr2_det] at h
  rw [corr2_hadamard_self_det, corr2_det]
  have hsq : 0 ≤ 1 - r ^ 2 := by nlinarith
  have hr : 0 ≤ r ^ 2 := sq_nonneg r
  nlinarith

/-- For `0 < |r| < 1` the correlation `r` is strictly reduced to `r^2` and the determinant
strictly increases: `1 - r^2 < 1 - r^4`. -/
theorem corr2_det_lt_hadamard_self_det {r : ℝ} (hr_pos : 0 < r ^ 2) (hr_lt : r ^ 2 < 1) :
    (corr2 r).det < ((corr2 r).hadamard (corr2 r)).det := by
  rw [corr2_hadamard_self_det, corr2_det]
  have h : 0 < r ^ 2 * (1 - r ^ 2) := mul_pos hr_pos (by linarith)
  nlinarith

end ShannonC7.Schur2x2

#print axioms ShannonC7.Schur2x2.det_hadamard_two
#print axioms ShannonC7.Schur2x2.det_mul_le_det_hadamard_two
#print axioms ShannonC7.Schur2x2.det_mul_lt_det_hadamard_two
#print axioms ShannonC7.Schur2x2.hadamard_posSemidef_two
#print axioms ShannonC7.Schur2x2.corr2_posSemidef
#print axioms ShannonC7.Schur2x2.corr2_hadamard_self
#print axioms ShannonC7.Schur2x2.corr2_det
#print axioms ShannonC7.Schur2x2.corr2_hadamard_self_det
#print axioms ShannonC7.Schur2x2.corr2_det_le_hadamard_self_det
#print axioms ShannonC7.Schur2x2.corr2_det_lt_hadamard_self_det
