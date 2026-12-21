import Mathlib

/-!
# Schur product theorem for 2×2 real symmetric PSD matrices

This file gives a self-contained, elementary development of the `2 × 2` case of
the Schur (entrywise/Hadamard) product theorem over `ℝ`.

A real symmetric `2 × 2` matrix is encoded by the triple `(a, b, c)` standing for
`[[a, b], [b, c]]`.  The predicate `PSD2 a b c` is the principal-minor
characterization `0 ≤ a ∧ 0 ≤ c ∧ b ^ 2 ≤ a * c`.

Main results:

* `hadamard_psd2`: the entrywise product `(a*a', b*b', c*c')` of two `PSD2`
  triples is again `PSD2` (Schur product theorem, `2 × 2` case).
* `psd2_iff_quadratic_nonnegative`: `PSD2` is equivalent to nonnegativity of
  the associated homogeneous quadratic form.
* `psd2_entrywisePow`: every entrywise power of a `PSD2` matrix is `PSD2`;
  in particular the entrywise square (`n = 2`, the `G^{∘ 2}` operation).
* `gram2_psd2`, `gram2_hadamard_psd2`, `gram2_entrywisePow_psd2`: the Gram
  matrix of two vectors in any real inner-product space is `PSD2`, and its
  Hadamard products/powers with another such Gram matrix remain `PSD2`.

All proofs are complete kernel-checked terms with no placeholders, custom
axioms, computational decision shortcuts, or metaprogramming tricks.  The file
was developed in the Pod 5 Lean staging tree against Mathlib v4.32.2.

## Prior-art note

Mathlib's `Matrix.PosSemidef.hadamard` (`Mathlib/Analysis/Matrix/Order.lean`)
already proves the general Schur product theorem for arbitrary matrices over
`𝕜`, and `ShannonC7/AsymptoticSpectrumProbe.lean` already invokes it in
`projRank_ge_lovaszTheta`.  What is new here is only the standalone, elementary
`2 × 2` minor-inequality formulation with explicit `PSD2`/`QForm2` predicates
and Gram corollaries; the mathematics is the classical Schur (1911) theorem.
-/

namespace SchurProduct2x2

open scoped InnerProductSpace

/-- `PSD2 a b c` says that the real symmetric `2 × 2` matrix
`[[a, b], [b, c]]` is positive semidefinite, via its principal minors:
`0 ≤ a`, `0 ≤ c`, and `b ^ 2 ≤ a * c`. -/
def PSD2 (a b c : ℝ) : Prop :=
  0 ≤ a ∧ 0 ≤ c ∧ b ^ 2 ≤ a * c

/-- The homogeneous quadratic form associated with the symmetric matrix
`[[a, b], [b, c]]`, evaluated at `(x, y)`. -/
def QForm2 (a b c : ℝ) : Prop :=
  ∀ x y : ℝ, 0 ≤ a * x ^ 2 + 2 * b * x * y + c * y ^ 2

/-- The zero `2 × 2` matrix is `PSD2`. -/
theorem psd2_zero : PSD2 0 0 0 := by
  norm_num [PSD2]

/-- The identity `2 × 2` matrix is `PSD2`. -/
theorem psd2_one : PSD2 1 0 1 := by
  norm_num [PSD2]

/-- Nonnegative scaling preserves `PSD2`. -/
theorem psd2_smul {t a b c : ℝ} (ht : 0 ≤ t) (h : PSD2 a b c) :
    PSD2 (t * a) (t * b) (t * c) := by
  rcases h with ⟨ha, hc, hb⟩
  refine ⟨mul_nonneg ht ha, mul_nonneg ht hc, ?_⟩
  calc
    (t * b) ^ 2 = t ^ 2 * b ^ 2 := by ring
    _ ≤ t ^ 2 * (a * c) := mul_le_mul_of_nonneg_left hb (sq_nonneg t)
    _ = (t * a) * (t * c) := by ring

/-- A symmetric `2 × 2` matrix satisfies the principal-minor criterion iff its
associated quadratic form is nonnegative on all of `ℝ × ℝ`. -/
theorem psd2_iff_quadratic_nonnegative {a b c : ℝ} :
    PSD2 a b c ↔ QForm2 a b c := by
  constructor
  · intro h x y
    rcases h with ⟨ha, hc, hb⟩
    by_cases ha0 : a = 0
    · subst a
      have hb2 : b ^ 2 ≤ 0 := by simpa using hb
      have hb0 : b = 0 := sq_eq_zero_iff.mp (le_antisymm hb2 (sq_nonneg b))
      subst b
      simpa using mul_nonneg hc (sq_nonneg y)
    · have hapos : 0 < a := lt_of_le_of_ne ha (Ne.symm ha0)
      have hkey : a * (a * x ^ 2 + 2 * b * x * y + c * y ^ 2) =
          (a * x + b * y) ^ 2 + (a * c - b ^ 2) * y ^ 2 := by ring
      have hnonneg : 0 ≤ a * (a * x ^ 2 + 2 * b * x * y + c * y ^ 2) := by
        rw [hkey]
        have hdet : 0 ≤ a * c - b ^ 2 := by linarith
        have hterm : 0 ≤ (a * c - b ^ 2) * y ^ 2 := mul_nonneg hdet (sq_nonneg y)
        nlinarith [sq_nonneg (a * x + b * y)]
      exact nonneg_of_mul_nonneg_right hnonneg hapos
  · intro h
    have ha : 0 ≤ a := by simpa [QForm2] using h 1 0
    have hc : 0 ≤ c := by simpa [QForm2] using h 0 1
    refine ⟨ha, hc, ?_⟩
    by_cases hc0 : c = 0
    · rw [hc0, mul_zero]
      by_cases ha0 : a = 0
      · have hb_nonpos : b ≤ 0 := by
          have h1 := h (-1) 1
          rw [ha0, hc0] at h1
          nlinarith
        have hb_nonneg : 0 ≤ b := by
          have h1 := h 1 1
          rw [ha0, hc0] at h1
          nlinarith
        have hb0 : b = 0 := le_antisymm hb_nonpos hb_nonneg
        rw [hb0]
        norm_num
      · have hapos : 0 < a := lt_of_le_of_ne ha (Ne.symm ha0)
        have hneg : 0 ≤ -a * b ^ 2 := by
          have h1 := h (-b) a
          rw [hc0] at h1
          have hid : a * (-b) ^ 2 + 2 * b * (-b) * a + 0 * a ^ 2 = -a * b ^ 2 := by
            ring
          rw [hid] at h1
          exact h1
        have habs : a * b ^ 2 ≤ 0 := by linarith
        have hab : 0 ≤ a * b ^ 2 := mul_nonneg ha (sq_nonneg b)
        have hzero : a * b ^ 2 = 0 := le_antisymm habs hab
        have hb2 : b ^ 2 = 0 := (mul_eq_zero.mp hzero).resolve_left (ne_of_gt hapos)
        rw [hb2]
    · have hcpos : 0 < c := lt_of_le_of_ne hc (Ne.symm hc0)
      have h1 := h c (-b)
      have hid : a * c ^ 2 + 2 * b * c * (-b) + c * (-b) ^ 2 = c * (a * c - b ^ 2) := by
        ring
      rw [hid] at h1
      have hdet : 0 ≤ a * c - b ^ 2 := nonneg_of_mul_nonneg_right h1 hcpos
      linarith

/-- `PSD2` is closed under addition (convexity of the `2 × 2` PSD cone). -/
theorem psd2_add {a b c a' b' c' : ℝ} (h : PSD2 a b c) (h' : PSD2 a' b' c') :
    PSD2 (a + a') (b + b') (c + c') := by
  have hq := (psd2_iff_quadratic_nonnegative.mp h)
  have hq' := (psd2_iff_quadratic_nonnegative.mp h')
  apply psd2_iff_quadratic_nonnegative.mpr
  intro x y
  have hx := hq x y
  have hx' := hq' x y
  have hid : (a + a') * x ^ 2 + 2 * (b + b') * x * y + (c + c') * y ^ 2 =
      (a * x ^ 2 + 2 * b * x * y + c * y ^ 2) +
        (a' * x ^ 2 + 2 * b' * x * y + c' * y ^ 2) := by ring
  rw [hid]
  linarith

/-- **Schur product theorem, `2 × 2` case.**  The entrywise (Hadamard) product
of two real symmetric positive-semidefinite `2 × 2` matrices is positive
semidefinite. -/
theorem hadamard_psd2 {a b c a' b' c' : ℝ}
    (h : PSD2 a b c) (h' : PSD2 a' b' c') :
    PSD2 (a * a') (b * b') (c * c') := by
  rcases h with ⟨ha, hc, hb⟩
  rcases h' with ⟨ha', hc', hb'⟩
  refine ⟨mul_nonneg ha ha', mul_nonneg hc hc', ?_⟩
  have hprod : b ^ 2 * b' ^ 2 ≤ (a * c) * (a' * c') :=
    mul_le_mul hb hb' (sq_nonneg b') (mul_nonneg ha hc)
  calc
    (b * b') ^ 2 = b ^ 2 * b' ^ 2 := by ring
    _ ≤ (a * c) * (a' * c') := hprod
    _ = (a * a') * (c * c') := by ring

/-- Every entrywise power `(a ^ n, b ^ n, c ^ n)` of a `PSD2` matrix is
`PSD2`.  (`n = 0` gives the all-ones matrix; `n = 2` is `G^{∘ 2}`.) -/
theorem psd2_entrywisePow {a b c : ℝ} (h : PSD2 a b c) :
    ∀ n : ℕ, PSD2 (a ^ n) (b ^ n) (c ^ n)
  | 0 => by norm_num [PSD2]
  | n + 1 => by
      have ih := psd2_entrywisePow h n
      have hstep := hadamard_psd2 ih h
      simpa only [pow_succ] using hstep

/-- The entrywise square of a `PSD2` matrix is `PSD2` (the `G^{∘ 2}` case). -/
theorem psd2_hadamardSquare {a b c : ℝ} (h : PSD2 a b c) :
    PSD2 (a ^ 2) (b ^ 2) (c ^ 2) := by
  simpa only [sq] using psd2_entrywisePow h 2

/-- The Gram matrix of two vectors `u, v` in any real inner-product space is
positive semidefinite: `PSD2 ‖u‖² ⟪u,v⟫_ℝ ‖v‖²`. -/
theorem gram2_psd2 {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (u v : E) : PSD2 (‖u‖ ^ 2) ⟪u, v⟫_ℝ (‖v‖ ^ 2) := by
  refine ⟨sq_nonneg ‖u‖, sq_nonneg ‖v‖, ?_⟩
  have hcs : |⟪u, v⟫_ℝ| ≤ ‖u‖ * ‖v‖ := abs_real_inner_le_norm u v
  have hsq : |⟪u, v⟫_ℝ| ^ 2 ≤ (‖u‖ * ‖v‖) ^ 2 :=
    pow_le_pow_left₀ (abs_nonneg _) hcs 2
  rw [sq_abs, mul_pow] at hsq
  exact hsq

/-- Hadamard product of two `2 × 2` Gram matrices is `PSD2`. -/
theorem gram2_hadamard_psd2 {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (u v u' v' : E) :
    PSD2 (‖u‖ ^ 2 * ‖u'‖ ^ 2) (⟪u, v⟫_ℝ * ⟪u', v'⟫_ℝ) (‖v‖ ^ 2 * ‖v'‖ ^ 2) :=
  hadamard_psd2 (gram2_psd2 u v) (gram2_psd2 u' v')

/-- Every entrywise power of the Gram matrix of `u, v` is `PSD2`. -/
theorem gram2_entrywisePow_psd2 {E : Type*} [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] (u v : E) (n : ℕ) :
    PSD2 ((‖u‖ ^ 2) ^ n) ((⟪u, v⟫_ℝ) ^ n) ((‖v‖ ^ 2) ^ n) :=
  psd2_entrywisePow (gram2_psd2 u v) n

/-- The entrywise square of a `2 × 2` Gram matrix is `PSD2` (`G^{∘ 2}`). -/
theorem gram2_hadamardSquare_psd2 {E : Type*} [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] (u v : E) :
    PSD2 ((‖u‖ ^ 2) ^ 2) ((⟪u, v⟫_ℝ) ^ 2) ((‖v‖ ^ 2) ^ 2) :=
  psd2_hadamardSquare (gram2_psd2 u v)

end SchurProduct2x2

#print axioms SchurProduct2x2.psd2_zero
#print axioms SchurProduct2x2.psd2_smul
#print axioms SchurProduct2x2.psd2_iff_quadratic_nonnegative
#print axioms SchurProduct2x2.psd2_add
#print axioms SchurProduct2x2.hadamard_psd2
#print axioms SchurProduct2x2.psd2_entrywisePow
#print axioms SchurProduct2x2.psd2_hadamardSquare
#print axioms SchurProduct2x2.gram2_psd2
#print axioms SchurProduct2x2.gram2_hadamard_psd2
#print axioms SchurProduct2x2.gram2_entrywisePow_psd2
#print axioms SchurProduct2x2.gram2_hadamardSquare_psd2
