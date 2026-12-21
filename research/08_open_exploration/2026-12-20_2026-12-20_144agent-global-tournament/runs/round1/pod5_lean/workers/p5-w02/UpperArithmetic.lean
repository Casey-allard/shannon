import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Exact arithmetic certificates from the `ShannonC7` upper-bound atlas

This standalone, Mathlib-only module isolates and kernel-checks exact rational and
integer arithmetic content extracted from the five upper-bound modules

* `ShannonC7/Lovasz.lean`
* `ShannonC7/LovaszC7.lean`
* `ShannonC7/CubicBounds.lean`
* `ShannonC7/Haemers.lean`
* `ShannonC7/NonPerronBarrier.lean`.

Nothing here proves a new analytic bound.  The theorems record the exact arithmetic
facts which the existing certificates delegate to `norm_num` / `decide`:

1. `3317667207395 / 10^12` is in `(3, 4)` and makes the Lovász cubic
   `q^3 + 7q^2 - 49q + 49` strictly positive (the hypothesis of
   `ShannonC7.lovaszThetaC7_lt_of_cubic_pos`), with exact cleared numerator
   `27561653810580127043154875`.
2. The Möbius substitution `t = 7c / (1 + c)` carries `8c^3 - 4c^2 - 4c + 1`
   to `t^3 + 7t^2 - 49t + 49` after clearing the denominator `(1+c)^3`.
3. The cubic `X^3 + 7X^2 - 49X + 49` has discriminant `392^2 = 153664`.
4. The intermediate-value bracket used by `NonPerronBarrier` has exact values
   `f(-12) = -83 < 0` and `f(-11) = 104 > 0`.
5. The mod-3 null-cone form used to prove rationality-freeness has only the
   trivial zero over `ZMod 3`.
6. In `Haemers.lean`, the certified `10`-point independent set in `C7 ⊠ C7`
   forces rank at least `4` because `10 ≤ r^2` and `3^2 = 9 < 10`.

The module intentionally imports no `ShannonC7` files so it can be checked with
the Mathlib cache alone.  It is pure kernel: every proof is a kernel-checked
term from `norm_num`, `ring`, `decide`, `omega` and `Nat.mul_le_mul`, with no
placeholders, no custom logical assumptions, and no evaluator escape hatches.
-/

namespace UpperArithmetic

/-- The 12-place rational endpoint `3317667207395 / 10^12` used by
`ShannonC7.lovaszThetaC7_lt_rational` and `ShannonC7.c7_upper_rational`. -/
def upperQ : ℚ := 3317667207395 / 1000000000000

/-- The denominator of `upperQ` is exactly `10^12`. -/
theorem upper_den_eq_power : (1000000000000 : ℕ) = 10 ^ 12 := by
  norm_num

/-- The rational endpoint lies strictly above the `q ≥ 3` side condition. -/
theorem upperQ_gt_three : (3 : ℚ) < upperQ := by
  unfold upperQ
  norm_num

/-- The rational endpoint is also below `4` (used for the conjugate modulus in
`NonPerronBarrier`). -/
theorem upperQ_lt_four : upperQ < 4 := by
  unfold upperQ
  norm_num

/-- Exact rational positivity of the Lovász cubic at the 12-place endpoint. -/
theorem upperQ_cubic_pos :
    0 < upperQ ^ 3 + 7 * upperQ ^ 2 - 49 * upperQ + 49 := by
  unfold upperQ
  norm_num

/-- Exact cleared numerator of the cubic at `q = 3317667207395 / 10^12`.
This is `D^3 * (q^3 + 7 q^2 - 49 q + 49)` for `D = 10^12`. -/
theorem cubic_numerator_eq :
    (3317667207395 : ℤ) ^ 3
      + 7 * (3317667207395 : ℤ) ^ 2 * (1000000000000 : ℤ)
      - 49 * (3317667207395 : ℤ) * (1000000000000 : ℤ) ^ 2
      + 49 * (1000000000000 : ℤ) ^ 3
    = 27561653810580127043154875 := by
  norm_num

/-- Positivity follows from the exact cleared numerator, independently of
rational division. -/
theorem cubic_numerator_pos :
    0 < (3317667207395 : ℤ) ^ 3
      + 7 * (3317667207395 : ℤ) ^ 2 * (1000000000000 : ℤ)
      - 49 * (3317667207395 : ℤ) * (1000000000000 : ℤ) ^ 2
      + 49 * (1000000000000 : ℤ) ^ 3 := by
  rw [cubic_numerator_eq]
  norm_num

/-- Clearing `(1+c)^3` in the Möbius substitution `t = 7c/(1+c)` maps the
`cos(π/7)` cubic `8c^3 - 4c^2 - 4c + 1` to the Lovász cubic
`t^3 + 7t^2 - 49t + 49`, with exact factor `49`.  This is the polynomial
identity used in `lovasz_cubic_of_cos_cubic` (private in `CubicBounds.lean`). -/
theorem lovasz_cubic_change_of_variables (c : ℚ) :
    (7 * c) ^ 3 + 7 * (7 * c) ^ 2 * (1 + c)
      - 49 * (7 * c) * (1 + c) ^ 2 + 49 * (1 + c) ^ 3
    = 49 * (8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1) := by
  ring

/-- Discriminant of the monic cubic `X^3 + 7X^2 - 49X + 49`.
With `b = 7`, `c = -49`, `d = 49`, this is
`b^2c^2 - 4c^3 - 4b^3d - 27d^2 + 18bcd = 392^2 = 153664`. -/
theorem lovasz_cubic_discriminant :
    (7 : ℤ) ^ 2 * (-49 : ℤ) ^ 2 - 4 * (-49 : ℤ) ^ 3
      - 4 * (7 : ℤ) ^ 3 * (49 : ℤ) - 27 * (49 : ℤ) ^ 2
      + 18 * (7 : ℤ) * (-49 : ℤ) * (49 : ℤ)
    = 392 ^ 2 := by
  norm_num

/-- Exact integer values at the endpoints `-12` and `-11` used by the
intermediate-value theorem `exists_lovaszCubic_root_lt_neg_eleven`. -/
theorem lovasz_cubic_ivt_bracket :
    ((-12 : ℤ) ^ 3 + 7 * (-12 : ℤ) ^ 2 - 49 * (-12 : ℤ) + 49 = -83) ∧
    ((-11 : ℤ) ^ 3 + 7 * (-11 : ℤ) ^ 2 - 49 * (-11 : ℤ) + 49 = 104) := by
  norm_num

/-- The homogeneous mod-3 null-cone form
`x^3 + 7x^2y - 49xy^2 + 49y^3` has only the trivial zero over `ZMod 3`.
This is the finite-field arithmetic engine behind the proofs of
`lovaszThetaC7_pow_ne_rat` (`CubicBounds.lean`) and
`lovaszCubicPoly_not_isRoot` (`NonPerronBarrier.lean`). -/
theorem cubic_mod_three_only_trivial_zero :
    ∀ x y : ZMod 3,
      x ^ 3 + 7 * x ^ 2 * y - 49 * x * y ^ 2 + 49 * y ^ 3 = 0 →
        x = 0 ∧ y = 0 := by
  decide

/-- Arithmetic endgame of `haemers_minrank_c7_ge_four`: from a fitting matrix
of rank `r` one obtains `10 ≤ r^2`; since `3^2 = 9 < 10`, this forces `4 ≤ r`. -/
theorem haemers_rank_square_threshold (r : ℕ) (h : 10 ≤ r * r) : 4 ≤ r := by
  by_contra h4
  have h3 : r ≤ 3 := by omega
  have h9 : r * r ≤ 9 := by
    calc r * r ≤ 3 * 3 := Nat.mul_le_mul h3 h3
      _ = 9 := by norm_num
  omega

end UpperArithmetic

#print axioms UpperArithmetic.upper_den_eq_power
#print axioms UpperArithmetic.upperQ_gt_three
#print axioms UpperArithmetic.upperQ_lt_four
#print axioms UpperArithmetic.upperQ_cubic_pos
#print axioms UpperArithmetic.cubic_numerator_eq
#print axioms UpperArithmetic.cubic_numerator_pos
#print axioms UpperArithmetic.lovasz_cubic_change_of_variables
#print axioms UpperArithmetic.lovasz_cubic_discriminant
#print axioms UpperArithmetic.lovasz_cubic_ivt_bracket
#print axioms UpperArithmetic.cubic_mod_three_only_trivial_zero
#print axioms UpperArithmetic.haemers_rank_square_threshold
