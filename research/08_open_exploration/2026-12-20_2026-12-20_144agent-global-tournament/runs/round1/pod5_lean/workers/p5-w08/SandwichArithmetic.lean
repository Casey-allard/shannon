import Mathlib.Data.Rat.Defs
import Mathlib.Tactic.NormNum

/-!
# Exact rational arithmetic for the canonical `Θ(C₇)` sandwich

Standalone, Mathlib-only, pure-kernel arithmetic supporting the rational
thresholds used in the public `ShannonC7.Main` sandwich and the `C₅`/complement
calibration bounds.

All inequalities are stated over `ℚ` and proved by `norm_num` alone.
This is a pure-kernel arithmetic module with no placeholders or untrusted axioms.
-/

namespace SandwichArithmetic

/-- `10^12` in `ℚ` is the integer `1000000000000`. -/
theorem ten_pow_twelve_rat : (10 : ℚ) ^ 12 = 1000000000000 := by
  norm_num

/-- `10^15` in `ℚ` is the integer `1000000000000000`. -/
theorem ten_pow_fifteen_rat : (10 : ℚ) ^ 15 = 1000000000000000 := by
  norm_num

/-- Canonical `C₇` lower threshold: `3258840066218353 / 10^15 > 3.25884`. -/
theorem canonical_lower_gt_decimal_325884 :
    (3258840066218353 : ℚ) / (10 : ℚ) ^ 15 > (3.25884 : ℚ) := by
  norm_num

/-- The same lower threshold written with explicit denominator `100000`. -/
theorem canonical_lower_gt_325884 :
    (3258840066218353 : ℚ) / (10 : ℚ) ^ 15 > (325884 : ℚ) / 100000 := by
  norm_num

/-- Canonical `C₇` lower bound lies strictly below the rational Lovász upper
enclosure `3317667207395 / 10^12`. -/
theorem canonical_lower_lt_upper_rational :
    (3258840066218353 : ℚ) / (10 : ℚ) ^ 15 <
      (3317667207395 : ℚ) / (10 : ℚ) ^ 12 := by
  norm_num

/-- Combined canonical sandwich arithmetic bracket
`3.25884 < 3258840066218353 / 10^15 < 3317667207395 / 10^12`. -/
theorem canonical_sandwich_thresholds :
    (3.25884 : ℚ) < (3258840066218353 : ℚ) / (10 : ℚ) ^ 15 ∧
    (3258840066218353 : ℚ) / (10 : ℚ) ^ 15 <
      (3317667207395 : ℚ) / (10 : ℚ) ^ 12 := by
  constructor <;> norm_num

/-- The rational `sqrt(5)` lower bracket squared strictly exceeds `5`. -/
theorem sqrt5_lower_sq_gt_five :
    ((2236067977499790 : ℚ) / (10 : ℚ) ^ 15) ^ 2 > 5 := by
  norm_num

/-- The rational `sqrt(5)` upper bracket squared lies strictly below `5`. -/
theorem sqrt5_upper_sq_lt_five :
    5 > ((2236067977499789 : ℚ) / (10 : ℚ) ^ 15) ^ 2 := by
  norm_num

/-- Exact rational bracket for `√5`:
`(2236067977499789/10^15)^2 < 5 < (2236067977499790/10^15)^2`. -/
theorem sqrt5_rational_bracket :
    ((2236067977499789 : ℚ) / (10 : ℚ) ^ 15) ^ 2 < 5 ∧
    5 < ((2236067977499790 : ℚ) / (10 : ℚ) ^ 15) ^ 2 := by
  constructor <;> norm_num

/-- Strict improvement of the `Stage20Records` complement lower bound over the
`ComplementLower` baseline:
`2036699207167477 / 10^15 < 2056599295491104 / 10^15`. -/
theorem complement_lower_strict_improvement :
    (2036699207167477 : ℚ) / (10 : ℚ) ^ 15 <
      (2056599295491104 : ℚ) / (10 : ℚ) ^ 15 := by
  norm_num

/-- The canonical `C₇` lower threshold exceeds even the upper rational `√5`
bracket. -/
theorem canonical_lower_gt_sqrt5_upper_bracket :
    (3258840066218353 : ℚ) / (10 : ℚ) ^ 15 >
      (2236067977499790 : ℚ) / (10 : ℚ) ^ 15 := by
  norm_num

/-- The canonical lower bound is strictly greater than `3`. -/
theorem canonical_lower_gt_three :
    (3258840066218353 : ℚ) / (10 : ℚ) ^ 15 > 3 := by
  norm_num

/-- The rational Lovász upper enclosure is strictly greater than `3`. -/
theorem upper_rational_gt_three :
    (3317667207395 : ℚ) / (10 : ℚ) ^ 12 > 3 := by
  norm_num

/-- The complement baseline lower bound is strictly greater than `2`. -/
theorem complement_baseline_gt_two :
    (2036699207167477 : ℚ) / (10 : ℚ) ^ 15 > 2 := by
  norm_num

/-- The improved complement lower bound is strictly greater than `2`. -/
theorem complement_s20_gt_two :
    (2056599295491104 : ℚ) / (10 : ℚ) ^ 15 > 2 := by
  norm_num

end SandwichArithmetic

#print axioms SandwichArithmetic.ten_pow_twelve_rat
#print axioms SandwichArithmetic.ten_pow_fifteen_rat
#print axioms SandwichArithmetic.canonical_lower_gt_decimal_325884
#print axioms SandwichArithmetic.canonical_lower_gt_325884
#print axioms SandwichArithmetic.canonical_lower_lt_upper_rational
#print axioms SandwichArithmetic.canonical_sandwich_thresholds
#print axioms SandwichArithmetic.sqrt5_lower_sq_gt_five
#print axioms SandwichArithmetic.sqrt5_upper_sq_lt_five
#print axioms SandwichArithmetic.sqrt5_rational_bracket
#print axioms SandwichArithmetic.complement_lower_strict_improvement
#print axioms SandwichArithmetic.canonical_lower_gt_sqrt5_upper_bracket
#print axioms SandwichArithmetic.canonical_lower_gt_three
#print axioms SandwichArithmetic.upper_rational_gt_three
#print axioms SandwichArithmetic.complement_baseline_gt_two
#print axioms SandwichArithmetic.complement_s20_gt_two
