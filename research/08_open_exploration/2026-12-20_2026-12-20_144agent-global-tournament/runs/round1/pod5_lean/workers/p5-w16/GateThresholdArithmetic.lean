import Mathlib

/-!
# GateThresholdArithmetic

Pure-kernel `ℚ` arithmetic certificates around the Species 1 / Species 2
tournament gate thresholds (see `checks/verify_candidate.py`).

Everything in this file is **exact rational arithmetic** over `ℚ`, checked by
`norm_num` (ordinary kernel proof terms).  Every declaration is checked by pure
kernel reduction; the only axioms reported at the end are `propext`,
`Classical.choice` and `Quot.sound` (the standard Mathlib kernel axioms).

Nothing here is a trigonometric or spectral theorem.  In particular the
rationals `33176672073940954 / 10^16` and `2109916264174742 / 10^15` are
*decimal approximations* (with the rounding direction chosen in the brief) to
`vartheta(C7) = 7 cos (pi/7) / (1 + cos (pi/7))` and `1 + sec (pi/7)`
respectively; this file does not assert that either transcendental number
equals, or is bounded by, the corresponding rational.  What is proved here is
the exact `ℚ` arithmetic that the gate compares, plus the purely algebraic
complement-squeeze implication over `ℚ`.

All inequalities below were independently checked with exact integer /
`fractions.Fraction` arithmetic in `verify_thresholds.py` before being stated.
-/

namespace GateThresholdArithmetic

/-! ## 1. `√5` rational brackets (Gate 2: `φ(C5) ≥ √5`) -/

/-- The 15-decimal lower rational bracket: `(2236067977499789 / 10^15)^2 < 5`. -/
theorem sqrt5_15dp_lower_sq_lt_five :
    ((2236067977499789 : ℚ) / (10 : ℚ) ^ 15) ^ 2 < 5 := by
  norm_num

/-- The 15-decimal upper rational bracket: `5 < (2236067977499790 / 10^15)^2`. -/
theorem sqrt5_15dp_upper_sq_gt_five :
    5 < ((2236067977499790 : ℚ) / (10 : ℚ) ^ 15) ^ 2 := by
  norm_num

/-- Bundled 15-decimal `√5` bracket demanded by the assignment. -/
theorem gate2_sqrt5_15dp_bracket :
    ((2236067977499789 : ℚ) / (10 : ℚ) ^ 15) ^ 2 < 5 ∧
      5 < ((2236067977499790 : ℚ) / (10 : ℚ) ^ 15) ^ 2 :=
  ⟨sqrt5_15dp_lower_sq_lt_five, sqrt5_15dp_upper_sq_gt_five⟩

/-- A tighter 18-decimal lower bracket: `(2236067977499789696 / 10^18)^2 < 5`. -/
theorem sqrt5_18dp_lower_sq_lt_five :
    ((2236067977499789696 : ℚ) / (10 : ℚ) ^ 18) ^ 2 < 5 := by
  norm_num

/-- A tighter 18-decimal upper bracket: `5 < (2236067977499789697 / 10^18)^2`. -/
theorem sqrt5_18dp_upper_sq_gt_five :
    5 < ((2236067977499789697 : ℚ) / (10 : ℚ) ^ 18) ^ 2 := by
  norm_num

/-- Bundled 18-decimal `√5` bracket (strictly tighter than the 15-decimal one). -/
theorem gate2_sqrt5_18dp_bracket :
    ((2236067977499789696 : ℚ) / (10 : ℚ) ^ 18) ^ 2 < 5 ∧
      5 < ((2236067977499789697 : ℚ) / (10 : ℚ) ^ 18) ^ 2 :=
  ⟨sqrt5_18dp_lower_sq_lt_five, sqrt5_18dp_upper_sq_gt_five⟩

/-- A looser 12-decimal lower bracket: `(2236067977499 / 10^12)^2 < 5`. -/
theorem sqrt5_12dp_lower_sq_lt_five :
    ((2236067977499 : ℚ) / (10 : ℚ) ^ 12) ^ 2 < 5 := by
  norm_num

/-- A looser 12-decimal upper bracket: `5 < (2236067977500 / 10^12)^2`. -/
theorem sqrt5_12dp_upper_sq_gt_five :
    5 < ((2236067977500 : ℚ) / (10 : ℚ) ^ 12) ^ 2 := by
  norm_num

/-- The 15-decimal bracket refines the 12-decimal bracket on the lower side. -/
theorem sqrt5_12dp_lt_15dp_lower :
    ((2236067977499 : ℚ) / (10 : ℚ) ^ 12) <
      ((2236067977499789 : ℚ) / (10 : ℚ) ^ 15) := by
  norm_num

/-- The 15-decimal lower endpoint is strictly below its upper endpoint. -/
theorem sqrt5_15dp_lower_lt_upper :
    ((2236067977499789 : ℚ) / (10 : ℚ) ^ 15) <
      ((2236067977499790 : ℚ) / (10 : ℚ) ^ 15) := by
  norm_num

/-- The 18-decimal lower bracket refines the 15-decimal lower bracket. -/
theorem sqrt5_15dp_lower_lt_18dp_lower :
    ((2236067977499789 : ℚ) / (10 : ℚ) ^ 15) <
      ((2236067977499789696 : ℚ) / (10 : ℚ) ^ 18) := by
  norm_num

/-- The 18-decimal upper bracket refines the 15-decimal upper bracket. -/
theorem sqrt5_18dp_upper_lt_15dp_upper :
    ((2236067977499789697 : ℚ) / (10 : ℚ) ^ 18) <
      ((2236067977499790 : ℚ) / (10 : ℚ) ^ 15) := by
  norm_num

/-- The 15-decimal upper bracket stays below the loose 12-decimal upper bracket. -/
theorem sqrt5_15dp_upper_lt_12dp_upper :
    ((2236067977499790 : ℚ) / (10 : ℚ) ^ 15) <
      ((2236067977500 : ℚ) / (10 : ℚ) ^ 12) := by
  norm_num

/-! ## 2. `vartheta(C7)` decimal rational `33176672073940954 / 10^16` -/

/-- The decimal rational is positive. -/
theorem varthetaDec_pos :
    (0 : ℚ) < (33176672073940954 : ℚ) / (10 : ℚ) ^ 16 := by
  norm_num

/-- `33176672073940954 / 10^16 > 3.3176672073940 = 33176672073940 / 10^13`. -/
theorem varthetaDec_gt_13dp :
    ((33176672073940 : ℚ) / (10 : ℚ) ^ 13) <
      ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) := by
  norm_num

/-- `33176672073940954 / 10^16 < 33176672073941 / 10^13 = 3.3176672073941`. -/
theorem varthetaDec_lt_13dp :
    ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) <
      ((33176672073941 : ℚ) / (10 : ℚ) ^ 13) := by
  norm_num

/-- `33176672073940954 / 10^16 > 3317667207394095 / 10^15 = 3.317667207394095`. -/
theorem varthetaDec_gt_15dp :
    ((3317667207394095 : ℚ) / (10 : ℚ) ^ 15) <
      ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) := by
  norm_num

/-- `33176672073940954 / 10^16 < 3317667207394096 / 10^15 = 3.317667207394096`. -/
theorem varthetaDec_lt_15dp :
    ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) <
      ((3317667207394096 : ℚ) / (10 : ℚ) ^ 15) := by
  norm_num

/-- Bundled 15-decimal bracket around the 16-digit decimal rational. -/
theorem gate3_varthetaDec_15dp_bracket :
    ((3317667207394095 : ℚ) / (10 : ℚ) ^ 15) <
        ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ∧
      ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) <
        ((3317667207394096 : ℚ) / (10 : ℚ) ^ 15) :=
  ⟨varthetaDec_gt_15dp, varthetaDec_lt_15dp⟩

/-- Exact reduced square of the decimal rational. -/
theorem varthetaDec_sq_eq :
    ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 2 =
      (275172892475453390479360169607529 : ℚ) /
        (25000000000000000000000000000000 : ℚ) := by
  norm_num

/-- Exact reduced cube of the decimal rational. -/
theorem varthetaDec_cube_eq :
    ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 3 =
      (4564660408647965685898050195755883306935249921333 : ℚ) /
        (125000000000000000000000000000000000000000000000 : ℚ) := by
  norm_num

/-- Square comparison: `11 < (33176672073940954 / 10^16)^2`. -/
theorem varthetaDec_sq_gt_eleven :
    (11 : ℚ) < ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 2 := by
  norm_num

/-- Square comparison: `(33176672073940954 / 10^16)^2 < 11.01 = 1101 / 100`. -/
theorem varthetaDec_sq_lt_eleven_01 :
    ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 2 < (1101 : ℚ) / 100 := by
  norm_num

/-- Tight square comparison: `11.006915 = 11006915 / 10^6 < v^2`. -/
theorem varthetaDec_sq_gt_tight :
    (11006915 : ℚ) / (10 : ℚ) ^ 6 <
      ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 2 := by
  norm_num

/-- Tight square comparison: `v^2 < 11006916 / 10^6 = 11.006916`. -/
theorem varthetaDec_sq_lt_tight :
    ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 2 <
      (11006916 : ℚ) / (10 : ℚ) ^ 6 := by
  norm_num

/-- Cube comparison: `36 < (33176672073940954 / 10^16)^3`. -/
theorem varthetaDec_cube_gt_36 :
    (36 : ℚ) < ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 3 := by
  norm_num

/-- Cube comparison: `(33176672073940954 / 10^16)^3 < 37`. -/
theorem varthetaDec_cube_lt_37 :
    ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 3 < 37 := by
  norm_num

/-- Tight cube comparison: `36.517 = 36517 / 1000 < v^3`. -/
theorem varthetaDec_cube_gt_tight :
    (36517 : ℚ) / (10 : ℚ) ^ 3 <
      ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 3 := by
  norm_num

/-- Tight cube comparison: `v^3 < 36518 / 1000 = 36.518`. -/
theorem varthetaDec_cube_lt_tight :
    ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 3 <
      (36518 : ℚ) / (10 : ℚ) ^ 3 := by
  norm_num

/-- Bundled square bracket for the decimal rational. -/
theorem gate3_varthetaDec_sq_bracket :
    (11006915 : ℚ) / (10 : ℚ) ^ 6 <
        ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 2 ∧
      ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 2 <
        (11006916 : ℚ) / (10 : ℚ) ^ 6 :=
  ⟨varthetaDec_sq_gt_tight, varthetaDec_sq_lt_tight⟩

/-- Bundled cube bracket for the decimal rational. -/
theorem gate3_varthetaDec_cube_bracket :
    (36517 : ℚ) / (10 : ℚ) ^ 3 <
        ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 3 ∧
      ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ^ 3 <
        (36518 : ℚ) / (10 : ℚ) ^ 3 :=
  ⟨varthetaDec_cube_gt_tight, varthetaDec_cube_lt_tight⟩

/-! ## 3. `1 + sec(pi/7)` decimal rational `2109916264174742 / 10^15` -/

/-- The decimal rational is positive. -/
theorem secDec_pos :
    (0 : ℚ) < (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 := by
  norm_num

/-- `2.109916264174741 = 2109916264174741 / 10^15 < 2109916264174742 / 10^15`. -/
theorem secDec_gt_lower :
    (2109916264174741 : ℚ) / (10 : ℚ) ^ 15 <
      (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 := by
  norm_num

/-- `2109916264174742 / 10^15 < 2109916264174743 / 10^15 = 2.109916264174743`. -/
theorem secDec_lt_upper :
    (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 <
      (2109916264174743 : ℚ) / (10 : ℚ) ^ 15 := by
  norm_num

/-- Coarse lower bracket: `2.1099 = 21099 / 10000 < s`. -/
theorem secDec_gt_coarse :
    (21099 : ℚ) / (10 : ℚ) ^ 4 < (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 := by
  norm_num

/-- Coarse upper bracket: `s < 211 / 100 = 2.11`. -/
theorem secDec_lt_coarse :
    (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 < (211 : ℚ) / 100 := by
  norm_num

/-- Bundled 15-decimal bracket around the `1 + sec(pi/7)` decimal rational. -/
theorem gate3_secDec_15dp_bracket :
    (2109916264174741 : ℚ) / (10 : ℚ) ^ 15 <
        (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 ∧
      (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 <
        (2109916264174743 : ℚ) / (10 : ℚ) ^ 15 :=
  ⟨secDec_gt_lower, secDec_lt_upper⟩

/-! ## 4. Complement squeeze arithmetic -/

/-- Exact reduced value: `7 / (33176672073940954 / 10^16) = 35000000000000000 / 16588336036970477`. -/
theorem complement_squeeze_identity :
    7 / ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) =
      (35000000000000000 : ℚ) / 16588336036970477 := by
  norm_num

/-- The requested strict squeeze inequality:
`7 / (33176672073940954 / 10^16) > 2109916264174742 / 10^15`. -/
theorem complement_squeeze_strict :
    (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 <
      7 / ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) := by
  norm_num

/-- The same squeeze also stays below the next 15-decimal rational. -/
theorem complement_squeeze_upper :
    7 / ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) <
      (2109916264174743 : ℚ) / (10 : ℚ) ^ 15 := by
  norm_num

/-- Cross-multiplied form: `s * v < 7` for the two decimal rationals. -/
theorem secDec_mul_varthetaDec_lt_seven :
    ((2109916264174742 : ℚ) / (10 : ℚ) ^ 15) *
        ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) < 7 := by
  norm_num

/-- Bundled complement-squeeze arithmetic (`s < 7 / v < s + 10^-15`). -/
theorem gate3_complement_squeeze :
    (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 <
        7 / ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) ∧
      7 / ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) <
        (2109916264174743 : ℚ) / (10 : ℚ) ^ 15 :=
  ⟨complement_squeeze_strict, complement_squeeze_upper⟩

/-- Algebraic squeeze for arbitrary rationals: if `0 < a < varthetaDec(F)`
and `7 ≤ a * b`, then `b > secDec(F)`.  This is the exact rational content of
the gate's complement-duality implication
`φ(C7) < vartheta(C7) ⟹ φ(Cbar7) > 1 + sec(pi/7)`
when the two transcendental thresholds are replaced by their decimal
rationals.  No claim is made here that those rationals equal the
transcendental constants. -/
theorem complement_squeeze_conditional {a b : ℚ} (ha : 0 < a)
    (ha_lt : a < (33176672073940954 : ℚ) / (10 : ℚ) ^ 16)
    (hdual : (7 : ℚ) ≤ a * b) :
    (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 < b := by
  have hsecpos :
      (0 : ℚ) < (2109916264174742 : ℚ) / (10 : ℚ) ^ 15 := by
    norm_num
  have hkey :
      ((2109916264174742 : ℚ) / (10 : ℚ) ^ 15) *
          ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) < 7 := by
    norm_num
  have hstep :
      ((2109916264174742 : ℚ) / (10 : ℚ) ^ 15) * a < 7 := by
    have hmul :
        ((2109916264174742 : ℚ) / (10 : ℚ) ^ 15) * a <
          ((2109916264174742 : ℚ) / (10 : ℚ) ^ 15) *
            ((33176672073940954 : ℚ) / (10 : ℚ) ^ 16) :=
      mul_lt_mul_of_pos_left ha_lt hsecpos
    exact lt_trans hmul hkey
  have hlt :
      ((2109916264174742 : ℚ) / (10 : ℚ) ^ 15) <
        7 / a := by
    rw [lt_div_iff₀ ha]
    exact hstep
  have hle : (7 : ℚ) / a ≤ b := by
    rw [div_le_iff₀ ha]
    simpa [mul_comm] using hdual
  exact lt_of_lt_of_le hlt hle

/-! ## 5. Species 1 local-conditioning baseline `(3/7)^d` for `d = 4,5,6,7` -/

/-- Exact rational baseline at `d = 4`: `(3/7)^4 = 81 / 2401`. -/
theorem species1_baseline_d4 :
    ((3 : ℚ) / 7) ^ 4 = (81 : ℚ) / 2401 := by
  norm_num

/-- Exact rational baseline at `d = 5`: `(3/7)^5 = 243 / 16807`. -/
theorem species1_baseline_d5 :
    ((3 : ℚ) / 7) ^ 5 = (243 : ℚ) / 16807 := by
  norm_num

/-- Exact rational baseline at `d = 6`: `(3/7)^6 = 729 / 117649`. -/
theorem species1_baseline_d6 :
    ((3 : ℚ) / 7) ^ 6 = (729 : ℚ) / 117649 := by
  norm_num

/-- Exact rational baseline at `d = 7`: `(3/7)^7 = 2187 / 823543`. -/
theorem species1_baseline_d7 :
    ((3 : ℚ) / 7) ^ 7 = (2187 : ℚ) / 823543 := by
  norm_num

/-- The Species 1 baselines are strictly positive rationals. -/
theorem species1_baselines_pos :
    (0 : ℚ) < ((3 : ℚ) / 7) ^ 4 ∧
      (0 : ℚ) < ((3 : ℚ) / 7) ^ 5 ∧
        (0 : ℚ) < ((3 : ℚ) / 7) ^ 6 ∧
          (0 : ℚ) < ((3 : ℚ) / 7) ^ 7 := by
  norm_num

/-! ## Axiom audit (kernel axioms only) -/

#print axioms GateThresholdArithmetic.sqrt5_15dp_lower_sq_lt_five
#print axioms GateThresholdArithmetic.sqrt5_15dp_upper_sq_gt_five
#print axioms GateThresholdArithmetic.gate2_sqrt5_15dp_bracket
#print axioms GateThresholdArithmetic.sqrt5_18dp_lower_sq_lt_five
#print axioms GateThresholdArithmetic.sqrt5_18dp_upper_sq_gt_five
#print axioms GateThresholdArithmetic.gate2_sqrt5_18dp_bracket
#print axioms GateThresholdArithmetic.sqrt5_12dp_lower_sq_lt_five
#print axioms GateThresholdArithmetic.sqrt5_12dp_upper_sq_gt_five
#print axioms GateThresholdArithmetic.sqrt5_12dp_lt_15dp_lower
#print axioms GateThresholdArithmetic.sqrt5_15dp_lower_lt_upper
#print axioms GateThresholdArithmetic.sqrt5_15dp_lower_lt_18dp_lower
#print axioms GateThresholdArithmetic.sqrt5_18dp_upper_lt_15dp_upper
#print axioms GateThresholdArithmetic.sqrt5_15dp_upper_lt_12dp_upper
#print axioms GateThresholdArithmetic.varthetaDec_pos
#print axioms GateThresholdArithmetic.varthetaDec_gt_13dp
#print axioms GateThresholdArithmetic.varthetaDec_lt_13dp
#print axioms GateThresholdArithmetic.varthetaDec_gt_15dp
#print axioms GateThresholdArithmetic.varthetaDec_lt_15dp
#print axioms GateThresholdArithmetic.gate3_varthetaDec_15dp_bracket
#print axioms GateThresholdArithmetic.varthetaDec_sq_eq
#print axioms GateThresholdArithmetic.varthetaDec_cube_eq
#print axioms GateThresholdArithmetic.varthetaDec_sq_gt_eleven
#print axioms GateThresholdArithmetic.varthetaDec_sq_lt_eleven_01
#print axioms GateThresholdArithmetic.varthetaDec_sq_gt_tight
#print axioms GateThresholdArithmetic.varthetaDec_sq_lt_tight
#print axioms GateThresholdArithmetic.varthetaDec_cube_gt_36
#print axioms GateThresholdArithmetic.varthetaDec_cube_lt_37
#print axioms GateThresholdArithmetic.varthetaDec_cube_gt_tight
#print axioms GateThresholdArithmetic.varthetaDec_cube_lt_tight
#print axioms GateThresholdArithmetic.gate3_varthetaDec_sq_bracket
#print axioms GateThresholdArithmetic.gate3_varthetaDec_cube_bracket
#print axioms GateThresholdArithmetic.secDec_pos
#print axioms GateThresholdArithmetic.secDec_gt_lower
#print axioms GateThresholdArithmetic.secDec_lt_upper
#print axioms GateThresholdArithmetic.secDec_gt_coarse
#print axioms GateThresholdArithmetic.secDec_lt_coarse
#print axioms GateThresholdArithmetic.gate3_secDec_15dp_bracket
#print axioms GateThresholdArithmetic.complement_squeeze_identity
#print axioms GateThresholdArithmetic.complement_squeeze_strict
#print axioms GateThresholdArithmetic.complement_squeeze_upper
#print axioms GateThresholdArithmetic.secDec_mul_varthetaDec_lt_seven
#print axioms GateThresholdArithmetic.gate3_complement_squeeze
#print axioms GateThresholdArithmetic.complement_squeeze_conditional
#print axioms GateThresholdArithmetic.species1_baseline_d4
#print axioms GateThresholdArithmetic.species1_baseline_d5
#print axioms GateThresholdArithmetic.species1_baseline_d6
#print axioms GateThresholdArithmetic.species1_baseline_d7
#print axioms GateThresholdArithmetic.species1_baselines_pos

end GateThresholdArithmetic
