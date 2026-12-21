import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Exact record arithmetic certificates (`ShannonC7.RecordArithmetic`)

Mathlib-only exact integer/rational certificates extracted while inventorying the
ordinary verifier engines and world-record modules
`TrieVerifier`, `ValidTuple`, `HeteroLayered`, `LayeredSubstLower`, `ComplementLower`,
`ContinuousTorusAndCatalytic`, `LinearPrimeCayley`, `Stage20Records`,
`Stage21Records`, and `Stage21C2Records`.

Every theorem below is a closed `ℕ`, `ℚ`, or `ℝ` comparison/identity verified by pure
kernel `norm_num` only (no forbidden tactics or extra axioms).  Together they
certify:

* finite-power primal record improvements and exact gaps (`d = 8, 9, 18, 19, 20`);
* the exact weight × fibre-size lift identities that produce those records;
* the complement lower-bound numerator improvements and integer power comparisons
  against the Bohman–Holzman `17^(1/4)` and `35^(1/5)` benchmarks;
* exact integer-cube certificates for `7^(1/3)` (the linear Shannon capacity of
  `C₇ᶜ`), including its strict separation from the `C₇ᶜ` nonlinear lower bounds;
* the four arithmetic inequalities behind the Stage-21 dual clique-cover pincer.

Theorems are in the root namespace so their names are stable for downstream citation;
`#print axioms` output is captured in `RecordArithmetic.lean.compile.log`.
-/

/-! ## 1. Finite-power primal record progressions -/

/-- `Stage21Records` improves `Pow8Lower`: `12,119 < 12,143`. -/
theorem record_pow8_improvement : 12119 < 12143 := by norm_num

/-- `Stage21Records`/`Stage21C2Records` upgrade the `d = 9` record: `39,652 < 39,676 < 39,684`. -/
theorem record_pow9_hierarchy : 39652 < 39676 ∧ 39676 < 39684 := by norm_num

/-- `Stage21C2Records` improves the `d = 18` record over `Pow15to19Lower`. -/
theorem record_pow18_improvement : 1638223423 < 1643048719 := by norm_num

/-- Exact `d = 18` gain: `1,643,048,719 - 1,638,223,423 = 4,825,296`. -/
theorem record_pow18_gap : 1643048719 - 1638223423 = 4825296 := by norm_num

/-- `Stage21C2Records` improves the `d = 19` record over `Pow15to19Lower`. -/
theorem record_pow19_improvement : 5352795852 < 5359696580 := by norm_num

/-- Exact `d = 19` gain: `5,359,696,580 - 5,352,795,852 = 6,900,728`. -/
theorem record_pow19_gap : 5359696580 - 5352795852 = 6900728 := by norm_num

/-- Wave-26 `C21(R10A, baseR5, baseR5)` improves the `d = 20` record. -/
theorem record_pow20_improvement : 18184254657 < 18184849857 := by norm_num

/-- Exact `d = 20` gain: `18,184,849,857 - 18,184,254,657 = 595,200`. -/
theorem record_pow20_gap : 18184849857 - 18184254657 = 595200 := by norm_num

/-! ## 2. Exact lift arithmetic producing the finite-power records -/

/-- `baseR5` weights `(359, 341, 8, 8, 26)` paired with the `d = 8` witness fibres
`(28, 5, 10, 22, 5)` produce `12,143`. -/
theorem record_pow8_lift_arithmetic :
    359 * 28 + 341 * 5 + 8 * (10 + 22) + 26 * 5 = 12143 := by norm_num

/-- Same lift with `Stage21Records` `d = 9` witness `(101, 7, 60, 46, 7)` produces `39,676`. -/
theorem record_pow9_s21_lift_arithmetic :
    359 * 101 + 341 * 7 + 8 * (60 + 46) + 26 * 7 = 39676 := by norm_num

/-- Same lift with `Stage21C2Records` gauge-fixed `(95, 13, 64, 37, 13)` witness produces `39,684`. -/
theorem record_pow9_s21c2_lift_arithmetic :
    359 * 95 + 341 * 13 + 8 * (64 + 37) + 26 * 13 = 39684 := by norm_num

/-- `s15SepP0` weights paired with the `d = 18` witness `(28, 5, 10, 22, 5)` produce
`1,643,048,719`. -/
theorem record_pow18_lift_arithmetic :
    46990439 * 28 + 41253285 * 5 + 2504616 * (10 + 22) + 8180458 * 5 = 1643048719 := by
  norm_num

/-- `s15SepP0` weights paired with the `d = 19` witness `(95, 13, 64, 37, 13)` produce
`5,359,696,580`. -/
theorem record_pow19_lift_arithmetic :
    46990439 * 95 + 41253285 * 13 + 2504616 * (64 + 37) + 8180458 * 13 = 5359696580 := by
  norm_num

/-- `ComplementLower`'s `d = 5` witness count `35` beats the earlier `d = 4` count `17`'s
root benchmark: `17^5 < 35^4`. -/
theorem complement_35_beats_bh : 17 ^ 5 < 35 ^ 4 := by norm_num

/-! ## 3. Complement lower-bound constants -/

/-- The Stage-20 complement numerator improves the baseline numerator at common
denominator `10^15`: `2,036,699,207,167,477 < 2,056,599,295,491,104`. -/
theorem complement_lower_s20_numerator_improvement :
    2036699207167477 < 2056599295491104 := by norm_num

/-- Exact numerator gain at denominator `10^15`:
`2,056,599,295,491,104 - 2,036,699,207,167,477 = 19,900,088,323,627`. -/
theorem complement_lower_s20_gap :
    2056599295491104 - 2036699207167477 = 19900088323627 := by norm_num

/-- Exact rational comparison of the two certified complement lower bounds. -/
theorem complement_lower_rat_strict_improvement :
    ((2036699207167477 : ℚ) / 1000000000000000) <
      ((2056599295491104 : ℚ) / 1000000000000000) := by norm_num

/-- `ComplementLower`'s baseline lower bound exceeds `17^(1/4)` (fourth-power certificate). -/
theorem complement_baseline_gt_bh_pow4 :
    17 * (1000000000000000 : ℕ) ^ 4 < 2036699207167477 ^ 4 := by norm_num

/-- `ComplementLower`'s baseline lower bound exceeds `35^(1/5)` (fifth-power certificate). -/
theorem complement_baseline_gt_35_pow5 :
    35 * (1000000000000000 : ℕ) ^ 5 < 2036699207167477 ^ 5 := by norm_num

/-- `Stage20Records`'s upgraded lower bound exceeds `17^(1/4)`. -/
theorem complement_s20_gt_bh_pow4 :
    17 * (1000000000000000 : ℕ) ^ 4 < 2056599295491104 ^ 4 := by norm_num

/-- `Stage20Records`'s upgraded lower bound exceeds `35^(1/5)`. -/
theorem complement_s20_gt_35_pow5 :
    35 * (1000000000000000 : ℕ) ^ 5 < 2056599295491104 ^ 5 := by norm_num

/-! ## 4. `7^(1/3)` comparisons via exact integer cubes -/

/-- Rational bracket from integer cubes: `19/10 < 7^(1/3) < 1913/1000`. -/
theorem seven_cuberoot_rational_bracket :
    19 ^ 3 < 7 * 100 ^ 3 ∧ 7 * 1000 ^ 3 < 1913 ^ 3 := by norm_num

/-- Upper bound `7^(1/3) < 2` via `7 < 2^3`. -/
theorem seven_cuberoot_upper_two : 7 < 2 ^ 3 := by norm_num

/-- Exact cube certificate: the `ComplementLower` rational bound is strictly above
`7^(1/3)`, i.e. `7 * 10^45 < 2,036,699,207,167,477^3`. -/
theorem complement_baseline_cube_gt_seven :
    7 * (1000000000000000 : ℕ) ^ 3 < 2036699207167477 ^ 3 := by norm_num

/-- Exact cube certificate for the Stage-20 complement bound. -/
theorem complement_s20_cube_gt_seven :
    7 * (1000000000000000 : ℕ) ^ 3 < 2056599295491104 ^ 3 := by norm_num

/-- Real-valued form: `Θ_lin(C₇ᶜ) = 7^(1/3)` is strictly below the `ComplementLower`
rational lower bound for `Θ(C₇ᶜ)`. -/
theorem seven_cuberoot_lt_complement_baseline :
    (7 : ℝ) ^ ((1 : ℝ) / 3) < (2036699207167477 : ℝ) / 1000000000000000 := by
  rw [show (1 : ℝ) / 3 = (3 : ℝ)⁻¹ by norm_num]
  rw [Real.rpow_inv_lt_iff_of_pos (by norm_num) (by positivity) (by norm_num)]
  norm_num

/-- Real-valued form for the Stage-20 complement lower bound. -/
theorem seven_cuberoot_lt_complement_s20 :
    (7 : ℝ) ^ ((1 : ℝ) / 3) < (2056599295491104 : ℝ) / 1000000000000000 := by
  rw [show (1 : ℝ) / 3 = (3 : ℝ)⁻¹ by norm_num]
  rw [Real.rpow_inv_lt_iff_of_pos (by norm_num) (by positivity) (by norm_num)]
  norm_num

/-- Real-valued rational bracket `19/10 < 7^(1/3) < 1913/1000`. -/
theorem nineteen_tenths_lt_seven_cuberoot :
    (19 : ℝ) / 10 < (7 : ℝ) ^ ((1 : ℝ) / 3) := by
  rw [show (1 : ℝ) / 3 = (3 : ℝ)⁻¹ by norm_num]
  rw [Real.lt_rpow_inv_iff_of_pos (by norm_num) (by norm_num) (by norm_num)]
  norm_num

theorem seven_cuberoot_lt_1913_thousandths :
    (7 : ℝ) ^ ((1 : ℝ) / 3) < (1913 : ℝ) / 1000 := by
  rw [show (1 : ℝ) / 3 = (3 : ℝ)⁻¹ by norm_num]
  rw [Real.rpow_inv_lt_iff_of_pos (by norm_num) (by positivity) (by norm_num)]
  norm_num

/-- Real-valued root comparison: the `ComplementLower` bound beats `17^(1/4)`. -/
theorem bh_root_lt_complement_baseline :
    (17 : ℝ) ^ ((1 : ℝ) / 4) < (2036699207167477 : ℝ) / 1000000000000000 := by
  rw [show (1 : ℝ) / 4 = (4 : ℝ)⁻¹ by norm_num]
  rw [Real.rpow_inv_lt_iff_of_pos (by norm_num) (by positivity) (by norm_num)]
  norm_num

/-- Real-valued root comparison: the `ComplementLower` bound beats `35^(1/5)`. -/
theorem thirtyfive_root_lt_complement_baseline :
    (35 : ℝ) ^ ((1 : ℝ) / 5) < (2036699207167477 : ℝ) / 1000000000000000 := by
  rw [show (1 : ℝ) / 5 = (5 : ℝ)⁻¹ by norm_num]
  rw [Real.rpow_inv_lt_iff_of_pos (by norm_num) (by positivity) (by norm_num)]
  norm_num

/-- Real-valued root comparison: the Stage-20 bound beats `17^(1/4)`. -/
theorem bh_root_lt_complement_s20 :
    (17 : ℝ) ^ ((1 : ℝ) / 4) < (2056599295491104 : ℝ) / 1000000000000000 := by
  rw [show (1 : ℝ) / 4 = (4 : ℝ)⁻¹ by norm_num]
  rw [Real.rpow_inv_lt_iff_of_pos (by norm_num) (by positivity) (by norm_num)]
  norm_num

/-- Real-valued root comparison: the Stage-20 bound beats `35^(1/5)`. -/
theorem thirtyfive_root_lt_complement_s20 :
    (35 : ℝ) ^ ((1 : ℝ) / 5) < (2056599295491104 : ℝ) / 1000000000000000 := by
  rw [show (1 : ℝ) / 5 = (5 : ℝ)⁻¹ by norm_num]
  rw [Real.rpow_inv_lt_iff_of_pos (by norm_num) (by positivity) (by norm_num)]
  norm_num

/-! ## 5. Stage-21 dual clique-cover pincer constants -/

/-- The four arithmetic inequalities of `Stage21Records.paley_pincer_below_1109`,
re-certified in Mathlib-only arithmetic. -/
theorem paley_clique_cover_pincer_arithmetic :
    ((7 * ((7 * 10) / 2)) / 2) ^ 2 < 17 * 1109 ∧
    ((7 * ((7 * 14) / 2)) / 2) ^ 2 < 29 * 1109 ∧
    ((7 * ((7 * 14) / 2)) / 2) ^ 2 < 37 * 1109 ∧
    ((7 * ((7 * 17) / 2)) / 2) ^ 2 < 41 * 1109 := by norm_num

/-! ## 6. Axiom audit -/

#print axioms record_pow8_improvement
#print axioms record_pow9_hierarchy
#print axioms record_pow18_improvement
#print axioms record_pow19_improvement
#print axioms record_pow20_improvement
#print axioms record_pow8_lift_arithmetic
#print axioms record_pow9_s21c2_lift_arithmetic
#print axioms record_pow18_lift_arithmetic
#print axioms record_pow19_lift_arithmetic
#print axioms complement_lower_s20_numerator_improvement
#print axioms complement_lower_rat_strict_improvement
#print axioms complement_baseline_gt_bh_pow4
#print axioms complement_baseline_gt_35_pow5
#print axioms seven_cuberoot_rational_bracket
#print axioms complement_baseline_cube_gt_seven
#print axioms seven_cuberoot_lt_complement_baseline
#print axioms thirtyfive_root_lt_complement_s20
#print axioms paley_clique_cover_pincer_arithmetic
