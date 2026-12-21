import Mathlib.Tactic.NormNum

/-!
# `FinitePowerArithmetic`: exact finite-power arithmetic certificates for `C₇`

Standalone Mathlib-only arithmetic companion to the finite-power record modules
(`SmallPowers`, `FinitePowerUpper`, `AlphaC7Cube`, `AlphaC7Quad`, `Pow6Lower`,
`Pow8Lower`, `Pow9Lower`, `Pow20Lower`, `Pow15to19Lower`).  It deliberately
does **not** import those modules or `ShannonC7.Defs`, so it compiles in
isolation and carries no proof-search cost from the 29k-line record proofs.

What is certified here is arithmetic consistency of the named numbers from
`ShannonC7/Main.lean`, not the graph-theoretic lower/upper bounds themselves.
The graph-theoretic statements live in the imported-module theorems:

* `ShannonC7.alpha_c7_pow1`, `alpha_c7_pow2`, `alpha_c7_pow3` (exact values),
* `ShannonC7.alpha_c7_pow4_ge`, `alpha_c7_pow4_le_114`,
* `ShannonC7.alpha_c7_pow5_ge_367`, `alpha_c7_pow5_le_399`,
* `ShannonC7.alpha_c7_pow6_ge_1109`, `alpha_c7_pow8_ge_12119`,
  `alpha_c7_pow9_ge_39652`, `alpha_c7_pow10_ge_134753`,
  `alpha_c7_pow15_ge_49496279`, ..., `alpha_c7_pow20_ge_18184254657`,
* `ShannonC7.alpha_c7_pow20_ge_18184849857` (Wave 26 upgrade),
* and the Stage 21 upgrades `alpha_c7_pow8_ge_12143`,
  `alpha_c7_pow9_ge_39676`, `alpha_c7_pow9_ge_39684`,
  `alpha_c7_pow18_ge_1643048719`, `alpha_c7_pow19_ge_5359696580`.

Every fact below is first checked exactly in `check_arithmetic.py`; only true
facts are stated.  All proofs are pure kernel arithmetic via `norm_num`.
-/

namespace FinitePowerArithmetic

/-! ## 1. Exact sandwich consistency and upper-bound improvements -/

theorem pow4_lower_le_upper : (108 : ℕ) ≤ 114 := by norm_num

theorem pow5_lower_le_upper : (367 : ℕ) ≤ 399 := by norm_num

/-- The `AlphaC7Quad` upper bound `114` strictly improves the
`FinitePowerUpper` baseline `115`. -/
theorem pow4_upper_lt_baseline : (114 : ℕ) < 115 := by norm_num

/-- The `AlphaC7Quad` upper bound `399` strictly improves the
`FinitePowerUpper` baseline `401`. -/
theorem pow5_upper_lt_baseline : (399 : ℕ) < 401 := by norm_num

/-! ## 2. Strict chain of the named finite-power lower bounds -/

theorem pow4_lower_lt_pow5_lower : (108 : ℕ) < 367 := by norm_num

theorem pow5_lower_lt_pow6_lower : (367 : ℕ) < 1109 := by norm_num

theorem pow6_lower_lt_pow8_lower : (1109 : ℕ) < 12119 := by norm_num

theorem pow8_lower_lt_pow9_lower : (12119 : ℕ) < 39652 := by norm_num

theorem pow9_lower_lt_pow10_lower : (39652 : ℕ) < 134753 := by norm_num

theorem pow10_lower_lt_pow15_lower : (134753 : ℕ) < 49496279 := by norm_num

theorem pow15_lower_lt_pow16_lower : (49496279 : ℕ) < 150928469 := by norm_num

theorem pow16_lower_lt_pow17_lower : (150928469 : ℕ) < 499837158 := by norm_num

theorem pow17_lower_lt_pow18_lower : (499837158 : ℕ) < 1638223423 := by norm_num

theorem pow18_lower_lt_pow19_lower : (1638223423 : ℕ) < 5352795852 := by norm_num

theorem pow19_lower_lt_pow20_lower : (5352795852 : ℕ) < 18184254657 := by norm_num

/-- The Wave 26 twentieth-power record strictly improves the `Pow20Lower` record. -/
theorem pow20_w26_strict_improvement : (18184254657 : ℕ) < 18184849857 := by norm_num

/-! ## 3. Stage 21 incremental upgrades -/

theorem pow8_s21_improves : (12119 : ℕ) < 12143 := by norm_num

theorem pow9_s21_improves : (39652 : ℕ) < 39676 := by norm_num

theorem pow9_s21c2_improves : (39676 : ℕ) < 39684 := by norm_num

theorem pow18_s21c2_improves : (1638223423 : ℕ) < 1643048719 := by norm_num

theorem pow19_s21c2_improves : (5352795852 : ℕ) < 5359696580 := by norm_num

/-! ## 4. Exact small-power relations (`α(C₇^⊠1) = 3` and supermultiplicativity) -/

/-- `α(C₇^⊠2) = 10` is strictly larger than `α(C₇)^2 = 3^2 = 9`. -/
theorem pow1_sq_lt_pow2 : (3 : ℕ) ^ 2 < 10 := by norm_num

theorem pow2_mul_pow1_lt_pow3 : (10 : ℕ) * 3 < 33 := by norm_num

theorem pow3_mul_pow1_lt_pow4 : (33 : ℕ) * 3 < 108 := by norm_num

theorem pow4_mul_pow1_lt_pow5 : (108 : ℕ) * 3 < 367 := by norm_num

/-- `α(C₇^⊠6) ≥ 1109` strictly surpasses `3 × α(C₇^⊠5) ≥ 3 × 367 = 1101`. -/
theorem pow5_mul_pow1_lt_pow6 : (367 : ℕ) * 3 < 1109 := by norm_num

theorem pow2_mul_pow3_lt_pow5 : (10 : ℕ) * 33 < 367 := by norm_num

theorem pow3_sq_lt_pow6 : (33 : ℕ) ^ 2 < 1109 := by norm_num

theorem pow4_sq_lt_pow8 : (108 : ℕ) ^ 2 < 12119 := by norm_num

theorem pow5_sq_lt_pow10 : (367 : ℕ) ^ 2 < 134753 := by norm_num

theorem pow10_sq_lt_pow20 : (134753 : ℕ) ^ 2 < 18184254657 := by norm_num

theorem pow15_beats_pow5_cube : (367 : ℕ) ^ 3 < 49496279 := by norm_num

theorem pow16_beats_pow8_sq : (12119 : ℕ) ^ 2 < 150928469 := by norm_num

theorem pow18_beats_pow6_cube : (1109 : ℕ) ^ 3 < 1638223423 := by norm_num

theorem pow20_beats_pow4_fifth : (108 : ℕ) ^ 5 < 18184254657 := by norm_num

theorem pow20_w26_beats_pow10_sq : (134753 : ℕ) ^ 2 < 18184849857 := by norm_num

theorem trivial_pow6_lt_record : (3 : ℕ) ^ 6 < 1109 := by norm_num

theorem trivial_pow8_lt_record : (3 : ℕ) ^ 8 < 12119 := by norm_num

theorem trivial_pow20_lt_record : (3 : ℕ) ^ 20 < 18184254657 := by norm_num

/-! ## 5. Exact rational root certificates -/

/-- `(316/100)^2 = 9.9856 < 10 = α(C₇^⊠2)`, a rational lower bound on
`α(C₇^⊠2)^(1/2)`. -/
theorem pow2_root_rational_cert : ((316 : ℚ) / 100) ^ 2 < (10 : ℚ) := by norm_num

/-- `(318/100)^3 < 33 = α(C₇^⊠3)`. -/
theorem pow3_root_rational_cert : ((318 : ℚ) / 100) ^ 3 < (33 : ℚ) := by norm_num

/-- `(16/5)^4 < 108 ≤ α(C₇^⊠4)`. -/
theorem pow4_root_rational_cert : ((16 : ℚ) / 5) ^ 4 < (108 : ℚ) := by
  norm_num

/-- Exact rational certificate for the `c7_lower_polak_schrijver` decimal
`325786596 / 100000000`: its fifth power is `< 367 ≤ α(C₇^⊠5)`. -/
theorem pow5_polak_schrijver_rational_cert :
    ((325786596 : ℚ) / 100000000) ^ 5 < (367 : ℚ) := by
  norm_num

/-- Cross-multiplied `ℕ` form of the rational fifth-root certificate. -/
theorem pow5_polak_schrijver_cross_mul :
    (325786596 : ℕ) ^ 5 < 367 * 100000000 ^ 5 := by
  norm_num

/-! ## 6. Combined entry points -/

/-- Combined integer summary of the main finite-power relations. -/
theorem finite_power_integer_summary :
    (108 : ℕ) ≤ 114 ∧ (367 : ℕ) ≤ 399 ∧ (1109 : ℕ) < 12119 ∧
    (18184254657 : ℕ) < 18184849857 ∧ (3 : ℕ) ^ 2 < 10 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> norm_num

/-- Combined rational summary: exact rational lower bound certificates. -/
theorem finite_power_rational_summary :
    ((316 : ℚ) / 100) ^ 2 < (10 : ℚ) ∧
    ((318 : ℚ) / 100) ^ 3 < (33 : ℚ) ∧
    ((16 : ℚ) / 5) ^ 4 < (108 : ℚ) ∧
    ((325786596 : ℚ) / 100000000) ^ 5 < (367 : ℚ) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

/-! ## 7. Axiom audit -/

#print axioms pow4_lower_le_upper
#print axioms pow20_w26_strict_improvement
#print axioms pow1_sq_lt_pow2
#print axioms pow5_polak_schrijver_rational_cert
#print axioms finite_power_integer_summary
#print axioms finite_power_rational_summary

end FinitePowerArithmetic
