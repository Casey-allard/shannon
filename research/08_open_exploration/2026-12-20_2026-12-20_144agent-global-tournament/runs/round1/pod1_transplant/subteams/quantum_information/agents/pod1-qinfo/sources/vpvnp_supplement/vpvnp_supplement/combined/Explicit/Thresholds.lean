/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider (developed with Claude Code)
-/
import Paper.Rate
import Paper.Fields
import Paper.Approximate

/-!
# Explicit thresholds for the flat case

Anthropic's development "VP != VNP over every field" (repository anthropics/formal-math, folder `vp-vnp`,
commit 11b6c7e3c927df2658f513b6b68ea7f8929c62c5, Apache-2.0) states its flat-case lower bounds with an
existential threshold `∃ m₀`. Its proof of `Paper.rate_of_projection` chooses `m₀ = 2 ^ (200 * (κ + 3) ^ 3)`.
This file states the same bounds with that threshold written as a number.

* `rate_of_projection_explicit` follows `Paper.rate_of_projection`. Its proof is the proof body of
  `Paper.rate_of_projection` (file `Paper/Rate.lean`) after the line that chooses the witness, copied unchanged.
  It uses Anthropic's public lemma `Paper.exists_cube_root`.
* `flat_rate_complete_explicit` follows `Paper.flat_rate_complete`.
* `thm_flat_rate_explicit` follows `Paper.thm_flat_rate` (the permanent, κ = 3: threshold `2 ^ 43200`).
* `flat_rate_hc_explicit` follows `Paper.flat_rate_hc` (the Hamiltonian cycle polynomial, κ = 40: threshold
  `2 ^ 15901400`).
* `flat_rate_approx_complete_explicit` follows `Paper.flat_rate_approx_complete`.
* `thm_flat_rate_approx_explicit` and `flat_rate_hc_approx_explicit` are the versions for approximating
  circuits, obtained from `flat_rate_approx_complete_explicit` with `Paper.gridComplete_perm` and
  `Paper.gridComplete_hc`, as in `Paper.approx_rate_closed` and `Paper.thm_approx`.

The thresholds stay symbolic: only the exponents `200 * (3 + 3) ^ 3 = 43200` and `200 * (40 + 3) ^ 3 = 15901400`
are computed.
-/

namespace Explicit

open Finset Nc Nc.Price Nc.CaseI Ov Paper

/-- `Paper.rate_of_projection` with the threshold `2 ^ (200 * (κ + 3) ^ 3)` stated. The proof is the proof of
`Paper.rate_of_projection` after its first line. -/
theorem rate_of_projection_explicit (κ : ℕ) : ∀ P : ℕ → ℕ → Prop,
    (∀ k ℓ m s : ℕ, 2 ≤ k → 1 ≤ ℓ → 100 * √k ≤ (ℓ : ℝ) → κ * k ^ 3 * ℓ * 2 ^ (k * ℓ) ≤ m → P m s →
      (2 : ℝ) ^ ((ℓ : ℝ) * (k : ℝ) ^ (3 / 2 : ℝ) / 16) ≤ ((5 * s : ℕ) : ℝ)) →
    ∀ m ≥ 2 ^ (200 * (κ + 3) ^ 3), ∀ s, P m s → (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro P hP m hm s hs
  -- From here on the lines of `Paper.rate_of_projection` (Paper/Rate.lean, lines 342 to 407), unchanged.
  obtain ⟨B, hB⟩ : ∃ B, B = Nat.log 2 m := ⟨_, rfl⟩
  have hm0 : m ≠ 0 := by
    have : 1 ≤ 2 ^ (200 * (κ + 3) ^ 3) := Nat.one_le_two_pow
    omega
  have hB1 : 200 * (κ + 3) ^ 3 ≤ B := hB ▸ Nat.le_log_of_pow_le (by norm_num) hm
  obtain ⟨r, hr1, hr2⟩ := exists_cube_root B
  have hr : κ + 2 ≤ r := by
    by_contra hlt
    have : (r + 1) ^ 3 ≤ (κ + 3) ^ 3 := Nat.pow_le_pow_left (by omega) 3
    omega
  have hmL : 2 ^ B ≤ m := hB ▸ Nat.pow_log_le_self 2 hm0
  have hmU : m < 2 ^ (B + 1) := hB ▸ Nat.lt_pow_succ_log_self (by norm_num) m
  have hfit : κ * (r ^ 2) ^ 3 * (100 * r) * 2 ^ (r ^ 2 * (100 * r)) ≤ 2 ^ (200 * r ^ 3) := by
    have a1 : κ ≤ 2 ^ r := (Nat.lt_two_pow_self (n := κ)).le.trans (Nat.pow_le_pow_right (by norm_num) (by omega))
    have a2 : (r ^ 2) ^ 3 ≤ 2 ^ (6 * r) := by
      rw [← pow_mul, show (2 : ℕ) * 3 = 6 from rfl, Nat.mul_comm 6 r, pow_mul]
      exact Nat.pow_le_pow_left (Nat.lt_two_pow_self (n := r)).le 6
    have a3 : 100 * r ≤ 2 ^ (100 * r) := (Nat.lt_two_pow_self).le
    have h2 : κ * (r ^ 2) ^ 3 * (100 * r) ≤ 2 ^ (100 * r ^ 3) := by
      calc κ * (r ^ 2) ^ 3 * (100 * r) ≤ 2 ^ r * 2 ^ (6 * r) * 2 ^ (100 * r) :=
            Nat.mul_le_mul (Nat.mul_le_mul a1 a2) a3
        _ = 2 ^ (107 * r) := by rw [← pow_add, ← pow_add]; congr 1; ring
        _ ≤ _ := Nat.pow_le_pow_right (by norm_num) (by nlinarith [Nat.mul_le_mul hr hr])
    rw [show r ^ 2 * (100 * r) = 100 * r ^ 3 by ring]
    calc κ * (r ^ 2) ^ 3 * (100 * r) * 2 ^ (100 * r ^ 3) ≤ 2 ^ (100 * r ^ 3) * 2 ^ (100 * r ^ 3) :=
          Nat.mul_le_mul_right _ h2
      _ = _ := by rw [← pow_add]; congr 1; ring
  have hrR : (2 : ℝ) ≤ r := by exact_mod_cast (by omega : 2 ≤ r)
  have hsq : √((r ^ 2 : ℕ) : ℝ) = r := by push_cast; exact Real.sqrt_sq (by linarith)
  have hlow := hP (r ^ 2) (100 * r) m s (le_trans (by omega : 2 ≤ r) (Nat.le_self_pow (by norm_num) r)) (by omega)
    (by rw [hsq]; push_cast; exact le_rfl) (hfit.trans ((Nat.pow_le_pow_right (by norm_num) hr1).trans hmL)) hs
  have hs0 : (0 : ℝ) < s := by
    have := (Real.rpow_pos_of_pos (show (0 : ℝ) < 2 by norm_num) _).trans_le hlow
    push_cast at this
    linarith
  have hk0 : (0 : ℝ) < ((r ^ 2 : ℕ) : ℝ) := by push_cast; positivity
  rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, Real.rpow_add hk0, Real.rpow_one, ← Real.sqrt_eq_rpow, hsq] at hlow
  push_cast at hlow
  rw [← Real.le_logb_iff_rpow_le (by norm_num) (by positivity), Real.logb_mul (by norm_num) hs0.ne'] at hlow
  have h5 : Real.logb 2 5 ≤ 3 := by
    rw [Real.logb_le_iff_le_rpow (by norm_num) (by norm_num)]
    norm_num
  have hlM : Real.logb 2 m ≤ 1600 * (r : ℝ) ^ 3 := by
    have h1 : B + 1 ≤ 1600 * r ^ 3 := by
      have h2 : (r + 1) ^ 3 ≤ (2 * r) ^ 3 := Nat.pow_le_pow_left (by omega) 3
      rw [mul_pow] at h2
      omega
    have h3 : Real.logb 2 m ≤ ((B + 1 : ℕ) : ℝ) := by
      rw [Real.logb_le_iff_le_rpow (by norm_num) (by exact_mod_cast Nat.pos_of_ne_zero hm0), Real.rpow_natCast]
      exact_mod_cast hmU.le
    exact h3.trans (by exact_mod_cast h1)
  have hl0 : 0 ≤ Real.logb 2 m := Real.logb_nonneg (by norm_num) (by exact_mod_cast Nat.pos_of_ne_zero hm0)
  have hpow : Real.logb 2 m ^ (4 / 3 : ℝ) ≤ 1600 ^ 2 * (r : ℝ) ^ 4 := by
    refine (Real.rpow_le_rpow hl0 hlM (by norm_num)).trans ?_
    rw [Real.mul_rpow (by norm_num) (by positivity)]
    refine mul_le_mul ?_ (le_of_eq ?_) (by positivity) (by norm_num)
    · calc (1600 : ℝ) ^ (4 / 3 : ℝ) ≤ (1600 : ℝ) ^ ((2 : ℕ) : ℝ) :=
            Real.rpow_le_rpow_of_exponent_le (by norm_num) (by norm_num)
        _ = _ := Real.rpow_natCast _ 2
    · rw [← Real.rpow_natCast (r : ℝ) 3, ← Real.rpow_mul (by linarith)]
      norm_num
  have h4 : (16 : ℝ) ≤ (r : ℝ) ^ 4 := by
    calc (16 : ℝ) = 2 ^ 4 := by norm_num
      _ ≤ _ := pow_le_pow_left₀ (by norm_num) hrR 4
  rw [← Real.lt_logb_iff_rpow_lt (by norm_num) hs0, div_lt_iff₀ (by norm_num)]
  nlinarith

/-- The two exponents. -/
theorem exponent_perm : 200 * (3 + 3) ^ 3 = 43200 := by norm_num

theorem exponent_hc : 200 * (40 + 3) ^ 3 = 15901400 := by norm_num

/-- `Paper.flat_rate_complete` with the threshold `2 ^ (200 * (κ + 3) ^ 3)` stated. -/
theorem flat_rate_complete_explicit (κ : ℕ) : ∀ (K : Type) [Field K], Flat K →
    ∀ G : ∀ S : ℕ, MvPolynomial (Fin S × Fin S) K, GridComplete K G κ →
    ∀ m ≥ 2 ^ (200 * (κ + 3) ^ 3), ∀ s : ℕ, Computes (G m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro K _ hK G hG
  refine rate_of_projection_explicit κ _ fun k ℓ m s hk hℓ hℓk hm hs => prop_flat_rate hK hk hℓk ?_
  obtain ⟨E, hE, he⟩ := fkl_complete hG hk hℓ hm
  exact he ▸ hs.aeval E hE

/-- E2. `Paper.thm_flat_rate` (the permanent) with the threshold `2 ^ 43200` stated. -/
theorem thm_flat_rate_explicit {K : Type} [Field K] (hK : Flat K) (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2 ^ 43200, ∀ s, Computes (genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro m hm
  rw [← exponent_perm] at hm
  exact rate_of_projection_explicit 3 _
    (fun k ℓ m s hk hℓ hℓk hm hs => prop_flat_rate hK hk hℓk (lem_fkl_perm h2 hk hℓ hm hs)) m hm

/-- E3. `Paper.flat_rate_hc` (the Hamiltonian cycle polynomial) with the threshold `2 ^ 15901400` stated. -/
theorem flat_rate_hc_explicit {K : Type} [Field K] (hK : Flat K) :
    ∀ m ≥ 2 ^ 15901400, ∀ s, Computes (genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro m hm
  rw [← exponent_hc] at hm
  exact flat_rate_complete_explicit 40 K hK _ (gridComplete_hc K) m hm

/-- `Paper.flat_rate_approx_complete` with the threshold `2 ^ (200 * (κ + 3) ^ 3)` stated. -/
theorem flat_rate_approx_complete_explicit (κ : ℕ) : ∀ (K : Type) [Field K], Flat K →
    ∀ G : ∀ S : ℕ, MvPolynomial (Fin S × Fin S) K, GridComplete K G κ →
    ∀ m ≥ 2 ^ (200 * (κ + 3) ^ 3), ∀ s : ℕ, Approximates (G m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro K _ hK G hG
  refine rate_of_projection_explicit κ _ fun k ℓ m s hk hℓ hℓk hm hs => ?_
  obtain ⟨E, hE, he⟩ := fkl_complete hG hk hℓ hm
  have hap : Approximates (fkl K k ℓ) (5 * s) := he ▸ hs.aeval E hE
  refine rate_pow hk ?_ (flat_rate_approximating hK hk hℓk hap)
  obtain ⟨Q, ⟨l, -, a, ha, -⟩, -⟩ := hap
  omega

/-- E4, permanent. The bound of `thm_flat_rate_explicit` for approximating circuits. -/
theorem thm_flat_rate_approx_explicit {K : Type} [Field K] (hK : Flat K) (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2 ^ 43200, ∀ s, Approximates (genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro m hm
  rw [← exponent_perm] at hm
  exact flat_rate_approx_complete_explicit 3 K hK _ (gridComplete_perm h2) m hm

/-- E4, Hamiltonian cycle polynomial. The bound of `flat_rate_hc_explicit` for approximating circuits. -/
theorem flat_rate_hc_approx_explicit {K : Type} [Field K] (hK : Flat K) :
    ∀ m ≥ 2 ^ 15901400, ∀ s, Approximates (genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro m hm
  rw [← exponent_hc] at hm
  exact flat_rate_approx_complete_explicit 40 K hK _ (gridComplete_hc K) m hm

end Explicit
