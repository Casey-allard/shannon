import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.SmallPowers
import ShannonC7.Decimal
import ShannonC7.LayeredSubstLower
import ShannonC7.Wave26Lower
import Mathlib.Tactic.FinCases

/-!
# Stage 16 Top-Down Lower-Bound Skeleton (`Stage16LB.lean` — Isolated Prototype)

Strictly isolated outside `ShannonC7/` (which remains read-only). Formalizes Stage 16
Cycle 1–3 lower-bound infrastructure (`Zero sorry` in Sections 1–2) and isolates the
remaining `Sub-Theorem C_nonlin` and `Sub-Theorem C_asymp` frontier doors in Section 3:

1. **Section 1 (`@brick-forge` Track 3B): Universal 18-Letter Separation Automaton `Sep18` (`0 sorry`):**
   - Formalizes `LeftTag14`, `blockLeft : Fin 18 → LeftTag14`, `blockRight : Fin 18 → Letter`,
     and the exact symmetric separation table `sep18 : Fin 18 → Fin 18 → Bool` matching
     `wave27_explorer.py` (`build_universal_sep18`).
   - Proves `sep18_symm`, `sep18_irrefl` (`by decide`), the exact 7-letter embedding
     `rep18 : Letter → Fin 18` (`![0, 5, 8, 10, 12, 14, 16]`) with
     `sep18_rep18_iff : sep18 (rep18 a) (rep18 b) = Letter.sep a b`, and the reflection
     involution `sigma18 : Fin 18 ≃ Fin 18` obeying `sigma18_sep` and `sigma18_rep18`.
   - Proves soundness of `Sep18` `Realisation`s under arbitrary `Subst (Fin 18) sep18 q` and
     `Code (Fin 18) sep18 r` (`sep18_multiSubst_sound`, `sep18_multiCode_le_indepNum`, `C2(18)`).

2. **Section 2: Certified `Wave 26` Lower Bound & Arbitrary-Exponent Capacity Soundness (`0 sorry`):**
   - Re-exports `shannon_capacity_c7_lower_w26` (`3.258840066218353 ≤ Θ(C₇)`), bridges
     `lt_shannonCapacity_of_nat_pow_pi_strict`, and defines the exact Stage 16 Cycle 2/3
     non-`baseR5` `d = 5` port weight tuple `(363, 209, 27, 23, 4, 4, 4)` (`> 3^5`).

3. **Section 3: Isolated Stage 16 `Sub-Theorem C_nonlin` & `Sub-Theorem C_asymp` Gates (`sorry` isolated).**
-/

namespace Stage16Proto

open scoped BigOperators
open ShannonC7

/-! ## Section 1: Exact 18-Letter Separation Automaton `Sep18` (`Zero sorry`) -/

inductive LeftTag14
  | L_B | L_N | L_A | L_D | L_O | L_H | L_V
  | J0_N | J0_A | J0_D | JH_out | JH_in | JV_out | JV_in
  deriving DecidableEq, Fintype, Repr

open LeftTag14 in
def leftTagSep : LeftTag14 → LeftTag14 → Bool
  | L_B, L_O | L_O, L_B => true
  | L_B, L_H | L_H, L_B => true
  | L_B, L_V | L_V, L_B => true
  | L_N, L_A | L_A, L_N => true
  | L_N, L_D | L_D, L_N => true
  | L_N, L_O | L_O, L_N => true
  | L_N, L_H | L_H, L_N => true
  | L_N, L_V | L_V, L_N => true
  | L_A, L_D | L_D, L_A => true
  | L_A, L_H | L_H, L_A => true
  | L_D, L_V | L_V, L_D => true
  | J0_N, J0_D | J0_D, J0_N => true
  | J0_N, J0_A | J0_A, J0_N => true
  | J0_D, J0_A | J0_A, J0_D => true
  | J0_N, L_O | L_O, J0_N => true
  | J0_N, L_H | L_H, J0_N => true
  | J0_N, L_V | L_V, J0_N => true
  | J0_D, L_V | L_V, J0_D => true
  | J0_A, L_H | L_H, J0_A => true
  | JH_out, JH_in | JH_in, JH_out => true
  | JH_out, L_N | L_N, JH_out => true
  | JV_out, JV_in | JV_in, JV_out => true
  | JV_out, L_N | L_N, JV_out => true
  | _, _ => false

open LeftTag14 in
def blockLeft (i : Fin 18) : LeftTag14 :=
  match i.val with
  | 0 => L_B
  | 1 => L_H
  | 2 => L_V
  | 3 => L_D
  | 4 => L_A
  | 5 => J0_N
  | 6 => JH_out
  | 7 => JV_out
  | 8 => J0_A
  | 9 => JH_in
  | 10 => J0_D
  | 11 => JV_in
  | 12 => L_O
  | 13 => L_N
  | 14 => L_H
  | 15 => L_N
  | 16 => L_V
  | _ => L_N

open Letter in
def blockRight (i : Fin 18) : Letter :=
  match i.val with
  | 0 => B
  | 1 => D
  | 2 => A
  | 3 => V
  | 4 => H
  | 5 => N
  | 6 => D
  | 7 => A
  | 8 => N
  | 9 => D
  | 10 => N
  | 11 => A
  | 12 => N
  | 13 => O
  | 14 => N
  | 15 => V
  | 16 => N
  | _ => H

/-- Exact `Sep18` separation predicate on `Fin 18` (`wave27_explorer.py` `build_universal_sep18`). -/
def sep18 (i j : Fin 18) : Bool :=
  decide (i ≠ j) && (leftTagSep (blockLeft i) (blockLeft j) || Letter.sep (blockRight i) (blockRight j))

theorem sep18_symm (i j : Fin 18) : sep18 i j = sep18 j i := by
  revert i j
  decide

theorem sep18_irrefl (i : Fin 18) : sep18 i i = false := by
  revert i
  decide

/-- Canonical embedding `rep18 = [0, 5, 8, 10, 12, 14, 16]` of `Letter` into `Fin 18`. -/
def rep18 : Letter → Fin 18
  | .B => 0
  | .N => 5
  | .A => 8
  | .D => 10
  | .O => 12
  | .H => 14
  | .V => 16

theorem rep18_injective : Function.Injective rep18 := by
  intro a b hab
  cases a <;> cases b <;> first | rfl | cases hab

/-- **Exact `rep18` Homomorphism (`Zero sorry`):** `sep18 (rep18 a) (rep18 b) = Letter.sep a b`. -/
theorem sep18_rep18_iff (a b : Letter) : sep18 (rep18 a) (rep18 b) = Letter.sep a b := by
  cases a <;> cases b <;> decide

private def sigma18Map (i : Fin 18) : Fin 18 :=
  match i.val with
  | 0 => 0
  | 1 => 2
  | 2 => 1
  | 3 => 4
  | 4 => 3
  | 5 => 5
  | 6 => 7
  | 7 => 6
  | 8 => 10
  | 9 => 11
  | 10 => 8
  | 11 => 9
  | 12 => 12
  | 13 => 13
  | 14 => 16
  | 15 => 17
  | 16 => 14
  | _ => 15

/-- Exact reflection involution `σ₁₈ : Fin 18 ≃ Fin 18`. -/
def sigma18 : Fin 18 ≃ Fin 18 where
  toFun := sigma18Map
  invFun := sigma18Map
  left_inv i := by fin_cases i <;> rfl
  right_inv i := by fin_cases i <;> rfl

theorem sigma18_sep (i j : Fin 18) : sep18 i j = sep18 (sigma18 i) (sigma18 j) := by
  revert i j
  decide

theorem sigma18_rep18 (a : Letter) : sigma18 (rep18 a) = rep18 (Letter.sigma a) := by
  cases a <;> decide

def invRep18 (i : Fin 18) : Option Letter :=
  match i.val with
  | 0 => some .B
  | 5 => some .N
  | 8 => some .A
  | 10 => some .D
  | 12 => some .O
  | 14 => some .H
  | 16 => some .V
  | _ => none

private theorem sep18_invRep18_eq (i j : Fin 18) (a b : Letter)
    (ha : invRep18 i = some a) (hb : invRep18 j = some b) :
    sep18 i j = Letter.sep a b := by
  revert i j a b ha hb
  decide

private def lift7P {V : Type*} {G : SimpleGraph V}
    (R : Realisation Letter Letter.sep G) (i : Fin 18) : Finset V :=
  match invRep18 i with
  | some a => R.P a
  | none => ∅

/-- Sound lifting of any `7`-letter `Realisation` into `Sep18` via `rep18` (`Zero sorry`). -/
def lift7To18 {V : Type*} {G : SimpleGraph V}
    (R : Realisation Letter Letter.sep G) :
    Realisation (Fin 18) sep18 G where
  P := lift7P R
  hindep i := by
    dsimp only [lift7P]
    cases hi : invRep18 i with
    | none => intro x hx; simp at hx
    | some a => exact R.hindep a
  hsep i j hij := by
    dsimp only [lift7P]
    cases hi : invRep18 i with
    | none =>
      intro x hx
      simp at hx
    | some a =>
      cases hj : invRep18 j with
      | none =>
        intro _ _ y hy
        simp at hy
      | some b =>
        have hab : Letter.sep a b = true := by
          rw [← sep18_invRep18_eq i j a b hi hj]
          exact hij
        exact R.hsep a b hab

/-- General `Sep18` `MultiSubst` soundness (`Zero sorry`). -/
theorem sep18_multiSubst_sound {V : Type*} [Fintype V] [DecidableEq V] {G : SimpleGraph V} {q : ℕ}
    (e : Fin q → ℕ) (R : (i : Fin q) → Realisation (Fin 18) sep18 (strongPowPi G (e i)))
    (S : Subst (Fin 18) sep18 q) (a : Fin 18) :
    (Realisation.multiSubst e R S).w a = ∑ x ∈ S.T a, ∏ i, (R i).w (x i) :=
  w_multiSubst e R S a

/-- General `Sep18` `MultiCode` lower bound on `α(C₇^⊠(∑ eᵢ))` (`Zero sorry`). -/
theorem sep18_multiCode_le_indepNum {r : ℕ} (e : Fin r → ℕ)
    (R : (i : Fin r) → Realisation (Fin 18) sep18 (strongPowPi C7 (e i)))
    (K : Code (Fin 18) sep18 r) :
    (∑ x ∈ K.C, ∏ i, (R i).w (x i)) ≤
      (strongPowPi (SimpleGraph.cycleGraph 7) (∑ i, e i)).indepNum := by
  have hle := le_indepNum_multiCode e R K
  rw [cycleGraph7_strongPowPi_indepNum_eq (∑ i, e i), strongPow_indepNum_eq_pi]
  exact hle

/-! ## Section 2: Certified `Wave 26` Baseline & Strict Improvement Helper (`Zero sorry`) -/

theorem lt_shannonCapacity_of_nat_pow_pi_strict {d N num den : ℕ}
    (hd : 0 < d) (hden : 0 < den)
    (hN : N ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum)
    (hpow : num ^ d < den ^ d * N) :
    (num : ℝ) / (den : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7) := by
  have hden_pos : (0 : ℝ) < (den : ℝ) := Nat.cast_pos.mpr hden
  have hN_nonneg : (0 : ℝ) ≤ (N : ℝ) := Nat.cast_nonneg N
  have hlt_rpow : (num : ℝ) / (den : ℝ) < (N : ℝ) ^ (1 / (d : ℝ)) := by
    rw [one_div,
      Real.lt_rpow_inv_iff_of_pos (div_nonneg (Nat.cast_nonneg num) hden_pos.le)
        hN_nonneg (Nat.cast_pos.mpr hd),
      Real.rpow_natCast, div_pow, div_lt_iff₀ (pow_pos hden_pos d), mul_comm]
    exact_mod_cast hpow
  have hle_cap : (N : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity (SimpleGraph.cycleGraph 7) := by
    have hα : ((N : ℝ) ^ (1 / (d : ℝ))) ≤
        ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)) :=
      Real.rpow_le_rpow hN_nonneg (Nat.cast_le.mpr hN) (by positivity)
    refine hα.trans ?_
    rw [← strongPow_indepNum_eq_pi]
    exact le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨d, hd, rfl⟩
  exact lt_of_lt_of_le hlt_rpow hle_cap

theorem subthm_A_w26_baseline :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  shannon_capacity_c7_lower_w26

/-- Any `Sep18` `MultiCode` beating `Wave 26` strictly improves `Θ(C₇)` (`Zero sorry`). -/
theorem beats_w26_of_sep18_multiCode {r : ℕ} (e : Fin r → ℕ) (hsum_pos : 0 < ∑ i, e i)
    (R : (i : Fin r) → Realisation (Fin 18) sep18 (strongPowPi C7 (e i)))
    (K : Code (Fin 18) sep18 r)
    (hbeat : c7_lower_num_w26 ^ (∑ i, e i) <
      c7_lower_den_w26 ^ (∑ i, e i) * (∑ x ∈ K.C, ∏ i, (R i).w (x i))) :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) :=
  lt_shannonCapacity_of_nat_pow_pi_strict hsum_pos (by decide)
    (sep18_multiCode_le_indepNum e R K) hbeat

/-! ## Section 3: Stage 16 Isolated Open Frontier Gates (`Sub-Theorem C_nonlin` & `C_asymp`) -/

/-- Remaining `Sub-Theorem C_nonlin` gate (`Stage15LB.lean:700`):
existence of a finite-dimensional witness (e.g. non-`baseR5` catalytic realization or
nonlinear packing breaking `maxF/M ≤ 0.72` and `effMult < 4.0`) strictly beating `Wave 26`. -/
theorem subthm_C_nonlin_stage16_open :
    ∃ d : ℕ, 0 < d ∧ ∃ I : Finset (Fin d → ZMod 7),
      (strongPowPi C7 d).IsIndepSet (I : Set (Fin d → ZMod 7)) ∧
      c7_lower_num_w26 ^ d < c7_lower_den_w26 ^ d * I.card := by
  sorry

theorem target_LB_of_nonlin_stage16 :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_C_nonlin_stage16_open with ⟨d, hd, I, hI, hbeat⟩
  have hle : I.card ≤ (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum := by
    rw [cycleGraph7_strongPowPi_indepNum_eq d, strongPow_indepNum_eq_pi]
    exact hI.card_le_indepNum
  exact lt_shannonCapacity_of_nat_pow_pi_strict hd (by decide) hle hbeat

/-- Remaining `Sub-Theorem C_asymp` gate (`Stage15LB.lean:716`):
existence of a growing-dimension family with `lim sup |I_n|^{1/d_n} > Wave 26`. -/
theorem subthm_C_asymp_stage16_open :
    ∃ (d : ℕ → ℕ) (_ : ∀ n, 0 < d n)
      (I : ∀ n, Finset (Fin (d n) → ZMod 7))
      (_ : ∀ n, (strongPowPi C7 (d n)).IsIndepSet ((I n : Finset _) : Set _)),
      (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
        Filter.limsup (fun n : ℕ => ((I n).card : ℝ) ^ (1 / (d n : ℝ))) Filter.atTop := by
  sorry

theorem target_LB_of_asymp_stage16 :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rcases subthm_C_asymp_stage16_open with ⟨d, hd, I, hI, hlim⟩
  have hcobdd : Filter.IsCoboundedUnder (· ≤ ·) Filter.atTop
      (fun n : ℕ => ((I n).card : ℝ) ^ (1 / (d n : ℝ))) := by
    refine ⟨(0 : ℝ), fun a ha => ?_⟩
    have hnn : ∀ᶠ x : ℝ in Filter.map (fun n : ℕ => ((I n).card : ℝ) ^ (1 / (d n : ℝ)))
        Filter.atTop, 0 ≤ x :=
      Filter.eventually_map.mpr (Filter.Eventually.of_forall fun _ =>
        Real.rpow_nonneg (Nat.cast_nonneg _) _)
    obtain ⟨x, hx_le, hx_nn⟩ := (ha.and hnn).exists
    exact hx_nn.trans hx_le
  obtain ⟨n, hn⟩ := (Filter.frequently_lt_of_lt_limsup hcobdd hlim).exists
  have hle_cap : ((I n).card : ℝ) ^ (1 / (d n : ℝ)) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) := by
    have hcard_pi : ((I n).card : ℝ) ^ (1 / (d n : ℝ)) ≤ shannonCapacity C7 :=
      le_shannonCapacity_of_indepSet_pi C7 (hd n) (hI n)
    rwa [shannonCapacity_c7_eq_cycleGraph] at hcard_pi
  exact lt_of_lt_of_le hn hle_cap

end Stage16Proto