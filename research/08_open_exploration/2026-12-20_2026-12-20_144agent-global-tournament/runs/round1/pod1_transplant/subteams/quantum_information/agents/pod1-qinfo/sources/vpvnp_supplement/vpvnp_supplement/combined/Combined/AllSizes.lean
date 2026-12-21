/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.
-/
import Combined.Main

/-!
# The flat-case lower bounds for every size `m ≥ 2`

`Combined.perm_explicit` and `Combined.hc_explicit` hold from the thresholds `2 ^ 43200` and `2 ^ 15901400` on.
Below the thresholds the bound `2 ^ ((log₂ m) ^ (4/3) / 1600 ^ 2)` is smaller than `m`, and a counting argument
gives `m` gates.

* `card_vars_le`: a circuit with `s` gates computes only polynomials in at most `s` variables (every variable of
  the result is the value of an input gate). `card_vars_le_of_approximates`: the same for approximating circuits.
* `bound_of_le`: if `2 ≤ m ≤ s` and `log₂ m < 1600 ^ 6`, the bound is below `s`.
* `le_card_vars_genPerm`, `le_card_vars_genHC`: the permanent depends on the `m` diagonal variables, the
  Hamiltonian cycle polynomial on the `m` variables `(i, i + 1)` of the cycle `finRotate m`.
* A1 `perm_all`, A2 `hc_all`, A3 `perm_approx_all`, `hc_approx_all`: the four bounds for every `m ≥ 2`.

The thresholds stay symbolic: only `log₂ m < 43200` (resp. `< 15901400`) is derived from `m < 2 ^ 43200`
(resp. `m < 2 ^ 15901400`) through `Real.logb_lt_iff_lt_rpow`.
-/

namespace Combined

open MvPolynomial Finset

section Counting

variable {F σ : Type*} [CommSemiring F]

/-- The variables of the input gates among the first `s` entries of `l`. -/
noncomputable def inputVars (l : ℕ → MvPolynomial σ F) (s : ℕ) : Finset σ :=
  open Classical in (range s).biUnion fun j => if ∃ v, l j = X v then (l j).vars else ∅

theorem vars_subset_inputVars {l : ℕ → MvPolynomial σ F} {s : ℕ} (hl : ∀ k < s, Nc.IsStep l k) :
    ∀ k < s, (l k).vars ⊆ inputVars l s := by
  classical
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk
    rcases hl k hk with ⟨i, hi⟩ | ⟨a, ha⟩ | ⟨i, hi, j, hj, he⟩ | ⟨i, hi, j, hj, he⟩
    · intro v hv
      simp only [inputVars, mem_biUnion, mem_range]
      refine ⟨k, hk, ?_⟩
      split_ifs with h
      · exact hv
      · exact absurd ⟨i, hi⟩ h
    · rw [ha, vars_C]
      exact empty_subset _
    · rw [he]
      exact (vars_add_subset _ _).trans (union_subset (ih i hi (by omega)) (ih j hj (by omega)))
    · rw [he]
      exact (vars_mul _ _).trans (union_subset (ih i hi (by omega)) (ih j hj (by omega)))

theorem card_inputVars_le [Nontrivial F] (l : ℕ → MvPolynomial σ F) (s : ℕ) : (inputVars l s).card ≤ s := by
  classical
  refine (card_biUnion_le).trans ?_
  calc ∑ j ∈ range s, (if ∃ v, l j = X v then (l j).vars else ∅).card ≤ ∑ _j ∈ range s, 1 := by
        refine sum_le_sum fun j _ => ?_
        split_ifs with h
        · obtain ⟨v, hv⟩ := h
          rw [hv, vars_X]
          simp
        · simp
    _ = s := by simp

/-- The counting lemma: a polynomial computed with `s` gates has at most `s` variables. -/
theorem card_vars_le [Nontrivial F] {p : MvPolynomial σ F} {s : ℕ} (h : Nc.Computes p s) : p.vars.card ≤ s := by
  obtain ⟨l, hl, k, hk, rfl⟩ := h
  exact (card_le_card (vars_subset_inputVars hl k hk)).trans (card_inputVars_le l s)

/-- A variable on which the value at a point depends is a variable of the polynomial. -/
theorem mem_vars_of_eval_ne {p : MvPolynomial σ F} {v : σ} {x y : σ → F} (hxy : ∀ w, w ≠ v → x w = y w)
    (h : eval x p ≠ eval y p) : v ∈ p.vars := by
  by_contra hv
  apply h
  exact eval₂_congr (f := RingHom.id F) (p := p) x y fun {i c} hi hc => hxy i fun hiv =>
    hv (hiv ▸ (mem_vars_iff_mem_support i).2 ⟨c, mem_support_iff.2 hc, hi⟩)

end Counting

section Bound

/-- `m < 2 ^ N` gives `log₂ m < N`; the power stays symbolic. -/
theorem logb_lt_of_lt_two_pow {m N : ℕ} (hm : 1 ≤ m) (h : m < 2 ^ N) : Real.logb 2 m < N := by
  have hm0 : (0 : ℝ) < m := by exact_mod_cast hm
  rw [Real.logb_lt_iff_lt_rpow (by norm_num) hm0, Real.rpow_natCast]
  exact_mod_cast h

/-- Below `log₂ m = 1600 ^ 6` the bound is smaller than `m`. -/
theorem bound_of_le {m s : ℕ} (hm : 2 ≤ m) (hL : Real.logb 2 m < 1600 ^ 6) (hs : m ≤ s) :
    (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  have hm0 : (0 : ℝ) < m := by exact_mod_cast (by omega : 0 < m)
  set L := Real.logb 2 m with hLdef
  have hL0 : 0 < L := Real.logb_pos (by norm_num) (by exact_mod_cast (by omega : 1 < m))
  have hcube : L ^ (1 / 3 : ℝ) < 1600 ^ 2 := by
    by_contra hge
    have hge := not_lt.1 hge
    have h3 : ((1600 : ℝ) ^ 2) ^ 3 ≤ (L ^ (1 / 3 : ℝ)) ^ 3 := pow_le_pow_left₀ (by norm_num) hge 3
    rw [← Real.rpow_natCast (L ^ (1 / 3 : ℝ)) 3, ← Real.rpow_mul hL0.le] at h3
    norm_num at h3
    linarith
  have hexp : L ^ (4 / 3 : ℝ) / 1600 ^ 2 < L := by
    rw [div_lt_iff₀ (by norm_num), show (4 / 3 : ℝ) = 1 + 1 / 3 by norm_num, Real.rpow_add hL0, Real.rpow_one]
    exact mul_lt_mul_of_pos_left hcube hL0
  calc (2 : ℝ) ^ (L ^ (4 / 3 : ℝ) / 1600 ^ 2) < (2 : ℝ) ^ L :=
        Real.rpow_lt_rpow_of_exponent_lt (by norm_num) hexp
    _ = m := Real.rpow_logb (by norm_num) (by norm_num) hm0
    _ ≤ s := by exact_mod_cast hs

end Bound

section Polynomials

variable (K : Type) [Field K]

/-- The permanent depends on the `m` diagonal variables. -/
theorem diag_mem_vars_genPerm (m : ℕ) (i₀ : Fin m) : (i₀, i₀) ∈ (Nc.genPerm K m).vars := by
  classical
  refine mem_vars_of_eval_ne (x := fun q => if q.1 = q.2 then 1 else 0)
    (y := fun q => if q.1 = q.2 ∧ q.2 ≠ i₀ then 1 else 0) ?_ ?_
  · rintro ⟨a, b⟩ hw
    by_cases hab : a = b
    · subst hab
      have : a ≠ i₀ := fun h => hw (h ▸ rfl)
      simp [this]
    · simp [hab]
  · rw [Paper.genPerm_eq]
    simp only [map_sum, map_prod, eval_X]
    rw [sum_eq_single (1 : Equiv.Perm (Fin m))]
    · rw [sum_eq_zero]
      · simp
      · intro σ _
        rw [prod_boole]
        simp only [mem_univ, true_implies, ite_eq_right_iff, one_ne_zero, imp_false, not_forall]
        exact ⟨i₀, by simp⟩
    · intro σ _ hσ
      rw [prod_boole]
      split_ifs with h
      · exact absurd (Equiv.ext fun i => by simpa using h i (mem_univ i)) hσ
      · rfl
    · simp

theorem le_card_vars_genPerm (m : ℕ) : m ≤ (Nc.genPerm K m).vars.card := by
  classical
  calc m = (univ.image fun i : Fin m => (i, i)).card := by
        rw [card_image_of_injective _ fun a b h => (Prod.mk.inj h).1, card_univ, Fintype.card_fin]
    _ ≤ _ := card_le_card fun q hq => by
        obtain ⟨i, -, rfl⟩ := mem_image.1 hq
        exact diag_mem_vars_genPerm K m i

end Polynomials

/-- A1. The permanent: the bound of `perm_explicit` for every `m ≥ 2`. -/
theorem perm_all (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d)
    (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2, ∀ s, Nc.Computes (Nc.genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro m hm s hs
  by_cases hbig : 2 ^ 43200 ≤ m
  · exact perm_explicit K hflat h2 m hbig s hs
  · have hL := logb_lt_of_lt_two_pow (by clear hbig; omega) (not_le.1 hbig)
    refine bound_of_le hm (hL.trans (by norm_num)) ?_
    exact (le_card_vars_genPerm K m).trans (card_vars_le hs)

section Cycle

variable (K : Type) [Field K]

theorem finRotate_isCycleOn {m : ℕ} (hm : 2 ≤ m) : (finRotate m).IsCycleOn Set.univ := by
  have h := (isCycle_finRotate_of_le hm).isCycleOn
  have hu : {x | finRotate m x ≠ x} = Set.univ := by
    ext x
    simp only [Set.mem_ofPred_eq, Set.mem_univ, iff_true]
    rw [← Equiv.Perm.mem_support, support_finRotate_of_le hm]
    exact mem_univ x
  rwa [hu] at h

/-- The Hamiltonian cycle polynomial depends on the `m` variables `(i, finRotate m i)`. -/
theorem cycle_mem_vars_genHC {m : ℕ} (hm : 2 ≤ m) (i₀ : Fin m) : (i₀, finRotate m i₀) ∈ (Nc.genHC K m).vars := by
  classical
  set c := finRotate m with hc
  refine mem_vars_of_eval_ne (x := fun q => if q.2 = c q.1 then 1 else 0)
    (y := fun q => if q.2 = c q.1 ∧ q.1 ≠ i₀ then 1 else 0) ?_ ?_
  · rintro ⟨a, b⟩ hw
    by_cases hab : b = c a
    · subst hab
      have : a ≠ i₀ := fun h => hw (h ▸ rfl)
      simp [this]
    · simp [hab]
  · have hcm : c ∈ univ.filter fun σ : Equiv.Perm (Fin m) => σ.IsCycleOn Set.univ :=
      mem_filter.2 ⟨mem_univ _, finRotate_isCycleOn hm⟩
    unfold Nc.genHC
    simp only [map_sum, map_prod, eval_X]
    rw [sum_eq_single_of_mem c (by convert hcm)]
    · rw [sum_eq_zero]
      · simp
      · intro σ _
        rw [prod_boole]
        simp only [mem_univ, true_implies, ite_eq_right_iff, one_ne_zero, imp_false, not_forall]
        exact ⟨i₀, by simp⟩
    · intro σ _ hσ
      rw [prod_boole]
      split_ifs with h
      · exact absurd (Equiv.ext fun i => by simpa using h i (mem_univ i)) hσ
      · rfl

theorem le_card_vars_genHC {m : ℕ} (hm : 2 ≤ m) : m ≤ (Nc.genHC K m).vars.card := by
  classical
  calc m = (univ.image fun i : Fin m => (i, finRotate m i)).card := by
        rw [card_image_of_injective _ fun a b h => (Prod.mk.inj h).1, card_univ, Fintype.card_fin]
    _ ≤ _ := card_le_card fun q hq => by
        obtain ⟨i, -, rfl⟩ := mem_image.1 hq
        exact cycle_mem_vars_genHC K hm i

end Cycle

/-- A2. The Hamiltonian cycle polynomial: the bound of `hc_explicit` for every `m ≥ 2`. -/
theorem hc_all (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d) :
    ∀ m ≥ 2, ∀ s, Nc.Computes (Nc.genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro m hm s hs
  by_cases hbig : 2 ^ 15901400 ≤ m
  · exact hc_explicit K hflat m hbig s hs
  · have hL := logb_lt_of_lt_two_pow (by clear hbig; omega) (not_le.1 hbig)
    refine bound_of_le hm (hL.trans (by norm_num)) ?_
    exact (le_card_vars_genHC K hm).trans (card_vars_le hs)

/-- The counting lemma for approximating circuits: the computed polynomial over the Laurent series has every variable
of `f`, since its coefficient of order 0 is the coefficient of `f`. -/
theorem card_vars_le_of_approximates {K X : Type*} [Field K] {f : MvPolynomial X K} {s : ℕ}
    (h : Nc.Approximates f s) : f.vars.card ≤ s := by
  obtain ⟨p, hp, hcoeff⟩ := h
  refine (card_le_card fun v hv => ?_).trans (card_vars_le hp)
  obtain ⟨d, hd, hvd⟩ := (mem_vars_iff_mem_support v).1 hv
  refine (mem_vars_iff_mem_support v).2 ⟨d, mem_support_iff.2 fun h0 => ?_, hvd⟩
  have h1 := hcoeff d 0 le_rfl
  rw [h0] at h1
  exact mem_support_iff.1 hd (by simpa using h1.symm)

/-- A3. `perm_all` for approximating circuits. -/
theorem perm_approx_all (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d)
    (h2 : (2 : K) ≠ 0) :
    ∀ m ≥ 2, ∀ s, Nc.Approximates (Nc.genPerm K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro m hm s hs
  by_cases hbig : 2 ^ 43200 ≤ m
  · exact perm_approx_explicit K hflat h2 m hbig s hs
  · have hL := logb_lt_of_lt_two_pow (by clear hbig; omega) (not_le.1 hbig)
    refine bound_of_le hm (hL.trans (by norm_num)) ?_
    exact (le_card_vars_genPerm K m).trans (card_vars_le_of_approximates hs)

/-- A3. `hc_all` for approximating circuits. -/
theorem hc_approx_all (K : Type) [Field K] (hflat : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d) :
    ∀ m ≥ 2, ∀ s, Nc.Approximates (Nc.genHC K m) s →
      (2 : ℝ) ^ (Real.logb 2 m ^ (4 / 3 : ℝ) / 1600 ^ 2) < s := by
  intro m hm s hs
  by_cases hbig : 2 ^ 15901400 ≤ m
  · exact hc_approx_explicit K hflat m hbig s hs
  · have hL := logb_lt_of_lt_two_pow (by clear hbig; omega) (not_le.1 hbig)
    refine bound_of_le hm (hL.trans (by norm_num)) ?_
    exact (le_card_vars_genHC K hm).trans (card_vars_le_of_approximates hs)

end Combined
