import Mathlib
import ShannonC7.Defs

/-!
# Power lower bounds for Shannon capacity

This module proves reusable lower-bound infrastructure for the Shannon capacity of
finite graphs:

* `indepNum_pow_le_strongPow`: `α(G)^d ≤ α(G^⊠d)` for every finite graph `G`
  and every `d : ℕ` (including `d = 0`, where `strongPow G 0 = ⊥` on
  `StrongPowV V 0 = PUnit`).
* `exists_indepSet_card_pow`: there is an explicit independent set in
  `strongPow G d` whose cardinality is exactly `α(G)^d`.
* `indepNum_le_strongPow_pow_root`: `α(G) ≤ α(G^⊠d)^(1/d)` for `d > 0`.
* `shannonCapacity_ge_indepNum`: `α(G) ≤ Θ(G)` for every finite graph `G`,
  derived from `le_shannonCapacity_of_indepSet` applied to the independent set
  of size `α(G)` in `strongPow G 1`.
* `indepNum_rpow_le_shannonCapacity`: the weaker root consequence
  `α(G)^(1/d) ≤ Θ(G)` for `d > 0`.

No `sorry`, `admit`, custom axioms, `native_decide`, `partial`, or `unsafe` are
used; the only axioms are the standard kernel axioms recorded by
`#print axioms` at the end of the file.
-/

namespace ShannonC7

universe u

/-- For any finite graph `G` and `d : ℕ`, the `d`-th power of the independence
number is at most the independence number of the `d`-fold strong power:
`α(G)^d ≤ α(G^⊠d)`. -/
theorem indepNum_pow_le_strongPow {V : Type u} [Fintype V] (G : SimpleGraph V) :
    ∀ d : ℕ, G.indepNum ^ d ≤ (strongPow G d).indepNum := by
  intro d
  induction d with
  | zero =>
      -- `strongPow G 0 = ⊥` on `StrongPowV V 0 = PUnit`, whose independence
      -- number is 1; on the left `G.indepNum ^ 0 = 1`.
      have hcard : (Finset.univ : Finset (StrongPowV V 0)).card = 1 := by
        rw [Finset.card_univ]
        simpa using card_strongPowV (V := V) 0
      have hind : (strongPow G 0).IsIndepSet
          ((Finset.univ : Finset (StrongPowV V 0)) : Set (StrongPowV V 0)) := by
        intro a _ b _ _ hadj
        simp [strongPow] at hadj
      rw [pow_zero]
      calc (1 : ℕ) = (Finset.univ : Finset (StrongPowV V 0)).card := hcard.symm
        _ ≤ (strongPow G 0).indepNum := hind.card_le_indepNum
  | succ d ih =>
      calc G.indepNum ^ (d + 1)
          = G.indepNum * G.indepNum ^ d := pow_succ' _ _
        _ ≤ G.indepNum * (strongPow G d).indepNum :=
              Nat.mul_le_mul_left _ ih
        _ ≤ (G ⊠ strongPow G d).indepNum := indepNum_mul_le G (strongPow G d)
        _ = (strongPow G (d + 1)).indepNum := rfl

/-- An independent set in `strongPow G d` of cardinality exactly `α(G)^d`. -/
theorem exists_indepSet_card_pow {V : Type u} [Fintype V] (G : SimpleGraph V) (d : ℕ) :
    ∃ s : Finset (StrongPowV V d),
      (strongPow G d).IsIndepSet (s : Set (StrongPowV V d)) ∧
        s.card = G.indepNum ^ d := by
  by_cases hd : d = 0
  · subst d
    refine ⟨Finset.univ, ?_, ?_⟩
    · intro a _ b _ _ hadj
      simp [strongPow] at hadj
    · rw [Finset.card_univ]
      simpa using card_strongPowV (V := V) 0
  · obtain ⟨t, ht_indep, ht_card⟩ := (strongPow G d).exists_isNIndepSet_indepNum
    have hle : G.indepNum ^ d ≤ t.card := by
      rw [ht_card]
      exact indepNum_pow_le_strongPow G d
    obtain ⟨s, hst, hscard⟩ := Finset.exists_subset_card_eq (s := t) hle
    refine ⟨s, ?_, hscard⟩
    intro a ha b hb hne hadj
    exact ht_indep
      (Finset.mem_coe.mpr (hst (Finset.mem_coe.mp ha)))
      (Finset.mem_coe.mpr (hst (Finset.mem_coe.mp hb)))
      hne hadj

/-- The `d`-th root form of `indepNum_pow_le_strongPow`:
`α(G) ≤ α(G^⊠d)^(1/d)` for every `d > 0`. -/
theorem indepNum_le_strongPow_pow_root {V : Type u} [Fintype V] (G : SimpleGraph V)
    {d : ℕ} (hd : 0 < d) :
    (G.indepNum : ℝ) ≤ ((strongPow G d).indepNum : ℝ) ^ (1 / (d : ℝ)) := by
  have hcast : (G.indepNum : ℝ) ^ d ≤ ((strongPow G d).indepNum : ℝ) := by
    exact_mod_cast indepNum_pow_le_strongPow G d
  have hroot : ((G.indepNum : ℝ) ^ d) ^ (1 / (d : ℝ)) ≤
      ((strongPow G d).indepNum : ℝ) ^ (1 / (d : ℝ)) := by
    refine Real.rpow_le_rpow (by positivity) hcast ?_
    positivity
  have hleft : ((G.indepNum : ℝ) ^ d) ^ (1 / (d : ℝ)) = (G.indepNum : ℝ) := by
    rw [← Real.rpow_natCast (G.indepNum : ℝ) d, ← Real.rpow_mul (Nat.cast_nonneg _),
      mul_one_div_cancel (Nat.cast_pos.mpr hd).ne', Real.rpow_one]
  calc (G.indepNum : ℝ)
      = ((G.indepNum : ℝ) ^ d) ^ (1 / (d : ℝ)) := hleft.symm
    _ ≤ ((strongPow G d).indepNum : ℝ) ^ (1 / (d : ℝ)) := hroot

/-- For every finite graph `G`, `α(G) ≤ Θ(G)`.

This is derived from `le_shannonCapacity_of_indepSet` using the independent set
of size `α(G)^1 = α(G)` in `strongPow G 1` supplied by
`exists_indepSet_card_pow`.  (The library module `ShannonC7.LinearPrimeCayley`
already contains a theorem with the name `indepNum_le_shannonCapacity`, proved
via `strongPowOneIso`; we use a distinct name here to avoid a clash when both
modules are imported together.) -/
theorem shannonCapacity_ge_indepNum {V : Type u} [Fintype V] (G : SimpleGraph V) :
    shannonCapacity G ≥ (G.indepNum : ℝ) := by
  obtain ⟨s, hs_indep, hs_card⟩ := exists_indepSet_card_pow G 1
  have h := le_shannonCapacity_of_indepSet G (d := 1) Nat.one_pos hs_indep
  rw [hs_card] at h
  simpa using h

/-- The weaker root consequence `α(G)^(1/d) ≤ Θ(G)` for every `d > 0`. -/
theorem indepNum_rpow_le_shannonCapacity {V : Type u} [Fintype V] (G : SimpleGraph V)
    {d : ℕ} (hd : 0 < d) :
    (G.indepNum : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity G := by
  by_cases hzero : G.indepNum = 0
  · have hleft : (G.indepNum : ℝ) ^ (1 / (d : ℝ)) = 0 := by
      rw [hzero, Nat.cast_zero]
      exact Real.zero_rpow (by positivity)
    rw [hleft]
    exact shannonCapacity_nonneg G
  · have hge1 : (1 : ℝ) ≤ (G.indepNum : ℝ) := by
      exact_mod_cast Nat.one_le_iff_ne_zero.mpr hzero
    have hexp : 1 / (d : ℝ) ≤ 1 := by
      have hd1 : (1 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
      rw [div_le_one (by positivity)]
      exact hd1
    calc (G.indepNum : ℝ) ^ (1 / (d : ℝ))
        ≤ (G.indepNum : ℝ) ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_le hge1 hexp
      _ = (G.indepNum : ℝ) := Real.rpow_one _
      _ ≤ shannonCapacity G := shannonCapacity_ge_indepNum G

end ShannonC7

#print axioms ShannonC7.indepNum_pow_le_strongPow
#print axioms ShannonC7.exists_indepSet_card_pow
#print axioms ShannonC7.indepNum_le_strongPow_pow_root
#print axioms ShannonC7.shannonCapacity_ge_indepNum
#print axioms ShannonC7.indepNum_rpow_le_shannonCapacity
