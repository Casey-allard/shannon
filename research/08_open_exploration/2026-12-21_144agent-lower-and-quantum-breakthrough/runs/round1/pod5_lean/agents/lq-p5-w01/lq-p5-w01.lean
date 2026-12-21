import Init
import Init.Omega

namespace Pod5

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-! ## Case formulas for the cyclic distance -/

/-- Case formula when `b ≤ a < n`: the difference `a - b` is already reduced. -/
theorem p5Cyc_eq_of_le {n a b : Nat} (hn : 0 < n) (hb : b ≤ a) (ha : a < n) :
    p5Cyc n a b = min (a - b) (n - (a - b)) := by
  have h1 : a + n - b = n + (a - b) := by omega
  have h2 : (n + (a - b)) % n = a - b := by
    rw [Nat.add_comm n (a - b), Nat.add_mod_right]
    exact Nat.mod_eq_of_lt (by omega)
  simp only [p5Cyc]
  rw [h1, h2]

/-- Case formula when `a ≤ b < n`: the difference `b - a` is already reduced,
and the forward residue is `n - (b - a)` (or `0` when `a = b`). -/
theorem p5Cyc_eq_of_ge {n a b : Nat} (hn : 0 < n) (ha : a ≤ b) (hb : b < n) :
    p5Cyc n a b = min (b - a) (n - (b - a)) := by
  by_cases heq : b = a
  · subst b
    have h1 : a + n - a = n := by omega
    simp [p5Cyc, h1]
  · have hsub : a + n - b = n - (b - a) := by omega
    have hmod : (n - (b - a)) % n = n - (b - a) := Nat.mod_eq_of_lt (by omega)
    have hdiff : n - (n - (b - a)) = b - a := by omega
    simp only [p5Cyc]
    rw [hsub, hmod, hdiff, Nat.min_comm]

/-! ## General cyclic-distance lemmas -/

/-- Symmetry of the cyclic distance. -/
theorem p5Cyc_symm {n : Nat} (a b : Fin n) :
    p5Cyc n a.val b.val = p5Cyc n b.val a.val := by
  by_cases hn : n = 0
  · subst n
    exact absurd a.isLt (Nat.not_lt_zero _)
  · have hn' : 0 < n := by omega
    by_cases h : b.val ≤ a.val
    · rw [p5Cyc_eq_of_le hn' h a.isLt, p5Cyc_eq_of_ge hn' h a.isLt]
    · have h' : a.val ≤ b.val := by omega
      rw [p5Cyc_eq_of_ge hn' h' b.isLt, p5Cyc_eq_of_le hn' h' b.isLt]

/-- The cyclic distance is strictly less than `n` when `n > 0`. -/
theorem p5Cyc_lt {n : Nat} (hn : 0 < n) (a b : Fin n) :
    p5Cyc n a.val b.val < n := by
  simp only [p5Cyc]
  exact Nat.lt_of_le_of_lt (Nat.min_le_left _ _) (Nat.mod_lt _ hn)

/-- The cyclic distance is at most half of `n` (so it is symmetric and bounded by `⌊n/2⌋`). -/
theorem p5Cyc_le_half {n : Nat} (hn : 0 < n) (a b : Fin n) :
    2 * p5Cyc n a.val b.val ≤ n := by
  simp only [p5Cyc]
  have hlt : ((a.val + n - b.val) % n) < n := Nat.mod_lt _ hn
  have h1 : min ((a.val + n - b.val) % n) (n - (a.val + n - b.val) % n)
      ≤ (a.val + n - b.val) % n := Nat.min_le_left _ _
  have h2 : min ((a.val + n - b.val) % n) (n - (a.val + n - b.val) % n)
      ≤ n - (a.val + n - b.val) % n := Nat.min_le_right _ _
  omega

/-- Zero cyclic distance characterises equality in `Fin n` (`n > 0`). -/
theorem p5Cyc_zero_iff {n : Nat} (hn : 0 < n) (a b : Fin n) :
    p5Cyc n a.val b.val = 0 ↔ a = b := by
  constructor
  · intro h
    by_cases hba : b.val ≤ a.val
    · rw [p5Cyc_eq_of_le hn hba a.isLt] at h
      by_cases hz : a.val - b.val = 0
      · exact Fin.ext (by omega)
      · have hpos : 0 < a.val - b.val := by omega
        have hpos2 : 0 < n - (a.val - b.val) := by omega
        have hminpos : 0 < min (a.val - b.val) (n - (a.val - b.val)) :=
          Nat.lt_min.mpr ⟨hpos, hpos2⟩
        omega
    · have hab : a.val ≤ b.val := by omega
      rw [p5Cyc_eq_of_ge hn hab b.isLt] at h
      by_cases hz : b.val - a.val = 0
      · exact Fin.ext (by omega)
      · have hpos : 0 < b.val - a.val := by omega
        have hpos2 : 0 < n - (b.val - a.val) := by omega
        have hminpos : 0 < min (b.val - a.val) (n - (b.val - a.val)) :=
          Nat.lt_min.mpr ⟨hpos, hpos2⟩
        omega
  · intro hab
    have hv : a.val = b.val := congrArg Fin.val hab
    rw [hv]
    have h1 : b.val + n - b.val = n := by omega
    simp [p5Cyc, h1]

/-! ## Finite `C_7` facts -/

/-- On `Fin 7`, cyclic distance `< 2` means equality or distance exactly one. -/
theorem p5Cyc7_lt_two_iff (a b : Fin 7) :
    p5Cyc 7 a.val b.val < 2 ↔ a = b ∨ p5Cyc 7 a.val b.val = 1 := by
  constructor
  · intro h
    by_cases hz : p5Cyc 7 a.val b.val = 0
    · exact Or.inl ((p5Cyc_zero_iff (by omega) a b).mp hz)
    · exact Or.inr (by omega)
  · intro h
    cases h with
    | inl hab =>
      have h0 : p5Cyc 7 b.val b.val = 0 :=
        (p5Cyc_zero_iff (by omega) b b).mpr rfl
      rw [hab]
      omega
    | inr h1 => omega

/-- On `Fin 7`, cyclic distance exactly one is adjacency in the 7-cycle
(both directions). -/
theorem p5Cyc7_eq_one_iff_adj (a b : Fin 7) :
    p5Cyc 7 a.val b.val = 1 ↔
      (a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val := by
  revert a b
  decide

/-- General-`n` adjacency characterisation for `b ≤ a` and `n ≥ 2`. -/
theorem p5Cyc_eq_one_iff_adj_of_le {n : Nat} (hn : 1 < n) (a b : Fin n)
    (hba : b.val ≤ a.val) :
    p5Cyc n a.val b.val = 1 ↔
      (a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val := by
  have hn0 : 0 < n := by omega
  rw [p5Cyc_eq_of_le hn0 hba a.isLt]
  have hmin : min (a.val - b.val) (n - (a.val - b.val)) = 1 ↔
      a.val - b.val = 1 ∨ a.val - b.val = n - 1 := by
    constructor
    · intro h
      by_cases hle : a.val - b.val ≤ n - (a.val - b.val)
      · rw [Nat.min_eq_left hle] at h
        exact Or.inl h
      · have hle' : n - (a.val - b.val) ≤ a.val - b.val := by omega
        rw [Nat.min_eq_right hle'] at h
        exact Or.inr (by omega)
    · intro h
      cases h with
      | inl h1 =>
        rw [h1]
        exact Nat.min_eq_left (by omega)
      | inr h1 =>
        rw [h1]
        have h2 : n - (n - 1) = 1 := by omega
        rw [h2]
        exact Nat.min_eq_right (by omega)
  have hA : (a.val + 1) % n = b.val ↔ (a.val = n - 1 ∧ b.val = 0) := by
    constructor
    · intro h
      by_cases hlt : a.val + 1 < n
      · rw [Nat.mod_eq_of_lt hlt] at h
        omega
      · have hge : a.val + 1 = n := by omega
        rw [hge, Nat.mod_self] at h
        exact ⟨by omega, by omega⟩
    · intro h
      obtain ⟨ha, hb⟩ := h
      rw [ha, hb]
      have h2 : n - 1 + 1 = n := by omega
      rw [h2, Nat.mod_self]
  have hB : (b.val + 1) % n = a.val ↔ a.val = b.val + 1 := by
    constructor
    · intro h
      by_cases hlt : b.val + 1 < n
      · rw [Nat.mod_eq_of_lt hlt] at h
        omega
      · have hge : b.val + 1 = n := by omega
        rw [hge, Nat.mod_self] at h
        omega
    · intro h
      rw [h]
      exact Nat.mod_eq_of_lt (by omega)
  constructor
  · intro h
    cases hmin.mp h with
    | inl hm1 => exact Or.inr (hB.mpr (by omega))
    | inr hmn1 => exact Or.inl (hA.mpr (by omega))
  · intro h
    apply hmin.mpr
    cases h with
    | inl hA' =>
      have hb := hA.mp hA'
      exact Or.inr (by omega)
    | inr hB' =>
      have hb := hB.mp hB'
      exact Or.inl (by omega)

/-- General-`n` adjacency characterisation for `n ≥ 2`. -/
theorem p5Cyc_eq_one_iff_adj {n : Nat} (hn : 1 < n) (a b : Fin n) :
    p5Cyc n a.val b.val = 1 ↔
      (a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val := by
  by_cases h : b.val ≤ a.val
  · exact p5Cyc_eq_one_iff_adj_of_le hn a b h
  · have h' : a.val ≤ b.val := by omega
    have hswap := p5Cyc_eq_one_iff_adj_of_le hn b a h'
    rw [p5Cyc_symm a b, hswap]
    exact Or.comm

end Pod5

#print axioms Pod5.p5Cyc_eq_of_le
#print axioms Pod5.p5Cyc_eq_of_ge
#print axioms Pod5.p5Cyc_symm
#print axioms Pod5.p5Cyc_lt
#print axioms Pod5.p5Cyc_le_half
#print axioms Pod5.p5Cyc_zero_iff
#print axioms Pod5.p5Cyc7_lt_two_iff
#print axioms Pod5.p5Cyc7_eq_one_iff_adj
#print axioms Pod5.p5Cyc_eq_one_iff_adj_of_le
#print axioms Pod5.p5Cyc_eq_one_iff_adj
