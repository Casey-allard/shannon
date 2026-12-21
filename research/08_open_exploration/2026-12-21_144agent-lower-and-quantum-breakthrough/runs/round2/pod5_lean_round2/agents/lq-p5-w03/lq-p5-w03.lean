import Init
import Init.Omega

namespace Pod5

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-! ### Basic cyclic-distance bounds -/

/-- If `b ≤ a < n`, the stepped difference is `a - b`. -/
theorem cyc_mod_of_le {n a b : Nat} (hb : b ≤ a) (ha : a < n) :
    (a + n - b) % n = a - b := by
  have h1 : a + n - b = (a - b) + n := by omega
  rw [h1, Nat.add_mod_right]
  exact Nat.mod_eq_of_lt (by omega)

/-- If `a < b < n`, the stepped difference is already reduced. -/
theorem cyc_mod_of_lt {n a b : Nat} (hab : a < b) (hb : b < n) :
    (a + n - b) % n = a + n - b := by
  apply Nat.mod_eq_of_lt
  omega

theorem cyc_le_of_ge {n a b : Nat} (hb : b ≤ a) (ha : a < n) :
    p5Cyc n a b ≤ a - b := by
  unfold p5Cyc
  rw [cyc_mod_of_le hb ha]
  exact Nat.min_le_left _ _

theorem cyc_le_of_ge_compl {n a b : Nat} (hb : b ≤ a) (ha : a < n) :
    p5Cyc n a b ≤ n - (a - b) := by
  unfold p5Cyc
  rw [cyc_mod_of_le hb ha]
  exact Nat.min_le_right _ _

theorem cyc_le_of_lt {n a b : Nat} (hab : a < b) (hb : b < n) :
    p5Cyc n a b ≤ b - a := by
  unfold p5Cyc
  rw [cyc_mod_of_lt hab hb]
  have h : n - (a + n - b) = b - a := by omega
  rw [← h]
  exact Nat.min_le_right _ _

theorem cyc_le_of_lt_mod {n a b : Nat} (hab : a < b) (hb : b < n) :
    p5Cyc n a b ≤ a + n - b := by
  unfold p5Cyc
  rw [cyc_mod_of_lt hab hb]
  exact Nat.min_le_left _ _

/-! ### The finite residue case split for `p5Cyc 7` -/

theorem min7_lt_two {x : Nat} (hx : x < 7) (h : min x (7 - x) < 2) :
    x = 0 ∨ x = 1 ∨ x = 6 := by
  rw [Nat.min_def] at h
  split at h <;> omega

/-- On `Z/7`, cyclic distance `< 2` means equal or adjacent cyclically,
including the two wraparound adjacent pairs `(0,6)` and `(6,0)`. -/
theorem cyc7_case {ku kv : Nat} (hku : ku < 7) (hkv : kv < 7)
    (h : p5Cyc 7 ku kv < 2) :
    ku = kv ∨ kv = ku + 1 ∨ ku = kv + 1 ∨
      (ku = 0 ∧ kv = 6) ∨ (ku = 6 ∧ kv = 0) := by
  unfold p5Cyc at h
  by_cases hle : kv ≤ ku
  · have hd : (ku + 7 - kv) % 7 = ku - kv := by
      have h1 : ku + 7 - kv = (ku - kv) + 7 := by omega
      rw [h1, Nat.add_mod_right]
      exact Nat.mod_eq_of_lt (by omega)
    rw [hd] at h
    have hcases := min7_lt_two (by omega : ku - kv < 7) h
    rcases hcases with h0 | h1 | h6
    · omega
    · right; right; left; omega
    · right; right; right; right; omega
  · have hlt : ku < kv := by omega
    have hd : (ku + 7 - kv) % 7 = ku + 7 - kv := by
      apply Nat.mod_eq_of_lt
      omega
    rw [hd] at h
    have hcases := min7_lt_two (by omega : ku + 7 - kv < 7) h
    rcases hcases with h0 | h1 | h6
    · omega
    · right; right; right; left; omega
    · right; left; omega

/-- Integer quotient of a resolution-`q` numerator is a `Fin 7` label. -/
theorem div_lt_seven {q u : Nat} (hq : 0 < q) (hu : u < 7 * q) : u / q < 7 := by
  rw [Nat.div_lt_iff_lt_mul hq]
  omega

/-! ### Main per-coordinate lemma -/

/-- If two resolution-`q` numerators have their floor labels at cyclic
distance `< 2` in `Z/7`, then the scaled cyclic distance is `< 2q`. -/
theorem p5_floor_conflict_imp {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7 * q) u.val v.val < 2 * q := by
  let ku := u.val / q
  let kv := v.val / q
  let ru := u.val % q
  let rv := v.val % q
  have hu : u.val = q * ku + ru := (Nat.div_add_mod u.val q).symm
  have hv : v.val = q * kv + rv := (Nat.div_add_mod v.val q).symm
  have hru : ru < q := Nat.mod_lt _ hq
  have hrv : rv < q := Nat.mod_lt _ hq
  have hku : ku < 7 := div_lt_seven hq u.isLt
  have hkv : kv < 7 := div_lt_seven hq v.isLt
  have hh : p5Cyc 7 ku kv < 2 := h
  have hcases := cyc7_case hku hkv hh
  rcases hcases with hsame | hadj1 | hadj2 | hwrap1 | hwrap2
  · -- same floor: ku = kv
    have hv' : v.val = q * ku + rv := by rw [hv, ← hsame]
    rcases Nat.lt_or_ge ru rv with hlt | hge
    · -- ru < rv, so u < v and v - u = rv - ru < q
      have huv : u.val < v.val := by
        rw [hu, hv']
        omega
      have hsub : v.val - u.val = rv - ru := by
        rw [hu, hv']
        omega
      have hcyc := cyc_le_of_lt (n := 7 * q) huv v.isLt
      rw [hsub] at hcyc
      omega
    · -- rv ≤ ru, so v ≤ u and u - v = ru - rv < q
      have hvu : v.val ≤ u.val := by
        rw [hu, hv']
        omega
      have hsub : u.val - v.val = ru - rv := by
        rw [hu, hv']
        omega
      have hcyc := cyc_le_of_ge (n := 7 * q) hvu u.isLt
      rw [hsub] at hcyc
      omega
  · -- ordinary adjacent floor: kv = ku + 1
    have hv' : v.val = q * ku + q + rv := by
      rw [hv, hadj1, Nat.mul_add, Nat.mul_one]
    have huv : u.val < v.val := by
      rw [hu, hv']
      omega
    have hsub : v.val - u.val = q + rv - ru := by
      rw [hu, hv']
      omega
    have hcyc := cyc_le_of_lt (n := 7 * q) huv v.isLt
    rw [hsub] at hcyc
    omega
  · -- ordinary adjacent floor: ku = kv + 1
    have hu' : u.val = q * kv + q + ru := by
      rw [hu, hadj2, Nat.mul_add, Nat.mul_one]
    have hvu : v.val < u.val := by
      rw [hv, hu']
      omega
    have hsub : u.val - v.val = q + ru - rv := by
      rw [hv, hu']
      omega
    have hcyc := cyc_le_of_ge (n := 7 * q) (Nat.le_of_lt hvu) u.isLt
    rw [hsub] at hcyc
    omega
  · -- wraparound: ku = 0, kv = 6; the short distance crosses zero
    rcases hwrap1 with ⟨hku0, hkv6⟩
    have hu' : u.val = ru := by
      rw [hu, hku0, Nat.mul_zero, Nat.zero_add]
    have hv' : v.val = q * 6 + rv := by
      rw [hv, hkv6]
    have huv : u.val < v.val := by
      rw [hu', hv']
      omega
    have hcyc := cyc_le_of_lt_mod (n := 7 * q) huv v.isLt
    have hbound : u.val + 7 * q - v.val < 2 * q := by
      rw [hu', hv']
      omega
    omega
  · -- wraparound: ku = 6, kv = 0; the short distance crosses zero
    rcases hwrap2 with ⟨hku6, hkv0⟩
    have hu' : u.val = q * 6 + ru := by
      rw [hu, hku6]
    have hv' : v.val = rv := by
      rw [hv, hkv0, Nat.mul_zero, Nat.zero_add]
    have hvu : v.val ≤ u.val := by
      rw [hu', hv']
      omega
    have hcyc := cyc_le_of_ge_compl (n := 7 * q) hvu u.isLt
    have hbound : 7 * q - (u.val - v.val) < 2 * q := by
      rw [hu', hv']
      omega
    omega

/-- Contrapositive form: if the scaled cyclic distance is at least `2q`, then
the floor labels in `Z/7` have cyclic distance at least `2` (in particular
they are unequal). -/
theorem p5_floor_nonconflict {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : 2 * q ≤ p5Cyc (7 * q) u.val v.val) :
    2 ≤ p5Cyc 7 (u.val / q) (v.val / q) := by
  by_cases hlt : p5Cyc 7 (u.val / q) (v.val / q) < 2
  · have hconf := p5_floor_conflict_imp hq u v hlt
    omega
  · omega

theorem p5Cyc_self (n a : Nat) : p5Cyc n a a = 0 := by
  unfold p5Cyc
  have h : a + n - a = n := by omega
  rw [h, Nat.mod_self]
  simp

/-- The floor map is injective on non-conflicting pairs: equal floor labels
would have cyclic distance `0 < 2`. -/
theorem p5_floor_labels_ne {q : Nat} (hq : 0 < q) (u v : Fin (7 * q))
    (h : 2 * q ≤ p5Cyc (7 * q) u.val v.val) :
    u.val / q ≠ v.val / q := by
  have hge := p5_floor_nonconflict hq u v h
  intro heq
  rw [heq, p5Cyc_self] at hge
  omega

#print axioms Pod5.cyc_mod_of_le
#print axioms Pod5.cyc_mod_of_lt
#print axioms Pod5.cyc_le_of_ge
#print axioms Pod5.cyc_le_of_ge_compl
#print axioms Pod5.cyc_le_of_lt
#print axioms Pod5.cyc_le_of_lt_mod
#print axioms Pod5.min7_lt_two
#print axioms Pod5.cyc7_case
#print axioms Pod5.div_lt_seven
#print axioms Pod5.p5_floor_conflict_imp
#print axioms Pod5.p5_floor_nonconflict
#print axioms Pod5.p5Cyc_self
#print axioms Pod5.p5_floor_labels_ne

end Pod5
