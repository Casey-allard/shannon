import Init
import Init.Omega

/-!
# `lq-p5-w04` — the floor-transfer reduction for resolution-q torus packings

This self-contained `Init`-only file formalizes the central reduction used by
the lower-bound engine: a packing in the exact rational torus
`T = R / (7/2) Z` at resolution `q` maps by coordinatewise division by `q`
to a packing in `Z_7^d` of the same cardinality.

The key per-coordinate arithmetic fact is that if the quotients
`u / q` and `v / q` (which live in `Fin 7`) are equal or adjacent cyclically,
then `u` and `v` (which live in `Fin (7*q)`) are at cyclic distance `< 2*q`.
-/

namespace Pod5

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Integer-scaled torus points at resolution `q`: coordinate `u` means `u/(2q)`
modulo `7/2`; numerator range `0 .. 7q-1`. -/
def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2   -- equal or adjacent in C7

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-- Floor map from resolution-`q` torus numerators to `Z_7^d`. -/
def p5FloorMap (q d : Nat) (hq : 0 < q) (x : TorusPoint q d) : Z7Point d :=
  fun i => ⟨(x i).val / q, (Nat.div_lt_iff_lt_mul hq).2 (x i).isLt⟩

/-! ## Elementary formula for `p5Cyc` -/

/-- For `0 < n` and `a ≤ b < n`, `p5Cyc n a b` is the minimum of the forward
and backward gaps. -/
theorem p5Cyc_eq_of_le {n a b : Nat} (_hn : 0 < n) (hab : a ≤ b) (hb : b < n) :
    p5Cyc n a b = min (b - a) (n - (b - a)) := by
  unfold p5Cyc
  have h1 : a + n - b = n - (b - a) := by omega
  rw [h1]
  dsimp only
  by_cases h : b - a = 0
  · have h2 : n - (b - a) = n := by omega
    rw [h2, Nat.mod_self]
    rw [h]
    simp
  · have hlt : n - (b - a) < n := by omega
    rw [Nat.mod_eq_of_lt hlt]
    have h3 : n - (n - (b - a)) = b - a := by omega
    rw [h3, Nat.min_comm]

/-- For `b ≤ a < n`, `p5Cyc n a b` is the minimum of the forward and backward
gaps. -/
theorem p5Cyc_eq_of_ge {n a b : Nat} (hb : b ≤ a) (ha : a < n) :
    p5Cyc n a b = min (a - b) (n - (a - b)) := by
  unfold p5Cyc
  have h1 : a + n - b = n + (a - b) := by omega
  rw [h1]
  rw [Nat.add_comm n (a - b), Nat.add_mod_right]
  have hlt : a - b < n := by omega
  rw [Nat.mod_eq_of_lt hlt]

/-- Symmetry of the cyclic distance on `Z/n` for inputs in range. -/
theorem p5Cyc_symm {n a b : Nat} (hn : 0 < n) (ha : a < n) (hb : b < n) :
    p5Cyc n a b = p5Cyc n b a := by
  by_cases hab : a ≤ b
  · rw [p5Cyc_eq_of_le hn hab hb,
      p5Cyc_eq_of_ge (n := n) (a := b) (b := a) hab hb]
  · have hba : b ≤ a := by omega
    rw [p5Cyc_eq_of_ge (n := n) (a := a) (b := b) hba ha,
      p5Cyc_eq_of_le hn hba ha]

/-- `p5Cyc 7 a a = 0`, in particular `< 2`. -/
theorem p5Cyc_self (n a : Nat) (hn : 0 < n) : p5Cyc n a a = 0 := by
  unfold p5Cyc
  have h : a + n - a = n := by omega
  rw [h, Nat.mod_self]
  simp

theorem p5Cyc_self_lt_two (a : Nat) : p5Cyc 7 a a < 2 := by
  rw [p5Cyc_self 7 a (by omega)]
  omega

/-! ## Per-coordinate floor lemma -/

/-- Auxiliary form for `u/q ≤ v/q`. -/
theorem p5Cyc_floor_aux (q u v : Nat) (hq : 0 < q)
    (hu : u < 7 * q) (hv : v < 7 * q)
    (huv : u / q ≤ v / q)
    (h : p5Cyc 7 (u / q) (v / q) < 2) :
    p5Cyc (7 * q) u v < 2 * q := by
  have hq7 : 0 < 7 * q := by omega
  have hua : u / q < 7 := by
    apply Nat.div_lt_of_lt_mul (m := u) (n := q) (k := 7)
    omega
  have hva : v / q < 7 := by
    apply Nat.div_lt_of_lt_mul (m := v) (n := q) (k := 7)
    omega
  have huq0 : 0 ≤ u / q := Nat.zero_le _
  have hvq0 : 0 ≤ v / q := Nat.zero_le _
  have hu_eq : q * (u / q) + u % q = u := Nat.div_add_mod u q
  have hv_eq : q * (v / q) + v % q = v := Nat.div_add_mod v q
  have hru : u % q < q := Nat.mod_lt u hq
  have hrv : v % q < q := Nat.mod_lt v hq
  have h7 : p5Cyc 7 (u / q) (v / q) =
      min (v / q - u / q) (7 - (v / q - u / q)) :=
    p5Cyc_eq_of_le (by omega) huv hva
  rw [h7] at h
  have hcases : v / q - u / q = 0 ∨ v / q - u / q = 1 ∨ v / q - u / q = 6 := by
    by_cases hmin : v / q - u / q ≤ 7 - (v / q - u / q)
    · rw [Nat.min_eq_left hmin] at h
      omega
    · have hmin' : 7 - (v / q - u / q) ≤ v / q - u / q := by omega
      rw [Nat.min_eq_right hmin'] at h
      omega
  rcases hcases with h0 | h1 | h6
  · -- same block
    have hbeq : v / q = u / q := by omega
    by_cases huv' : u ≤ v
    · rw [p5Cyc_eq_of_le hq7 huv' hv]
      apply Nat.lt_of_le_of_lt (Nat.min_le_left _ _)
      rw [hbeq] at hv_eq
      have hgap : v - u < q := by omega
      omega
    · have hvu : v ≤ u := by omega
      rw [p5Cyc_eq_of_ge (n := 7 * q) (a := u) (b := v) hvu hu]
      apply Nat.lt_of_le_of_lt (Nat.min_le_left _ _)
      rw [hbeq] at hv_eq
      have hgap : u - v < q := by omega
      omega
  · -- next block
    have hbeq : v / q = u / q + 1 := by omega
    have huv' : u ≤ v := by
      rw [hbeq, Nat.mul_add, Nat.mul_one] at hv_eq
      omega
    rw [p5Cyc_eq_of_le hq7 huv' hv]
    apply Nat.lt_of_le_of_lt (Nat.min_le_left _ _)
    rw [hbeq, Nat.mul_add, Nat.mul_one] at hv_eq
    omega
  · -- wrap around: block 0 versus block 6
    have ha0 : u / q = 0 := by omega
    have hb6 : v / q = 6 := by omega
    have huv' : u ≤ v := by
      rw [ha0] at hu_eq
      rw [hb6] at hv_eq
      omega
    rw [p5Cyc_eq_of_le hq7 huv' hv]
    apply Nat.lt_of_le_of_lt (Nat.min_le_right _ _)
    rw [ha0] at hu_eq
    rw [hb6] at hv_eq
    omega

/-- Per-coordinate floor lemma: if the floor quotients are equal or cyclically
adjacent in `Z_7`, then the original numerators are at cyclic distance `< 2q`
in `Z_(7q)`. -/
theorem p5Cyc_floor_lt (q u v : Nat) (hq : 0 < q)
    (hu : u < 7 * q) (hv : v < 7 * q)
    (h : p5Cyc 7 (u / q) (v / q) < 2) :
    p5Cyc (7 * q) u v < 2 * q := by
  have hq7 : 0 < 7 * q := by omega
  have hua : u / q < 7 := by
    apply Nat.div_lt_of_lt_mul (m := u) (n := q) (k := 7)
    omega
  have hva : v / q < 7 := by
    apply Nat.div_lt_of_lt_mul (m := v) (n := q) (k := 7)
    omega
  have huq0 : 0 ≤ u / q := Nat.zero_le _
  have hvq0 : 0 ≤ v / q := Nat.zero_le _
  by_cases hle : u / q ≤ v / q
  · exact p5Cyc_floor_aux q u v hq hu hv hle h
  · have hge : v / q ≤ u / q := by omega
    have hswap7 : p5Cyc 7 (v / q) (u / q) < 2 := by
      rw [p5Cyc_symm (n := 7) (by omega) hva hua]
      exact h
    have haux := p5Cyc_floor_aux q v u hq hv hu hge hswap7
    rw [p5Cyc_symm (n := 7 * q) hq7 hv hu] at haux
    exact haux

/-- Pure-integer per-coordinate floor conflict implication. -/
theorem p5_floor_conflict_imp (q d : Nat) (hq : 0 < q)
    (u v : TorusPoint q d)
    (h : p5Z7Conflict d (p5FloorMap q d hq u) (p5FloorMap q d hq v)) :
    p5TorusConflict q d u v := by
  intro i
  exact p5Cyc_floor_lt q (u i).val (v i).val hq (u i).isLt (v i).isLt (h i)

/-- The floor map sends `Z_7`-conflicts on floors to torus conflicts. -/
theorem p5FloorMap_conflict (q d : Nat) (hq : 0 < q)
    (x y : TorusPoint q d)
    (h : p5Z7Conflict d (p5FloorMap q d hq x) (p5FloorMap q d hq y)) :
    p5TorusConflict q d x y :=
  p5_floor_conflict_imp q d hq x y h

/-! ## Injectivity on packings and transfer of packings -/

/-- On a torus packing, the floor map is injective. -/
theorem p5FloorMap_injOn (q d : Nat) (hq : 0 < q)
    (S : List (TorusPoint q d)) (hS : p5TorusPacking q d S) :
    ∀ x ∈ S, ∀ y ∈ S,
      p5FloorMap q d hq x = p5FloorMap q d hq y → x = y := by
  intro x hx y hy heq
  by_cases hxy : x = y
  · exact hxy
  · exfalso
    have hconf : p5Z7Conflict d (p5FloorMap q d hq x) (p5FloorMap q d hq y) := by
      intro i
      rw [heq]
      exact p5Cyc_self_lt_two ((p5FloorMap q d hq y i).val)
    have ht : p5TorusConflict q d x y :=
      p5FloorMap_conflict q d hq x y hconf
    exact (hS.2 x hx y hy hxy) ht

/-- An auxiliary map-nodup lemma for lists. -/
theorem p5List_nodup_map {α β : Type} (f : α → β) :
    ∀ (l : List α), l.Nodup →
      (∀ a ∈ l, ∀ b ∈ l, f a = f b → a = b) →
      (l.map f).Nodup
  | [], _, _ => List.nodup_nil
  | a :: t, h, hinj => by
      rw [List.nodup_cons] at h
      obtain ⟨ha_notin, ht_nodup⟩ := h
      rw [List.map_cons, List.nodup_cons]
      constructor
      · intro hmem
        rw [List.mem_map] at hmem
        obtain ⟨c, hc, hfc⟩ := hmem
        have hac : a = c := by
          apply hinj a (by simp) c (by simp [hc])
          exact hfc.symm
        subst hac
        exact ha_notin hc
      · exact p5List_nodup_map f t ht_nodup
          (fun x hx y hy => hinj x (by simp [hx]) y (by simp [hy]))

/-- The floor map of a resolution-`q` torus packing is a `Z_7^d` packing of
the same length. -/
theorem p5TorusPacking_floor_map (q d : Nat) (hq : 0 < q)
    (S : List (TorusPoint q d)) (hS : p5TorusPacking q d S) :
    p5Z7Packing d (S.map (p5FloorMap q d hq)) ∧
      (S.map (p5FloorMap q d hq)).length = S.length := by
  constructor
  · constructor
    · exact p5List_nodup_map (p5FloorMap q d hq) S hS.1
        (p5FloorMap_injOn q d hq S hS)
    · intro x hx y hy hne hconf
      rw [List.mem_map] at hx
      rw [List.mem_map] at hy
      obtain ⟨a, ha, rfl⟩ := hx
      obtain ⟨b, hb, rfl⟩ := hy
      have hab : a ≠ b := by
        intro hab
        apply hne
        rw [hab]
      exact (hS.2 a ha b hb hab) (p5FloorMap_conflict q d hq a b hconf)
  · exact List.length_map _

/-- Corollary: any resolution-`q` torus packing of size `M` yields a
`Z_7^d` packing of the same size `M`. -/
theorem p5TorusPacking_exists_z7_packing (q d : Nat) (hq : 0 < q)
    (S : List (TorusPoint q d)) (hS : p5TorusPacking q d S) :
    ∃ T : List (Z7Point d), p5Z7Packing d T ∧ T.length = S.length := by
  refine ⟨S.map (p5FloorMap q d hq), ?_⟩
  exact p5TorusPacking_floor_map q d hq S hS

end Pod5

#print axioms Pod5.p5Cyc_eq_of_le
#print axioms Pod5.p5Cyc_eq_of_ge
#print axioms Pod5.p5Cyc_symm
#print axioms Pod5.p5Cyc_self
#print axioms Pod5.p5Cyc_self_lt_two
#print axioms Pod5.p5Cyc_floor_aux
#print axioms Pod5.p5Cyc_floor_lt
#print axioms Pod5.p5_floor_conflict_imp
#print axioms Pod5.p5FloorMap_conflict
#print axioms Pod5.p5FloorMap_injOn
#print axioms Pod5.p5List_nodup_map
#print axioms Pod5.p5TorusPacking_floor_map
#print axioms Pod5.p5TorusPacking_exists_z7_packing
