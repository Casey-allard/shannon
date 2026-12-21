import Init
import Init.Omega

/-!
Pod5Master.lean — lead's integrated pure-Lean 4.32.2 (`Init` only, no Mathlib/Std)
formalization of the exact rational continuous-torus packing -> Theta(C7) lower bound,
plus discrete-witness reduction.

Main results (namespace Pod5):
  p5FloorLemma                 per-coordinate floor arithmetic
  p5TorusPacking_exists_z7_packing   resolution-q torus packing -> Z7^d packing, same size
  p5Nodup_map_of_injOn         list Nodup under injective map
  p5Z7Packing_product          Cartesian product of discrete packings (dimensions add, sizes multiply)
  p5Z7Packing_pow              M-point packing in dim d -> M^k-point packing in dim d*k
  p5ThetaGe_of_z7Packing       discrete packing -> ThetaGe M d
  p5ThetaGeRat_of_ineq         rational decimal lower-bound implication
  p5Master_z7_to_thetaGe       discrete certificate -> ThetaGe
  p5Master_torus_to_thetaGe    rational torus certificate -> ThetaGe  (MAIN THEOREM)
  p5Master_z7_to_thetaGeRat    discrete certificate -> ThetaGeRat
  p5Master_torus_to_thetaGeRat rational torus certificate -> ThetaGeRat
  p5TorusD5_368_baseline       size-368 torus packing in d=5 -> ThetaGeRat baseline

All theorems are checked by #print axioms at the end of the file.
-/

set_option linter.unusedVariables false

namespace Pod5

def p5AbsDiff (a b : Nat) : Nat := if a ≤ b then b - a else a - b

def p5Cyc (n a b : Nat) : Nat := min (p5AbsDiff a b) (n - p5AbsDiff a b)

theorem p5AbsDiff_comm (a b : Nat) : p5AbsDiff a b = p5AbsDiff b a := by
  unfold p5AbsDiff
  by_cases h : a ≤ b
  · by_cases h' : b ≤ a
    · have hab : a = b := Nat.le_antisymm h h'
      subst hab
      simp
    · have hlt : a < b := Nat.lt_of_not_le h'
      simp [h, h']
  · have hlt : b < a := Nat.lt_of_not_le h
    have hba : b ≤ a := Nat.le_of_lt hlt
    simp [h, hba]

theorem p5Cyc_comm (n a b : Nat) : p5Cyc n a b = p5Cyc n b a := by
  unfold p5Cyc
  rw [p5AbsDiff_comm a b]

theorem p5AbsDiff_lt {a b n : Nat} (ha : a < n) (hb : b < n) : p5AbsDiff a b < n := by
  unfold p5AbsDiff
  by_cases h : a ≤ b <;> simp [h] <;> omega

theorem p5AbsDiff_eq_zero_iff (a b : Nat) : p5AbsDiff a b = 0 ↔ a = b := by
  unfold p5AbsDiff
  by_cases h : a ≤ b
  · simp only [h, if_true]
    omega
  · simp only [h, if_false]
    omega

theorem p5Cyc_eq_zero_iff {n : Nat} (hn : 0 < n) (a b : Fin n) :
    p5Cyc n a.val b.val = 0 ↔ a = b := by
  unfold p5Cyc
  have hlt : p5AbsDiff a.val b.val < n := p5AbsDiff_lt a.isLt b.isLt
  constructor
  · intro h
    have hz : p5AbsDiff a.val b.val = 0 := by
      rcases Nat.eq_zero_or_pos (p5AbsDiff a.val b.val) with h0 | hpos
      · exact h0
      · rw [Nat.min_def] at h
        split at h <;> omega
    exact Fin.ext ((p5AbsDiff_eq_zero_iff a.val b.val).mp hz)
  · intro h
    subst h
    simp [p5AbsDiff]

theorem p5Cyc_lt_self {n : Nat} (hn : 0 < n) (a b : Fin n) : p5Cyc n a.val b.val < n := by
  unfold p5Cyc
  have hlt : p5AbsDiff a.val b.val < n := p5AbsDiff_lt a.isLt b.isLt
  rw [Nat.min_def]
  split <;> omega

theorem p5Cyc7_lt_two_cases {ku kv : Nat} (hku : ku < 7) (hkv : kv < 7)
    (h : p5Cyc 7 ku kv < 2) :
    ku = kv ∨ ku + 1 = kv ∨ kv + 1 = ku ∨ (ku = 6 ∧ kv = 0) ∨ (ku = 0 ∧ kv = 6) := by
  unfold p5Cyc p5AbsDiff at h
  by_cases hle : ku ≤ kv
  · rw [if_pos hle] at h
    by_cases hle' : kv ≤ ku
    · have : ku = kv := Nat.le_antisymm hle hle'
      exact Or.inl this
    · have hlt : ku < kv := Nat.lt_of_not_le hle'
      rw [Nat.min_def] at h
      rcases Nat.lt_or_ge (kv - ku) 2 with h2 | h2
      · have h1 : kv - ku = 1 := by omega
        exact Or.inr (Or.inl (by omega))
      · have h7 : 7 - (kv - ku) < 2 := by
          split at h <;> omega
        exact Or.inr (Or.inr (Or.inr (Or.inr (by omega))))
  · rw [if_neg hle] at h
    have hlt : kv < ku := Nat.lt_of_not_le hle
    rw [Nat.min_def] at h
    rcases Nat.lt_or_ge (ku - kv) 2 with h2 | h2
    · have h1 : ku - kv = 1 := by omega
      exact Or.inr (Or.inr (Or.inl (by omega)))
    · have h7 : 7 - (ku - kv) < 2 := by
        split at h <;> omega
      exact Or.inr (Or.inr (Or.inr (Or.inl (by omega))))

theorem p5FloorLemma {q : Nat} (hq : 0 < q) (u v : Fin (7*q))
    (h : p5Cyc 7 (u.val / q) (v.val / q) < 2) :
    p5Cyc (7*q) u.val v.val < 2*q := by
  have hku : u.val / q < 7 := by
    rw [Nat.div_lt_iff_lt_mul hq]
    exact u.isLt
  have hkv : v.val / q < 7 := by
    rw [Nat.div_lt_iff_lt_mul hq]
    exact v.isLt
  have hu1 : q * (u.val / q) ≤ u.val := by
    have := Nat.div_add_mod u.val q
    omega
  have hu2 : u.val < q * (u.val / q) + q := by
    have hm := Nat.mod_lt u.val hq
    have := Nat.div_add_mod u.val q
    omega
  have hv1 : q * (v.val / q) ≤ v.val := by
    have := Nat.div_add_mod v.val q
    omega
  have hv2 : v.val < q * (v.val / q) + q := by
    have hm := Nat.mod_lt v.val hq
    have := Nat.div_add_mod v.val q
    omega
  rcases p5Cyc7_lt_two_cases hku hkv h with
    heq | hstep | hstep | ⟨h6,h0⟩ | ⟨h0,h6⟩
  · have hsub : v.val < q * (u.val / q) + q := by
      rw [← heq] at hv2
      exact hv2
    have hqk : q * (u.val / q) = q * (v.val / q) := by rw [heq]
    have h1 : p5AbsDiff u.val v.val < q := by
      unfold p5AbsDiff
      by_cases huv : u.val ≤ v.val
      · rw [if_pos huv]; omega
      · rw [if_neg huv]; omega
    unfold p5Cyc
    exact Nat.lt_of_le_of_lt (Nat.min_le_left _ _) (by omega)
  · have hvq : v.val / q = u.val / q + 1 := hstep.symm
    have hqk : q * (v.val / q) = q * (u.val / q) + q := by
      rw [hvq, Nat.mul_add, Nat.mul_one]
    have huv : u.val < v.val := by omega
    have h1 : p5AbsDiff u.val v.val = v.val - u.val := by
      unfold p5AbsDiff; simp [Nat.le_of_lt huv]
    have hlt : v.val - u.val < 2*q := by omega
    unfold p5Cyc
    rw [h1]
    exact Nat.lt_of_le_of_lt (Nat.min_le_left _ _) hlt
  · have huq : u.val / q = v.val / q + 1 := hstep.symm
    have hqk : q * (u.val / q) = q * (v.val / q) + q := by
      rw [huq, Nat.mul_add, Nat.mul_one]
    have hvu : v.val < u.val := by omega
    have hle : ¬ u.val ≤ v.val := by omega
    have h1 : p5AbsDiff u.val v.val = u.val - v.val := by
      unfold p5AbsDiff; simp [hle]
    have hlt : u.val - v.val < 2*q := by omega
    unfold p5Cyc
    rw [h1]
    exact Nat.lt_of_le_of_lt (Nat.min_le_left _ _) hlt
  · have hu6 : q * (u.val / q) = q * 6 := by rw [h6]
    have hv0 : q * (v.val / q) = 0 := by rw [h0]; simp
    have huv : v.val < u.val := by omega
    have h1 : p5AbsDiff u.val v.val = u.val - v.val := by
      unfold p5AbsDiff; simp [show ¬ u.val ≤ v.val by omega]
    have hle : 7*q - (u.val - v.val) < 2*q := by omega
    unfold p5Cyc
    rw [h1]
    exact Nat.lt_of_le_of_lt (Nat.min_le_right _ _) hle
  · have hu0 : q * (u.val / q) = 0 := by rw [h0]; simp
    have hv6 : q * (v.val / q) = q * 6 := by rw [h6]
    have hvu : u.val < v.val := by omega
    have h1 : p5AbsDiff u.val v.val = v.val - u.val := by
      unfold p5AbsDiff; simp [show u.val ≤ v.val by omega]
    have hle : 7*q - (v.val - u.val) < 2*q := by omega
    unfold p5Cyc
    rw [h1]
    exact Nat.lt_of_le_of_lt (Nat.min_le_right _ _) hle

end Pod5

namespace Pod5

def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def Z7Point (d : Nat) := Fin d → Fin 7

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

def p5FloorCoord {q : Nat} (hq : 0 < q) (u : Fin (7 * q)) : Fin 7 :=
  ⟨u.val / q, by rw [Nat.div_lt_iff_lt_mul hq]; exact u.isLt⟩

def p5FloorPoint (q d : Nat) (hq : 0 < q) (x : TorusPoint q d) : Z7Point d :=
  fun i => p5FloorCoord hq (x i)

theorem p5FloorPoint_conflict {q d : Nat} (hq : 0 < q) (x y : TorusPoint q d)
    (h : p5Z7Conflict d (p5FloorPoint q d hq x) (p5FloorPoint q d hq y)) :
    p5TorusConflict q d x y := by
  intro i
  exact p5FloorLemma hq (x i) (y i) (h i)

theorem p5FloorPoint_eq_of_conflict {q d : Nat} (hq : 0 < q) (x y : TorusPoint q d)
    (hxy : p5FloorPoint q d hq x = p5FloorPoint q d hq y) : p5TorusConflict q d x y := by
  apply p5FloorPoint_conflict hq x y
  intro i
  have hi : p5FloorPoint q d hq x i = p5FloorPoint q d hq y i := by rw [hxy]
  rw [hi]
  have h0 : p5Cyc 7 (p5FloorPoint q d hq y i).val (p5FloorPoint q d hq y i).val = 0 := by
    simp [p5Cyc, p5AbsDiff]
  omega

theorem p5FloorPoint_injOn {q d : Nat} (hq : 0 < q) {S : List (TorusPoint q d)}
    (hS : p5TorusPacking q d S) :
    ∀ x ∈ S, ∀ y ∈ S, p5FloorPoint q d hq x = p5FloorPoint q d hq y → x = y := by
  intro x hx y hy hxy
  by_cases h : x = y
  · exact h
  · exfalso
    exact hS.2 x hx y hy h (p5FloorPoint_eq_of_conflict hq x y hxy)

theorem p5Nodup_map_of_injOn {α β : Type} {f : α → β} {S : List α}
    (hinj : ∀ x ∈ S, ∀ y ∈ S, f x = f y → x = y) (hS : S.Nodup) :
    (S.map f).Nodup := by
  induction S with
  | nil => simp
  | cons a l ih =>
      rw [List.nodup_cons] at hS
      rw [List.map_cons, List.nodup_cons]
      constructor
      · intro hmem
        rcases List.mem_map.mp hmem with ⟨b, hb, hfb⟩
        have haS : a ∈ a :: l := List.mem_cons_self
        have hbS : b ∈ a :: l := List.mem_cons_of_mem a hb
        have hab : a = b := hinj a haS b hbS hfb.symm
        subst hab
        exact hS.1 hb
      · exact ih (fun x hx y hy => hinj x (List.mem_cons_of_mem a hx) y (List.mem_cons_of_mem a hy)) hS.2

theorem p5FloorPoint_map_packing {q d : Nat} (hq : 0 < q) {S : List (TorusPoint q d)}
    (hS : p5TorusPacking q d S) :
    p5Z7Packing d (S.map (p5FloorPoint q d hq)) ∧
      (S.map (p5FloorPoint q d hq)).length = S.length := by
  constructor
  · constructor
    · exact p5Nodup_map_of_injOn (p5FloorPoint_injOn hq hS) hS.1
    · intro a ha b hb hab
      rcases List.mem_map.mp ha with ⟨x, hx, rfl⟩
      rcases List.mem_map.mp hb with ⟨y, hy, rfl⟩
      have hxy : x ≠ y := fun h => hab (by rw [h])
      intro hc
      exact hS.2 x hx y hy hxy (p5FloorPoint_conflict hq x y hc)
  · exact List.length_map _

theorem p5TorusPacking_exists_z7_packing {q d : Nat} (hq : 0 < q) {S : List (TorusPoint q d)}
    (hS : p5TorusPacking q d S) :
    ∃ T : List (Z7Point d), p5Z7Packing d T ∧ T.length = S.length :=
  ⟨S.map (p5FloorPoint q d hq), (p5FloorPoint_map_packing hq hS).1,
    (p5FloorPoint_map_packing hq hS).2⟩

end Pod5

namespace Pod5

def p5Cat {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) : Fin (d1 + d2) → α :=
  fun i => Fin.addCases (fun j => x j) (fun j => y j) i

theorem p5Cat_left {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) (j : Fin d1) :
    p5Cat x y (Fin.castAdd d2 j) = x j := by
  unfold p5Cat
  exact Fin.addCases_left j

theorem p5Cat_right {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) (j : Fin d2) :
    p5Cat x y (Fin.natAdd d1 j) = y j := by
  unfold p5Cat
  exact Fin.addCases_right j

theorem p5Cat_inj {α : Type} {d1 d2 : Nat} {x x' : Fin d1 → α} {y y' : Fin d2 → α}
    (h : p5Cat x y = p5Cat x' y') : x = x' ∧ y = y' := by
  constructor
  · funext j
    have hj : p5Cat x y (Fin.castAdd d2 j) = p5Cat x' y' (Fin.castAdd d2 j) := by rw [h]
    rw [p5Cat_left, p5Cat_left] at hj
    exact hj
  · funext j
    have hj : p5Cat x y (Fin.natAdd d1 j) = p5Cat x' y' (Fin.natAdd d1 j) := by rw [h]
    rw [p5Cat_right, p5Cat_right] at hj
    exact hj

theorem p5Z7Conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    p5Z7Conflict (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
      p5Z7Conflict d1 x x' ∧ p5Z7Conflict d2 y y' := by
  constructor
  · intro h
    constructor
    · intro j
      have := h (Fin.castAdd d2 j)
      simpa [p5Cat, Fin.addCases_left] using this
    · intro j
      have := h (Fin.natAdd d1 j)
      simpa [p5Cat, Fin.addCases_right] using this
  · intro h i
    exact Fin.addCases
      (motive := fun i => p5Cyc 7 ((p5Cat x y) i).val ((p5Cat x' y') i).val < 2)
      (fun j => by simpa [p5Cat, Fin.addCases_left] using h.1 j)
      (fun j => by simpa [p5Cat, Fin.addCases_right] using h.2 j) i

def p5PairList {α β : Type} : List α → List β → List (α × β)
  | [], _ => []
  | x :: xs, T => T.map (fun y => (x, y)) ++ p5PairList xs T

theorem p5PairList_mem {α β : Type} {S : List α} {T : List β} {a : α} {b : β} :
    (a, b) ∈ p5PairList S T ↔ a ∈ S ∧ b ∈ T := by
  induction S with
  | nil => simp [p5PairList]
  | cons x xs ih =>
      rw [p5PairList]
      simp only [List.mem_append, List.mem_map, Prod.mk.injEq, List.mem_cons, ih]
      constructor
      · intro h
        rcases h with ⟨y, hy, hxa, hyb⟩ | ⟨haxs, hbT⟩
        · subst hxa; subst hyb
          exact ⟨Or.inl rfl, hy⟩
        · exact ⟨Or.inr haxs, hbT⟩
      · intro h
        rcases h with ⟨hx | hxs, hbT⟩
        · refine Or.inl ⟨b, hbT, ?_, rfl⟩
          exact hx.symm
        · exact Or.inr ⟨hxs, hbT⟩

theorem p5PairList_length {α β : Type} (S : List α) (T : List β) :
    (p5PairList S T).length = S.length * T.length := by
  induction S with
  | nil => simp [p5PairList]
  | cons x xs ih =>
      rw [p5PairList, List.length_append, List.length_map, ih, List.length_cons]
      rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem p5PairList_nodup {α β : Type} {S : List α} {T : List β}
    (hS : S.Nodup) (hT : T.Nodup) : (p5PairList S T).Nodup := by
  induction S with
  | nil => simp [p5PairList]
  | cons x xs ih =>
      rw [List.nodup_cons] at hS
      rw [p5PairList, List.nodup_append]
      refine ⟨?_, ih hS.2, ?_⟩
      · exact List.Pairwise.map (fun y => (x, y))
          (fun a b hab heq => hab (Prod.mk.inj heq).2) hT
      · intro p hp q hq
        rcases p with ⟨a1, b1⟩
        rcases q with ⟨a2, b2⟩
        have hp1 : a1 = x := by
          rcases List.mem_map.mp hp with ⟨y, _, hy⟩
          exact (Prod.mk.inj hy).1.symm
        have hq1 : a2 ∈ xs := ((p5PairList_mem).mp hq).1
        intro hpq
        have h12 : a1 = a2 := (Prod.mk.inj hpq).1
        have hax : a2 = x := by rw [← h12, hp1]
        exact hS.1 (hax ▸ hq1)

def p5ProdListZ7 {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    List (Z7Point (d1 + d2)) :=
  (p5PairList S T).map (fun p => p5Cat p.1 p.2)

theorem p5ProdListZ7_length {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    (p5ProdListZ7 S T).length = S.length * T.length := by
  unfold p5ProdListZ7
  rw [List.length_map, p5PairList_length]

theorem p5Z7Packing_product {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : p5Z7Packing d1 S) (hT : p5Z7Packing d2 T) :
    p5Z7Packing (d1 + d2) (p5ProdListZ7 S T) ∧
      (p5ProdListZ7 S T).length = S.length * T.length := by
  constructor
  · constructor
    · unfold p5ProdListZ7
      apply p5Nodup_map_of_injOn
      · intro p hp q hq heq
        have hmem_p := (p5PairList_mem).mp hp
        have hmem_q := (p5PairList_mem).mp hq
        have hinj := p5Cat_inj heq
        exact Prod.ext hinj.1 hinj.2
      · exact p5PairList_nodup hS.1 hT.1
    · intro a ha b hb hab hc
      unfold p5ProdListZ7 at ha hb
      rcases List.mem_map.mp ha with ⟨p, hp, rfl⟩
      rcases List.mem_map.mp hb with ⟨q, hq, rfl⟩
      have hpq : p ≠ q := fun h => hab (by rw [h])
      have hconf := (p5Z7Conflict_cat_iff p.1 q.1 p.2 q.2).mp hc
      have hmp := (p5PairList_mem).mp hp
      have hmq := (p5PairList_mem).mp hq
      by_cases h1 : p.1 = q.1
      · have h2 : p.2 ≠ q.2 := by
          intro h2
          apply hpq
          rcases p with ⟨p1,p2⟩; rcases q with ⟨q1,q2⟩
          simp only at h1 h2 ⊢
          rw [h1, h2]
        exact hT.2 p.2 hmp.2 q.2 hmq.2 h2 hconf.2
      · exact hS.2 p.1 hmp.1 q.1 hmq.1 h1 hconf.1
  · exact p5ProdListZ7_length S T

end Pod5

namespace Pod5

def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

theorem p5Z7Packing_pow {d : Nat} {S : List (Z7Point d)} (hS : p5Z7Packing d S) :
    ∀ k : Nat, ∃ T : List (Z7Point (d * k)), p5Z7Packing (d * k) T ∧ T.length = S.length ^ k := by
  intro k
  induction k with
  | zero =>
      refine ⟨[fun i => Fin.elim0 i], ?_, ?_⟩
      · constructor
        · simp
        · intro x hx y hy hxy
          simp only [List.mem_singleton] at hx hy
          subst hx; subst hy
          exact absurd rfl hxy
      · simp
  | succ k ih =>
      rcases ih with ⟨T, hTpack, hTlen⟩
      rcases p5Z7Packing_product hTpack hS with ⟨hPpack, hPlen⟩
      have hdim : d * k + d = d * (k + 1) := by
        rw [Nat.mul_add, Nat.mul_one]
      cases hdim
      refine ⟨p5ProdListZ7 T S, hPpack, ?_⟩
      rw [hPlen, hTlen, Nat.pow_succ]

theorem p5ThetaGe_of_z7Packing {d : Nat} {S : List (Z7Point d)} (hS : p5Z7Packing d S) :
    ThetaGe S.length d :=
  fun k => p5Z7Packing_pow hS k

theorem p5ThetaGeRat_of_ineq {a b M d : Nat} (hb : 0 < b)
    (hineq : a ^ d ≤ M * b ^ d) (h : ThetaGe M d) : ThetaGeRat a b d := by
  intro k
  rcases h k with ⟨S, hS, hlen⟩
  refine ⟨S, hS, ?_⟩
  rw [hlen, Nat.pow_mul a d k, Nat.pow_mul b d k]
  have hpow : (a ^ d) ^ k ≤ (M * b ^ d) ^ k := Nat.pow_le_pow_left hineq k
  rw [Nat.mul_pow] at hpow
  calc (a ^ d) ^ k ≤ M ^ k * (b ^ d) ^ k := hpow
    _ = (b ^ d) ^ k * M ^ k := Nat.mul_comm _ _

theorem p5Master_z7_to_thetaGe {d : Nat} {S : List (Z7Point d)} (hS : p5Z7Packing d S) :
    ThetaGe S.length d := p5ThetaGe_of_z7Packing hS

theorem p5Master_torus_to_thetaGe {q d : Nat} (hq : 0 < q) {S : List (TorusPoint q d)}
    (hS : p5TorusPacking q d S) : ThetaGe S.length d := by
  rcases p5TorusPacking_exists_z7_packing hq hS with ⟨T, hTpack, hTlen⟩
  have h := p5ThetaGe_of_z7Packing hTpack
  rw [hTlen] at h
  exact h

theorem p5Master_z7_to_thetaGeRat {a b d : Nat} (hb : 0 < b) {S : List (Z7Point d)}
    (hS : p5Z7Packing d S) (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d :=
  p5ThetaGeRat_of_ineq hb hineq (p5ThetaGe_of_z7Packing hS)

theorem p5Master_torus_to_thetaGeRat {q a b d : Nat} (hq : 0 < q) (hb : 0 < b)
    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S)
    (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d :=
  p5ThetaGeRat_of_ineq hb hineq (p5Master_torus_to_thetaGe hq hS)

theorem p5BaselineD5Ineq : 32588407547461085 ^ 5 ≤ 368 * (10 ^ 16) ^ 5 := by decide

theorem p5TorusD5_368_baseline {q : Nat} (hq : 0 < q) {S : List (TorusPoint q 5)}
    (hS : p5TorusPacking q 5 S) (hlen : S.length = 368) :
    ThetaGeRat 32588407547461085 (10 ^ 16) 5 := by
  apply p5Master_torus_to_thetaGeRat hq (by decide : 0 < 10 ^ 16) hS
  rw [hlen]
  exact p5BaselineD5Ineq

end Pod5


-- Axiom audit for every exported theorem
#print axioms Pod5.p5AbsDiff_comm
#print axioms Pod5.p5Cyc_comm
#print axioms Pod5.p5AbsDiff_lt
#print axioms Pod5.p5AbsDiff_eq_zero_iff
#print axioms Pod5.p5Cyc_eq_zero_iff
#print axioms Pod5.p5Cyc_lt_self
#print axioms Pod5.p5Cyc7_lt_two_cases
#print axioms Pod5.p5FloorLemma
#print axioms Pod5.p5FloorPoint_conflict
#print axioms Pod5.p5FloorPoint_eq_of_conflict
#print axioms Pod5.p5FloorPoint_injOn
#print axioms Pod5.p5Nodup_map_of_injOn
#print axioms Pod5.p5FloorPoint_map_packing
#print axioms Pod5.p5TorusPacking_exists_z7_packing
#print axioms Pod5.p5Cat_left
#print axioms Pod5.p5Cat_right
#print axioms Pod5.p5Cat_inj
#print axioms Pod5.p5Z7Conflict_cat_iff
#print axioms Pod5.p5PairList_mem
#print axioms Pod5.p5PairList_length
#print axioms Pod5.p5PairList_nodup
#print axioms Pod5.p5ProdListZ7_length
#print axioms Pod5.p5Z7Packing_product
#print axioms Pod5.p5Z7Packing_pow
#print axioms Pod5.p5ThetaGe_of_z7Packing
#print axioms Pod5.p5ThetaGeRat_of_ineq
#print axioms Pod5.p5Master_z7_to_thetaGe
#print axioms Pod5.p5Master_torus_to_thetaGe
#print axioms Pod5.p5Master_z7_to_thetaGeRat
#print axioms Pod5.p5Master_torus_to_thetaGeRat
#print axioms Pod5.p5BaselineD5Ineq
#print axioms Pod5.p5TorusD5_368_baseline
