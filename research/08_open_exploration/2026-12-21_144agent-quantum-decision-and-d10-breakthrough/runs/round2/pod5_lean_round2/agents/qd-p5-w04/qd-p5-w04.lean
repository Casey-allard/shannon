import Init
import Init.Omega

set_option maxRecDepth 1000000
set_option maxHeartbeats 0

namespace Pod5

/-! Canonical cyclic-L_infinity packing interface on Z_7^d. -/

def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ (p5Z7Conflict d x y)

def p5Z7 (a : Nat) : Fin 7 := ⟨a % 7, Nat.mod_lt a (by decide)⟩

/-! Fast per-coordinate cyclic-close decision and finite symmetry/reflexivity. -/

def cycClose (a b : Fin 7) : Bool := decide (p5Cyc 7 a.val b.val < 2)

theorem cycClose_iff (a b : Fin 7) :
    cycClose a b = true ↔ p5Cyc 7 a.val b.val < 2 := by
  unfold cycClose
  simp

theorem p5Cyc_self (n a : Nat) (hn : 0 < n) : p5Cyc n a a < 2 := by
  unfold p5Cyc
  have h1 : a + n - a = n := by omega
  rw [h1, Nat.mod_self]
  simp

theorem p5Cyc_symm_fin (a b : Fin 7) :
    p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val := by
  revert a b
  decide

def p5Pt10 (a b c d e f g h i j : Nat) : Z7Point 10 :=
  fun k =>
    if k.val = 0 then p5Z7 a
    else if k.val = 1 then p5Z7 b
    else if k.val = 2 then p5Z7 c
    else if k.val = 3 then p5Z7 d
    else if k.val = 4 then p5Z7 e
    else if k.val = 5 then p5Z7 f
    else if k.val = 6 then p5Z7 g
    else if k.val = 7 then p5Z7 h
    else if k.val = 8 then p5Z7 i
    else p5Z7 j

def p5Idx10 : List (Fin 10) := [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]

theorem p5Idx10_eq : p5Idx10 = List.finRange 10 := by decide

theorem p5MemIdx10 (i : Fin 10) : i ∈ p5Idx10 := by
  rw [p5Idx10_eq]
  exact List.mem_finRange i

def conflictB10 (x y : Z7Point 10) : Bool :=
  p5Idx10.all (fun i => cycClose (x i) (y i))

theorem conflictB10_iff (x y : Z7Point 10) :
    conflictB10 x y = true ↔ p5Z7Conflict 10 x y := by
  constructor
  · intro h i
    exact (cycClose_iff (x i) (y i)).mp ((List.all_eq_true.mp h) i (p5MemIdx10 i))
  · intro h
    apply List.all_eq_true.mpr
    intro i _
    exact (cycClose_iff (x i) (y i)).mpr (h i)

theorem p5Z7Conflict_symm (x y : Z7Point 10) :
    p5Z7Conflict 10 x y ↔ p5Z7Conflict 10 y x := by
  constructor
  · intro h i
    rw [p5Cyc_symm_fin (y i) (x i)]
    exact h i
  · intro h i
    rw [p5Cyc_symm_fin (x i) (y i)]
    exact h i

theorem conflictB10_self (x : Z7Point 10) : conflictB10 x x = true := by
  apply (conflictB10_iff x x).mpr
  intro i
  exact p5Cyc_self 7 (x i).val (by decide)

/-! Generic finite- list checker (sound for every d=10 point list). -/

def p5OkWith (x : Z7Point 10) (ys : List (Z7Point 10)) : Bool :=
  ys.all (fun y => !conflictB10 x y)

def p5CheckList : List (Z7Point 10) → Bool
  | [] => true
  | x :: xs => p5OkWith x xs && p5CheckList xs

theorem bool_and_left {a b : Bool} (h : (a && b) = true) : a = true := by
  cases a <;> simp_all

theorem bool_and_right {a b : Bool} (h : (a && b) = true) : b = true := by
  cases a <;> simp_all

theorem bool_not_true {b : Bool} (h : (!b) = true) : b = false := by
  cases b <;> simp_all

theorem p5OkWith_spec {x y : Z7Point 10} {ys : List (Z7Point 10)}
    (h : p5OkWith x ys = true) (hy : y ∈ ys) :
    conflictB10 x y = false := by
  have h1 := (List.all_eq_true.mp h) y hy
  exact bool_not_true h1

theorem p5CheckList_sound : ∀ S : List (Z7Point 10),
    p5CheckList S = true → p5Z7Packing 10 S := by
  intro S
  induction S with
  | nil =>
      intro _
      exact ⟨List.nodup_nil, by intro x hx; cases hx⟩
  | cons x xs ih =>
      intro h
      change (p5OkWith x xs && p5CheckList xs) = true at h
      have h1 : p5OkWith x xs = true := bool_and_left h
      have h2 : p5CheckList xs = true := bool_and_right h
      obtain ⟨hnd_xs, hconf_xs⟩ := ih h2
      have hxnotmem : x ∉ xs := by
        intro hmem
        have hs := p5OkWith_spec h1 hmem
        rw [conflictB10_self x] at hs
        exact Bool.noConfusion hs
      refine ⟨List.nodup_cons.mpr ⟨hxnotmem, hnd_xs⟩, ?_⟩
      intro a ha b hb hne
      rcases List.mem_cons.mp ha with ha0 | ha'
      · subst a
        rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          exact absurd rfl hne
        · intro hconf
          have hs := p5OkWith_spec h1 hb'
          have ht : conflictB10 x b = true := (conflictB10_iff x b).mpr hconf
          rw [hs] at ht
          exact Bool.noConfusion ht
      · rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          intro hconf
          have hs := p5OkWith_spec h1 ha'
          have ht : conflictB10 x a = true :=
            (conflictB10_iff x a).mpr ((p5Z7Conflict_symm a x).mp hconf)
          rw [hs] at ht
          exact Bool.noConfusion ht
        · exact hconf_xs a ha' b hb' hne

/-! Scoped kernel-checked subset: the first 8 points of the verified d10
M=134753 witness (sha256 661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94). -/

def p5SeedSub : List (Z7Point 10) :=
  [ p5Pt10 0 0 0 0 4 0 3 5 6 5
  , p5Pt10 0 0 0 0 4 1 3 4 4 6
  , p5Pt10 0 0 0 0 4 3 4 0 3 5
  , p5Pt10 0 0 0 0 4 4 4 6 1 6
  , p5Pt10 0 0 0 0 4 5 3 1 3 4
  , p5Pt10 0 0 0 0 4 6 0 6 4 5
  , p5Pt10 0 0 0 0 4 6 4 3 4 0
  , p5Pt10 0 0 0 0 4 6 4 5 3 2
  ]

theorem p5SeedSub_check : p5CheckList p5SeedSub = true := by decide

theorem p5SeedSub_length : p5SeedSub.length = 8 := rfl

theorem p5SeedSub_packing :
    ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 8 :=
  ⟨p5SeedSub, p5CheckList_sound p5SeedSub p5SeedSub_check, p5SeedSub_length⟩

end Pod5

#print axioms Pod5.cycClose_iff
#print axioms Pod5.p5Cyc_symm_fin
#print axioms Pod5.conflictB10_iff
#print axioms Pod5.p5Z7Conflict_symm
#print axioms Pod5.conflictB10_self
#print axioms Pod5.p5CheckList_sound
#print axioms Pod5.p5SeedSub_check
#print axioms Pod5.p5SeedSub_length
#print axioms Pod5.p5SeedSub_packing
