import Init
import Init.Omega

namespace Pod5

/-! Canonical definitions from WORKER_BRIEF §3 (pod5_lean). -/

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
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! Concrete point constructors for the seed data. -/

def p5Z7 (a : Nat) : Fin 7 := ⟨a % 7, Nat.mod_lt a (by decide)⟩

def p5Pt5 (a b c d e : Nat) : Z7Point 5 :=
  fun i =>
    if i.val = 0 then p5Z7 a
    else if i.val = 1 then p5Z7 b
    else if i.val = 2 then p5Z7 c
    else if i.val = 3 then p5Z7 d
    else if i.val = 4 then p5Z7 e
    else p5Z7 0

/-! Computable Bool checker and its soundness. -/

def p5Idx5 : List (Fin 5) := [0, 1, 2, 3, 4]

theorem p5Idx5_eq_finRange : p5Idx5 = List.finRange 5 := by decide

theorem p5MemIdx5 (i : Fin 5) : i ∈ p5Idx5 := by
  rw [p5Idx5_eq_finRange]
  exact List.mem_finRange i

/-- Bool test for a conflicting pair: some coordinate has cyclic distance < 2. -/
def p5Z7ConflictB (x y : Z7Point 5) : Bool :=
  p5Idx5.all (fun i => decide (p5Cyc 7 (x i).val (y i).val < 2))

theorem p5Z7ConflictB_iff (x y : Z7Point 5) :
    p5Z7ConflictB x y = true ↔ p5Z7Conflict 5 x y := by
  constructor
  · intro h i
    have h' := (List.all_eq_true.mp h) i (p5MemIdx5 i)
    exact of_decide_eq_true h'
  · intro h
    apply List.all_eq_true.mpr
    intro i _
    exact decide_eq_true (h i)

/-- Bool test for equality of two `Z_7^5` points. -/
def p5PointEqB (x y : Z7Point 5) : Bool :=
  p5Idx5.all (fun i => decide ((x i).val = (y i).val))

theorem p5PointEqB_iff (x y : Z7Point 5) :
    p5PointEqB x y = true ↔ x = y := by
  constructor
  · intro h
    funext i
    have h' := (List.all_eq_true.mp h) i (p5MemIdx5 i)
    exact Fin.eq_of_val_eq (of_decide_eq_true h')
  · intro h
    cases h
    apply List.all_eq_true.mpr
    intro i _
    exact decide_eq_true rfl

/-- Check one point against all points in a tail: both conflict orientations and
distinctness. -/
def p5OkWith (x : Z7Point 5) (ys : List (Z7Point 5)) : Bool :=
  ys.all (fun y =>
    (! p5Z7ConflictB x y) && (! p5Z7ConflictB y x) && (! p5PointEqB x y))

/-- Pairwise checker over a list of `Z_7^5` points (cubic if unfolded naively,
quadratic pair checks in the recursive presentation). -/
def p5CheckList : List (Z7Point 5) → Bool
  | [] => true
  | x :: xs => p5OkWith x xs && p5CheckList xs

theorem p5And_left {a b : Bool} (h : (a && b) = true) : a = true := by
  cases a <;> simp_all

theorem p5And_right {a b : Bool} (h : (a && b) = true) : b = true := by
  cases a <;> simp_all

theorem p5Not_true {b : Bool} (h : (!b) = true) : b = false := by
  cases b <;> simp_all

theorem p5OkWith_spec {x y : Z7Point 5} {ys : List (Z7Point 5)}
    (h : p5OkWith x ys = true) (hy : y ∈ ys) :
    p5Z7ConflictB x y = false ∧ p5Z7ConflictB y x = false ∧ p5PointEqB x y = false := by
  have h1 := (List.all_eq_true.mp h) y hy
  have h2 := p5And_right h1
  have h23 := p5And_left h1
  exact ⟨p5Not_true (p5And_left h23), p5Not_true (p5And_right h23), p5Not_true h2⟩

theorem p5CheckList_sound : ∀ S : List (Z7Point 5),
    p5CheckList S = true → p5Z7Packing 5 S := by
  intro S
  induction S with
  | nil =>
      intro _
      exact ⟨List.nodup_nil, by intro x hx; cases hx⟩
  | cons x xs ih =>
      intro h
      change (p5OkWith x xs && p5CheckList xs) = true at h
      have h1 : p5OkWith x xs = true := p5And_left h
      have h2 : p5CheckList xs = true := p5And_right h
      obtain ⟨hnd_xs, hconf_xs⟩ := ih h2
      have hxnotmem : x ∉ xs := by
        intro hmem
        have hs := p5OkWith_spec h1 hmem
        have hself : p5PointEqB x x = true := (p5PointEqB_iff x x).mpr rfl
        rw [hself] at hs
        exact Bool.noConfusion hs.2.2
      refine ⟨List.nodup_cons.mpr ⟨hxnotmem, hnd_xs⟩, ?_⟩
      intro a ha b hb hne
      rcases List.mem_cons.mp ha with ha0 | ha'
      · subst a
        rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          exact absurd rfl hne
        · intro hconf
          have hs := p5OkWith_spec h1 hb'
          have ht : p5Z7ConflictB x b = true := (p5Z7ConflictB_iff x b).mpr hconf
          rw [hs.1] at ht
          exact Bool.noConfusion ht
      · rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          intro hconf
          have hs := p5OkWith_spec h1 ha'
          have ht : p5Z7ConflictB a x = true := (p5Z7ConflictB_iff a x).mpr hconf
          rw [hs.2.1] at ht
          exact Bool.noConfusion ht
        · exact hconf_xs a ha' b hb' hne

/-! Literal witness data: 100 rows of `d5_M367.txt` (read-only seed input). -/

def p5SeedD5 : List (Z7Point 5) :=
  [ p5Pt5 0 0 1 0 4
  , p5Pt5 0 0 1 2 5
  , p5Pt5 0 0 3 6 4
  , p5Pt5 0 0 4 5 6
  , p5Pt5 0 0 5 4 1
  , p5Pt5 0 0 6 1 2
  , p5Pt5 0 0 6 3 3
  , p5Pt5 0 1 0 5 4
  , p5Pt5 0 1 1 4 6
  , p5Pt5 0 1 2 4 4
  , p5Pt5 0 1 3 1 5
  , p5Pt5 0 1 3 3 6
  , p5Pt5 0 1 4 0 0
  , p5Pt5 0 1 5 6 2
  , p5Pt5 0 2 0 0 5
  , p5Pt5 0 2 0 2 6
  , p5Pt5 0 2 1 6 0
  , p5Pt5 0 2 2 6 5
  , p5Pt5 0 2 3 5 0
  , p5Pt5 0 2 4 2 1
  , p5Pt5 0 2 4 4 2
  , p5Pt5 0 2 5 1 3
  , p5Pt5 0 2 6 3 4
  , p5Pt5 0 3 0 4 0
  , p5Pt5 0 3 1 1 1
  , p5Pt5 0 3 1 3 2
  , p5Pt5 0 3 2 1 6
  , p5Pt5 0 3 2 3 0
  , p5Pt5 0 3 3 0 1
  , p5Pt5 0 3 4 6 3
  , p5Pt5 0 3 6 5 5
  , p5Pt5 0 4 0 6 1
  , p5Pt5 0 4 1 5 3
  , p5Pt5 0 4 2 5 1
  , p5Pt5 0 4 3 2 2
  , p5Pt5 0 4 3 4 3
  , p5Pt5 0 4 5 1 4
  , p5Pt5 0 4 5 3 5
  , p5Pt5 0 4 6 0 6
  , p5Pt5 0 4 6 2 0
  , p5Pt5 0 5 0 1 2
  , p5Pt5 0 5 0 3 3
  , p5Pt5 0 5 2 0 2
  , p5Pt5 0 5 3 6 4
  , p5Pt5 0 5 5 5 6
  , p5Pt5 0 5 6 4 1
  , p5Pt5 0 6 0 5 3
  , p5Pt5 0 6 2 2 3
  , p5Pt5 0 6 2 4 3
  , p5Pt5 0 6 4 1 4
  , p5Pt5 0 6 4 3 5
  , p5Pt5 0 6 5 0 6
  , p5Pt5 0 6 5 2 0
  , p5Pt5 0 6 6 6 1
  , p5Pt5 1 0 0 1 0
  , p5Pt5 1 0 0 3 1
  , p5Pt5 1 0 1 0 2
  , p5Pt5 1 0 2 0 0
  , p5Pt5 1 0 2 2 1
  , p5Pt5 1 0 3 6 2
  , p5Pt5 1 0 5 5 4
  , p5Pt5 1 0 6 4 6
  , p5Pt5 1 1 0 5 2
  , p5Pt5 1 1 2 4 2
  , p5Pt5 1 1 3 1 3
  , p5Pt5 1 1 4 3 4
  , p5Pt5 1 1 5 0 5
  , p5Pt5 1 1 5 2 6
  , p5Pt5 1 1 6 6 0
  , p5Pt5 1 2 0 0 3
  , p5Pt5 1 2 1 2 4
  , p5Pt5 1 2 2 6 3
  , p5Pt5 1 2 4 5 5
  , p5Pt5 1 2 5 4 0
  , p5Pt5 1 2 6 1 1
  , p5Pt5 1 2 6 3 2
  , p5Pt5 1 3 1 4 5
  , p5Pt5 1 3 3 1 4
  , p5Pt5 1 3 3 3 5
  , p5Pt5 1 3 4 0 6
  , p5Pt5 1 3 5 6 1
  , p5Pt5 1 3 6 5 3
  , p5Pt5 1 4 0 0 4
  , p5Pt5 1 4 0 2 5
  , p5Pt5 1 4 1 6 6
  , p5Pt5 1 4 3 5 6
  , p5Pt5 1 4 4 2 0
  , p5Pt5 1 4 4 4 1
  , p5Pt5 1 4 5 1 2
  , p5Pt5 1 4 5 3 3
  , p5Pt5 1 5 0 4 6
  , p5Pt5 1 5 1 1 0
  , p5Pt5 1 5 1 3 1
  , p5Pt5 1 5 2 1 5
  , p5Pt5 1 5 2 3 6
  , p5Pt5 1 5 3 0 0
  , p5Pt5 1 5 4 6 2
  , p5Pt5 1 5 5 5 4
  , p5Pt5 1 6 0 6 6
  , p5Pt5 1 6 1 5 1
  ]

theorem p5Seed_check : p5CheckList p5SeedD5 = true := by decide

theorem p5SeedD5_length : p5SeedD5.length = 100 := rfl

theorem p5Bench100 :
    ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 100 :=
  ⟨p5SeedD5, p5CheckList_sound p5SeedD5 p5Seed_check, p5SeedD5_length⟩

end Pod5

#print axioms Pod5.p5Z7ConflictB_iff
#print axioms Pod5.p5PointEqB_iff
#print axioms Pod5.p5CheckList_sound
#print axioms Pod5.p5Seed_check
#print axioms Pod5.p5SeedD5_length
#print axioms Pod5.p5Bench100
