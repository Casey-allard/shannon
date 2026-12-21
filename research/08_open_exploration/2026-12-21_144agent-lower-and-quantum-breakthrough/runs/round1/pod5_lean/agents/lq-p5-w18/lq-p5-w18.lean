import Init
import Init.Omega

set_option maxRecDepth 1000000
set_option maxHeartbeats 0

namespace Pod5

/-! ## Canonical definitions from WORKER_BRIEF §3 -/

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

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! ## Concrete constructors for the seed points -/

def p5Z7 (a : Nat) : Fin 7 := ⟨a % 7, Nat.mod_lt a (by decide)⟩

/-- A point of `Z_7^5` from five natural-number coordinates (reduced mod 7). -/
def p5Pt5 (a b c d e : Nat) : Z7Point 5 :=
  fun i =>
    if i.val = 0 then p5Z7 a
    else if i.val = 1 then p5Z7 b
    else if i.val = 2 then p5Z7 c
    else if i.val = 3 then p5Z7 d
    else if i.val = 4 then p5Z7 e
    else p5Z7 0

/-! ## Fast coordinate conflict test

For coordinates in `0..6` the cyclic distance on `Z/7` is below 2 exactly when
`|a-b| ∈ {0,1,6}`.  This avoids `%` during the kernel check; its equivalence to
the canonical `p5Cyc 7 ... < 2` predicate is proved once below by finite case
analysis on `Fin 7` (49 cases). -/

def p5ConfNat (a b : Nat) : Bool :=
  let raw := if a ≥ b then a - b else b - a
  decide (raw ≤ 1) || decide (raw = 6)

theorem p5Cyc7_symm (a b : Fin 7) :
    p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val := by
  revert a b
  decide

theorem p5Cyc7_self (a : Fin 7) : p5Cyc 7 a.val a.val < 2 := by
  revert a
  decide

theorem p5ConfNat_iff_fin (a b : Fin 7) :
    p5ConfNat a.val b.val = true ↔ p5Cyc 7 a.val b.val < 2 := by
  revert a b
  decide

/-! ## Computable Bool checker and its soundness -/

/-- The five coordinates of `Fin 5`, as an explicit list (faster to reduce than
`List.finRange`). -/
def p5Idx5 : List (Fin 5) := [0, 1, 2, 3, 4]

theorem p5Idx5_eq_finRange : p5Idx5 = List.finRange 5 := by decide

theorem p5MemIdx5 (i : Fin 5) : i ∈ p5Idx5 := by
  rw [p5Idx5_eq_finRange]
  exact List.mem_finRange i

/-- Bool test: `x` and `y` conflict (all five coordinates have cyclic distance
below 2). -/
def p5Z7ConflictB (x y : Z7Point 5) : Bool :=
  p5Idx5.all (fun i => p5ConfNat (x i).val (y i).val)

theorem p5Z7ConflictB_iff (x y : Z7Point 5) :
    p5Z7ConflictB x y = true ↔ p5Z7Conflict 5 x y := by
  constructor
  · intro h i
    exact (p5ConfNat_iff_fin (x i) (y i)).mp ((List.all_eq_true.mp h) i (p5MemIdx5 i))
  · intro h
    apply List.all_eq_true.mpr
    intro i _
    exact (p5ConfNat_iff_fin (x i) (y i)).mpr (h i)

theorem p5Z7Conflict_symm (x y : Z7Point 5) :
    p5Z7Conflict 5 x y ↔ p5Z7Conflict 5 y x := by
  constructor
  · intro h i
    rw [p5Cyc7_symm (y i) (x i)]
    exact h i
  · intro h i
    rw [p5Cyc7_symm (x i) (y i)]
    exact h i

theorem p5Z7ConflictB_self (x : Z7Point 5) : p5Z7ConflictB x x = true := by
  apply (p5Z7ConflictB_iff x x).mpr
  intro i
  exact p5Cyc7_self (x i)

/-- Check `x` against every point in the tail `ys` (one orientation; symmetry
of conflict is proved above and distinctness is detected because a point
conflicts with itself). -/
def p5OkWith (x : Z7Point 5) (ys : List (Z7Point 5)) : Bool :=
  ys.all (fun y => ! p5Z7ConflictB x y)

/-- Pairwise checker: every unordered pair of distinct points is non-conflicting. -/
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
    p5Z7ConflictB x y = false := by
  have h1 := (List.all_eq_true.mp h) y hy
  exact p5Not_true h1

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
        rw [p5Z7ConflictB_self x] at hs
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
          have ht : p5Z7ConflictB x b = true := (p5Z7ConflictB_iff x b).mpr hconf
          rw [hs] at ht
          exact Bool.noConfusion ht
      · rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          intro hconf
          have hs := p5OkWith_spec h1 ha'
          have ht : p5Z7ConflictB x a = true := (p5Z7ConflictB_iff x a).mpr ((p5Z7Conflict_symm a x).mp hconf)
          rw [hs] at ht
          exact Bool.noConfusion ht
        · exact hconf_xs a ha' b hb' hne


/-! ## Literal witness data: all 367 rows of `seeds/d5_M367.txt`

Read-only seed sha256:
`d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`.
-/

def p5SeedD5Full : List (Z7Point 5) :=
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
  , p5Pt5 1 6 2 5 6
  , p5Pt5 1 6 3 4 1
  , p5Pt5 1 6 4 1 2
  , p5Pt5 1 6 4 3 3
  , p5Pt5 1 6 6 0 4
  , p5Pt5 1 6 6 2 5
  , p5Pt5 2 0 0 4 4
  , p5Pt5 2 0 1 1 5
  , p5Pt5 2 0 1 3 6
  , p5Pt5 2 0 2 3 4
  , p5Pt5 2 0 3 0 5
  , p5Pt5 2 0 3 2 6
  , p5Pt5 2 0 4 6 0
  , p5Pt5 2 0 5 5 2
  , p5Pt5 2 1 0 6 5
  , p5Pt5 2 1 1 5 0
  , p5Pt5 2 1 2 5 5
  , p5Pt5 2 1 3 4 0
  , p5Pt5 2 1 4 1 1
  , p5Pt5 2 1 4 3 2
  , p5Pt5 2 1 5 0 3
  , p5Pt5 2 1 6 2 4
  , p5Pt5 2 2 0 1 6
  , p5Pt5 2 2 0 3 0
  , p5Pt5 2 2 1 0 1
  , p5Pt5 2 2 1 2 2
  , p5Pt5 2 2 2 0 6
  , p5Pt5 2 2 2 2 0
  , p5Pt5 2 2 3 6 1
  , p5Pt5 2 2 4 5 3
  , p5Pt5 2 2 6 4 5
  , p5Pt5 2 3 0 5 1
  , p5Pt5 2 3 1 4 3
  , p5Pt5 2 3 2 4 1
  , p5Pt5 2 3 3 1 2
  , p5Pt5 2 3 3 3 3
  , p5Pt5 2 3 5 0 4
  , p5Pt5 2 3 5 2 5
  , p5Pt5 2 3 6 6 6
  , p5Pt5 2 4 0 0 2
  , p5Pt5 2 4 0 2 3
  , p5Pt5 2 4 2 6 2
  , p5Pt5 2 4 3 5 4
  , p5Pt5 2 4 5 4 6
  , p5Pt5 2 4 6 1 0
  , p5Pt5 2 4 6 3 1
  , p5Pt5 2 5 0 4 4
  , p5Pt5 2 5 2 1 3
  , p5Pt5 2 5 2 3 4
  , p5Pt5 2 5 4 0 5
  , p5Pt5 2 5 4 2 5
  , p5Pt5 2 5 5 6 0
  , p5Pt5 2 5 6 5 2
  , p5Pt5 2 6 1 6 4
  , p5Pt5 2 6 3 5 4
  , p5Pt5 2 6 4 4 6
  , p5Pt5 2 6 5 1 0
  , p5Pt5 2 6 5 3 1
  , p5Pt5 2 6 6 0 2
  , p5Pt5 2 6 6 2 3
  , p5Pt5 3 0 0 4 2
  , p5Pt5 3 0 1 1 3
  , p5Pt5 3 0 2 1 1
  , p5Pt5 3 0 2 3 2
  , p5Pt5 3 0 3 0 3
  , p5Pt5 3 0 4 2 4
  , p5Pt5 3 0 5 6 5
  , p5Pt5 3 0 6 5 0
  , p5Pt5 3 1 0 6 3
  , p5Pt5 3 1 2 5 3
  , p5Pt5 3 1 4 4 5
  , p5Pt5 3 1 5 1 6
  , p5Pt5 3 1 5 3 0
  , p5Pt5 3 1 6 0 1
  , p5Pt5 3 1 6 2 2
  , p5Pt5 3 2 1 1 4
  , p5Pt5 3 2 1 3 5
  , p5Pt5 3 2 3 0 4
  , p5Pt5 3 2 3 2 5
  , p5Pt5 3 2 4 6 6
  , p5Pt5 3 2 5 5 1
  , p5Pt5 3 2 6 4 3
  , p5Pt5 3 3 0 6 4
  , p5Pt5 3 3 1 5 6
  , p5Pt5 3 3 3 4 6
  , p5Pt5 3 3 4 1 0
  , p5Pt5 3 3 4 3 1
  , p5Pt5 3 3 5 0 2
  , p5Pt5 3 3 5 2 3
  , p5Pt5 3 4 0 1 5
  , p5Pt5 3 4 0 3 6
  , p5Pt5 3 4 1 0 0
  , p5Pt5 3 4 1 2 1
  , p5Pt5 3 4 2 0 5
  , p5Pt5 3 4 2 2 6
  , p5Pt5 3 4 3 6 0
  , p5Pt5 3 4 4 5 2
  , p5Pt5 3 4 5 4 4
  , p5Pt5 3 5 0 5 0
  , p5Pt5 3 5 1 4 2
  , p5Pt5 3 5 2 4 0
  , p5Pt5 3 5 3 1 1
  , p5Pt5 3 5 3 3 2
  , p5Pt5 3 5 4 0 3
  , p5Pt5 3 5 6 6 5
  , p5Pt5 3 6 0 0 0
  , p5Pt5 3 6 0 2 1
  , p5Pt5 3 6 1 6 2
  , p5Pt5 3 6 2 6 0
  , p5Pt5 3 6 3 5 2
  , p5Pt5 3 6 5 4 4
  , p5Pt5 3 6 6 1 5
  , p5Pt5 3 6 6 3 6
  , p5Pt5 4 0 0 5 5
  , p5Pt5 4 0 1 4 0
  , p5Pt5 4 0 2 4 5
  , p5Pt5 4 0 3 1 6
  , p5Pt5 4 0 3 3 0
  , p5Pt5 4 0 4 0 1
  , p5Pt5 4 0 4 2 2
  , p5Pt5 4 0 5 6 3
  , p5Pt5 4 1 0 0 6
  , p5Pt5 4 1 0 2 0
  , p5Pt5 4 1 1 6 1
  , p5Pt5 4 1 2 6 6
  , p5Pt5 4 1 3 5 1
  , p5Pt5 4 1 4 4 3
  , p5Pt5 4 1 6 1 4
  , p5Pt5 4 1 6 3 5
  , p5Pt5 4 2 0 4 1
  , p5Pt5 4 2 1 1 2
  , p5Pt5 4 2 1 3 3
  , p5Pt5 4 2 2 1 0
  , p5Pt5 4 2 2 3 1
  , p5Pt5 4 2 3 0 2
  , p5Pt5 4 2 3 2 3
  , p5Pt5 4 2 5 6 4
  , p5Pt5 4 2 6 5 6
  , p5Pt5 4 3 0 6 2
  , p5Pt5 4 3 2 5 2
  , p5Pt5 4 3 3 4 4
  , p5Pt5 4 3 5 1 5
  , p5Pt5 4 3 5 3 6
  , p5Pt5 4 3 6 0 0
  , p5Pt5 4 3 6 2 1
  , p5Pt5 4 4 0 1 3
  , p5Pt5 4 4 1 3 4
  , p5Pt5 4 4 2 0 3
  , p5Pt5 4 4 3 2 4
  , p5Pt5 4 4 4 6 5
  , p5Pt5 4 4 5 5 0
  , p5Pt5 4 4 6 4 2
  , p5Pt5 4 5 1 5 5
  , p5Pt5 4 5 3 4 5
  , p5Pt5 4 5 4 1 6
  , p5Pt5 4 5 4 3 0
  , p5Pt5 4 5 5 0 1
  , p5Pt5 4 5 5 2 2
  , p5Pt5 4 5 6 6 3
  , p5Pt5 4 6 0 3 4
  , p5Pt5 4 6 1 0 5
  , p5Pt5 4 6 1 2 6
  , p5Pt5 4 6 3 6 5
  , p5Pt5 4 6 4 5 0
  , p5Pt5 4 6 5 4 2
  , p5Pt5 5 0 0 5 3
  , p5Pt5 5 0 2 4 3
  , p5Pt5 5 0 4 1 4
  , p5Pt5 5 0 4 3 5
  , p5Pt5 5 0 5 0 6
  , p5Pt5 5 0 5 2 0
  , p5Pt5 5 0 6 6 1
  , p5Pt5 5 1 1 0 4
  , p5Pt5 5 1 1 2 5
  , p5Pt5 5 1 3 6 4
  , p5Pt5 5 1 4 5 6
  , p5Pt5 5 1 5 4 1
  , p5Pt5 5 1 6 1 2
  , p5Pt5 5 1 6 3 3
  , p5Pt5 5 2 0 5 4
  , p5Pt5 5 2 1 4 6
  , p5Pt5 5 2 3 1 5
  , p5Pt5 5 2 3 3 6
  , p5Pt5 5 2 4 0 0
  , p5Pt5 5 2 4 2 1
  , p5Pt5 5 2 5 6 2
  , p5Pt5 5 3 0 2 6
  , p5Pt5 5 3 1 0 5
  , p5Pt5 5 3 1 6 0
  , p5Pt5 5 3 3 5 0
  , p5Pt5 5 3 4 4 2
  , p5Pt5 5 3 5 1 3
  , p5Pt5 5 3 6 3 4
  , p5Pt5 5 4 0 4 0
  , p5Pt5 5 4 1 1 1
  , p5Pt5 5 4 1 3 2
  , p5Pt5 5 4 2 2 6
  , p5Pt5 5 4 3 0 1
  , p5Pt5 5 4 3 2 2
  , p5Pt5 5 4 4 6 3
  , p5Pt5 5 4 6 5 5
  , p5Pt5 5 5 0 6 1
  , p5Pt5 5 5 1 5 3
  , p5Pt5 5 5 2 5 1
  , p5Pt5 5 5 3 4 3
  , p5Pt5 5 5 5 1 4
  , p5Pt5 5 5 5 3 5
  , p5Pt5 5 5 6 0 6
  , p5Pt5 5 5 6 2 0
  , p5Pt5 5 6 0 1 2
  , p5Pt5 5 6 0 3 2
  , p5Pt5 5 6 2 0 1
  , p5Pt5 5 6 2 2 2
  , p5Pt5 5 6 2 2 4
  , p5Pt5 5 6 3 6 3
  , p5Pt5 5 6 5 5 5
  , p5Pt5 5 6 6 4 0
  , p5Pt5 6 0 0 0 6
  , p5Pt5 6 0 1 5 1
  , p5Pt5 6 0 2 6 6
  , p5Pt5 6 0 3 5 1
  , p5Pt5 6 0 4 2 2
  , p5Pt5 6 0 4 4 3
  , p5Pt5 6 0 6 1 4
  , p5Pt5 6 0 6 3 5
  , p5Pt5 6 1 0 3 1
  , p5Pt5 6 1 1 0 2
  , p5Pt5 6 1 1 2 3
  , p5Pt5 6 1 2 1 0
  , p5Pt5 6 1 2 3 1
  , p5Pt5 6 1 3 0 2
  , p5Pt5 6 1 5 6 4
  , p5Pt5 6 1 6 5 6
  , p5Pt5 6 2 0 5 2
  , p5Pt5 6 2 2 5 2
  , p5Pt5 6 2 3 2 3
  , p5Pt5 6 2 4 4 4
  , p5Pt5 6 2 5 1 5
  , p5Pt5 6 2 5 3 6
  , p5Pt5 6 2 6 0 0
  , p5Pt5 6 3 0 1 3
  , p5Pt5 6 3 1 3 4
  , p5Pt5 6 3 2 0 3
  , p5Pt5 6 3 4 6 5
  , p5Pt5 6 3 5 5 0
  , p5Pt5 6 3 6 3 2
  , p5Pt5 6 4 1 5 5
  , p5Pt5 6 4 3 2 4
  , p5Pt5 6 4 3 4 5
  , p5Pt5 6 4 4 1 6
  , p5Pt5 6 4 4 3 0
  , p5Pt5 6 4 5 0 1
  , p5Pt5 6 4 6 6 3
  , p5Pt5 6 5 0 1 4
  , p5Pt5 6 5 0 3 5
  , p5Pt5 6 5 1 0 6
  , p5Pt5 6 5 3 6 6
  , p5Pt5 6 5 4 5 1
  , p5Pt5 6 5 5 2 2
  , p5Pt5 6 5 5 4 3
  , p5Pt5 6 6 0 5 5
  , p5Pt5 6 6 1 2 0
  , p5Pt5 6 6 2 4 5
  , p5Pt5 6 6 3 1 6
  , p5Pt5 6 6 3 3 0
  , p5Pt5 6 6 4 0 1
  , p5Pt5 6 6 5 6 3
  ]

/-- Kernel-certified subset: the first 100 rows of the seed. -/
def p5SeedD5Sub : List (Z7Point 5) :=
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

/-! ## Evaluation receipts on the exact full 367-point data

`#eval` is NOT a proof; these lines only record the executable checker result
for the full data.  The kernel certificate below is on `p5SeedD5Sub`. -/

#eval p5CheckList p5SeedD5Full
#eval p5SeedD5Full.length
#eval p5CheckList p5SeedD5Sub

/-! ## Kernel-certified subset theorem (100 points, 4,950 pairs) -/

theorem p5SeedD5Sub_check : p5CheckList p5SeedD5Sub = true := by decide

theorem p5SeedD5Sub_length : p5SeedD5Sub.length = 100 := rfl

theorem p5SeedD5Sub_packing :
    ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 100 :=
  ⟨p5SeedD5Sub, p5CheckList_sound p5SeedD5Sub p5SeedD5Sub_check, p5SeedD5Sub_length⟩

end Pod5

#print axioms Pod5.p5Cyc7_symm
#print axioms Pod5.p5Cyc7_self
#print axioms Pod5.p5ConfNat_iff_fin
#print axioms Pod5.p5Z7ConflictB_iff
#print axioms Pod5.p5Z7Conflict_symm
#print axioms Pod5.p5Z7ConflictB_self
#print axioms Pod5.p5CheckList_sound
#print axioms Pod5.p5SeedD5Sub_check
#print axioms Pod5.p5SeedD5Sub_length
#print axioms Pod5.p5SeedD5Sub_packing
