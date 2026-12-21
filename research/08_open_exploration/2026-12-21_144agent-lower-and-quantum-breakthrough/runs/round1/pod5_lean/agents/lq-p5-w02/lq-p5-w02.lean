import Init
import Init.Omega

namespace Pod5

/-! ## Canonical definitions (WORKER_BRIEF §3) -/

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

/-! ## Basic facts about the cyclic distance -/

theorem p5Cyc_self (n a : Nat) : p5Cyc n a a = 0 := by
  simp [p5Cyc]

/-- On the valid range `a, b < n`, the cyclic distance is symmetric. -/
theorem p5Cyc_symm {n a b : Nat} (ha : a < n) (hb : b < n) :
    p5Cyc n a b = p5Cyc n b a := by
  unfold p5Cyc
  by_cases hab : a = b
  · subst b
    simp
  · have hlt : b < a ∨ a < b := by omega
    cases hlt with
    | inl hba =>
        have hd : (a + n - b) % n = a - b := by
          have h1 : a + n - b = n + (a - b) := by omega
          rw [h1, Nat.add_comm, Nat.add_mod_right, Nat.mod_eq_of_lt]
          omega
        have hd' : (b + n - a) % n = n - (a - b) := by
          have h1 : b + n - a = n - (a - b) := by omega
          rw [h1, Nat.mod_eq_of_lt]
          omega
        rw [hd, hd']
        dsimp only
        have hx : n - (n - (a - b)) = a - b := by omega
        rw [hx, Nat.min_comm]
    | inr hab' =>
        have hd : (a + n - b) % n = n - (b - a) := by
          have h1 : a + n - b = n - (b - a) := by omega
          rw [h1, Nat.mod_eq_of_lt]
          omega
        have hd' : (b + n - a) % n = b - a := by
          have h1 : b + n - a = n + (b - a) := by omega
          rw [h1, Nat.add_comm, Nat.add_mod_right, Nat.mod_eq_of_lt]
          omega
        rw [hd, hd']
        dsimp only
        have hx : n - (n - (b - a)) = b - a := by omega
        rw [hx, Nat.min_comm]

theorem p5Z7Conflict_self {d : Nat} (x : Z7Point d) : p5Z7Conflict d x x := by
  intro i
  simp [p5Cyc_self]

theorem p5Z7Conflict_symm {d : Nat} (x y : Z7Point d) :
    p5Z7Conflict d x y ↔ p5Z7Conflict d y x := by
  constructor
  · intro h i
    have hx : (x i).val < 7 := (x i).isLt
    have hy : (y i).val < 7 := (y i).isLt
    rw [← p5Cyc_symm hx hy]
    exact h i
  · intro h i
    have hx : (x i).val < 7 := (x i).isLt
    have hy : (y i).val < 7 := (y i).isLt
    rw [p5Cyc_symm hx hy]
    exact h i

/-! ## List helper -/

/-- A symmetric pairwise relation holds for every two distinct members of a
list. -/
theorem p5Pairwise_rel_of_mem_ne {α : Type} {R : α → α → Prop}
    (hsymm : ∀ a b, R a b → R b a) {l : List α} (h : l.Pairwise R)
    {x y : α} (hx : x ∈ l) (hy : y ∈ l) (hxy : x ≠ y) : R x y := by
  induction l with
  | nil => cases hx
  | cons a l ih =>
      rw [List.pairwise_cons] at h
      simp only [List.mem_cons] at hx hy
      rcases hx with rfl | hx'
      · rcases hy with rfl | hy'
        · exact False.elim (hxy rfl)
        · exact h.1 y hy'
      · rcases hy with rfl | hy'
        · exact hsymm y x (h.1 x hx')
        · exact ih h.2 hx' hy' 

/-! ## Packing characterization -/

theorem p5Z7Packing_pairwise (d : Nat) (S : List (Z7Point d)) :
    p5Z7Packing d S ↔
      S.Nodup ∧ List.Pairwise (fun x y => ¬ p5Z7Conflict d x y) S := by
  constructor
  · intro h
    refine ⟨h.1, ?_⟩
    rw [List.pairwise_iff_forall_sublist]
    intro a b hab
    have ha : a ∈ S := hab.subset (by simp)
    have hb : b ∈ S := hab.subset (by simp)
    have hpair : [a, b].Pairwise (fun x y : Z7Point d => x ≠ y) :=
      List.Pairwise.sublist hab h.1
    have hne : a ≠ b := List.pairwise_pair.mp hpair
    exact h.2 a ha b hb hne
  · rintro ⟨hN, hP⟩
    refine ⟨hN, ?_⟩
    intro x hx y hy hxy
    exact p5Pairwise_rel_of_mem_ne
      (R := fun a b : Z7Point d => ¬ p5Z7Conflict d a b)
      (by
        intro a b h hc
        exact h ((p5Z7Conflict_symm b a).mp hc))
      hP hx hy hxy

theorem p5Z7Packing_nil (d : Nat) : p5Z7Packing d [] := by
  simp [p5Z7Packing]

theorem p5Z7Packing_singleton {d : Nat} (x : Z7Point d) :
    p5Z7Packing d [x] := by
  simp [p5Z7Packing]

theorem p5Z7Packing_sublist {d : Nat} {S T : List (Z7Point d)}
    (hsub : List.Sublist T S) (hS : p5Z7Packing d S) : p5Z7Packing d T := by
  rw [p5Z7Packing_pairwise] at hS ⊢
  exact ⟨List.Nodup.sublist hsub hS.1, List.Pairwise.sublist hsub hS.2⟩

theorem p5Z7Packing_take {d : Nat} (i : Nat) {S : List (Z7Point d)}
    (hS : p5Z7Packing d S) : p5Z7Packing d (S.take i) :=
  p5Z7Packing_sublist (List.take_sublist i S) hS

theorem p5Z7Packing_drop {d : Nat} (i : Nat) {S : List (Z7Point d)}
    (hS : p5Z7Packing d S) : p5Z7Packing d (S.drop i) :=
  p5Z7Packing_sublist (List.drop_sublist i S) hS

theorem p5TorusPacking_nil (q d : Nat) : p5TorusPacking q d [] := by
  simp [p5TorusPacking]

theorem p5TorusPacking_singleton {q d : Nat} (x : TorusPoint q d) :
    p5TorusPacking q d [x] := by
  simp [p5TorusPacking]

/-- At resolution `q = 1` the torus conflict/packing notions are exactly the
discrete `C_7^{⊠d}` notions. -/
theorem p5TorusPacking_one_iff (d : Nat) (S : List (Z7Point d)) :
    p5TorusPacking 1 d S ↔ p5Z7Packing d S :=
  Iff.rfl

/-- The unique point of `Z_7^d` when `d = 0`. -/
def p5Z7PointZero (d : Nat) (hd : d = 0) : Z7Point d :=
  fun i => Fin.elim0 (Eq.mp (congrArg Fin hd) i)

/-! ## The zero-dimensional degeneration -/

theorem p5Z7Point_zero_eq (x y : Z7Point 0) : x = y := by
  funext i
  exact Fin.elim0 i

theorem p5Z7Point_zero_nodup_length_le_one {S : List (Z7Point 0)}
    (h : S.Nodup) : S.length ≤ 1 := by
  cases S with
  | nil => simp
  | cons a l =>
      cases l with
      | nil => simp
      | cons b l' =>
          have hN := List.nodup_cons.mp h
          have hab : a = b := p5Z7Point_zero_eq a b
          exact False.elim (hN.1 (by simp [hab]))

/-- `ThetaGe M 0` holds exactly when `M ≤ 1`: in dimension zero the space
`Z_7^0` is a single point, so a `Nodup` packing has at most one element. -/
theorem p5ThetaGe_zero (M : Nat) : ThetaGe M 0 ↔ M ≤ 1 := by
  constructor
  · intro h
    rcases h 1 with ⟨S, hpack, hlen⟩
    have hle : S.length ≤ 1 := p5Z7Point_zero_nodup_length_le_one hpack.1
    have hSlen : S.length = M := by simpa using hlen
    omega
  · intro hM k
    have hM01 : M = 0 ∨ M = 1 := by omega
    cases hM01 with
    | inl h0 =>
        subst M
        cases k with
        | zero =>
            exact ⟨[p5Z7PointZero (0 * 0) (Nat.zero_mul 0)],
              p5Z7Packing_singleton _, by simp⟩
        | succ k =>
            exact ⟨[], p5Z7Packing_nil (0 * (k + 1)), by simp⟩
    | inr h1 =>
        subst M
        exact ⟨[p5Z7PointZero (0 * k) (Nat.zero_mul k)],
          p5Z7Packing_singleton _, by simp⟩

#print axioms Pod5.p5Cyc_self
#print axioms Pod5.p5Cyc_symm
#print axioms Pod5.p5Z7Conflict_self
#print axioms Pod5.p5Z7Conflict_symm
#print axioms Pod5.p5Pairwise_rel_of_mem_ne
#print axioms Pod5.p5Z7Packing_pairwise
#print axioms Pod5.p5Z7Packing_nil
#print axioms Pod5.p5Z7Packing_singleton
#print axioms Pod5.p5Z7Packing_sublist
#print axioms Pod5.p5Z7Packing_take
#print axioms Pod5.p5Z7Packing_drop
#print axioms Pod5.p5TorusPacking_nil
#print axioms Pod5.p5TorusPacking_singleton
#print axioms Pod5.p5TorusPacking_one_iff
#print axioms Pod5.p5Z7Point_zero_eq
#print axioms Pod5.p5Z7Point_zero_nodup_length_le_one
#print axioms Pod5.p5ThetaGe_zero

end Pod5
