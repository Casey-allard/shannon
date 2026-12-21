/-
  Pod 5 · worker lq-p5-w22 · task "graph_equiv"

  Self-contained pure-Lean-4.32.2 (Init only) bridge between the cyclic
  distance conflict predicate p5Cyc/p5Z7Conflict and the graph-theoretic
  adjacency of C7 and its strong powers C7^⊠d.

  Pure kernel proof: only core Init imports, no Mathlib/Std/Lake, and no
  forbidden proof placeholders or trust-expanding declarations.
-/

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
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2   -- equal or adjacent in C7

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Adjacency in the 7-cycle `C7`, as a relation on `Fin 7`. -/
def p5Adj7 (a b : Fin 7) : Prop :=
  (a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val

/-- The strong-product (categorical/OR product) adjacency on `Z_7^d`:
the two points are distinct and agree or are `C7`-adjacent in every
coordinate. -/
def p5PowAdj (d : Nat) (x y : Z7Point d) : Prop :=
  x ≠ y ∧ ∀ i : Fin d, x i = y i ∨ p5Adj7 (x i) (y i)

/-! ## Small arithmetic helpers -/

/-- Every `Fin 7` has one of the seven explicit numerical valuations. -/
theorem fin7_cases (a : Fin 7) :
    a.val = 0 ∨ a.val = 1 ∨ a.val = 2 ∨ a.val = 3 ∨
    a.val = 4 ∨ a.val = 5 ∨ a.val = 6 := by
  omega

/-- The cyclic distance of a point from itself is zero. -/
theorem p5Cyc_self (n a : Nat) : p5Cyc n a a = 0 := by
  unfold p5Cyc
  rw [Nat.add_comm a n, Nat.add_sub_cancel, Nat.mod_self]
  simp

/-! ## 1. `C7` adjacency versus cyclic distance 1 -/

theorem p5Adj7_iff_cyc_eq_one (a b : Fin 7) :
    p5Adj7 a b ↔ p5Cyc 7 a.val b.val = 1 := by
  have ha := fin7_cases a
  have hb := fin7_cases b
  unfold p5Adj7 p5Cyc
  rcases ha with h | h | h | h | h | h | h <;>
    rcases hb with h' | h' | h' | h' | h' | h' | h' <;>
    rw [h, h'] <;> decide

theorem p5Adj7_symm (a b : Fin 7) : p5Adj7 a b ↔ p5Adj7 b a := by
  unfold p5Adj7
  exact Or.comm

theorem p5Adj7_irrefl (a : Fin 7) : ¬ p5Adj7 a a := by
  have ha := fin7_cases a
  unfold p5Adj7
  rcases ha with h | h | h | h | h | h | h <;>
    rw [h] <;> decide

/-- Alias: `C7` has no self-loops. -/
theorem p5Adj7_not_self (a : Fin 7) : ¬ p5Adj7 a a := p5Adj7_irrefl a

/-- Coordinatewise: cyclic distance `< 2` on `Z/7` is equality or `C7`
adjacency. -/
theorem p5Cyc7_lt_two_iff (a b : Fin 7) :
    p5Cyc 7 a.val b.val < 2 ↔ a = b ∨ p5Adj7 a b := by
  have ha := fin7_cases a
  have hb := fin7_cases b
  unfold p5Cyc p5Adj7
  rcases ha with h | h | h | h | h | h | h <;>
    rcases hb with h' | h' | h' | h' | h' | h' | h' <;>
    rw [Fin.ext_iff, h, h'] <;> decide

/-! ## 2. Conflict predicate versus the strong product -/

theorem p5Z7Conflict_iff_strong (d : Nat) (x y : Z7Point d) :
    p5Z7Conflict d x y ↔
      ∀ i : Fin d, x i = y i ∨ p5Adj7 (x i) (y i) := by
  unfold p5Z7Conflict
  constructor
  · intro h i
    exact (p5Cyc7_lt_two_iff (x i) (y i)).mp (h i)
  · intro h i
    exact (p5Cyc7_lt_two_iff (x i) (y i)).mpr (h i)

/-! ## 3. Independent sets of the strong power -/

theorem p5PowAdj_symm (d : Nat) (x y : Z7Point d) :
    p5PowAdj d x y ↔ p5PowAdj d y x := by
  unfold p5PowAdj
  constructor
  · rintro ⟨hne, h⟩
    refine ⟨fun hxy => hne hxy.symm, ?_⟩
    intro i
    rcases h i with hxi | hadj
    · exact Or.inl hxi.symm
    · exact Or.inr ((p5Adj7_symm (x i) (y i)).mp hadj)
  · rintro ⟨hne, h⟩
    refine ⟨fun hxy => hne hxy.symm, ?_⟩
    intro i
    rcases h i with hyi | hadj
    · exact Or.inl hyi.symm
    · exact Or.inr ((p5Adj7_symm (y i) (x i)).mp hadj)

theorem p5PowAdj_irrefl (d : Nat) (x : Z7Point d) : ¬ p5PowAdj d x x :=
  fun h => h.1 rfl

/-- For distinct points, strong-product adjacency agrees with the cyclic
conflict predicate. -/
theorem p5PowAdj_iff_conflict (d : Nat) (x y : Z7Point d) :
    p5PowAdj d x y ↔ x ≠ y ∧ p5Z7Conflict d x y := by
  unfold p5PowAdj
  constructor
  · rintro ⟨hne, h⟩
    exact ⟨hne, (p5Z7Conflict_iff_strong d x y).mpr h⟩
  · rintro ⟨hne, hc⟩
    exact ⟨hne, (p5Z7Conflict_iff_strong d x y).mp hc⟩

theorem p5Z7Packing_iff_indepSet (d : Nat) (S : List (Z7Point d)) :
    p5Z7Packing d S ↔
      S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5PowAdj d x y := by
  unfold p5Z7Packing
  constructor
  · rintro ⟨hn, hc⟩
    refine ⟨hn, ?_⟩
    intro x hx y hy hne hadj
    exact hc x hx y hy hne ((p5PowAdj_iff_conflict d x y).mp hadj).2
  · rintro ⟨hn, hind⟩
    refine ⟨hn, ?_⟩
    intro x hx y hy hne hconf
    exact hind x hx y hy hne ((p5PowAdj_iff_conflict d x y).mpr ⟨hne, hconf⟩)

/-- If a relation holds on all ordered pairs of distinct members of a
duplicate-free list, it is a `List.Pairwise` relation. -/
theorem pairwise_of_nodup_forall_mem {α : Type} {R : α → α → Prop}
    (l : List α) (hn : l.Nodup)
    (h : ∀ x ∈ l, ∀ y ∈ l, x ≠ y → R x y) :
    l.Pairwise R := by
  rw [List.pairwise_iff_getElem]
  intro i j hi hj hij
  have hne : l[i] ≠ l[j] := by
    intro heq
    have hp : List.Pairwise (fun x y : α => x ≠ y) l :=
      List.nodup_iff_pairwise_ne.mp hn
    exact (List.pairwise_iff_getElem.mp hp i j hi hj hij) heq
  exact h l[i] (List.getElem_mem hi) l[j] (List.getElem_mem hj) hne

/-- A symmetric `List.Pairwise` relation holds on all ordered pairs of
distinct members. -/
theorem forall_mem_of_pairwise {α : Type} {R : α → α → Prop}
    (hR : ∀ {x y : α}, R x y → R y x)
    (l : List α) (hp : l.Pairwise R) :
    ∀ x ∈ l, ∀ y ∈ l, x ≠ y → R x y := by
  induction l with
  | nil => intro x hx; cases hx
  | cons a t ih =>
    intro x hx y hy hne
    rw [List.pairwise_cons] at hp
    rw [List.mem_cons] at hx hy
    rcases hx with rfl | hx
    · rcases hy with rfl | hy
      · exact absurd rfl hne
      · exact hp.1 y hy
    · rcases hy with rfl | hy
      · exact hR (hp.1 x hx)
      · exact ih hp.2 x hx y hy hne

/-- Equivalently, a `Z_7^d` packing is a duplicate-free list whose `List.Pairwise`
strong-adjacency relation is empty (with `Nodup` retained: `List.Pairwise`
alone does not exclude repeated entries because `p5PowAdj` is irreflexive). -/
theorem p5Z7Packing_iff_pairwise (d : Nat) (S : List (Z7Point d)) :
    p5Z7Packing d S ↔
      S.Nodup ∧ S.Pairwise (fun x y => ¬ p5PowAdj d x y) := by
  rw [p5Z7Packing_iff_indepSet]
  constructor
  · rintro ⟨hn, h⟩
    refine ⟨hn, pairwise_of_nodup_forall_mem S hn ?_⟩
    intro x hx y hy hne
    exact h x hx y hy hne
  · rintro ⟨hn, hp⟩
    refine ⟨hn, ?_⟩
    exact forall_mem_of_pairwise
      (R := fun x y => ¬ p5PowAdj d x y)
      (fun {x y} hxy hyx => hxy ((p5PowAdj_symm d x y).mpr hyx)) S hp

/-! ## 4. The `q = 1` torus conflict predicate -/

/-- At `q = 1`, the torus conflict predicate is definitionally the `Z_7^d`
conflict predicate (`7*1` and `2*1` reduce definitionally). -/
theorem p5TorusConflict_one_iff_z7Conflict (d : Nat) (x y : TorusPoint 1 d) :
    p5TorusConflict 1 d x y ↔ p5Z7Conflict d x y := Iff.rfl

theorem p5TorusConflict_one_self (d : Nat) (x : TorusPoint 1 d) :
    p5TorusConflict 1 d x x := by
  intro i
  rw [p5Cyc_self]
  decide

/-- Corrected form of the requested equivalence: for **distinct** `q = 1`
torus points, torus conflict is exactly strong-product adjacency. -/
theorem p5TorusConflict_one_iff_powAdj (d : Nat)
    (x y : TorusPoint 1 d) (hne : x ≠ y) :
    p5TorusConflict 1 d x y ↔ p5PowAdj d x y := by
  constructor
  · intro h
    exact (p5PowAdj_iff_conflict d x y).mpr
      ⟨hne, (p5TorusConflict_one_iff_z7Conflict d x y).mp h⟩
  · intro h
    exact (p5TorusConflict_one_iff_z7Conflict d x y).mpr
      ((p5PowAdj_iff_conflict d x y).mp h).2

/-- Equivalently, `q = 1` torus conflict is the reflexive/enlarged conflict
relation: equality or strong-product adjacency. -/
theorem p5TorusConflict_one_iff_eq_or_powAdj (d : Nat)
    (x y : TorusPoint 1 d) :
    p5TorusConflict 1 d x y ↔ x = y ∨ p5PowAdj d x y := by
  haveI hdec : Decidable (x = y) :=
    decidable_of_decidable_of_iff (p := ∀ i : Fin d, x i = y i) funext_iff.symm
  by_cases hxy : x = y
  · constructor
    · intro _
      exact Or.inl hxy
    · intro _
      rw [← hxy]
      exact p5TorusConflict_one_self d x
  · constructor
    · intro h
      exact Or.inr ((p5TorusConflict_one_iff_powAdj d x y hxy).mp h)
    · intro h
      rcases h with heq | hadj
      · exact absurd heq hxy
      · exact (p5TorusConflict_one_iff_powAdj d x y hxy).mpr hadj

/-- The literal `q = 1` equivalence without the distinctness hypothesis is
false: `x = y` is a conflict (distance `0 < 2`) but not a strong-product
adjacency (`p5PowAdj` is irreflexive). -/
theorem not_p5TorusConflict_one_iff_powAdj_literal :
    ¬ (∀ (d : Nat) (x y : TorusPoint 1 d),
        p5TorusConflict 1 d x y ↔ p5PowAdj d x y) := by
  intro h
  let x : TorusPoint 1 1 := fun _ => ⟨0, by decide⟩
  have hc : p5TorusConflict 1 1 x x := p5TorusConflict_one_self 1 x
  have hna : ¬ p5PowAdj 1 x x := p5PowAdj_irrefl 1 x
  exact hna ((h 1 x x).mp hc)

end Pod5

-- Kernel dependency audit for every theorem in this file.
#print axioms Pod5.fin7_cases
#print axioms Pod5.p5Cyc_self
#print axioms Pod5.p5Adj7_iff_cyc_eq_one
#print axioms Pod5.p5Adj7_symm
#print axioms Pod5.p5Adj7_irrefl
#print axioms Pod5.p5Adj7_not_self
#print axioms Pod5.p5Cyc7_lt_two_iff
#print axioms Pod5.p5Z7Conflict_iff_strong
#print axioms Pod5.p5PowAdj_symm
#print axioms Pod5.p5PowAdj_irrefl
#print axioms Pod5.p5PowAdj_iff_conflict
#print axioms Pod5.p5Z7Packing_iff_indepSet
#print axioms Pod5.pairwise_of_nodup_forall_mem
#print axioms Pod5.forall_mem_of_pairwise
#print axioms Pod5.p5Z7Packing_iff_pairwise
#print axioms Pod5.p5TorusConflict_one_iff_z7Conflict
#print axioms Pod5.p5TorusConflict_one_iff_eq_or_powAdj
#print axioms Pod5.p5TorusConflict_one_self
#print axioms Pod5.p5TorusConflict_one_iff_powAdj
#print axioms Pod5.not_p5TorusConflict_one_iff_powAdj_literal
