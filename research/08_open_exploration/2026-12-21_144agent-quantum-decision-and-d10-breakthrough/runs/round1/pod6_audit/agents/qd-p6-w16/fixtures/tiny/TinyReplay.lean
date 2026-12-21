import Init

/-!
qd-pod6/qd-p6-w16 tiny local Lean 4.32.2 replay fixture.

It uses only `Init`, has no forbidden tokens, and exercises four axiom
footprints: none (`one_eq_one`, `true_intro`, `decide_demo`), `propext`
(`propext_demo`), and the full allowed set (`em_demo`).
-/

namespace QdP6W16

theorem one_eq_one : (1 : Nat) = 1 := rfl

theorem true_intro : True := by
  trivial

theorem propext_demo (p q : Prop) (h : p ↔ q) : p = q :=
  propext h

theorem em_demo (p : Prop) : p ∨ ¬p :=
  Classical.em p

theorem decide_demo : (2 + 2 = 4) := by
  decide

#print axioms QdP6W16.one_eq_one
#print axioms QdP6W16.true_intro
#print axioms QdP6W16.propext_demo
#print axioms QdP6W16.em_demo
#print axioms QdP6W16.decide_demo
