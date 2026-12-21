-- Probe real Lean 4.32.2 #print axioms output formats (no imports beyond Init).
theorem t_trivial : True := trivial

theorem foo' : True := trivial

theorem «a:b;c» : True := trivial

theorem t_propext (p q : Prop) (h : p = q) : p ↔ q := by rw [h]

theorem t_classical (p : Prop) : p ∨ ¬p := Classical.em p

theorem t_quot : Quot.mk (fun (a b : Nat) => a = b) (0 : Nat) = Quot.mk (fun (a b : Nat) => a = b) (0 : Nat) := rfl

#print axioms t_trivial
#print axioms foo'
#print axioms «a:b;c»
#print axioms t_propext
#print axioms t_classical
#print axioms t_quot
#print axioms propext
#print axioms Classical.choice
#print axioms Quot.sound
#print axioms Classical.em
