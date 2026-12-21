import Init

theorem t_rfl : 1 + 1 = 2 := rfl

theorem t_propext : (True ∧ True) = True := propext ⟨fun _ => trivial, fun _ => ⟨trivial, trivial⟩⟩

theorem t_em (p : Prop) : p ∨ ¬p := Classical.em p

theorem t_choice (α : Type) (h : Nonempty α) : α := Classical.choice h

theorem t_quot {α : Type} (r : α → α → Prop) (a b : α) (h : r a b) : Quot.mk r a = Quot.mk r b := Quot.sound h

#print axioms t_rfl
#print axioms t_propext
#print axioms t_em
#print axioms t_choice
#print axioms t_quot
