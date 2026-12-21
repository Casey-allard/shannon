import Init

namespace W16Good
theorem no_axioms : True := trivial
theorem uses_em (p : Prop) : p ∨ ¬p := Classical.em p
theorem uses_quotsound {α : Type} (r : α → α → Prop) (a b : α) (h : r a b) :
    Quot.mk r a = Quot.mk r b := Quot.sound h
end W16Good
