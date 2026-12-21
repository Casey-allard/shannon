import Init
theorem thm_uses_em (p : Prop) : p ∨ ¬p := Classical.em p

#print axioms thm_uses_em
