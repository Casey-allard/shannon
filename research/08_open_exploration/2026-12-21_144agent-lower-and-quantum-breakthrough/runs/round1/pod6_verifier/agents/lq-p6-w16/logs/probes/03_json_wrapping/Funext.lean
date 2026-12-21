import Init
theorem t_funext {α β : Type} (f g : α → β) (h : ∀ x, f x = g x) : f = g := funext h
#print axioms t_funext
