-- Probe line-wrapping of #print axioms in real Lean 4.32.2 via long declaration names.
theorem t_classical_with_a_very_long_name_that_pushes_the_axiom_list_past_the_default_pretty_printer_width_limit (p : Prop) : p ∨ ¬p := Classical.em p

theorem t_classical (p : Prop) : p ∨ ¬p := Classical.em p

#print axioms t_classical_with_a_very_long_name_that_pushes_the_axiom_list_past_the_default_pretty_printer_width_limit
#print axioms t_classical
