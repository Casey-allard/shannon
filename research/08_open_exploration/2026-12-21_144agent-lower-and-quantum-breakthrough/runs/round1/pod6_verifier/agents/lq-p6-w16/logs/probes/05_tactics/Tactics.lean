import Init

theorem t_rfl : 1 + 1 = 2 := rfl
theorem t_decide : 2 + 2 = 4 := by decide
theorem t_simp : (1 + 1 : Nat) = 2 := by simp
theorem t_omega (n : Nat) : n + 0 = n := by omega
theorem t_grind (n : Nat) : n + 0 = n := by grind
theorem t_bsimp (n : Nat) : n + 0 = n := by simp_all
theorem t_induction (n : Nat) : n = n := by
  induction n with
  | zero => rfl
  | succ k ih => rfl

#print axioms t_rfl
#print axioms t_decide
#print axioms t_simp
#print axioms t_omega
#print axioms t_grind
#print axioms t_bsimp
#print axioms t_induction
