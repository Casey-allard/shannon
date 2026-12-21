import Init
axiom ax_alpha : True
axiom ax_beta : True
axiom ax_gamma : True
axiom ax_delta : True
axiom ax_epsilon : True
axiom ax_zeta : True
axiom ax_eta : True
axiom ax_theta : True
axiom ax_iota : True
axiom ax_kappa : True
theorem t_many : True := by
  have h1 := ax_alpha
  have h2 := ax_beta
  have h3 := ax_gamma
  have h4 := ax_delta
  have h5 := ax_epsilon
  have h6 := ax_zeta
  have h7 := ax_eta
  have h8 := ax_theta
  have h9 := ax_iota
  have h10 := ax_kappa
  exact h1
#print axioms t_many
