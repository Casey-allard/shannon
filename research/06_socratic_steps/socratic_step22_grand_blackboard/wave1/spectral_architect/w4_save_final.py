import json
out={"G27":{"n":27,"alpha":6,"num_max_independent_sets":72,"vartheta":9,"haemers_ub":7,
 "L27":"I + 0.2 A27 (min p^T L p = 1/9 = 1/theta)", "Q27":"I + A27",
 "psi_10":9.000000000000057,"psi_11":6.000000000000002,"psi_20":81.00000000000006,
 "psi_21":53.99999653987912,"psi_22":35.99999999999999,
 "root_21":7.348468992918125,"root_22":6.0,
 "verdict":"PASS: theta=1 endpoint = alpha=6 <=7; all nontrivial values <9; no value >theta"},
 "theorem_checks": {"lower_bound":"f(theta) >= (1-theta)log(theta)+theta log(Theta) [tensor]",
   "b_obs_max":-0.01818951796914381, "b_obs_argmax":"d=5,k=5 psi=367", "b_floor":-0.017890352144589627,
   "affine_consistent":True}}
json.dump(out, open("results/w4_g27_final.json","w"), indent=1)
print("saved")
