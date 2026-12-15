#!/usr/bin/env python3
"""Track M3 — certified upper bounds for alpha(G_710^m), m = 2, 3, from the exact disjoint-union decomposition
G_710 = 32 K_1 + G_678 (alpha(G_678) = 335 by CP-SAT OPTIMAL alpha(G_710) = 367), theta multiplicativity
(theta(G^m) = theta(G)^m) and alpha(G (x) H) <= alpha(H) * chi_f-bar(G) (chi_f-bar(G_678) = 339, exact LP).
  alpha(G710^2) = 32^2 + 2*32*335 + alpha(G678^2)
  alpha(G710^3) = 32^3 + 3*32^2*335 + 3*32*alpha(G678^2) + alpha(G678^3)
CLI: python m3_upper_bounds.py <theta_UB(G_678 core)>"""
import json, sys, os
t = float(sys.argv[1]); a = 335; chi = 339
ub2_678 = min(t ** 2, a * chi)
ub3_678 = min(t ** 3, ub2_678 * chi, a * chi * chi)
ub2 = 32 ** 2 + 2 * 32 * a + ub2_678
ub3 = 32 ** 3 + 3 * 32 ** 2 * a + 3 * 32 * ub2_678 + ub3_678
res = {"theta_ub_G678": t, "alpha_G678": a, "chi_f_bar_G678": chi,
       "UB_alpha_G678_sq": ub2_678, "UB_alpha_G678_cube": ub3_678,
       "UB_alpha_G710_sq": ub2, "UB_alpha_G710_cube": ub3,
       "UB_theta_G710_sq": (32 + t) ** 2, "UB_theta_G710_cube": (32 + t) ** 3,
       "targets": {"sq": 135093, "cube": 49652700},
       "best_found": {"sq": 134753, "cube": 49496015},
       "excluded_by_UB": {"sq": ub2 < 135093, "cube": ub3 < 49652700}}
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "m3/upper_bounds.json"), "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res, indent=1))
