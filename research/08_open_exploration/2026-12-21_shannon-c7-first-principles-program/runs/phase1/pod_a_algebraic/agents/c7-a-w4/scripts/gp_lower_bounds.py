#!/usr/bin/env python3
"""Collect rigorous lower and upper bounds for G_p(C7) at a p grid.

Lower bounds proved: alpha(C7)=3; n^p=7^p (p<1); alpha(C7^2)^(1/2)=sqrt(10);
alpha(C7^3)^(1/3)=33^(1/3); certified Theta(C7) lower 3.2588407547461085.
Upper bounds: exact clique certificate (7/2)2^p; plus best search values from
phase1 outputs if present.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else None
THETA_LO = 3.2588407547461085
THETA = 3.3176672073940954
PS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 0.95]


def load(name):
    p = os.path.join(HERE, "..", "outputs", name)
    if os.path.exists(p):
        try:
            with open(p) as f:
                return json.load(f)
        except Exception:
            return None
    return None


bc = load("gp_blockcirculant.json")
gs = load("gp_global_scan.json")
wc = load("gp_weighted_cliques.json")
rows = []
for p in PS:
    lower = max(3.0, math.sqrt(10.0), 33.0 ** (1.0 / 3.0), THETA_LO)
    upper = 3.5 * 2.0 ** p
    search_best = None
    if bc and "d2" in bc and str(p) in bc["d2"]:
        search_best = bc["d2"][str(p)]["value"]
    rows.append(dict(p=p, lower_rigorous=lower, upper_clique=upper,
                     upper_search_best_documented=search_best,
                     below_theta_lower=lower < THETA,
                     upper_above_theta=upper > THETA))
    print(f"p={p:<5}: G_p in [{lower:.6f}, {upper:.6f}]  (theta={THETA:.6f})")
out = dict(theta=THETA, theta_lower=THETA_LO, rows=rows)
if OUT:
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
print("DONE")
