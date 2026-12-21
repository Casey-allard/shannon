#!/usr/bin/env python3
"""Explicit closed form for the Phase-5 DP threshold from the optimal final partition."""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs", "threshold_formula.json")
theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
y = (-5 + math.sqrt(25 + 8 * theta)) / 2
pstar = math.log2(y)
bound = 2 ** (pstar - 1) * (2 ** pstar + 5)
out = dict(theta=theta, y=y, p_star=pstar,
           formula="p* = log_2( (sqrt(25+8*theta)-5)/2 )",
           partition_A=[0, 2, 4, 5], partition_B=[1, 3, 6],
           Gp_A=2 ** pstar + 2, Gp_B=3,
           bound=bound, bound_minus_theta=bound - theta)
print(json.dumps(out, indent=1))
with open(OUT, "w") as f:
    json.dump(out, f, indent=1)
