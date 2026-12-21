#!/usr/bin/env python3
"""Analytic maximally-mixed (depolarised) block-frame point at r=11.

At Schmidt rank r, beta_i^u = (1/(49 r)) I_r satisfies beta_i^u >= 0 and
sum_u beta_i^u = (1/r) I_r = rho with Tr rho = 1, but cross products are
nonzero.  Its residual metric is sqrt(r)/(49 r)^2 and its F2 is
55 * 441 * r / (49 r)^4, the value observed to be the global attractor of
the direct squared-Frobenius F2 descent at r=11.
"""
import json, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
out = {}
for r in (2, 3, 4, 5, 9, 10, 11):
    c = 1.0 / (49.0 * r)
    cross = math.sqrt(r) * c * c
    F2 = 55 * 441 * r * c ** 4
    Fo = 2 * 55 * 441 * r * c ** 2
    out[str(r)] = {"beta_eig": c, "cross_product_fro_max": cross,
                   "sum_residual": 0.0, "residual_metric": cross,
                   "F2": F2, "Fo": Fo}
print(json.dumps(out["11"], indent=2))
with open(HERE.parent / "outputs/summaries/uniform_floor.json", "w") as f:
    json.dump(out, f, indent=2)
