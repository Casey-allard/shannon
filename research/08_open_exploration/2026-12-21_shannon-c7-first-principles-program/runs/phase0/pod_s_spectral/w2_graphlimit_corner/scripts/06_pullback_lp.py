#!/usr/bin/env python3
"""Pullback-LP diagnostic: do C4 pullbacks from C5 -> C7bar already obstruct a window point?

C4 says: for every hom phi: C5bar=C5 -> C7bar, and every x in C(C7), the vector
y_v = x_{phi(v)} lies in C(C5).  A valid spectral corner has
max_{y in C(C5)} geo(y) = 1/f(C5) <= 1/sqrt5.
Thus every x in C(C7) must satisfy
    sum_{i=0..4} log x_{phi(i)} <= -(5/2) log 5
for every homomorphism phi: C5 -> C7bar (closed walks of length 5 in C7bar).
We maximize (1/7) sum_i log x_i subject to these linear constraints by LP (HiGHS).
If the optimum were <= 1/theta(C7) this would be an elementary obstruction to the
window; if it is > 1/theta the C5 pullbacks alone do not obstruct.

Outputs: outputs/06_pullback_lp.json
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def main():
    steps = [2, -2, 3, -3]  # edges of C7bar = non-edges of C7
    walks = set()
    for seq in itertools.product(steps, repeat=5):
        if sum(seq) % 7 != 0:
            continue
        v = [0]
        for s in seq[:-1]:
            v.append((v[-1] + s) % 7)
        for off in range(7):
            walks.add(tuple((x + off) % 7 for x in v))
    walks = sorted(walks)
    A = np.zeros((len(walks), 7))
    for k, w in enumerate(walks):
        for i in w:
            A[k, i] += 1
    b = np.full(len(walks), -(5 / 2) * math.log(5))
    c = -np.ones(7) / 7
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * 7, method="highs")
    max_geo = math.exp(-res.fun)
    out = {
        "num_hom_C5_to_C7bar_vertex_cycles_with_rotations": len(walks),
        "lp_status": int(res.status),
        "lp_message": str(res.message),
        "max_geo_mean_allowed_by_C5_pullbacks": max_geo,
        "max_geo_exp": 1 / math.sqrt(5),
        "target_geo_needed_below_theta": 1 / THETA,
        "one_over_theta": 1 / THETA,
        "pullbacks_alone_obstruct": bool(max_geo <= 1 / THETA),
        "optimal_log_x": res.x.tolist(),
        "optimal_x": np.exp(res.x).tolist(),
        "note": (
            "The LP optimum equals 1/sqrt5 at the uniform x=(1/sqrt5,...). Since "
            "1/sqrt5 = 0.4472 > 1/theta = 0.3014, C5 pullbacks alone do not obstruct "
            "a spectral point below theta on C7; genuinely new C2/C4 constraints are needed."
        ),
    }
    (OUT / "06_pullback_lp.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: out[k] for k in out if k not in ("optimal_log_x", "optimal_x")}, indent=2))


if __name__ == "__main__":
    main()
