#!/usr/bin/env python3
"""Phase 2 lower-bound exploration: what can singular-value constraints alone give?

Necessary constraints for a d=2 d-representation M (nd=14):
  * sum sigma_i = ||M||_* >= |tr M| = 14
  * sum sigma_i^2 = ||M||_F^2 >= 14  (diagonal blocks I_2)
  * rank(M) >= H_f(C7)*d = 7
  * for an independent set I (size 3): M_II=I_6, so log-majorization gives
    prod_{i<=k} sigma_i >= 1 for every k<=6 (and sum_{i<=k} sigma_i >= k).
We minimize (1/2) sum sigma_i^p over sigma satisfying these necessary
constraints.  If the minimum is < theta, the constraints are insufficient for
a lower-bound proof; if > theta, they might yield a proof route.
"""
import json
import sys
import numpy as np
from scipy.optimize import minimize

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PS = [0.02, 0.1, 0.2, 0.35, 0.5]


def unpack(dv):
    # dv>=0 length 14 -> sorted descending sigma_i = sum_{j>=i} dv_j
    return np.cumsum(dv[::-1])[::-1]


def main():
    rng = np.random.default_rng(17)
    res = {}
    for p in PS:
        best = (np.inf, None)

        def obj(dv):
            s = unpack(np.maximum(dv, 0))
            return float(np.sum(s ** p) / 2.0)

        cons = [
            {"type": "eq", "fun": lambda dv: np.sum(unpack(np.maximum(dv, 0))) - 14.0},
            {"type": "ineq", "fun": lambda dv: np.sum(unpack(np.maximum(dv, 0)) ** 2) - 14.0},
            {"type": "ineq", "fun": lambda dv: np.sum(np.log(unpack(np.maximum(dv, 0))[:6]))},
            {"type": "ineq", "fun": lambda dv: np.sum(unpack(np.maximum(dv, 0))[:6]) - 6.0},
        ]
        for trial in range(30):
            x0 = np.abs(rng.normal(size=14))
            x0 = x0 / np.sum(np.cumsum(x0[::-1])[::-1]) * 14
            try:
                r = minimize(obj, x0, method="SLSQP", bounds=[(0, None)] * 14,
                             constraints=cons, options=dict(maxiter=500, ftol=1e-12))
            except Exception:
                continue
            s = unpack(np.maximum(r.x, 0))
            # check feasibility roughly
            if abs(np.sum(s) - 14) > 1e-4:
                continue
            if np.sum(s ** 2) < 14 - 1e-5:
                continue
            if np.sum(np.log(np.maximum(s[:6], 1e-15))) < -1e-4:
                continue
            v = float(np.sum(s ** p) / 2.0)
            if v < best[0]:
                best = (v, s.copy())
        res[str(p)] = dict(min_relaxed=float(best[0]),
                           sigma=[float(t) for t in best[1]] if best[1] is not None else None)
        print(f"p={p}: relaxed inf over necessary spectral constraints = {best[0]:.6f} "
              f"(theta=3.317667); below_theta={best[0] < 3.317667}", flush=True)
        if best[1] is not None:
            print("   sigma:", [round(float(t), 4) for t in best[1]], flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
