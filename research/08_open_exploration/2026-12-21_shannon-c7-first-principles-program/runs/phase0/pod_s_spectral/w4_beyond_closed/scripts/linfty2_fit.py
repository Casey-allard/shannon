#!/usr/bin/env python3
"""Evaluate the l_inf -> l_2 (equivalently l_2 -> l_1) norm fitting parameter
    F(G) = min_{M fitting G, diag=1} ||M||_{inf->2}^2
on C5 and C7 by symmetry reduction and by an independent cvxpy SOCP."""
from __future__ import annotations
import itertools, json, math, pathlib
import numpy as np
from scipy.optimize import minimize_scalar

OUT = pathlib.Path(__file__).resolve().parent.parent / "outputs" / "linfty2_fit.json"

def cycle(n):
    A = np.zeros((n, n)); idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1; A[idx, (idx - 1) % n] = 1
    return A

def signs(n):
    return np.array(list(itertools.product((-1.0, 1.0), repeat=n)))

def norm_inf2(A):
    S = signs(A.shape[1])
    return float(np.max(np.linalg.norm(A @ S.T, axis=0)))

def obj_cycle(n, b):
    A = cycle(n)
    M = np.eye(n) + b * A
    S = signs(n)
    vals = np.linalg.norm(M @ S.T, axis=0)
    return float(np.max(vals) ** 2)

res = {}
for n in (5, 7):
    A = cycle(n)
    # dense scan + local refine of convex 1d function
    grid = np.linspace(-2, 2, 4001)
    vals = [obj_cycle(n, float(b)) for b in grid]
    i = int(np.argmin(vals))
    lo = grid[max(0, i - 2)]; hi = grid[min(len(grid) - 1, i + 2)]
    r = minimize_scalar(lambda b: obj_cycle(n, float(b)), bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-14})
    bstar = float(r.x); fstar = float(r.fun)
    # also exact check at b=0 and b=-1/2 (row sums zero candidate)
    res[f"C{n}"] = {
        "symmetry_reduced_b_star": bstar,
        "F_value_min_inf2_sq": fstar,
        "F_root": math.sqrt(fstar),
        "value_at_b0": obj_cycle(n, 0.0),
        "value_at_b_minus_half": obj_cycle(n, -0.5),
        "attained_norm_inf2": math.sqrt(fstar),
        "theta": (math.sqrt(5.0) if n == 5 else 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))),
    }
    print(n, res[f"C{n}"])

# Independent full SOCP on C5 and C7 (dc clamping: mean of feasible point -> feasible)
try:
    import cvxpy as cp
    for n in (5, 7):
        A = cycle(n)
        edges = [(i, (i + 1) % n) for i in range(n)]
        S = signs(n)
        t = cp.Variable()
        M = cp.Variable((n, n), symmetric=True)
        cons = [M[i, i] == 1 for i in range(n)]
        for i in range(n):
            for j in range(n):
                if i != j and A[i, j] == 0:
                    cons.append(M[i, j] == 0)
        for k in range(S.shape[0]):
            cons.append(cp.norm(M @ S[k, :], 2) <= t)
        prob = cp.Problem(cp.Minimize(t), cons)
        vals_sol = {}
        for solver in ("CLARABEL", "SCS"):
            try:
                prob.solve(solver=solver, verbose=False)
                vals_sol[solver] = {"status": prob.status, "t": float(prob.value),
                                     "t_sq": float(prob.value) ** 2}
            except Exception as ex:  # pragma: no cover
                vals_sol[solver] = {"error": str(ex)}
        res[f"C{n}"]["socp_full"] = vals_sol
        print("socp", n, vals_sol)
except Exception as ex:
    res["socp_error"] = str(ex)

OUT.write_text(json.dumps(res, indent=2) + "\n")
print("wrote", OUT)
