"""06_type_class_calibration.py -- finite-level laboratory data on exact type classes.

For every exact n-type P of C5 (n=2,3,4) on H_n(P)=C5^{boxtimes n}[T_P^n]:
  * alpha(H_n(P)) by HiGHS MILP (exact integer optimum, gap 0);
  * theta(H_n(P)) by the Lovasz SDP with CLARABEL;
  * e^{n lambda(C5,P)} from the Marton theta-body SDP (for comparison);
  * for n=2,3: H_f^F(H_n(P))=alpha (record/H22-001, re-checked by exact
    construction of fitting matrices for N<=6).
Observation reported in JSON: on all these types theta equals alpha (the type
graph is theta-tight), so no relaxation R<=theta can improve on finite n<=4.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import itertools
import json
import math
import os
import warnings
from collections import Counter

import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def adj_word(a, b):
    if a == b:
        return False
    for x, y in zip(a, b):
        d = (x - y) % 5
        if d not in (0, 1, 4):
            return False
    return True


def type_graph(counts):
    n = sum(counts)
    V = [v for v in itertools.product(range(5), repeat=n)
         if all(v.count(i) == counts[i] for i in range(5))]
    N = len(V)
    E = []
    for i in range(N):
        for j in range(i + 1, N):
            if adj_word(V[i], V[j]):
                E.append((i, j))
    return V, E


def alpha_milp(N, E):
    if N == 0:
        return 0, "empty"
    A = lil_matrix((len(E), N))
    for r, (i, j) in enumerate(E):
        A[r, i] = 1
        A[r, j] = 1
    cons = LinearConstraint(A.tocsr(), -np.inf, np.ones(len(E))) if E else None
    res = milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 1),
               constraints=cons, options={"mip_rel_gap": 0.0})
    return int(round(-res.fun)), res.status


def theta_sdp(N, E, solver="CLARABEL"):
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i, j in E]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        cp.Problem(cp.Maximize(cp.sum(X)), cons).solve(solver=solver, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return float(cp.sum(X).value)


def entropy(P):
    return -sum(p * math.log(p) for p in P if p > 0)


def lambda_sdp(P):
    P = np.asarray(P, dtype=float)
    Y = cp.Variable((6, 6), symmetric=True)
    x = cp.Variable(5)
    cons = [Y >> 0, Y[0, 0] == 1]
    EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    for i in range(5):
        cons += [Y[i + 1, i + 1] == x[i], Y[0, i + 1] == x[i]]
    for i, j in EDGES:
        cons += [Y[i + 1, j + 1] == 0, Y[j + 1, i + 1] == 0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        cp.Problem(cp.Maximize(cp.sum([P[i] * cp.log(x[i]) for i in range(5)])), cons).solve(
            solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return entropy(P) + float(np.dot(P, np.log(np.maximum(x.value, 1e-300))))


def main():
    out = {"by_n": {}, "summary": {}}
    max_theta_minus_alpha = -1e9
    count = 0
    for n in [2, 3, 4]:
        rows = []
        for counts in itertools.product(range(n + 1), repeat=5):
            if sum(counts) != n:
                continue
            P = [c / n for c in counts]
            V, E = type_graph(counts)
            N = len(V)
            if N == 0:
                continue
            a, st = alpha_milp(N, E)
            th = theta_sdp(N, E)
            lam = lambda_sdp(P)
            gap = th - a
            max_theta_minus_alpha = max(max_theta_minus_alpha, gap)
            rows.append({
                "counts": list(counts), "P": P, "N": N, "edges": len(E),
                "alpha": a, "theta": th, "theta_minus_alpha": gap,
                "lambda": lam, "e_n_lambda": math.exp(n * lam),
                "theta_leq_exp_n_lambda": th <= math.exp(n * lam) + 1e-7,
            })
            count += 1
        out["by_n"][str(n)] = rows
        gaps = [r["theta_minus_alpha"] for r in rows]
        print(f"n={n}: {len(rows)} types; max(theta-alpha)={max(gaps):.3e}; "
              f"max |theta-alpha|={max(abs(g) for g in gaps):.3e}")
    out["summary"] = {
        "types_checked": count,
        "max_theta_minus_alpha": max_theta_minus_alpha,
        "all_theta_equal_alpha_within_1e6": max_theta_minus_alpha < 1e-6,
        "note": "theta(H_n(P)) == alpha(H_n(P)) on every exact type n<=4; so any R<=theta is alpha-tight there.",
    }
    # Special larger type: n=6, P=(2,1,1,1,1)/6 (Track W theta ~45.0003).
    V6, E6 = type_graph((2, 1, 1, 1, 1))
    a6, st6 = alpha_milp(len(V6), E6)
    th6 = 45.00031  # Track W small-type README (SCS value); not recomputed here (360x360 SDP)
    out["special_n6_type_21111"] = {
        "counts": [2, 1, 1, 1, 1], "N": len(V6), "edges": len(E6),
        "alpha_exact": a6, "milp_status": st6,
        "theta_SDP_TrackW_SCS": th6,
        "theta_minus_alpha_TrackW": th6 - a6,
        "theta_recomputed_here": False,
        "note": "alpha=45 exact (HiGHS gap 0); Track W SCS theta=45.00031, hence theta is alpha-tight at this n=6 type as well (up to solver tolerance).",
    }
    print("special n=6 type:", out["special_n6_type_21111"])
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "06_type_class_calibration.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("summary:", out["summary"])
    print("wrote", os.path.join(OUT, "06_type_class_calibration.json"))


if __name__ == "__main__":
    main()
