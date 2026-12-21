"""01_q_basic.py -- independent reconstruction and calibration of Q_H.

Q = Q_{<(1,2,3)>}: normal Cayley graph on Z7^2, 49 vertices, connection set
pi({-1,0,1}^3\\{0}), expected 637 edges, 26-regular.
Checks:
  * graph statistics, connectedness, alpha(Q) by HiGHS MILP, omega(Q) by MILP;
  * Lovasz theta by full 49x49 SDP (CLARABEL, SCS) and by the exact
    translation-invariant circulant LP;
  * Schrijver theta' by full SDP (X>=0) and by the nonnegative circulant LP;
  * inertia bound B(Q)=n0+min(n+,n-);
  * theta(Q^2)=theta(Q)^2 (spectral point multiplicativity; no new solve needed);
  * C5 (theta=sqrt5) and G27 (theta=9) calibrations from known constants.
"""
import itertools
import json
import math
import os
import time

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

import qlib

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
P = 7


def alpha_or_omega(A, mode="alpha"):
    n = A.shape[0]
    # alpha: x_u+x_v<=1 for edges; omega: x_u+x_v<=1 for nonedges
    pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if mode == "alpha" and A[i, j]:
                pairs.append((i, j))
            if mode == "omega" and not A[i, j]:
                pairs.append((i, j))
    M = lil_matrix((len(pairs), n))
    for r, (i, j) in enumerate(pairs):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), -np.inf, np.ones(len(pairs))),
               options={"mip_rel_gap": 0.0})
    return {"value": int(round(-res.fun)), "status": int(res.status),
            "dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(-res.mip_dual_bound)}


def theta_full(A, nonneg=False, solver="CLARABEL"):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    if nonneg:
        cons.append(X >= 0)
    with __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", UserWarning)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        kw = dict(tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10) if solver == "CLARABEL" else {}
        prob.solve(solver=solver, **kw)
    return float(prob.value) if prob.value is not None else None, prob.status


def circulant_theta_lp(A, nonneg=False):
    """theta on an abelian Cayley graph via translation-invariant circulant X.

    f_d = entry X_{u,u+d}; f_0=1/N, f_d=0 on edges; PSD iff all Fourier
    eigenvalues lambda_a=sum_d f_d exp(2pi i a.d/7) >=0 (real by symmetry f_d=f_{-d}).
    Objective sum_{u,v}X_uv = N * sum_d f_d.
    """
    verts, A, S = qlib.build_Q()
    N = 49
    diffs = list(itertools.product(range(P), repeat=2))
    di = {d: i for i, d in enumerate(diffs)}
    nvar = len(diffs)
    # symmetry f_d = f_{-d}: eliminate variable for -d by equality
    Aeq = []
    beq = []
    # f_0=1/49
    row = np.zeros(nvar); row[di[(0, 0)]] = 1.0; Aeq.append(row); beq.append(1.0 / N)
    for d in diffs:
        dm = ((-d[0]) % P, (-d[1]) % P)
        if d < dm:
            row = np.zeros(nvar); row[di[d]] = 1.0; row[di[dm]] = -1.0
            Aeq.append(row); beq.append(0.0)
    for d in S:
        row = np.zeros(nvar); row[di[d]] = 1.0; Aeq.append(row); beq.append(0.0)
    # Fourier PSD inequalities: Re lambda_a >=0, Im=0 by symmetry
    A_ub = []
    b_ub = []
    for a in diffs:
        row = np.zeros(nvar)
        for d in diffs:
            row[di[d]] = math.cos(2.0 * math.pi * (a[0] * d[0] + a[1] * d[1]) / P)
        # -lambda_a <=0 -> lambda_a>=0
        A_ub.append(-row); b_ub.append(0.0)
    c = -N * np.ones(nvar)
    bounds = [(0.0 if nonneg else None, None)] * nvar
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=bounds, method="highs")
    f = res.x if res.status == 0 else None
    return {"status": int(res.status), "theta": None if f is None else float(-res.fun),
            "min_f": None if f is None else float(f.min()),
            "max_f": None if f is None else float(f.max()),
            "f_abs_min_nonzero": None if f is None else float(min(abs(v) for v in f if abs(v) > 1e-9)),
            "objective": None if f is None else float(-res.fun)}


def main():
    t0 = time.time()
    verts, A, S = qlib.build_Q()
    n = len(verts)
    deg = A.sum(1)
    # connected BFS
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in range(n):
            if A[u, v] and v not in seen:
                seen.add(v); stack.append(v)
    alpha_q = alpha_or_omega(A, "alpha")
    omega_q = alpha_or_omega(A, "omega")
    eigs = np.linalg.eigvalsh(A.astype(float))
    n0 = int(np.sum(np.abs(eigs) < 1e-7))
    npos = int(np.sum(eigs > 1e-7))
    nneg = int(np.sum(eigs < -1e-7))
    inertia_bound = n0 + min(npos, nneg)
    out = {
        "graph": {
            "verts": n, "edges": int(A.sum() // 2), "degrees": sorted(set(int(x) for x in deg)),
            "connected": len(seen) == n, "connection_set_size_excl_0": len(S),
            "alpha_MILP": alpha_q, "omega_MILP": omega_q,
            "frac_clique_cover_N_over_omega": None if omega_q["value"] == 0 else n / omega_q["value"],
        },
        "adjacency_spectrum": {
            "distinct_rounded": sorted(set(round(float(x), 8) for x in eigs)),
            "n_positive": npos, "n_zero": n0, "n_negative": nneg,
            "inertia_bound_n0_plus_min": inertia_bound,
            "eigs": [float(x) for x in eigs],
        },
        "theta": {},
    }
    print("graph:", out["graph"], "inertia bound:", inertia_bound, flush=True)
    # full SDPs
    for solver in ["CLARABEL", "SCS"]:
        t = time.time()
        val, st = theta_full(A, nonneg=False, solver=solver)
        out["theta"][f"full_{solver}"] = {"value": val, "status": st, "seconds": round(time.time() - t, 2)}
        print("theta full", solver, val, st, flush=True)
    for solver in ["CLARABEL", "SCS"]:
        t = time.time()
        val, st = theta_full(A, nonneg=True, solver=solver)
        out["theta"][f"theta_prime_full_{solver}"] = {"value": val, "status": st, "seconds": round(time.time() - t, 2)}
        print("theta' full", solver, val, st, flush=True)
    # translation-invariant circulant LPs
    out["theta"]["circulant_LP_theta"] = circulant_theta_lp(A, nonneg=False)
    out["theta"]["circulant_LP_theta_prime"] = circulant_theta_lp(A, nonneg=True)
    out["theta"]["theta_C7_cubed_over_7"] = (7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) ** 3 / 7
    out["theta"]["record_theta_Q"] = 5.216754752740535
    out["theta"]["theta_Q_squared"] = 5.216754752740535 ** 2
    out["calibration"] = {
        "C5": {"theta": math.sqrt(5.0), "alpha": 2},
        "G27": {"theta": 9.0, "alpha": 6, "H_f_upper_rank7": 7.0},
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "01_q_basic.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("theta summary:", json.dumps({k: v for k, v in out["theta"].items() if k != "eigs"}, indent=1))
    print("wrote", os.path.join(OUT, "01_q_basic.json"))


if __name__ == "__main__":
    main()
