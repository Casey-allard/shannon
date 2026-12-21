#!/usr/bin/env python3
"""c7-v-w2 independent exact MILP optima (HiGHS via scipy.optimize.milp) and
Lovasz theta SDP values (cvxpy + CLARABEL) for the Pod S audit testbench.

Exact combinatorial optima:
  alpha(C7^2), alpha(C7^3)          (unweighted C7 strong powers)
  alpha(C5^2)                        (unweighted)
  alpha_w(C5[q]^2), alpha_w(C5[q]^3) (weighted blow-up, cells weighted q_i q_j ...)
  alpha(G27)
Theta values (numerical, CLARABEL, recorded as numerical not exact):
  theta(C5)=sqrt5, theta(C7), theta(C7bar), theta(G27), theta_w(C5[q]),
  plus p*_i = sqrt(q_i)(X sqrt q)_i/theta_w, lambda(C5,p*) and H(p*).
The exact statements for theta are in 00_exact_calibrations.py.
"""
from __future__ import annotations

import json
import math
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import cvxpy as cp

OUT = {}


def cycle(n):
    adj = [set() for _ in range(n)]
    for i in range(n):
        adj[i].add((i + 1) % n)
        adj[i].add((i - 1) % n)
    return adj


def strong_product_adj(adjA, adjB):
    nA, nB = len(adjA), len(adjB)
    closedA = [adjA[i] | {i} for i in range(nA)]
    closedB = [adjB[j] | {j} for j in range(nB)]
    N = nA * nB
    adj = [set() for _ in range(N)]
    for i in range(nA):
        for j in range(nB):
            u = i * nB + j
            for i2 in closedA[i]:
                for j2 in closedB[j]:
                    v = i2 * nB + j2
                    if v != u:
                        adj[u].add(v)
    return adj


def strong_power_adj(adj, k):
    out = adj
    for _ in range(k - 1):
        out = strong_product_adj(out, adj)
    return out


def mwis_milp(adj, weights, time_limit=120.0):
    """Exact max-weight independent set via HiGHS MILP. Returns (best_weight, x, status)."""
    n = len(adj)
    w = np.asarray(weights, dtype=float)
    rows, cols, vals = [], [], []
    lb, ub = [], []
    for u in range(n):
        for v in adj[u]:
            if u < v:
                r = len(lb)
                rows += [r, r]
                cols += [u, v]
                vals += [1.0, 1.0]
                lb.append(-np.inf)
                ub.append(1.0)
    A = None
    if rows:
        from scipy.sparse import csr_matrix
        A = csr_matrix((vals, (rows, cols)), shape=(len(lb), n))
    res = milp(c=-w, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)) if A is not None else None,
               options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": False})
    if res.x is None:
        return None, None, res.message
    x = np.round(res.x).astype(int)
    val = float(w @ x)
    # verify independence and integrality
    assert np.all(np.abs(res.x - x) < 1e-6)
    for u in range(n):
        if x[u]:
            for v in adj[u]:
                assert not x[v], f"not independent: {u},{v}"
    return val, x, res.message


def lovasz_theta(A, solver="CLARABEL"):
    """theta(G) = max J.X s.t. tr X=1, X_ij=0 on edges, X psd."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, 1) > 0)
    if len(edges):
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver)
    return float(prob.value), X.value, prob.status


def weighted_theta_C5(q, solver="CLARABEL"):
    """theta(C5[q]) = max (sqrt q)^T X (sqrt q) s.t. tr X=1, X_ij=0 on edges of C5, X psd."""
    q = np.asarray(q, dtype=float)
    sq = np.sqrt(q)
    A5 = cycle(5)
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(5):
        for j in A5[i]:
            if i < j:
                cons.append(X[i, j] == 0)
    obj = sq @ X @ sq
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=solver)
    return float(prob.value), X.value, prob.status


def main():
    t0 = time.time()
    from scipy.sparse import csr_matrix  # noqa

    A5 = cycle(5)
    A7 = cycle(7)

    # ---- exact MILP optima ------------------------------------------------
    print("=" * 78)
    print("c7-v-w2 exact MILP optima (HiGHS, mip_rel_gap=0)")
    print("=" * 78)
    checks = {}
    A7sq = strong_power_adj(A7, 2)
    t = time.time()
    val, x, msg = mwis_milp(A7sq, np.ones(49))
    assert val == 10.0, (val, msg)
    print(f"[C7^2] MILP alpha={val:.0f}  ({time.time()-t:.2f}s)")
    checks["alpha_C7_sq"] = int(val)

    A7cu = strong_power_adj(A7, 3)
    t = time.time()
    val, x, msg = mwis_milp(A7cu, np.ones(343), time_limit=20.0)
    print(f"[C7^3] MILP alpha={val if val is not None else 'NONE'}  ({time.time()-t:.2f}s)  msg={msg[:60]}")
    checks["alpha_C7_cu"] = None if val is None else int(val)

    # weighted blow-ups: cells (i,j), weight q_i q_j
    q = [359, 19, 8, 8, 348]
    A5sq = strong_power_adj(A5, 2)
    w2 = [q[i] * q[j] for i in range(5) for j in range(5)]
    t = time.time()
    val, x, msg = mwis_milp(A5sq, w2, time_limit=120.0)
    assert val is not None
    print(f"[C5[q]^2] MILP alpha_w^2={val:.0f}  ({time.time()-t:.2f}s)  msg={msg[:60]}")
    checks["alpha_w_sq"] = int(val)
    # diagonal witness weight
    diag = sum(q[i] * q[(2 * i) % 5] for i in range(5))
    print(f"[C5[q]^2] diagonal-code weight={diag}  (MILP matches: {int(val) == diag})")
    assert int(val) == diag == 134753

    A5cu = strong_power_adj(A5, 3)
    w3 = [q[i] * q[j] * q[k] for i in range(5) for j in range(5) for k in range(5)]
    t = time.time()
    val, x, msg = mwis_milp(A5cu, w3, time_limit=90.0)
    print(f"[C5[q]^3] MILP alpha_w^3={val if val is not None else 'NONE'}  ({time.time()-t:.2f}s)  msg={msg[:60]}")
    checks["alpha_w_cu"] = None if val is None else int(val)

    # G27 alpha via MILP (independent of 00 branch-and-bound)
    sys.path.insert(0, __file__.rsplit("/", 1)[0])
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "cal0", __file__.replace("01_milp_and_theta.py", "00_exact_calibrations.py"))
    cal0 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cal0)
    verts, G27adj = cal0.build_g27_independent()
    Ag27 = np.zeros((27, 27), dtype=int)
    for i in range(27):
        for j in G27adj[i]:
            Ag27[i, j] = 1
    t = time.time()
    val, x, msg = mwis_milp([set(np.nonzero(Ag27[i])[0]) for i in range(27)], np.ones(27))
    assert int(val) == 6, val
    print(f"[G27] MILP alpha={val:.0f}  ({time.time()-t:.2f}s)")
    checks["alpha_G27"] = int(val)
    OUT["milp"] = checks

    # ---- theta SDPs -------------------------------------------------------
    print()
    print("=" * 78)
    print("Lovasz theta SDP values (cvxpy+CLARABEL; numerical)")
    print("=" * 78)
    A5np = np.zeros((5, 5), dtype=int)
    for i in range(5):
        for j in A5[i]:
            A5np[i, j] = 1
    A7np = np.zeros((7, 7), dtype=int)
    for i in range(7):
        for j in A7[i]:
            A7np[i, j] = 1
    A7cnp = 1 - A7np - np.eye(7, dtype=int)

    th_vals = {}
    for name, A in [("C5", A5np), ("C7", A7np), ("C7bar", A7cnp), ("G27", Ag27)]:
        t = time.time()
        v, X, status = lovasz_theta(A)
        print(f"[theta] theta({name}) = {v:.12f}  status={status} ({time.time()-t:.2f}s)")
        th_vals[name] = v
    ref = {"C5": math.sqrt(5), "C7": 3.3176672073940954, "C7bar": 2.109916264174742,
           "G27": 9.0}
    for k in ref:
        print(f"[theta] |{k} - reference| = {abs(th_vals[k]-ref[k]):.3e}")
        assert abs(th_vals[k] - ref[k]) < 1e-6, (k, th_vals[k])
    # product check
    print(f"[theta] theta(C7)*theta(C7bar) = {th_vals['C7']*th_vals['C7bar']:.12f} (>=7), 7/theta(C7)={7/th_vals['C7']:.12f}")
    assert th_vals["C7"] * th_vals["C7bar"] >= 7 - 1e-8
    OUT["theta"] = th_vals

    # ---- weighted theta and p*, lambda, H ----------------------------------
    print()
    print("=" * 78)
    print("Weighted pentagon C5[q], q=(359,19,8,8,348)")
    print("=" * 78)
    q = np.asarray([359, 19, 8, 8, 348], dtype=float)
    tw, Xw, status = weighted_theta_C5(q)
    print(f"[weighted theta] theta_w = {tw:.12f}  status={status}")
    print(f"[weighted theta] record float 367.5885577389; bracket [367.588537328, 367.589300180]")
    assert 367.588537328 <= tw <= 367.589300180
    sq = np.sqrt(q)
    v = Xw @ sq
    p = sq * v / tw
    print(f"[p*] p = {np.array2string(p, precision=10, separator=', ')}")
    print(f"[p*] p* (record) = (0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087)")
    p_record = np.array([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])
    print(f"[p*] max|p_SDP - p_record| = {np.max(np.abs(p - p_record)):.3e} (SDP gradient accuracy; not used further)")
    assert np.max(np.abs(p - p_record)) < 1e-4
    assert abs(p.sum() - 1) < 1e-12
    # H and lambda evaluated at the recorded exact-type p* (the SDP gradient p has ~2e-5 error)
    H = float(-(p_record * np.log(p_record)).sum())
    lam = float(math.log(tw) - (p_record * np.log(q)).sum())
    print(f"[p*] H(p* record) = {H:.12f}  (record 0.7460183049)")
    print(f"[lambda] lambda(C5,p* record) = {lam:.12f}  (record 0.141752247105)")
    assert abs(H - 0.7460183049) < 1e-7
    assert abs(lam - 0.141752247105) < 1e-7
    # uniform calibration
    tu, Xu, stu = weighted_theta_C5(np.ones(5))
    print(f"[uniform] theta_w(q=1) = {tu:.12f}, sqrt5 = {math.sqrt(5):.12f}  status={stu}")
    assert abs(tu - math.sqrt(5)) < 1e-8
    pu = np.ones(5) / 5
    lam_u = float(math.log(tu) - (pu * np.log(np.ones(5))).sum())
    print(f"[uniform] lambda(C5,U) = {lam_u:.12f} = log sqrt5 = {math.log(math.sqrt(5)):.12f}")
    assert abs(lam_u - math.log(math.sqrt(5))) < 1e-8
    OUT["weighted"] = {"theta_w": tw, "p_star": p.tolist(), "H_p_star": H,
                       "lambda_p_star": lam, "theta_uniform": tu}
    print(f"\nTotal time {time.time()-t0:.1f}s")
    with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w") as fh:
        json.dump(OUT, fh, indent=2, default=str)


if __name__ == "__main__":
    main()
