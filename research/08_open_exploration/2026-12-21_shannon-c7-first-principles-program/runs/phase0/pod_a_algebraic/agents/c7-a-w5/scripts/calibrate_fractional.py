#!/usr/bin/env python3
"""Exact/numeric calibration of fractional, entropy and spectral invariants
on C5, C7, G27. Deterministic; writes JSON to outputs/ when --out is given.
"""
import sys, json, math, itertools
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix


def build_cycle(q):
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_g27():
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    nonadj = (A == 0) & (~np.eye(n, dtype=bool))
    assert np.all(A2[nonadj] == 5)
    return verts, A


def enumerate_cliques(A):
    """All nonempty cliques encoded as sorted tuples of vertices."""
    n = A.shape[0]
    cliques = []
    def rec(R, P):
        if R:
            cliques.append(tuple(sorted(R)))
        for idx in range(len(P)):
            v = P[idx]
            newP = [w for w in P[idx + 1:] if A[v, w] == 1]
            rec(R + [v], newP)
    rec([], list(range(n)))
    return cliques


def max_indep_milp(A):
    n = A.shape[0]
    iu = np.triu_indices(n, 1)
    mask = A[iu] == 1
    edges = np.stack([iu[0][mask], iu[1][mask]], axis=1)
    m = edges.shape[0]
    rows = np.repeat(np.arange(m), 2)
    cols = edges.reshape(-1)
    M = coo_matrix((np.ones(2 * m), (rows, cols)), shape=(m, n)).tocsr()
    res = milp(c=-np.ones(n), constraints=LinearConstraint(M, -np.inf * np.ones(m), np.ones(m)),
               integrality=np.ones(n), bounds=Bounds(0, 1))
    assert res.success
    return int(round(-res.fun))


def fractional_clique_cover(A, cliques=None):
    """theta_f(G) = min sum_C w_C s.t. sum_{C ni v} w_C >=1, w>=0.
    Returns (value, dual_value, primal w, dual x)."""
    n = A.shape[0]
    if cliques is None:
        cliques = enumerate_cliques(A)
    # remove cliques contained in another clique? keep all (safe)
    m = len(cliques)
    M = np.zeros((m, n))
    for j, C in enumerate(cliques):
        M[j, list(C)] = 1
    # primal min 1^T w s.t. -M w <= -1
    rp = linprog(np.ones(m), A_ub=-M.T, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    assert rp.success
    # dual max 1^T x s.t. M^T x <= 1, x>=0  (fractional packing)
    rd = linprog(-np.ones(n), A_ub=M, b_ub=np.ones(m), bounds=(0, None), method="highs")
    assert rd.success
    return float(rp.fun), float(-rd.fun), rp.x, rd.x


def vartheta_sdp(A, solver="CLARABEL"):
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges):
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver)
    assert prob.status in ("optimal", "optimal_inaccurate"), prob.status
    return float(prob.value), float(np.linalg.eigvalsh(X.value).min()), float(abs(np.trace(X.value) - 1))


def main():
    out = {}
    graphs = {"C5": build_cycle(5), "C7": build_cycle(7), "G27": build_g27()[1]}
    for name, A in graphs.items():
        n = A.shape[0]
        cliques = enumerate_cliques(A)
        omega = max(len(C) for C in cliques)
        theta_f, theta_f_dual, w, x = fractional_clique_cover(A, cliques)
        alpha = max_indep_milp(A)
        vth, mineig, trerr = vartheta_sdp(A)
        # exact known closed forms
        if name == "C5":
            vclosed = math.sqrt(5.0)
        elif name == "C7":
            vclosed = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
        else:
            vclosed = 9.0
        entry = {
            "n": n, "edges": int(A.sum() / 2), "omega": omega, "alpha_milp": alpha,
            "fractional_clique_cover_theta_f_primal": theta_f,
            "fractional_clique_cover_theta_f_dual_packing": theta_f_dual,
            "theta_f_formula_n_over_omega": n / omega,
            "fractional_chromatic_chi_f_n_over_alpha": n / alpha,
            "vartheta_sdp": vth, "vartheta_closed_form": vclosed,
            "vartheta_abs_diff": abs(vth - vclosed),
            "X_min_eig": mineig, "X_trace_err": trerr,
            "clique_count": len(cliques),
        }
        out[name] = entry
        print(name, json.dumps(entry, indent=2), flush=True)
    out["W32_3_window"] = {
        "vartheta_C7_comp": 7 / (7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))),
        "sqrt5": math.sqrt(5.0),
        "theta_lower_C23": 3.2588407547461085,
        "vartheta_C7": 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
    }
    if "--out" in sys.argv:
        path = sys.argv[sys.argv.index("--out") + 1]
        with open(path, "w") as f:
            json.dump(out, f, indent=2)
        print("wrote", path)


if __name__ == "__main__":
    main()
