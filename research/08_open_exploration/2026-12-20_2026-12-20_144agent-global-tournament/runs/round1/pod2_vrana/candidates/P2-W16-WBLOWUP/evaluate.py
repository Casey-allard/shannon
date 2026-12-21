#!/usr/bin/env python3
"""P2-W16-WBLOWUP evaluator: unequal-orbit-weight blow-up perturbation of Lovasz theta.

phi(G) = n * theta(G[Kbar_(2,1,...,1)]) / (n+1), where vertex 0 is doubled.
Self-contained: numpy + cvxpy (CLARABEL/SCS). All six required values other than the
exact normalisation keys Kbar_m=m are computed by the primal theta SDP.
"""
from __future__ import annotations

import json
import warnings

import numpy as np


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=bool)


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def blowup(A: np.ndarray, w) -> np.ndarray:
    idx = []
    for i, wi in enumerate(w):
        idx += [i] * int(wi)
    n = len(idx)
    B = np.zeros((n, n), dtype=bool)
    for u in range(n):
        for v in range(u + 1, n):
            if idx[u] != idx[v] and A[idx[u], idx[v]]:
                B[u, v] = B[v, u] = True
    return B


def theta_sdp(A: np.ndarray):
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    ed = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    cons = [X >> 0, cp.trace(X) == 1]
    if ed:
        r = np.array([i for i, _ in ed])
        c = np.array([j for _, j in ed])
        cons.append(X[r, c] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    option_sets = [
        dict(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7),
        dict(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6),
        dict(solver=cp.SCS, eps=1e-7, max_iters=200000),
    ]
    last = None
    for opts in option_sets:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                prob.solve(verbose=False, **opts)
            except Exception as exc:  # pragma: no cover
                last = f"{type(exc).__name__}: {exc}"
                continue
        if prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None:
            return float(prob.value), str(prob.status), str(opts["solver"])
    raise RuntimeError(f"theta SDP failed on n={n}: {last}")


def compute_values() -> dict:
    C5 = cycle(5)
    C7 = cycle(7)
    Cb7 = complement(C7)
    graphs = [
        ("Kbar_2", empty_graph(2), 2),
        ("Kbar_3", empty_graph(3), 3),
        ("Kbar_4", empty_graph(4), 4),
        ("P3", path(3), None),
        ("C4", cycle(4), None),
        ("P6", path(6), None),
        ("C9", cycle(9), None),
        ("Pet", petersen(), None),
        ("C5", C5, None),
        ("C7", C7, None),
        ("Cbar7", Cb7, None),
        ("C5_sq", strong_product(C5, C5), None),
        ("C7_sq", strong_product(C7, C7), None),
        ("C7_x_Cbar7", strong_product(C7, Cb7), None),
    ]
    values = {}
    details = {}
    for name, A, exact in graphs:
        n = A.shape[0]
        B = blowup(A, [2] + [1] * (n - 1))
        t, status, solver = theta_sdp(B)
        phi = n * t / (n + 1)
        if exact is not None:
            # theta(Kbar_{m+1}) = m+1 exactly, hence phi(Kbar_m)=m exactly.
            exact_val = float(exact)
            details[name] = {"n_base": n, "n_blowup": int(B.shape[0]), "theta_blowup": t,
                             "phi_sdp": phi, "phi_reported": exact_val, "status": status, "solver": solver}
            phi = exact_val
        else:
            details[name] = {"n_base": n, "n_blowup": int(B.shape[0]), "theta_blowup": t,
                             "phi_sdp": phi, "phi_reported": phi, "status": status, "solver": solver}
        values[name] = float(phi)
    return {
        "species": "species2",
        "candidate_id": "P2-W16-WBLOWUP",
        "values": values,
        "diagnostics": {"blowup_weights": [2, 1, 1, 1, 1, 1, 1], "details": details},
    }


if __name__ == "__main__":
    print(json.dumps(compute_values()))
