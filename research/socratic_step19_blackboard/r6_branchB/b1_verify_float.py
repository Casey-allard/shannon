"""Independent floating-point verifier for b1_anatomy_exact.py (shares no code with it).

G27 is built from the purely combinatorial incidence rule of the 27 lines (no Picard vectors).
Lovasz theta is solved by two SDP formulations (primal max <J,X> and dual min lambda_max) with CLARABEL and SCS.
"""
import itertools
import json
import numpy as np
import cvxpy as cp

def lines27():
    V = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", p) for p in itertools.combinations(range(6), 2)]
    def meet(x, y):
        if x == y:
            return False
        (tx, ix), (ty, iy) = x, y
        if tx == ty == "a" or tx == ty == "b":
            return False
        if {tx, ty} == {"a", "b"}:
            return ix != iy
        if tx == "c" and ty == "c":
            return len(set(ix) & set(iy)) == 0
        single = ix if tx != "c" else iy
        pair = iy if tx != "c" else ix
        return single in pair
    n = len(V)
    A = np.array([[1.0 if meet(V[a], V[b]) else 0.0 for b in range(n)] for a in range(n)])
    return A

def theta_primal(A, solver):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    cons += [X[i, j] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    p = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    p.solve(solver=solver)
    return p.value

def theta_dual(A, solver):
    n = A.shape[0]
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    # min lambda_max(J + Z) with Z supported on edges (Z_ij free on edges, 0 elsewhere)
    mask = np.triu(A, 1)
    cons = [Z[i, j] == 0 for i in range(n) for j in range(i, n) if not (i < j and A[i, j] == 1)]
    cons += [t * np.eye(n) - (np.ones((n, n)) + Z) >> 0]
    p = cp.Problem(cp.Minimize(t), cons)
    p.solve(solver=solver)
    return p.value

def cycle(n, steps):
    A = np.zeros((n, n))
    for i in range(n):
        for s in steps:
            A[i, (i + s) % n] = A[(i + s) % n, i] = 1
    return A

res = {}
A = lines27()
n = 27
deg = A.sum(1)
A2 = A @ A
assert np.all(deg == 10)
lam = {int(round(A2[i, j])) for i in range(n) for j in range(n) if i != j and A[i, j] == 1}
mu = {int(round(A2[i, j])) for i in range(n) for j in range(n) if i != j and A[i, j] == 0}
assert lam == {1} and mu == {5}
w, U = np.linalg.eigh(A)
vals = np.round(w, 8)
uniq, cnt = np.unique(vals, return_counts=True)
res["G27_spectrum"] = {str(u): int(c) for u, c in zip(uniq, cnt)}
M = A - np.eye(n)
res["rank(A-I)"] = int(np.linalg.matrix_rank(M, tol=1e-9))
ev = np.linalg.eigvalsh(M)
res["inertia(A-I)"] = [int((ev > 1e-9).sum()), int((ev < -1e-9).sum())]
# eigenspace of -5 projector, its entries
Ps = U[:, np.isclose(w, -5)] @ U[:, np.isclose(w, -5)].T
nonadj = [Ps[i, j] for i in range(n) for j in range(n) if i != j and A[i, j] == 0]
adj = [Ps[i, j] for i in range(n) for j in range(n) if A[i, j] == 1]
res["Es_diag_adj_nonadj"] = [float(Ps[0, 0]), float(np.mean(adj)), float(np.mean(nonadj)), float(np.ptp(adj)), float(np.ptp(nonadj))]
Ac = np.ones((n, n)) - np.eye(n) - A
for nm, G in [("G27", A), ("S27", Ac), ("C7", cycle(7, [1])), ("C7bar", cycle(7, [2, 3])), ("C5", cycle(5, [1]))]:
    res[f"theta_{nm}"] = {"primal_CLARABEL": theta_primal(G, "CLARABEL"), "dual_CLARABEL": theta_dual(G, "CLARABEL"),
                          "primal_SCS": theta_primal(G, "SCS")}
# C7 circulant fitting matrices aI + bA: scan a/b on a fine grid plus the three root values, min rank
C = cycle(7, [1])
ranks = []
for x in list(np.linspace(-4, 4, 8001)) + [-2 * np.cos(2 * np.pi * j / 7) for j in (1, 2, 3)]:
    ranks.append(np.linalg.matrix_rank(x * np.eye(7) + C, tol=1e-9))
res["C7_min_rank_aI_plus_A"] = int(min(ranks))
# C7bar circulant fitting matrices aI + bA2 + cA3: rank 3 achievable
A2c, A3c = cycle(7, [2]), cycle(7, [3])
c1, c2, c3 = [np.cos(2 * np.pi * j / 7) for j in (1, 2, 3)]
# kill pairs 1,2: eigenvalue_j = a + 2b cos(4 pi j/7) + 2c cos(6 pi j/7)
K = np.array([[1, 2 * np.cos(4 * np.pi * j / 7), 2 * np.cos(6 * np.pi * j / 7)] for j in (1, 2)])
null = np.linalg.svd(K)[2][-1]
Mbar = null[0] * np.eye(7) + null[1] * A2c + null[2] * A3c
res["C7bar_rank_kill_pairs_1_2"] = int(np.linalg.matrix_rank(Mbar, tol=1e-9))
res["C7bar_diag_nonzero"] = bool(abs(null[0]) > 1e-9)
with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))
