"""Pattern graph G_pat(T): vertices = self-feasible order-invariant patterns (levels <= L),
weight T^l/l!, edge P~Q iff some interleaving makes realisations confusable (= the relation
whose strong powers describe multi-zone pattern codes).  Compute alpha_w (CP-SAT) and
theta_w (CLARABEL) of G_pat(T); tail (V-only patterns above L) is isolated and added to both.
"""
import sys, pickle, math
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model


def load(fn):
    with open(fn, "rb") as fh:
        d = pickle.load(fh)
    idx, lev = {}, []
    for l in range(d["Lmax"] + 1):
        for i in range(len(d["Q"][l])):
            idx[(l, i)] = len(lev); lev.append(l)
    n = len(lev)
    A = np.zeros((n, n), bool)
    for (l1, l2), arr in d["confl"].items():
        for a, b in arr:
            u, v = idx[(l1, int(a))], idx[(l2, int(b))]
            A[u, v] = A[v, u] = True
    return np.array(lev), A, d["Lmax"]


def theta_w(A, w):
    """X = sum over diagonal + non-edges of free variables (sparse affine map)."""
    import scipy.sparse as sp
    n = len(w)
    pairs = [(i, i) for i in range(n)] + [tuple(p) for p in np.argwhere(np.triu(~A, 1))]
    rows, cols, vals = [], [], []
    for k, (i, j) in enumerate(pairs):
        rows.append(i * n + j); cols.append(k); vals.append(1.0)
        if i != j:
            rows.append(j * n + i); cols.append(k); vals.append(1.0)
    M = sp.csr_matrix((vals, (rows, cols)), shape=(n * n, len(pairs)))
    x = cp.Variable(len(pairs))
    X = cp.reshape(M @ x, (n, n), order="C")
    r = np.sqrt(w)
    obj = np.array([r[i] * r[j] * (1 if i == j else 2) for i, j in pairs])
    tr = np.array([1.0 if i == j else 0.0 for i, j in pairs])
    p = cp.Problem(cp.Maximize(obj @ x), [tr @ x == 1, X >> 0])
    p.solve(solver=cp.CLARABEL)
    return p.value


def alpha_w(A, w):
    m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in w]
    for u, v in np.argwhere(np.triu(A, 1)):
        m.AddBoolOr([x[u].Not(), x[v].Not()])
    m.Maximize(sum(int(round(1e8 * wi)) * xi for wi, xi in zip(w, x)))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 120; s.parameters.num_workers = 8
    s.Solve(m)
    return sum(wi for wi, xi in zip(w, x) if s.Value(xi))


if __name__ == "__main__":
    lev, A, L = load(sys.argv[1])
    for T in [float(t) for t in sys.argv[2].split(",")]:
        w = np.array([T ** l / math.factorial(l) for l in lev])
        tail = math.exp(T) - sum(T ** l / math.factorial(l) for l in range(L + 1))
        a = alpha_w(A, w) + tail
        th = theta_w(A, w) + tail
        print(f"T={T} n={len(w)} alpha_w={a:.6f} theta_w={th:.6f}  c_alpha={math.log(a)/T:.6f} c_theta={math.log(th)/T:.6f}  (theta_Pk corner 4-2sqrt2={4-2*math.sqrt(2):.6f})", flush=True)
