"""typelib.py -- small C5 type-class utilities for Phase 2 / w1.

C5 vertices 0..4, edges i~(i+1 mod 5).  For an exact type counts=(c0..c4),
n=sum counts, T_P^n is the set of words with counts c; H_n(P)=C5^{boxtimes n}[T_P^n].
Provides: type words/graphs, exact alpha MILP, Lovasz theta full SDP,
S_n orbital-reduced theta SDP and Schrijver theta', Marton lambda SDP,
fractional clique cover N/omega (vertex-transitive type graphs), and small helpers.
"""
from __future__ import annotations

import itertools
import math
import warnings

import cvxpy as cp
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

PENT = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]


def entropy(P):
    P = np.asarray(P, float)
    return -float(np.sum(P[P > 0] * np.log(P[P > 0])))


def words_type(counts):
    n = sum(counts)
    arr = []
    for i, c in enumerate(counts):
        arr += [i] * c
    # unique multiset permutations
    out = []

    def rec(prefix, remaining):
        if len(prefix) == n:
            out.append(tuple(prefix))
            return
        for sym in range(5):
            if remaining[sym] > 0:
                remaining[sym] -= 1
                prefix.append(sym)
                rec(prefix, remaining)
                prefix.pop()
                remaining[sym] += 1

    rec([], list(counts))
    return out


def adj_word(a, b):
    if a == b:
        return False
    for x, y in zip(a, b):
        d = (x - y) % 5
        if d not in (0, 1, 4):
            return False
    return True


def type_graph(counts):
    V = words_type(counts)
    N = len(V)
    E = []
    for i in range(N):
        vi = V[i]
        for j in range(i + 1, N):
            if adj_word(vi, V[j]):
                E.append((i, j))
    return V, E


def alpha_milp(counts, time_limit=None, mip_rel_gap=0.0):
    V, E = type_graph(counts)
    N = len(V)
    if N == 0:
        return {"N": 0, "edges": 0, "alpha": 0, "status": None}
    A = lil_matrix((len(E), N))
    for r, (i, j) in enumerate(E):
        A[r, i] = 1
        A[r, j] = 1
    cons = LinearConstraint(A.tocsr(), -np.inf, np.ones(len(E))) if E else None
    opts = {"mip_rel_gap": mip_rel_gap}
    if time_limit is not None:
        opts["time_limit"] = float(time_limit)
    res = milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 1),
               constraints=cons, options=opts)
    a = None if res.fun is None else int(round(-res.fun))
    dual = getattr(res, "mip_dual_bound", None)
    return {"N": N, "edges": len(E), "alpha": a, "status": int(res.status),
            "message": res.message,
            "dual_bound": None if dual is None else float(-dual),
            "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap)}


def theta_full(counts, nonneg=False, solver="CLARABEL"):
    V, E = type_graph(counts)
    N = len(V)
    X = cp.Variable((N, N), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i, j in E]
    if nonneg:
        cons.append(X >= 0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        kw = dict(tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10) if solver == "CLARABEL" else {}
        prob.solve(solver=solver, **kw)
    return float(prob.value) if prob.value is not None else None, prob.status, N, len(E)


def marton_lambda(counts, solver="CLARABEL"):
    P = np.asarray(counts, dtype=float)
    P = P / P.sum()
    Y = cp.Variable((6, 6), symmetric=True)
    x = cp.Variable(5)
    cons = [Y >> 0, Y[0, 0] == 1]
    for i in range(5):
        cons += [Y[i + 1, i + 1] == x[i], Y[0, i + 1] == x[i]]
    for i, j in PENT:
        cons += [Y[i + 1, j + 1] == 0, Y[j + 1, i + 1] == 0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob = cp.Problem(cp.Maximize(cp.sum([P[i] * cp.log(x[i]) for i in range(5)])), cons)
        if solver == "CLARABEL":
            prob.solve(solver=solver, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        else:
            prob.solve(solver=solver)
    val = None if prob.value is None else entropy(P) + float(prob.value)
    return val, prob.status


# ---------------------------------------------------------------------------
# S_n orbital reduction of the theta SDP (and Schrijver theta' by x>=0)
# ---------------------------------------------------------------------------
def orbital_data(ws, q=5):
    N = len(ws)
    maps = {}
    orb = np.empty((N, N), dtype=np.int32)
    for i, x in enumerate(ws):
        for j, y in enumerate(ws):
            M = np.zeros((q, q), dtype=np.int8)
            for a, b in zip(x, y):
                M[a, b] += 1
            t = tuple(int(v) for v in M.ravel())
            if t not in maps:
                maps[t] = len(maps)
            orb[i, j] = maps[t]
    rev = {}
    for t, k in maps.items():
        M = np.array(t, dtype=np.int8).reshape(q, q)
        rev[k] = maps[tuple(int(v) for v in M.T.ravel())]
    seen = set()
    basis = []
    for k in range(len(maps)):
        if k in seen:
            continue
        l = rev[k]
        seen.add(k)
        seen.add(l)
        basis.append((k, l))
    masks, sizes, edges = [], [], []
    for k, l in basis:
        mask = (orb == k) | (orb == l)
        masks.append(mask.astype(float))
        sizes.append(int(mask.sum()))
        i, j = np.argwhere(orb == k)[0]
        x, y = ws[i], ws[j]
        e = (x != y) and all(min((a - b) % q, (b - a) % q) <= 1 for a, b in zip(x, y))
        edges.append(bool(e))
    return masks, sizes, edges, orb


def theta_orbital(counts, solver="SCS", eps=1e-5, nonneg=False, max_iters=20000):
    ws = words_type(counts)
    N = len(ws)
    masks, sizes, edges, orb = orbital_data(ws)
    x = cp.Variable(len(masks))
    X = 0
    for k in range(len(masks)):
        X = X + x[k] * masks[k]
    diag = [k for k, M in enumerate(masks) if M.diagonal().sum() > 0.5]
    cons = [X >> 0, x[diag[0]] == 1.0 / N]
    cons += [x[k] == 0 for k, e in enumerate(edges) if e]
    if nonneg:
        cons += [x >= 0]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        if solver == "SCS":
            prob.solve(solver="SCS", eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=False)
        else:
            prob.solve(solver=solver)
    return (float(prob.value) if prob.value is not None else None, prob.status,
            len(masks), N)



def theta_orbital_sparse(counts, solver="SCS", eps=1e-4, nonneg=False, max_iters=20000):
    """S_n-orbital theta (or Schrijver theta') using sparse orbital masks.

    Memory is O(N^2) total sparse nonzeros instead of O(#orbitals * N^2).
    """
    from scipy.sparse import csr_matrix
    ws = words_type(counts)
    N = len(ws)
    q = 5
    maps = {}
    orb = np.empty((N, N), dtype=np.int32)
    for i, x in enumerate(ws):
        for j, y in enumerate(ws):
            M = np.zeros((q, q), dtype=np.int8)
            for a, b in zip(x, y):
                M[a, b] += 1
            t = tuple(int(v) for v in M.ravel())
            if t not in maps:
                maps[t] = len(maps)
            orb[i, j] = maps[t]
    rev = {}
    for t, k in maps.items():
        M = np.array(t, dtype=np.int8).reshape(q, q)
        rev[k] = maps[tuple(int(v) for v in M.T.ravel())]
    seen = set()
    basis = []
    for k in range(len(maps)):
        if k in seen:
            continue
        l = rev[k]
        seen.add(k); seen.add(l)
        basis.append((k, l))
    masks = []
    sizes = []
    edges = []
    diag_idx = None
    for idx, (k, l) in enumerate(basis):
        rows, cols = np.where((orb == k) | (orb == l))
        masks.append(csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N)))
        sizes.append(len(rows))
        if np.any(rows == cols):
            diag_idx = idx
        i, j = rows[0], cols[0]
        x, y = ws[i], ws[j]
        e = (x != y) and all(min((a - b) % q, (b - a) % q) <= 1 for a, b in zip(x, y))
        edges.append(bool(e))
    x = cp.Variable(len(masks))
    X = sum(x[k] * masks[k] for k in range(len(masks)))
    cons = [X >> 0, x[diag_idx] == 1.0 / N]
    cons += [x[k] == 0 for k, e in enumerate(edges) if e]
    if nonneg:
        cons += [x >= 0]
    prob = cp.Problem(cp.Maximize(sum(sizes[k] * x[k] for k in range(len(masks)))), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        if solver == "SCS":
            prob.solve(solver="SCS", eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=False)
        else:
            prob.solve(solver=solver)
    return (float(prob.value) if prob.value is not None else None, prob.status,
            len(masks), N)


def max_clique(A):
    """Exact maximum clique for small graphs by Bron-Kerbosch / branch-and-bound."""
    A = np.asarray(A, dtype=int)
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        mask = 0
        for j in range(n):
            if A[i, j]:
                mask |= 1 << j
        adj[i] = mask
    best = 0

    def expand(Rsize, P):
        nonlocal best
        best = max(best, Rsize)
        while P:
            if Rsize + P.bit_count() <= best:
                return
            vbit = P & -P
            v = vbit.bit_length() - 1
            P ^= vbit
            expand(Rsize + 1, P & adj[v])

    expand(0, (1 << n) - 1)
    return best


def frac_clique_cover_vertex_transitive(A):
    """For vertex-transitive H: fractional clique cover = |V| / omega(H)."""
    w = max_clique(A)
    return A.shape[0] / w if w > 0 else None, w
