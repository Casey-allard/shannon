#!/usr/bin/env python3
"""Common utilities for Phase-1 theta-weighted block-system screening."""
import itertools
import math
import numpy as np

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA5 = math.sqrt(5.0)

# exact-ish f values for the optimal primal X* of C7
F2 = (math.cos(math.pi / 7) + math.cos(2 * math.pi / 7)) / (7 * (1 + math.cos(math.pi / 7)))
F3 = (math.cos(math.pi / 7) + math.cos(4 * math.pi / 7)) / (7 * (1 + math.cos(math.pi / 7)))


def theta_weighted(edges, w, solver="CLARABEL"):
    """Weighted Lovasz theta of a simple graph.

    theta_w(H) = max <sqrt(w)sqrt(w)^T, X>  s.t. X >> 0, Tr X = 1,
                 X_ij = 0 for every edge {i,j}.
    This bounds alpha_w(H^boxtimes N)^{1/N} for the product weights.
    edges: list of unordered pairs (i,j) (loops ignored).
    w: nonnegative real weights (length s).
    """
    import cvxpy as cp
    s = len(w)
    w = np.asarray(w, dtype=float)
    X = cp.Variable((s, s), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i, j in edges:
        if i != j:
            cons.append(X[i, j] == 0)
    sw = np.sqrt(w)
    Wmat = np.outer(sw, sw)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
    try:
        prob.solve(solver=getattr(cp, solver), tol_gap_abs=1e-10, tol_gap_rel=1e-10,
                    tol_feas=1e-10)
    except Exception:
        prob.solve(solver=getattr(cp, solver))
    if prob.value is None:
        return None, str(prob.status)
    return float(prob.value), str(prob.status)


def alpha_weighted(s, edges, w, time_limit=30.0):
    """Exact max-weight independent set via HiGHS MILP (or None)."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    w = np.asarray(w, dtype=float)
    if not edges:
        return float(w.sum()), list(range(s)), "trivial"
    A = lil_matrix((len(edges), s))
    for k, (i, j) in enumerate(edges):
        A[k, i] = 1
        A[k, j] = 1
    res = milp(c=-w, integrality=np.ones(s), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), -np.inf * np.ones(len(edges)),
                                            np.ones(len(edges))),
               options={"disp": False, "time_limit": time_limit, "mip_rel_gap": 0.0})
    if res.x is None:
        return None, None, res.message
    chosen = [i for i in range(s) if res.x[i] > 0.5]
    return float(w[chosen].sum()), chosen, res.message


def conflict_matrix(words, n):
    """Adjacency (simple, distinct pairs) of the conflict graph on a list of words.

    words: iterable of tuples in Z7^n.  Conflict (related) iff every coordinate
    difference is in {0,1,6} mod 7.  Returns list of edges (i<j).
    """
    words = [tuple(int(x) % 7 for x in x) for x in words]
    edges = []
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            if all(((words[i][k] - words[j][k]) % 7) in (0, 1, 6) for k in range(n)):
                edges.append((i, j))
    return edges


def is_independent(words, n):
    ws = set(tuple(int(x) % 7 for x in x) for x in words)
    if len(ws) != len(words):
        return False
    B = list(itertools.product((-1 % 7, 0, 1), repeat=n))
    for v in ws:
        for s in B:
            if all(x == 0 for x in s):
                continue
            w = tuple((v[k] + s[k]) % 7 for k in range(n))
            if w in ws:
                return False
    return True


def strong_power_adj(edges, s, N):
    """Adjacency of looped strong product H^boxtimes N on s^N words.

    Convention: words w,w' are adjacent (for the separation graph) iff for
    every coordinate either equal or {w_j,w'_j} in edges, and w != w'.
    Returns edge list on index space 0..s^N-1 with base-s digits.
    """
    eset = set((min(i, j), max(i, j)) for i, j in edges if i != j)
    verts = list(itertools.product(range(s), repeat=N))
    idx = {v: i for i, v in enumerate(verts)}
    out = []
    for a in range(len(verts)):
        va = verts[a]
        for b in range(a + 1, len(verts)):
            vb = verts[b]
            ok = True
            for k in range(N):
                if va[k] == vb[k]:
                    continue
                if (min(va[k], vb[k]), max(va[k], vb[k])) not in eset:
                    ok = False
                    break
            if ok:
                out.append((a, b))
    return out, verts


def block_system_from_versions(versions, n):
    """Given disjoint independent sets in Z7^n, return H_A edges and weights.

    versions: list of lists of words.  Also verifies disjointness/independence.
    Returns dict with edges, weights, adjacency includes loops info.
    """
    allw = []
    weights = []
    ok = True
    for A in versions:
        if not is_independent(A, n):
            ok = False
        weights.append(len(A))
        allw.append([tuple(int(x) % 7 for x in w) for w in A])
    # disjointness
    seen = set()
    for A in allw:
        for x in A:
            if x in seen:
                ok = False
            seen.add(x)
    s = len(versions)
    edges = []
    for a in range(s):
        for b in range(a + 1, s):
            conflict = False
            for x in allw[a]:
                for y in allw[b]:
                    if all(((x[k] - y[k]) % 7) in (0, 1, 6) for k in range(n)):
                        conflict = True
                        break
                if conflict:
                    break
            if conflict:
                edges.append((a, b))
    return {"edges": edges, "weights": weights, "valid": ok,
            "total_words": sum(weights)}
