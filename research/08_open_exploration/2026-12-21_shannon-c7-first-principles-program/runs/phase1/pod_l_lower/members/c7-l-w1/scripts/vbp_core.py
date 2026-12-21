"""Core utilities for versioned-block-product (VBP) experiments at width m=2.
Standard library + numpy/scipy/cvxpy (CLARABEL).  No pycache (run with -B).
"""
import itertools, math, random
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

P = 7

def verts(m):
    return list(itertools.product(range(P), repeat=m))

def rel(u, v):
    """u ~ v: every coordinate difference in {0,+-1} mod 7 (includes equality)."""
    return all((u[k]-v[k]) % P in (0, 1, P-1) for k in range(len(u)))

def conflict_matrix(m):
    V = verts(m); n = len(V)
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            A[i, j] = rel(V[i], V[j])
    return V, A

# ---------- MITM / MILP maximum weight independent set ----------
def mwis_milp(n, weights, edges, time_limit=120.0, verbose=False):
    """Exact MWIS by HiGHS MILP.  weights positive integers. edges list (i,j)."""
    c = -np.asarray(weights, dtype=float)
    integrality = np.ones(n)
    bounds = Bounds(0, 1)
    if edges:
        A = lil_matrix((len(edges), n))
        for t, (i, j) in enumerate(edges):
            A[t, i] = 1; A[t, j] = 1
        cons = LinearConstraint(A.tocsr(), -np.inf, 1)
    else:
        cons = []
    opts = {'mip_rel_gap': 0.0, 'time_limit': time_limit, 'presolve': True}
    res = milp(c=c, integrality=integrality, bounds=bounds, constraints=cons, options=opts)
    if res.status not in (0,):
        return None, res
    return -res.fun, res

# ---------- weighted Lovasz theta (normalized, multiplicative) ----------
def theta_w(weights, edges, solver='CLARABEL', verbose=False, tol=1e-9):
    """theta_w(G) = max { sum_ij sqrt(w_i w_j) X_ij :
        X >= 0 (PSD), Tr X = 1, X_ij = 0 for distinct conflict edges }.
    Returns (value, status, X).
    """
    import cvxpy as cp
    s = len(weights)
    w = np.asarray(weights, dtype=float)
    sw = np.sqrt(w)
    B = np.outer(sw, sw)
    X = cp.Variable((s, s), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for (i, j) in edges:
        if i == j:
            continue
        cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(B, X))), cons)
    try:
        if solver == 'CLARABEL':
            prob.solve(solver=solver, verbose=verbose, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=500)
        else:
            prob.solve(solver=solver, verbose=verbose)
    except Exception as e:
        return None, str(e), None
    if X.value is None:
        return None, prob.status, None
    return float(prob.value), prob.status, X.value

def edge_list_from_conflict(C):
    s = C.shape[0]
    return [(i, j) for i in range(s) for j in range(i+1, s) if C[i, j]]

# ---------- strong-product MWIS (weighted) from a looped graph ----------
def strong_power_graph(C):
    """C: symmetric sxs boolean conflict matrix INCLUDING loops (C[i,i]=True).
    Returns (weights_function, vertices words, adjacency list of strong power) for y
    """
    pass

def strong_power_edges(C):
    """Vertices are all words in range(s)^N for N inferred from argument."""
    pass

def sp_vertices_edges(C, N):
    s = C.shape[0]
    words = list(itertools.product(range(s), repeat=N))
    idx = {w: i for i, w in enumerate(words)}
    n = len(words)
    edges = []
    # two distinct words adjacent in strong product iff for all j, C[w_j,w'_j]
    for i, w in enumerate(words):
        for j in range(i+1, n):
            u = words[j]
            if all(C[w[k], u[k]] for k in range(N)):
                edges.append((i, j))
    return words, edges

def strong_weights_edges(w, C, N):
    """Build H_A^{box N}: words in range(s)^N; weights products; conflict edges.
    C is sxs bool looped conflict matrix (C[i,i] true for nonempty versions).
    """
    s = len(w)
    words = np.array(list(itertools.product(range(s), repeat=N)), dtype=int)
    n = len(words)
    A = np.ones((n, n), dtype=bool)
    for k in range(N):
        A &= C[np.ix_(words[:, k], words[:, k])]
    np.fill_diagonal(A, False)
    iu = np.triu_indices(n, 1)
    mask = A[iu]
    edges = list(zip(iu[0][mask].tolist(), iu[1][mask].tolist()))
    wn = np.asarray(w, dtype=object)
    W = [int(np.prod(wn[words[i]])) for i in range(n)]
    return words, W, edges

def strong_mwis(w, C, N, time_limit=300.0):
    words, W, edges = strong_weights_edges(w, C, N)
    val, res = mwis_milp(len(words), W, edges, time_limit=time_limit)
    return val, res, len(words), len(edges)
