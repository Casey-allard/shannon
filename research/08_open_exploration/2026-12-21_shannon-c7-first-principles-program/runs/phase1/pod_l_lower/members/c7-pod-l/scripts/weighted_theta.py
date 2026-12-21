"""Lovasz theta and weighted-theta upper bound for product-weight Shannon capacity.

Standard theta SDP (Lovasz):
  theta(G) = max <J,X>  s.t. X >= 0 (PSD), Tr X = 1, X_ab = 0 for ab in E(G).

Weighted version: for a graph G on s vertices with nonnegative integer (or real)
vertex weights w_a, let G^{[w]} be the graph obtained by replacing vertex a by an
independent set of w_a copies and joining all copies of a to all copies of b
whenever ab is an edge of G.  Then for every N
  alpha( (G^{[w]})^{box N} ) >= max_{W indep in G^box N} sum_{w in W} prod_j w_{w_j},
so R(G,w)=sup_N (...) ^{1/N} <= theta(G^{[w]}).
For integer weights this is a valid (possibly loose) weighted-theta upper bound.
For real/rational weights one may use fractional multiplicities only if theta is
homogeneous; here we implement integer weights exactly, and expose a direct SDP
for the vertex-weighted theta body with anchor formulation if needed.

Eigenvalue/dual certificate: theta(G) also equals min t s.t. exists Y PSD with
Y_aa = t, Y_ab = 0 for non-edges?  We use the primal above and verify optimality
via dual values / residual.
"""
import numpy as np
import cvxpy as cp


def theta_sdp(n, edges, solver="CLARABEL"):
    """Unweighted Lovasz theta of graph on n vertices with edge list."""
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for (a, b) in edges:
        if a == b:
            raise ValueError("loop in edge list")
        cons.append(X[a, b] == 0)
    import warnings
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            prob.solve(solver=solver, tol_gap_abs=1e-9, tol_gap_rel=1e-9,
                       tol_feas=1e-9, max_iter=1000)
        except Exception:
            prob.solve(solver=solver)
    return {"value": (float(prob.value) if prob.value is not None else float("nan")),
            "status": prob.status,
            "X": None if X.value is None else np.asarray(X.value, dtype=float)}


def blowup_graph(s, edges, w):
    """Independent blow-up: vertex a -> w[a] independent copies; cross edges copied."""
    w = [int(v) for v in w]
    offs = [0]
    for v in w:
        offs.append(offs[-1] + v)
    n = offs[-1]
    adj = set()
    for (a, b) in edges:
        for i in range(offs[a], offs[a + 1]):
            for j in range(offs[b], offs[b + 1]):
                adj.add((min(i, j), max(i, j)))
    return n, sorted(adj), offs


def weighted_theta(s, edges, w, solver="CLARABEL"):
    """Upper bound theta(G^{[w]}) for integer weights; returns dict."""
    w = [int(v) for v in w]
    n, bedges, offs = blowup_graph(s, edges, w)
    res = theta_sdp(n, bedges, solver=solver)
    res["blowup_n"] = n
    res["blowup_edges"] = len(bedges)
    res["offsets"] = offs
    res["weights"] = w
    return res


def edges_from_sep(sep):
    s = len(sep)
    return [(a, b) for a in range(s) for b in range(a + 1, s) if not sep[a][b]]


if __name__ == "__main__":
    e5 = sorted({(min(i, (i + 1) % 5), max(i, (i + 1) % 5)) for i in range(5)})
    r = theta_sdp(5, e5); print("C5", r["value"], 5 ** 0.5, r["status"])
    e7 = sorted({(min(i, (i + 1) % 7), max(i, (i + 1) % 7)) for i in range(7)})
    r = theta_sdp(7, e7); print("C7", r["value"], 3.3176672073940954, r["status"])
    r = theta_sdp(3, []); print("edgeless3", r["value"], r["status"])
    r = theta_sdp(2, [(0, 1)]); print("K2", r["value"], r["status"])
    r = weighted_theta(5, e5, [2] * 5); print("C5 w=2 blowup theta", r["value"], "expected 2*sqrt5=", 2 * 5 ** 0.5, r["status"])
    r = weighted_theta(2, [(0, 1)], [5, 4]); print("K2 w=5,4", r["value"], "expected 5", r["status"])


def weighted_theta_basis(s, edges, w, solver="CLARABEL"):
    """Weighted Lovasz theta (vertex-weighted primal formulation):
       max sum_{a,b} sqrt(w_a w_b) X_ab
       s.t. X >= 0 (PSD), Tr X = 1, X_ab = 0 for ab in E(G).
    Works for real nonnegative weights.  This equals theta(G^{[w]}) for integer w.
    """
    import math
    w = np.asarray(w, dtype=float)
    sw = np.sqrt(w)
    X = cp.Variable((s, s), symmetric=True)
    obj = cp.sum(cp.multiply(np.outer(sw, sw), X))
    cons = [X >> 0, cp.trace(X) == 1]
    edges = sorted({(min(a, b), max(a, b)) for a, b in edges if a != b})
    for (a, b) in edges:
        cons.append(X[a, b] == 0)
    import warnings
    prob = cp.Problem(cp.Maximize(obj), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            prob.solve(solver=solver, tol_gap_abs=1e-9, tol_gap_rel=1e-9,
                       tol_feas=1e-9, max_iter=1000)
        except Exception:
            prob.solve(solver=solver)
    return {"value": (float(prob.value) if prob.value is not None else float("nan")),
            "status": prob.status,
            "X": None if X.value is None else np.asarray(X.value, dtype=float)}
