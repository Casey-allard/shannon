"""Red-team shared helpers (own code, nothing imported from authors' scripts).
Graph on letters 0..k-1 given by edge list; weighted alpha of strong powers by
(1) HiGHS MILP (scipy.optimize.milp) with edge-product clique constraints, and
(2) OR-Tools CP-SAT as an independent second solver. Every returned set is re-checked."""
import itertools, math
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

def adjacency(k, E):
    A = [[False] * k for _ in range(k)]
    for a, b in E:
        A[a][b] = A[b][a] = True
    return A

def conf_words(A, x, y):
    """x,y confusable (equal or adjacent in every coordinate)."""
    return all(p == q or A[p][q] for p, q in zip(x, y))

def check_indep(A, S):
    for x, y in itertools.combinations(S, 2):
        if conf_words(A, x, y):
            return False
    return True

def _cliques(k, E, m):
    # every vertex lies in some edge (assumed); products of edges cover all edges of G^m
    edges = [tuple(e) for e in E]
    return [list(itertools.product(*c)) for c in itertools.product(edges, repeat=m)]

def alpha_w_highs(k, E, w, m, time_limit=600):
    V = list(itertools.product(range(k), repeat=m)); idx = {v: i for i, v in enumerate(V)}
    c = -np.array([float(math.prod(w[a] for a in v)) for v in V])
    rows, cols = [], []
    cl = _cliques(k, E, m)
    for r, C in enumerate(cl):
        for v in set(C):
            rows.append(r); cols.append(idx[v])
    M = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cl), len(V))).tocsr()
    res = milp(c, constraints=LinearConstraint(M, -np.inf, 1), integrality=np.ones(len(V)),
               bounds=Bounds(0, 1), options={"mip_rel_gap": 0.0, "time_limit": time_limit, "disp": False})
    sel = [V[i] for i in range(len(V)) if res.x is not None and res.x[i] > 0.5]
    A = adjacency(k, E)
    assert check_indep(A, sel)
    val = sum(math.prod(w[a] for a in v) for v in sel)
    bound = -res.mip_dual_bound if getattr(res, "mip_dual_bound", None) is not None else None
    return val, bound, res.status, sel

def alpha_w_cpsat(k, E, w, m, time_limit=600, workers=8, hint=None):
    from ortools.sat.python import cp_model
    V = list(itertools.product(range(k), repeat=m)); idx = {v: i for i, v in enumerate(V)}
    md = cp_model.CpModel(); x = [md.NewBoolVar(f"x{i}") for i in range(len(V))]
    for C in _cliques(k, E, m):
        md.AddAtMostOne([x[idx[v]] for v in set(C)])
    md.Maximize(sum(math.prod(w[a] for a in v) * x[i] for i, v in enumerate(V)))
    if hint is not None:
        hs = set(hint)
        for i, v in enumerate(V):
            md.AddHint(x[i], v in hs)
    s = cp_model.CpSolver(); s.parameters.num_workers = workers; s.parameters.max_time_in_seconds = time_limit
    st = s.Solve(md)
    sel = [V[i] for i in range(len(V)) if s.Value(x[i])]
    A = adjacency(k, E); assert check_indep(A, sel)
    val = sum(math.prod(w[a] for a in v) for v in sel)
    return val, int(round(s.BestObjectiveBound())), s.StatusName(st), sel

def theta_w(k, E, w, solver="CLARABEL"):
    import cvxpy as cp
    X = cp.Variable((k, k), symmetric=True); s = np.sqrt(np.array(w, float))
    cons = [X >> 0, cp.trace(X) == 1] + [X[a, b] == 0 for a, b in E]
    pr = cp.Problem(cp.Maximize(s @ X @ s), cons); pr.solve(solver=solver)
    return pr.value

# pentagon B-A-V-H-D-B = 0-1-2-3-4-0 ; pendant N = 5 on B
QE = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
HE = QE + [(0, 5)]
def H_weights(q, n):
    return [q[0] + n, q[1], q[2], q[3], q[4], n]
def Z(m, aQ, n):
    """aQ[j] = alpha_w(Q^j), aQ[0]=1"""
    return sum(math.comb(m, j) * aQ[j] * n ** (m - j) for j in range(m + 1))
