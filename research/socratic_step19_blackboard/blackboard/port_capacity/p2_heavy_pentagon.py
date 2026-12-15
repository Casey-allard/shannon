"""Heavy-edge pentagon gadget P(K) := C_5 with weights (K,1,1,1,K) on cycle order 0-1-2-3-4-0
(heavy 0 ~ heavy 4). Compares: alpha_w(C5^m, w^m) (letter-level weighted), alpha of the
independent-copy blow-up C5[Kbar_w]^m (what C_7 letters actually realise), and theta_w (CLARABEL).
"""
import itertools, math, sys, time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

C5E = {(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)}
def adj5(a, b): return (min(a, b), max(a, b)) in C5E

def theta_w(w):
    n = len(w); s = np.sqrt(np.array(w, float))
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i in range(n) for j in range(i + 1, n) if adj5(i, j)]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), X))), cons)
    pr.solve(solver="CLARABEL")
    return pr.value

def solve_mwis(nv, weights, cliques, tl=120):
    m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in range(nv)]
    for c in cliques: m.AddAtMostOne([x[i] for i in c])
    m.Maximize(sum(int(weights[i]) * x[i] for i in range(nv)))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 8
    st = s.Solve(m)
    sel = [i for i in range(nv) if s.Value(x[i])]
    return int(round(s.ObjectiveValue())), int(round(s.BestObjectiveBound())), s.StatusName(st), sel

def weighted_power(w, mpow, tl=120):
    verts = list(itertools.product(range(5), repeat=mpow))
    idx = {v: i for i, v in enumerate(verts)}
    wt = [math.prod(w[a] for a in v) for v in verts]
    edges = sorted(C5E)
    cl = []
    for combo in itertools.product(edges, repeat=mpow):
        cl.append([idx[v] for v in itertools.product(*combo)])
    val, ub, st, sel = solve_mwis(len(verts), wt, cl, tl)
    # independent verification (zero shared logic): pairwise strong-product separation
    S = [verts[i] for i in sel]
    for a, b in itertools.combinations(S, 2):
        assert any(x != y and not adj5(x, y) for x, y in zip(a, b)), "conflict"
    assert sum(wt[i] for i in sel) == val
    return val, ub, st

def blowup_power(w, mpow, tl=120):
    base = [(l, c) for l in range(5) for c in range(w[l])]
    def badj(u, v): return u != v and adj5(u[0], v[0]) and u[0] != v[0]
    bedges = [(i, j) for i in range(len(base)) for j in range(i + 1, len(base)) if badj(base[i], base[j])]
    verts = list(itertools.product(range(len(base)), repeat=mpow))
    idx = {v: i for i, v in enumerate(verts)}
    cl = [[idx[v] for v in itertools.product(*combo)] for combo in itertools.product(bedges, repeat=mpow)]
    val, ub, st, sel = solve_mwis(len(verts), [1] * len(verts), cl, tl)
    S = [verts[i] for i in sel]
    for a, b in itertools.combinations(S, 2):
        assert any(x != y and not badj(base[x], base[y]) for x, y in zip(a, b)), "conflict"
    return val, ub, st

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "blowup":
        for K in [2, 3]:
            w = [K, 1, 1, 1, K]
            for mp in [2, 3]:
                v, ub, st = blowup_power(w, mp, 150)
                vw, _, stw = weighted_power(w, mp, 60)
                print(f"blow-up K={K} m={mp}: alpha={v} [{st}, ub {ub}] vs weighted {vw} [{stw}]; roots {v**(1/mp):.5f} vs {vw**(1/mp):.5f}; theta_w {theta_w(w):.5f}", flush=True)
    else:
        for K in [int(a) for a in sys.argv[2:]]:
            w = [K, 1, 1, 1, K]; th = theta_w(w)
            for mp in [2, 3, 4]:
                v, ub, st = weighted_power(w, mp, 240)
                print(f"K={K} m={mp}: aw={v} [{st} ub {ub}] root={v**(1/mp):.5f} theta_w={th:.5f} frac_of_excess={(v**(1/mp)-K-1)/(th-K-1):.3f}", flush=True)
