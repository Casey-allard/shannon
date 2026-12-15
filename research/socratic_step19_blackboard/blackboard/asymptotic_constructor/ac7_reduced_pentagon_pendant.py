#!/usr/bin/env python3
"""AC7: the coarsened port channel R = weighted pentagon + heavy pendant.

Merging the independent port-letter pairs Qa={PH(5), S+PH(3)} and Qb={S+PV(5), PV(3)}
of H' (and declaring Qa,Qb fully adjacent) gives a 6-vertex weighted graph R with
MORE conflicts than H', so  Theta_w(R) <= Theta_w(H') <= Theta(G_678):
    pentagon  v0=hub(327) - v1=XH(26) - v2=Qa(8) - v3=Qb(8) - v4=XV(19) - v0,
    pendant   u=N'(290) adjacent to v0 only.
alpha_w(R)=335 is attained by {v0,v2},{v0,v3},{u,v1,v4}.

Computes weighted theta of R and of H' (CLARABEL; SCS cross-check),
and alpha_w(R^m) for m=1..M by CP-SAT with product-of-cliques constraints.
"""
import itertools
import math
import sys
import time

import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

X0 = 3.2588407547461085
TARGET = X0 ** 5 - 32


def theta_w(n, edges, w, solver):
    X = cp.Variable((n, n), symmetric=True)
    sw = np.sqrt(np.array(w, dtype=float))
    cons = [X >> 0, cp.trace(X) == 1] + [X[a, b] == 0 for a, b in edges]
    p = cp.Problem(cp.Maximize(sw @ X @ sw), cons)
    p.solve(solver=solver)
    return p.value


def cliques_closed(n, edges):
    adj = [[a == b for b in range(n)] for a in range(n)]
    for a, b in edges:
        adj[a][b] = adj[b][a] = True
    res = []

    def bk(R, P, X):
        if not P and not X:
            res.append(tuple(sorted(R)))
            return
        for v in list(P):
            bk(R | {v}, {u for u in P if adj[v][u] and u != v}, {u for u in X if adj[v][u] and u != v})
            P = P - {v}
            X = X | {v}
    bk(set(), set(range(n)), set())
    return res, adj


def alpha_w_power(n, edges, w, m, tl):
    cl, adj = cliques_closed(n, edges)
    words = list(itertools.product(range(n), repeat=m))
    mdl = cp_model.CpModel()
    x = {u: mdl.NewBoolVar("") for u in words}
    for combo in itertools.product(cl, repeat=m):
        mem = list(itertools.product(*combo))
        if len(mem) > 1:
            mdl.AddAtMostOne([x[u] for u in mem])
    mdl.Maximize(sum(math.prod(w[a] for a in u) * x[u] for u in words))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tl
    s.parameters.num_workers = 16
    st = s.Solve(mdl)
    sol = [u for u in words if s.Value(x[u])]
    # independent check of the solution
    for a, b in itertools.combinations(sol, 2):
        assert not all(adj[p][q] for p, q in zip(a, b)), "conflict"
    return int(round(s.ObjectiveValue())), int(round(s.BestObjectiveBound())), s.StatusName(st), sol


def main():
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    # R: 0=v0 hub 327, 1=v1 XH 26, 2=v2 Qa 8, 3=v3 Qb 8, 4=v4 XV 19, 5=u N' 290
    wR = [327, 26, 8, 8, 19, 290]
    eR = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5)]
    # H': 0=hub 327, 1=N' 290, 2=XH 26, 3=XV 19, 4=PH 5, 5=S+PV 5, 6=S+PH 3, 7=PV 3
    wH = [327, 290, 26, 19, 5, 5, 3, 3]
    eH = [(0, 1), (0, 2), (0, 3), (2, 4), (2, 6), (3, 5), (3, 7), (4, 5), (4, 7), (6, 7)]
    for name, n, e, w in [("R", 6, eR, wR), ("H'", 8, eH, wH)]:
        t1 = theta_w(n, e, w, cp.CLARABEL)
        t2 = theta_w(n, e, w, cp.SCS)
        print(f"theta_w({name}) = {t1:.7f} (CLARABEL) / {t2:.7f} (SCS); target {TARGET:.7f}; "
              f"32+theta rate {(32 + t1) ** 0.2:.9f}")
    for m in range(1, M + 1):
        t0 = time.time()
        v, ub, st, sol = alpha_w_power(6, eR, wR, m, 600.0)
        print(f"R m={m}: alpha_w={v} ub={ub} {st} |words|={len(sol)} -> {v ** (1 / m):.6f} "
              f"(types: Theta(C7)^5 >= {32 + v ** (1 / m):.6f}, rate {(32 + v ** (1 / m)) ** 0.2:.9f}) "
              f"ub^(1/m)={ub ** (1 / m):.6f} [{time.time() - t0:.1f}s]")
        sys.stdout.flush()


if __name__ == "__main__":
    sys.exit(main())
