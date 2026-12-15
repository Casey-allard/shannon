"""r3 c10: self-similar induced-union bound for a weighted pentagon P = C5[p].
If P^b contains, as an INDUCED subgraph, an independent set I together with pairwise non-adjacent
induced 5-cycles Y_1..Y_k (all vertices of I non-adjacent to all Y_j) whose cycle order matches P's
(y_0~y_1~...~y_4~y_0, non-consecutive non-adjacent) with weights w(y_i) >= lam_j * p_i, then
x = Theta_w(P) satisfies  x^b >= w(I) + (sum_j lam_j) x   (Shannon: Theta of a disjoint union of an
independent set and copies >= sum; monotonicity in weights).  We search b=2,3 exhaustively for the
best single copy + exact MWIS of the remaining compatible vertices, and greedily for several copies.
usage: c10_induced_union.py b [weights]
"""
import sys, itertools, math
from ortools.sat.python import cp_model

b = int(sys.argv[1])
p = [int(t) for t in sys.argv[2].split(",")] if len(sys.argv) > 2 else [359, 19, 8, 8, 348]
V = list(itertools.product(range(5), repeat=b))
wt = {x: math.prod(p[a] for a in x) for x in V}
def adj(x, y):
    return x != y and all((a - c) % 5 in (0, 1, 4) for a, c in zip(x, y))
N = {x: set(y for y in V if adj(x, y)) for x in V}

def mwis(cands):
    # exact max weight independent set on candidate vertices (small) via networkx clique on complement
    cl = list(cands); S = set(cl)
    M = cp_model.CpModel(); v = {x: M.NewBoolVar("") for x in cl}
    for x in cl:
        for y in N[x]:
            if y in S and y > x: M.AddBoolOr([v[x].Not(), v[y].Not()])
    M.Maximize(sum(wt[x] * v[x] for x in cl))
    so = cp_model.CpSolver(); so.parameters.num_workers = 8; so.parameters.max_time_in_seconds = 60
    so.Solve(M)
    return int(so.ObjectiveValue()), [x for x in cl if so.Value(v[x])]

def root(A, lam):
    lo, hi = 1.0, 1e4
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid ** b - lam * mid - A > 0: hi = mid
        else: lo = mid
    return lo

# enumerate induced 5-cycles matching P's orientation (y_i plays letter i)
best = (0, None)
cycles = []
for y0 in V:
    for y1 in N[y0]:
        for y2 in N[y1]:
            if y2 in N[y0] or y2 == y0: continue
            for y3 in N[y2]:
                if y3 in N[y1] or y3 in N[y0] or y3 in (y0, y1): continue
                for y4 in N[y3] & N[y0]:
                    if y4 in N[y1] or y4 in N[y2] or y4 in (y1, y2): continue
                    ys = (y0, y1, y2, y3, y4)
                    lam = min(wt[ys[i]] / p[i] for i in range(5))
                    cycles.append((lam, ys))
cycles.sort(reverse=True)
print("b", b, "induced oriented 5-cycles", len(cycles), "top lam", [round(c[0], 2) for c in cycles[:5]])
alpha, _ = mwis(V)
print("alpha_w(P^b)", alpha, "rate", alpha ** (1 / b))
lim = int(sys.argv[3]) if len(sys.argv) > 3 else 400
for lam, ys in cycles[:lim]:
    blocked = set(ys).union(*[N[y] for y in ys])
    rest = [x for x in V if x not in blocked]
    A, _ = mwis(rest) if rest else (0, [])
    x = root(A, lam)
    if x > best[0]:
        best = (x, (lam, ys, A))
print("best single copy: x >=", best[0], "lam", best[1][0], "A", best[1][2], "cycle", best[1][1])
