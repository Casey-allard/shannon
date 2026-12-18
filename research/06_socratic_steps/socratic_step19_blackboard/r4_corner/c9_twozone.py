"""2-zone pattern codes = independent sets of G'^{x2} (strong square of the weighted pattern
graph).  Gain over concatenation iff alpha_w(G'^2) > alpha_w(G')^2.
G' = all self-feasible patterns of levels <= Lsub  +  a fixed list of higher patterns.
Strong-product independence encoded by product cliques of a greedy edge clique cover of G'.
"""
import sys, pickle, math, itertools
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, ".")
from c7_patgraph_theta import load


def clique_cover(A):
    n = len(A)
    unc = np.triu(A, 1).copy()
    cl = []
    for v in range(n):
        cl.append([v]) if not A[v].any() else None
    while unc.any():
        i, j = np.argwhere(unc)[0]
        C = [i, j]
        cand = [k for k in range(n) if A[i, k] and A[j, k] and k not in C]
        # greedy: prefer vertices covering uncovered edges
        while cand:
            best = max(cand, key=lambda k: sum(unc[min(k, c), max(k, c)] for c in C))
            C.append(best)
            cand = [k for k in cand if k != best and A[best, k]]
        for a, b in itertools.combinations(C, 2):
            unc[min(a, b), max(a, b)] = False
        cl.append(C)
    covered = set(v for C in cl for v in C)
    for v in range(n):
        if v not in covered:
            cl.append([v])
    return cl


def run(fn, T, Lsub, extra_levels, tl):
    lev, A, L = load(fn)
    keep = [i for i in range(len(lev)) if lev[i] <= Lsub] + [i for i in extra_levels]
    lev = lev[keep]; A = A[np.ix_(keep, keep)]
    w = np.array([T ** l / math.factorial(l) for l in lev])
    n = len(w)
    # 1-zone alpha
    m1 = cp_model.CpModel(); x1 = [m1.NewBoolVar("") for _ in range(n)]
    for u, v in np.argwhere(np.triu(A, 1)):
        m1.AddBoolOr([x1[u].Not(), x1[v].Not()])
    S = 10 ** 6
    m1.Maximize(sum(int(S * w[i]) * x1[i] for i in range(n)))
    s1 = cp_model.CpSolver(); s1.parameters.num_workers = 8; s1.parameters.max_time_in_seconds = 60
    s1.Solve(m1)
    a1 = sum(w[i] for i in range(n) if s1.Value(x1[i]))
    one = [i for i in range(n) if s1.Value(x1[i])]
    cl = clique_cover(A)
    # every vertex must lie in a clique (closed neighbourhood includes itself)
    m2 = cp_model.CpModel()
    X = {(i, j): m2.NewBoolVar("") for i in range(n) for j in range(n)}
    for C1 in cl:
        for C2 in cl:
            m2.Add(sum(X[(i, j)] for i in C1 for j in C2) <= 1)
    m2.Maximize(sum(int(S * S * w[i] * w[j] / 100) * X[(i, j)] for i in range(n) for j in range(n)))
    for (i, j), v in X.items():
        m2.AddHint(v, 1 if (i in one and j in one) else 0)
    s2 = cp_model.CpSolver(); s2.parameters.num_workers = 8; s2.parameters.max_time_in_seconds = tl
    st = s2.Solve(m2)
    a2 = sum(w[i] * w[j] for (i, j), v in X.items() if s2.Value(v))
    print(f"T={T} n={n} cliques={len(cl)} alpha1={a1:.6f} alpha1^2={a1*a1:.6f} alpha2={a2:.6f} "
          f"({s2.StatusName(st)}, bound {s2.BestObjectiveBound()*100/S/S:.6f})", flush=True)
    return a1, a2


if __name__ == "__main__":
    fn = sys.argv[1]; Lsub = int(sys.argv[2]); tl = float(sys.argv[3])
    for T in [float(t) for t in sys.argv[4].split(",")]:
        run(fn, T, Lsub, [], tl)
