"""r3 m4: C5-catalytic test for weighted pentagons: alpha of C5^m with per-coordinate weight vectors.
Usage: m4_catalytic.py "w;w;1,1,1,1,1;1,1,1,1,1" timelimit
"""
import sys, itertools, numpy as np
from ortools.sat.python import cp_model
def adj1(a, b): return (a - b) % 5 in (1, 4)
W = [[int(t) for t in blk.split(",")] for blk in sys.argv[1].split(";")]; m = len(W); tl = float(sys.argv[2])
V = list(itertools.product(range(5), repeat=m)); idx = {v: i for i, v in enumerate(V)}
wt = [int(np.prod([W[k][c] for k, c in enumerate(v)])) for v in V]
mdl = cp_model.CpModel(); x = [mdl.NewBoolVar(f"x{i}") for i in range(len(V))]
for base in V:
    mdl.Add(sum(x[idx[tuple((b + e[k]) % 5 for k, b in enumerate(base))]] for e in itertools.product((0, 1), repeat=m)) <= 1)
mdl.Maximize(sum(wt[i] * x[i] for i in range(len(V))))
s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 8
st = s.Solve(mdl); S = [V[i] for i in range(len(V)) if s.Value(x[i])]
for a, b in itertools.combinations(S, 2):
    assert any(p != q and not adj1(p, q) for p, q in zip(a, b))
print(sys.argv[1], "alpha_w in", [sum(wt[idx[v]] for v in S), int(round(s.BestObjectiveBound()))], s.StatusName(st), "code", S, flush=True)
