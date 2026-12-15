"""r3 m9: pendant peeling for UNIFORM cores: H = C5(k,k,k,k,k) on (B,A,V,H,D) + pendant N (weight n) adjacent to B only.
Exact alpha_w(H^m), m=2,3 (CP-SAT, re-checked) vs Z_m = sum_j C(m,j) k^j alpha(C5^j) n^(m-j)."""
import itertools, numpy as np
from math import comb
from ortools.sat.python import cp_model
# vertices 0..4 pentagon (0=B), 5 = N ~ 0
E = {(i, (i + 1) % 5) for i in range(5)} | {(0, 5)}
def adj(a, b): return (a, b) in E or (b, a) in E
def conf(u, v): return u != v and all(p == q or adj(p, q) for p, q in zip(u, v))
aC5 = [1, 2, 5, 10]
def alpha(w, m):
    V = list(itertools.product(range(6), repeat=m)); wt = [int(np.prod([w[c] for c in v])) for v in V]
    mdl = cp_model.CpModel(); x = [mdl.NewBoolVar("") for _ in V]
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if conf(V[i], V[j]): mdl.AddBoolOr([x[i].Not(), x[j].Not()])
    mdl.Maximize(sum(wt[i] * x[i] for i in range(len(V))))
    s = cp_model.CpSolver(); s.parameters.num_workers = 4; s.parameters.max_time_in_seconds = 600
    st = s.Solve(mdl); S = [V[i] for i in range(len(V)) if s.Value(x[i])]
    assert not any(conf(a, b) for a, b in itertools.combinations(S, 2))
    return sum(wt[V.index(v)] for v in S), s.StatusName(st)
import sys
HEAVY = len(sys.argv) > 1 and sys.argv[1] == "heavyB"
print("family:", "B weight = k + n (PP family)" if HEAVY else "B weight = k (pendant on a light vertex)")
for k in [1, 2, 3]:
    for n in [3, 10, 40]:
        w = ([k + n] if HEAVY else [k]) + [k] * 4 + [n]
        for m in [2, 3]:
            Z = sum(comb(m, j) * k ** j * aC5[j] * n ** (m - j) for j in range(m + 1))  # PP prediction n + core
            a, st = alpha(w, m)
            print(f"k={k} n={n} m={m}: alpha_w(H^m)={a} ({st})  Z_m={Z}  deficit={Z - a}", flush=True)
