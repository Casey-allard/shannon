"""Finite-K 2-zone pattern MIP: zones of length M each, levels <= Lsub per zone (all
self-feasible patterns), V-only tail (levels > Lsub) isolated.  Exact integer weights.
Writes the optimal code as 'P1 || P2' lines (core + tail families) for v_zones.py."""
import sys, math, pickle
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, ".")
from c7_patgraph_theta import load
from c9_twozone import clique_cover
LET = "BAVHD"
fn, K, Ms, Lsub, tl = sys.argv[1], int(sys.argv[2]), [int(x) for x in sys.argv[3].split(",")], int(sys.argv[4]), float(sys.argv[5])
with open(fn, "rb") as fh:
    d = pickle.load(fh)
names = []
for l in range(d["Lmax"] + 1):
    for p in d["Q"][l]:
        s = LET[p[l]]
        for i in range(l):
            s += "|" + LET[p[i]].lower() + "|" + LET[p[l + i + 1]]
        names.append(s)
lev, A, L = load(fn)
keep = [i for i in range(len(lev)) if lev[i] <= Lsub]
lev = lev[keep]; A = A[np.ix_(keep, keep)]; names = [names[i] for i in keep]
n = len(lev); cl = clique_cover(A)
for M in Ms:
    pw = [math.comb(M, l) * K ** (M - l) for l in range(M + 1)] + [0] * 20
    w = [pw[l] for l in lev]
    tail = sum(pw[l] for l in range(Lsub + 1, M + 1))
    top = max(w) ** 2
    m1 = cp_model.CpModel(); x1 = [m1.NewBoolVar("") for _ in range(n)]
    for u, v in np.argwhere(np.triu(A, 1)):
        m1.AddBoolOr([x1[u].Not(), x1[v].Not()])
    m1.Maximize(sum(w[i] * x1[i] for i in range(n)))
    s1 = cp_model.CpSolver(); s1.parameters.num_workers = 8; s1.Solve(m1)
    one = [i for i in range(n) if s1.Value(x1[i])]; a1 = sum(w[i] for i in one)
    m2 = cp_model.CpModel()
    X = {(i, j): m2.NewBoolVar("") for i in range(n) for j in range(n)}
    for C1 in cl:
        for C2 in cl:
            m2.Add(sum(X[(i, j)] for i in C1 for j in C2) <= 1)
    m2.Maximize(sum((w[i] * w[j] * 10 ** 6 // top) * X[(i, j)] for i in range(n) for j in range(n)))
    for (i, j), v in X.items():
        m2.AddHint(v, 1 if (i in one and j in one) else 0)
    s2 = cp_model.CpSolver(); s2.parameters.num_workers = 8; s2.parameters.max_time_in_seconds = tl
    st = s2.Solve(m2)
    ch = [k for k, v in X.items() if s2.Value(v)]
    a2 = sum(w[i] * w[j] for i, j in ch)
    tot = a2 + 2 * tail * a1 + tail * tail
    r = math.exp(math.log(tot) / (2 * M))
    print(f"K={K} m={2*M} {s2.StatusName(st)} alpha>={tot} rate={r:.6f} excess={r-K-1:.6f} (1-zone^2 would be {(a1+tail)**2})", flush=True)
    with open(f"code2z_K{K}_m{2*M}.txt", "w") as fh:
        for i, j in ch:
            fh.write(f"{names[i]} || {names[j]}\n")
        tails = ["B" + "|v|B" * l for l in range(Lsub + 1, M + 1)]
        for t in tails:
            for i in one:
                fh.write(f"{t} || {names[i]}\n{names[i]} || {t}\n")
            for t2 in tails:
                fh.write(f"{t} || {t2}\n")
