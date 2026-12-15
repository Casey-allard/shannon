"""Show optimal 2-zone code on levels<=2 pattern graph and theta of that graph."""
import sys, math, itertools
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, ".")
from c7_patgraph_theta import load, theta_w
from c9_twozone import clique_cover
import pickle
LET = "BAVHD"
with open(sys.argv[1], "rb") as fh:
    d = pickle.load(fh)
names = []
for l in range(d["Lmax"] + 1):
    for p in d["Q"][l]:
        s = LET[p[l]]
        for i in range(l):
            s += "|" + LET[p[i]].lower() + "|" + LET[p[l + i + 1]]
        names.append(s)
lev, A, L = load(sys.argv[1])
keep = [i for i in range(len(lev)) if lev[i] <= 2]
lev = lev[keep]; A = A[np.ix_(keep, keep)]; names = [names[i] for i in keep]
n = len(lev)
for T in [float(t) for t in sys.argv[2].split(",")]:
    w = np.array([T ** l / math.factorial(l) for l in lev])
    tail = math.exp(T) - sum(T ** l / math.factorial(l) for l in range(3))
    th = theta_w(A, w)
    cl = clique_cover(A)
    S = 10 ** 6
    m2 = cp_model.CpModel()
    X = {(i, j): m2.NewBoolVar("") for i in range(n) for j in range(n)}
    for C1 in cl:
        for C2 in cl:
            m2.Add(sum(X[(i, j)] for i in C1 for j in C2) <= 1)
    m2.Maximize(sum(int(S * S * w[i] * w[j] / 100) * X[(i, j)] for i in range(n) for j in range(n)))
    s2 = cp_model.CpSolver(); s2.parameters.num_workers = 8; s2.parameters.max_time_in_seconds = 300
    st = s2.Solve(m2)
    ch = [k for k, v in X.items() if s2.Value(v)]
    a2 = sum(w[i] * w[j] for i, j in ch)
    # 1-zone
    m1 = cp_model.CpModel(); x1 = [m1.NewBoolVar("") for _ in range(n)]
    for u, v in np.argwhere(np.triu(A, 1)):
        m1.AddBoolOr([x1[u].Not(), x1[v].Not()])
    m1.Maximize(sum(int(S * w[i]) * x1[i] for i in range(n)))
    s1 = cp_model.CpSolver(); s1.parameters.num_workers = 8; s1.Solve(m1)
    a1 = sum(w[i] for i in range(n) if s1.Value(x1[i]))
    F2 = a2 + 2 * tail * a1 + tail ** 2
    print(f"T={T}: alpha1={a1:.6f} theta1={th:.6f} alpha2={a2:.6f} ({s2.StatusName(st)}) tail={tail:.6f}")
    print(f"   1-zone c={math.log(a1 + tail)/T:.6f}  2-zone c={math.log(F2)/(2*T):.6f}  theta-ceiling c={math.log(th + tail)/T:.6f}")
    for i, j in sorted(ch, key=lambda k: (lev[k[0]] + lev[k[1]], k)):
        print("     ", names[i], " || ", names[j])
