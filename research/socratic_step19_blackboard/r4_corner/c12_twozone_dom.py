"""2-zone codes on the domination-reduced pattern graph (levels <= L), tail (V-only, levels > L)
isolated.  F2 = alpha(G'^2) + 2 tail alpha(G') + tail^2 ;  c2 = log F2 / (2T)."""
import sys, math, pickle
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, ".")
from c7_patgraph_theta import load
from c9_twozone import clique_cover
fn, domf, T, tl = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
lev, A, L = load(fn)
keep = np.load(domf)
lev = lev[keep]; A = A[np.ix_(keep, keep)]
n = len(lev)
w = np.array([T ** l / math.factorial(l) for l in lev])
tail = math.exp(T) - sum(T ** l / math.factorial(l) for l in range(L + 1))
S = 10 ** 6
m1 = cp_model.CpModel(); x1 = [m1.NewBoolVar("") for _ in range(n)]
for u, v in np.argwhere(np.triu(A, 1)):
    m1.AddBoolOr([x1[u].Not(), x1[v].Not()])
m1.Maximize(sum(int(S * w[i]) * x1[i] for i in range(n)))
s1 = cp_model.CpSolver(); s1.parameters.num_workers = 8; s1.Solve(m1)
one = [i for i in range(n) if s1.Value(x1[i])]
a1 = sum(w[i] for i in one)
cl = clique_cover(A)
m2 = cp_model.CpModel()
X = {(i, j): m2.NewBoolVar("") for i in range(n) for j in range(n)}
for C1 in cl:
    for C2 in cl:
        m2.Add(sum(X[(i, j)] for i in C1 for j in C2) <= 1)
m2.Maximize(sum(int(1e6 * w[i] * w[j]) * X[(i, j)] for i in range(n) for j in range(n)))
hint = set((i, j) for i in one for j in one)
if len(sys.argv) > 5:
    with open(sys.argv[5], "rb") as fh:
        hint = set(tuple(k) for k in pickle.load(fh)["ch"])
for (i, j), v in X.items():
    m2.AddHint(v, 1 if (i, j) in hint else 0)
s2 = cp_model.CpSolver(); s2.parameters.num_workers = 8; s2.parameters.max_time_in_seconds = tl
st = s2.Solve(m2)
ch = [k for k, v in X.items() if s2.Value(v)]
a2 = sum(w[i] * w[j] for i, j in ch)
F1 = a1 + tail; F2 = a2 + 2 * tail * a1 + tail ** 2
print(f"T={T} n={n} cliques={len(cl)} 1-zone c={math.log(F1)/T:.6f}  2-zone c={math.log(F2)/(2*T):.6f} "
      f"[{s2.StatusName(st)}; bound c<={math.log(s2.BestObjectiveBound()/1e6 + 2*tail*a1 + tail**2)/(2*T):.6f}]", flush=True)
with open(f"twozone_T{T}_L{L}.pkl", "wb") as fh:
    pickle.dump({"keep": keep, "ch": ch, "T": T}, fh)
