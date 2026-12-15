"""Export a 2-zone solution (c12 pickle) to 'P1 || P2' text: core pairs + V-only tail families
(levels Lc+1..Mmax) combined with the 1-zone optimum S of the same reduced graph."""
import sys, math, pickle
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, ".")
from c7_patgraph_theta import load
LET = "BAVHD"
fn, sol, out, Mmax = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
with open(fn, "rb") as fh:
    d = pickle.load(fh)
names = []
for l in range(d["Lmax"] + 1):
    for p in d["Q"][l]:
        s = LET[p[l]]
        for i in range(l):
            s += "|" + LET[p[i]].lower() + "|" + LET[p[l + i + 1]]
        names.append(s)
with open(sol, "rb") as fh:
    S = pickle.load(fh)
lev, A, L = load(fn)
keep = S["keep"]; T = S["T"]
lev = lev[keep]; A = A[np.ix_(keep, keep)]; names = [names[i] for i in keep]
w = [T ** l / math.factorial(l) for l in lev]; n = len(w)
m1 = cp_model.CpModel(); x1 = [m1.NewBoolVar("") for _ in range(n)]
for u, v in np.argwhere(np.triu(A, 1)):
    m1.AddBoolOr([x1[u].Not(), x1[v].Not()])
m1.Maximize(sum(int(1e6 * w[i]) * x1[i] for i in range(n)))
s1 = cp_model.CpSolver(); s1.parameters.num_workers = 8; s1.Solve(m1)
one = [i for i in range(n) if s1.Value(x1[i])]
tails = ["B" + "|v|B" * l for l in range(L + 1, Mmax + 1)]
with open(out, "w") as fh:
    for i, j in S["ch"]:
        fh.write(f"{names[i]} || {names[j]}\n")
    for t in tails:
        for i in one:
            fh.write(f"{t} || {names[i]}\n{names[i]} || {t}\n")
        for t2 in tails:
            fh.write(f"{t} || {t2}\n")
print("core pairs", len(S["ch"]), "one-zone set", [names[i] for i in one])
