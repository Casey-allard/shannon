"""Maximum pairing efficiency of relation systems (see report Sec. 3).
For each j a relation =>_j on [m]\\{j} with no 2-cycles; for a set S and j in S, top_S(j) = the source of S\\{j}
(element dominating all others) if it exists.  j is 'paired' in S if top_S(top_S(j)) = j.
Maximize the total number of paired (set, vertex) incidences over all s-subsets S; report the fraction.
usage: p09_mutual_frac.py m s tl [linear]  (linear=1 forces each =>_j to be a linear order)"""
import sys, itertools, os
from ortools.sat.python import cp_model

m = int(sys.argv[1]); s = int(sys.argv[2]); tl = float(sys.argv[3])
linear = len(sys.argv) > 4 and sys.argv[4] == "1"
md = cp_model.CpModel()
r = {}
for j in range(m):
    for a in range(m):
        for b in range(m):
            if len({j, a, b}) == 3:
                r[j, a, b] = md.NewBoolVar("")
for j in range(m):
    oth = [x for x in range(m) if x != j]
    for a, b in itertools.combinations(oth, 2):
        if linear:
            md.Add(r[j, a, b] + r[j, b, a] == 1)
        else:
            md.AddBoolOr([r[j, a, b].Not(), r[j, b, a].Not()])
    if linear:
        for a, b, c in itertools.permutations(oth, 3):
            md.AddBoolOr([r[j, a, b].Not(), r[j, b, c].Not(), r[j, a, c]])
srcv = {}
def src(j, T, a):
    key = (j, T, a)
    if key not in srcv:
        v = md.NewBoolVar("")
        lits = [r[j, a, b] for b in T if b != a]
        md.AddBoolAnd(lits).OnlyEnforceIf(v)
        md.AddBoolOr([l.Not() for l in lits]).OnlyEnforceIf(v.Not())
        srcv[key] = v
    return srcv[key]
obj = []
for S in itertools.combinations(range(m), s):
    for j, a in itertools.combinations(S, 2):
        Tj = tuple(x for x in S if x != j); Ta = tuple(x for x in S if x != a)
        p = md.NewBoolVar("")
        md.AddBoolAnd([src(j, Tj, a), src(a, Ta, j)]).OnlyEnforceIf(p)
        obj.append(p)
md.Maximize(sum(obj))
sv = cp_model.CpSolver(); sv.parameters.num_workers = int(os.environ.get("TP_WORKERS", "4"))
sv.parameters.max_time_in_seconds = tl
st = sv.Solve(md)
nS = len(list(itertools.combinations(range(m), s)))
print(f"m={m} s={s} linear={linear} {sv.StatusName(st)} pairs={int(sv.ObjectiveValue())} bound={int(sv.BestObjectiveBound())} "
      f"paired-fraction={2*sv.ObjectiveValue()/(nS*s):.4f} (ub {2*sv.BestObjectiveBound()/(nS*s):.4f})", flush=True)
