"""Existence of an 'involutive source system' on [m]:
for each j a relation =>_j on [m]\\{j} (no 2-cycles) such that every triple T has exactly one source
(an element dominating the other two), and for every 4-set S the map j -> source_j(S\\{j}) is an involution.
This is NECESSARY for a PP-exact B-forest in which every |S|=4 core code is a Lovasz product
(derived in TRACK_P_REPORT.md, Sec. 3).  usage: p07_source_system.py m tl"""
import sys, itertools, os
from ortools.sat.python import cp_model

m = int(sys.argv[1]); tl = float(sys.argv[2])
md = cp_model.CpModel()
r = {}
for j in range(m):
    for a in range(m):
        for b in range(m):
            if len({j, a, b}) == 3:
                r[j, a, b] = md.NewBoolVar("")
for j in range(m):
    for a, b in itertools.combinations([x for x in range(m) if x != j], 2):
        md.AddBoolOr([r[j, a, b].Not(), r[j, b, a].Not()])
src = {}
for j in range(m):
    others = [x for x in range(m) if x != j]
    for T in itertools.combinations(others, 3):
        vs = []
        for s in T:
            o1, o2 = [t for t in T if t != s]
            v = md.NewBoolVar("")
            md.AddBoolAnd([r[j, s, o1], r[j, s, o2]]).OnlyEnforceIf(v)
            md.AddBoolOr([r[j, s, o1].Not(), r[j, s, o2].Not()]).OnlyEnforceIf(v.Not())
            src[j, T, s] = v
            vs.append(v)
        md.AddExactlyOne(vs)
for S in itertools.combinations(range(m), 4):
    for j in S:
        for a in S:
            if a == j:
                continue
            Tj = tuple(x for x in S if x != j)
            Ta = tuple(x for x in S if x != a)
            md.Add(src[j, Tj, a] == src[a, Ta, j])
s = cp_model.CpSolver(); s.parameters.num_workers = int(os.environ.get("TP_WORKERS", "4"))
s.parameters.max_time_in_seconds = tl
st = s.Solve(md)
print("m", m, s.StatusName(st))
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) and m <= 7:
    for j in range(m):
        print(j, sorted((a, b) for (jj, a, b), v in r.items() if jj == j and s.Value(v)))
