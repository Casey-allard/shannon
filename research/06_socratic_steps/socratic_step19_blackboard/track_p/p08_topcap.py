"""Top-function caps.  For a core pattern S = {0..s-1} and a 'top function' t: S -> S u {None}, t(j) != j,
cap(t) = max weight of a Q^s code C such that every single-pair element of C (exactly one VH letter at j,
one AD letter at a, B elsewhere) has a = t(j).  (In any B-forest, the single-pair elements of C_S with VH at j
all use ONE partner, which is the source of S\\{j} for the relation =>_j; see report Sec. 3.)
Enumerates t up to permutations of positions.  usage: p08_topcap.py s tl"""
import sys, itertools, math, os
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *
from ortools.sat.python import cp_model

s = int(sys.argv[1]); tl = float(sys.argv[2])
AD = {1, 4}; VH = {2, 3}
V = list(itertools.product(range(5), repeat=s)); idx = {v: i for i, v in enumerate(V)}
E = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]


def canon(t):
    best = None
    for p in itertools.permutations(range(s)):
        inv = {p[i]: i for i in range(s)}
        # relabel position i -> p[i]
        tt = [None] * s
        for j in range(s):
            tt[p[j]] = None if t[j] is None else p[t[j]]
        key = tuple(-1 if x is None else x for x in tt)
        if best is None or key < best:
            best = key
    return best


seen = {}
for t in itertools.product(*[[None] + [a for a in range(s) if a != j] for j in range(s)]):
    c = canon(t)
    if c not in seen:
        seen[c] = t
print(len(seen), "classes")
for c, t in sorted(seen.items()):
    md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in V]
    for combo in itertools.product(E, repeat=s):
        md.AddAtMostOne([x[idx[v]] for v in itertools.product(*combo)])
    for i, v in enumerate(V):
        nb = [k for k in range(s) if v[k] != 0]
        if len(nb) == 2:
            k1, k2 = nb
            for j, a in ((k1, k2), (k2, k1)):
                if v[j] in VH and v[a] in AD and t[j] != a:
                    md.Add(x[i] == 0)
    md.Maximize(sum(math.prod(WQ[a] for a in v) * x[i] for i, v in enumerate(V)))
    sv = cp_model.CpSolver(); sv.parameters.num_workers = int(os.environ.get("TP_WORKERS", "4"))
    sv.parameters.max_time_in_seconds = tl
    st = sv.Solve(md)
    print("t =", ["-" if a is None else a for a in t], sv.StatusName(st), int(sv.ObjectiveValue()), int(sv.BestObjectiveBound()), flush=True)
