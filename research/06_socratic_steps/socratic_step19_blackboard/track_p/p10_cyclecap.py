"""cap(t) for one explicit top function t (see p08).  usage: p10_cyclecap.py tl t0 t1 ... ('-' = None)"""
import sys, itertools, math, os
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *
from ortools.sat.python import cp_model
tl = float(sys.argv[1]); t = [None if a == "-" else int(a) for a in sys.argv[2:]]; s = len(t)
AD = {1, 4}; VH = {2, 3}
V = list(itertools.product(range(5), repeat=s)); idx = {v: i for i, v in enumerate(V)}
E = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]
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
sel = [V[i] for i in range(len(V)) if sv.Value(x[i])]
for a, b in itertools.combinations(sel, 2):
    assert not all(CONF[p][q] for p, q in zip(a, b))
print("t =", sys.argv[2:], sv.StatusName(st), int(sv.ObjectiveValue()), int(sv.BestObjectiveBound()),
      "root %.5f" % (sv.ObjectiveValue() ** (1 / s)), flush=True)
print(" ".join(to_str(v) for v in sorted(sel, key=lambda v: -math.prod(WQ[a] for a in v))))
