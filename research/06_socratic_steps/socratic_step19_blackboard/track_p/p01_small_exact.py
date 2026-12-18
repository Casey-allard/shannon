"""Exact alpha_w(H6^m) for m=2,3 via CP-SAT; print optimal code in (light config, filler) form."""
import itertools, math, sys
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *
from ortools.sat.python import cp_model

m = int(sys.argv[1]); tl = float(sys.argv[2])
V = list(itertools.product(range(6), repeat=m)); idx = {v: i for i, v in enumerate(V)}
E = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (0, 5)]
md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in V]
for combo in itertools.product(E, repeat=m):
    md.AddAtMostOne([x[idx[v]] for v in itertools.product(*combo)])
md.Maximize(sum(word_w(v) * x[i] for i, v in enumerate(V)))
s = cp_model.CpSolver(); s.parameters.num_workers = 12; s.parameters.max_time_in_seconds = tl
st = s.Solve(md)
sel = [V[i] for i in range(len(V)) if s.Value(x[i])]
for a, b in itertools.combinations(sel, 2):
    assert not all(CONF[p][q] for p, q in zip(a, b))
print(m, s.StatusName(st), int(s.ObjectiveValue()), int(s.BestObjectiveBound()))
for v in sorted(sel, key=lambda v: -word_w(v)):
    print(to_str(v), word_w(v))
