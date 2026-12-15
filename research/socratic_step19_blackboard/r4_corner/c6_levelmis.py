"""Max number of mutually compatible patterns within a single level (no other levels)."""
import sys, pickle
from ortools.sat.python import cp_model
with open(sys.argv[1], "rb") as fh:
    d = pickle.load(fh)
for l in range(d["Lmax"] + 1):
    n = len(d["Q"][l]); m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in range(n)]
    for a, b in d["confl"][(l, l)]:
        m.AddBoolOr([x[int(a)].Not(), x[int(b)].Not()])
    m.Maximize(sum(x)); s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 300; s.parameters.num_workers = 8
    st = s.Solve(m); print(l, n, s.StatusName(st), int(s.ObjectiveValue()), s.BestObjectiveBound(), flush=True)
