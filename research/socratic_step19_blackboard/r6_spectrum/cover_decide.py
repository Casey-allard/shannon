"""Decision version: is there S with |S| >= K and C7bar^n[S] <= C5 ?  (CP-SAT, shadow model, own code).
Sound symmetry breaking: by translating/reflecting the target C5 (automorphism) nothing is fixed; by a
D7 map on coordinate 1 of the left (automorphism of C7bar^n) we may assume tau_1(0) ∋ 0 if tau_1(0) != ∅;
we do not use it (plain model)."""
import itertools, json, sys, time
from ortools.sat.python import cp_model
n, K, W, TL = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
m = cp_model.CpModel()
s = [[[m.NewBoolVar("") for i in range(7)] for j in range(n)] for a in range(5)]
for a in range(5):
    for b in (a, (a + 1) % 5):
        for j in range(n):
            for i in range(7):
                for k in ((i + 1) % 7, (i - 1) % 7):
                    m.AddBoolOr([s[a][j][i].Not(), s[b][j][k].Not()])
cov = []
for p in itertools.product(range(7), repeat=n):
    c = m.NewBoolVar("")
    ys = []
    for a in range(5):
        y = m.NewBoolVar("")
        for j in range(n):
            m.AddImplication(y, s[a][j][p[j]])
        ys.append(y)
    m.AddBoolOr(ys).OnlyEnforceIf(c)
    cov.append(c)
m.Add(sum(cov) >= K)
sol = cp_model.CpSolver(); sol.parameters.num_workers = W; sol.parameters.max_time_in_seconds = TL
t0 = time.time(); st = sol.Solve(m)
print(json.dumps({"n": n, "K": K, "status": sol.StatusName(st), "seconds": round(time.time() - t0, 1)}), flush=True)
