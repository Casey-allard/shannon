"""PP-exactness test: CP-SAT on H_6^m words with, for every core pattern S, the linear constraint
  w(C_S) = sum_{x: L(x) <= S <= L(x)+B(x)} w_Q(x|_S) >= target(|S|)
(target = best known alpha_w(Q^j) lower bound, times `frac` if given).  Feasible => a B-forest with all core
codes at target => alpha_w(H^m) >= Z_m(targets).  Optional cyclic symmetry (orbit variables).
usage: p06_pp_exact.py m tl sym(0/1) [frac] [a4] [a5]"""
import sys, itertools, math
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *
from ortools.sat.python import cp_model

m = int(sys.argv[1]); tl = float(sys.argv[2]); sym = sys.argv[3] == "1"
frac = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
a4 = int(sys.argv[5]) if len(sys.argv) > 5 else 2089 ** 2
a5 = int(sys.argv[6]) if len(sys.argv) > 6 else 94453 * 2089
AQ = {0: 1, 1: 45, 2: 2089, 3: 94453, 4: a4, 5: a5, 6: 2089 ** 3}
V = list(itertools.product(range(6), repeat=m)); idx = {v: i for i, v in enumerate(V)}
md = cp_model.CpModel()
if sym:
    orb = {}
    var = []
    for v in V:
        rots = [v[i:] + v[:i] for i in range(m)]
        r = min(rots)
        if r not in orb:
            orb[r] = md.NewBoolVar("")
        var.append(orb[r])
else:
    var = [md.NewBoolVar("") for _ in V]
E = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (0, 5)]
for combo in itertools.product(E, repeat=m):
    md.AddAtMostOne([var[idx[v]] for v in itertools.product(*combo)])
# pattern constraints
cov = {S: [] for r in range(m + 1) for S in itertools.combinations(range(m), r)}
for i, x in enumerate(V):
    L = [k for k in range(m) if 1 <= x[k] <= 4]
    Bp = [k for k in range(m) if x[k] == 0]
    for r in range(len(Bp) + 1):
        for U in itertools.combinations(Bp, r):
            S = tuple(sorted(L + list(U)))
            cov[S].append((i, math.prod(WQ[x[k]] for k in S)))
for S, lst in cov.items():
    t = AQ[len(S)]
    if len(S) >= 2:
        t = int(math.ceil(t * frac))
    md.Add(sum(c * var[i] for i, c in lst) >= t)
md.Maximize(sum(word_w(v) * var[i] for i, v in enumerate(V)))
s = cp_model.CpSolver(); import os; s.parameters.num_workers = int(os.environ.get("TP_WORKERS", "12")); s.parameters.max_time_in_seconds = tl
st = s.Solve(md)
print(m, "sym" if sym else "nosym", "frac", frac, s.StatusName(st), flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    sel = [V[i] for i in range(len(V)) if s.Value(var[i])]
    for a, b in itertools.combinations(sel, 2):
        assert not all(CONF[p][q] for p, q in zip(a, b))
    W_ = sum(word_w(v) for v in sel)
    Z = sum(math.comb(m, j) * AQ[j] * 322 ** (m - j) for j in range(m + 1))
    print("W", W_, "Z", Z, "W/Z", W_ / Z, "rate", W_ ** (1 / m), "bound", s.BestObjectiveBound(), flush=True)
    with open(f"pp_m{m}_{'sym' if sym else 'nosym'}.txt", "w") as f:
        for v in sorted(sel, key=lambda v: -word_w(v)):
            f.write(f"{to_str(v)} {word_w(v)}\n")
