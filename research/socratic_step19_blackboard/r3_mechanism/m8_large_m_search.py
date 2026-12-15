"""r3 m8: primal search for codes in weighted C5^m beating the square-saturation value alpha_w(C5^2)^(m/2).
Hint = best product of the optimal square code (and a singleton factor when m is odd). CP-SAT, no proof sought.
Usage: m8_large_m_search.py "w" m timelimit"""
import sys, itertools, json, numpy as np
from ortools.sat.python import cp_model
def adj1(a, b): return (a - b) % 5 in (1, 4)
def sep(a, b): return any(p != q and not adj1(p, q) for p, q in zip(a, b))
w = [int(t) for t in sys.argv[1].split(",")]; m = int(sys.argv[2]); tl = float(sys.argv[3])
V2 = list(itertools.product(range(5), repeat=2))
best2 = None
for S in itertools.combinations(range(25), 5):  # optimal square code among 5-sets (all max sets have size 4 or 5)
    pts = [V2[i] for i in S]
    if all(sep(a, b) for a, b in itertools.combinations(pts, 2)):
        val = sum(w[a] * w[b] for a, b in pts)
        if best2 is None or val > best2[0]: best2 = (val, pts)
a2 = max(best2[0], max(w[i] + w[(i + 2) % 5] for i in range(5)) ** 2)
single = max(((w[i] + w[(i + 2) % 5]), (i, (i + 2) % 5)) for i in range(5))
V = list(itertools.product(range(5), repeat=m)); idx = {v: i for i, v in enumerate(V)}
wt = [int(np.prod([w[c] for c in v])) for v in V]
hint = [()]
for _ in range(m // 2): hint = [h + p for h in hint for p in best2[1]]
if m % 2: hint = [h + (c,) for h in hint for c in single[1]]
mdl = cp_model.CpModel(); x = [mdl.NewBoolVar("") for _ in V]
for base in V:
    mdl.Add(sum(x[idx[tuple((b + e[k]) % 5 for k, b in enumerate(base))]] for e in itertools.product((0, 1), repeat=m)) <= 1)
hs = set(hint)
for i, v in enumerate(V): mdl.AddHint(x[i], v in hs)
mdl.Maximize(sum(wt[i] * x[i] for i in range(len(V))))
s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 8
st = s.Solve(mdl); S = [V[i] for i in range(len(V)) if s.Value(x[i])]
assert all(sep(a, b) for a, b in itertools.combinations(S, 2))
val = sum(wt[idx[v]] for v in S); sq = a2 ** (m / 2)
print(f"w={w} m={m} found {val} (bound {s.BestObjectiveBound():.0f}, {s.StatusName(st)}); hint weight "
      f"{sum(wt[idx[v]] for v in hint)}; SQ value a2^(m/2)={sq:.2f}; beats SQ: {val > sq + 1e-9}", flush=True)
with open(f"m8_out_{'_'.join(map(str,w))}_m{m}.json", "w") as fh: json.dump({"w": w, "m": m, "val": val, "code": S}, fh)
