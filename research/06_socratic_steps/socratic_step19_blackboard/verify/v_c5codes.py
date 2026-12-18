"""Lead check of weighted-C5 codes (cycle order B-A-V-H-D-B): independence, exact weight,
and (optional) exact optimum by own CP-SAT model.  usage: v_c5codes.py w1,..,w5 codefile [opt]"""
import sys, itertools
from ortools.sat.python import cp_model
w = [int(t) for t in sys.argv[1].split(",")]
L = "BAVHD"; ix = {c: i for i, c in enumerate(L)}
adj = lambda a, b: a != b and (a - b) % 5 in (1, 4)
with open(sys.argv[2]) as f: rows = [r.split() for r in f if r.strip()]
words = [tuple(ix[c] for c in r[0]) for r in rows]
def wt(v):
    x = 1
    for c in v: x *= w[c]
    return x
assert all(wt(v) == int(r[1]) for v, r in zip(words, rows)), "weight mismatch"
bad = sum(all(a == b or adj(a, b) for a, b in zip(u, v)) for u, v in itertools.combinations(words, 2))
W = sum(map(wt, words)); m = len(words[0])
print(sys.argv[2], "m", m, "words", len(words), "distinct", len(set(words)), "conflicts", bad, "W", W, "rate %.6f" % W ** (1 / m))
if len(sys.argv) > 3:
    V = list(itertools.product(range(5), repeat=m)); md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in V]
    # clique constraints: product of closed edges {i,i+1} per coordinate
    for e in itertools.product(range(5), repeat=m):
        cl = [k for k, v in enumerate(V) if all(v[j] in (e[j], (e[j] + 1) % 5) for j in range(m))]
        md.Add(sum(x[k] for k in cl) <= 1)
    md.Maximize(sum(wt(v) * x[k] for k, v in enumerate(V)))
    for k, v in enumerate(V): md.AddHint(x[k], v in set(words))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8; s.parameters.max_time_in_seconds = 3000
    st = s.Solve(md); print("  own CP-SAT:", int(s.ObjectiveValue()), "bound", int(s.BestObjectiveBound()), "OPTIMAL" if st == cp_model.OPTIMAL else "not proven")
