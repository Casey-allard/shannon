"""2-zone pattern MIP with general letter weights (P*, P_R).  Zones of length M each,
levels <= 2 per zone, V-only all-B tail isolated.  Exact integer weights."""
import sys, math, pickle
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, ".")
from c7_patgraph_theta import load
from c9_twozone import clique_cover
from c5_finite import pat_weight
fn = sys.argv[1]; wts = [int(x) for x in sys.argv[2].split(",")]; Ms = [int(x) for x in sys.argv[3].split(",")]
with open(fn, "rb") as fh:
    d = pickle.load(fh)
pats = [(l, p) for l in range(d["Lmax"] + 1) for p in d["Q"][l]]
lev, A, L = load(fn)
LS = int(sys.argv[4]) if len(sys.argv) > 4 else 2
TL = float(sys.argv[5]) if len(sys.argv) > 5 else 120
keep = [i for i in range(len(lev)) if lev[i] <= LS]
A0 = A[np.ix_(keep, keep)]; pats0 = [pats[i] for i in keep]
a1w = max(wts[i] + wts[j] for i, j in [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)])
for M in Ms:
    w0 = [pat_weight(p, l, wts, M) for l, p in pats0]
    # weighted domination: drop u if some alive v has w_v >= w_u and N[v] subset N[u]
    N0 = A0 | np.eye(len(w0), dtype=bool); alive = np.ones(len(w0), bool)
    for u in sorted(range(len(w0)), key=lambda k: w0[k]):
        for v in range(len(w0)):
            if v != u and alive[v] and w0[v] >= w0[u] and not np.any(N0[v] & ~N0[u] & alive) and (w0[v] > w0[u] or v < u or np.any(N0[u] & ~N0[v] & alive)):
                alive[u] = False; break
    idx = np.nonzero(alive)[0]
    A = A0[np.ix_(idx, idx)]; pats = [pats0[i] for i in idx]; w = [w0[i] for i in idx]; n = len(pats)
    cl = clique_cover(A)
    tail = sum(math.comb(M, l) * wts[2] ** l * wts[0] ** (M - l) for l in range(LS + 1, M + 1))
    m1 = cp_model.CpModel(); x1 = [m1.NewBoolVar("") for _ in range(n)]
    for u, v in np.argwhere(np.triu(A, 1)):
        m1.AddBoolOr([x1[u].Not(), x1[v].Not()])
    top1 = max(w)
    m1.Maximize(sum((w[i] * 10 ** 9 // top1) * x1[i] for i in range(n)))
    s1 = cp_model.CpSolver(); s1.parameters.num_workers = 8; s1.Solve(m1)
    one = [i for i in range(n) if s1.Value(x1[i])]; a1 = sum(w[i] for i in one)
    m2 = cp_model.CpModel(); X = {(i, j): m2.NewBoolVar("") for i in range(n) for j in range(n)}
    for C1 in cl:
        for C2 in cl:
            m2.Add(sum(X[(i, j)] for i in C1 for j in C2) <= 1)
    top = top1 * top1
    m2.Maximize(sum((w[i] * w[j] * 10 ** 9 // top) * X[(i, j)] for i in range(n) for j in range(n)))
    for (i, j), v in X.items():
        m2.AddHint(v, 1 if (i in one and j in one) else 0)
    s2 = cp_model.CpSolver(); s2.parameters.num_workers = 8; s2.parameters.max_time_in_seconds = TL
    st = s2.Solve(m2)
    a2 = sum(w[i] * w[j] for (i, j), v in X.items() if s2.Value(v))
    tot = a2 + 2 * tail * a1 + tail * tail
    r = math.exp(math.log(tot) / (2 * M))
    print(f"w={wts} m={2*M} L={LS} n={n} {s2.StatusName(st)} rate={r:.6f} excess={r - a1w:.6f} alpha>={tot}", flush=True)
    LET = "BAVHD"
    def nm(l, p):
        z = LET[p[l]]
        for i in range(l):
            z += "|" + LET[p[i]].lower() + "|" + LET[p[l + i + 1]]
        return z
    names = [nm(l, p) for l, p in pats]
    tails = ["B" + "|v|B" * l for l in range(LS + 1, M + 1)]
    with open(f"code2z_w{'_'.join(map(str, wts))}_m{2*M}_L{LS}.txt", "w") as fh:
        for (i, j), v in X.items():
            if s2.Value(v):
                fh.write(f"{names[i]} || {names[j]}\n")
        for t in tails:
            for i in one:
                fh.write(f"{t} || {names[i]}\n{names[i]} || {t}\n")
            for t2 in tails:
                fh.write(f"{t} || {t2}\n")
