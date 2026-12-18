"""Grow a marked-skeleton family layer by layer: for t = T0+1..Tmax, keep the candidates of length t that are
self-consistent and conflict-free with the whole current family (skel/skfilter mode 0), compute conflicts among
them (mode 1) and add a max-weight independent subset (CP-SAT, weights at design length m*).
usage: p13_skeleton_grow.py base.json Tmax mstar tl out.json [noBB(0/1)] [evalms]"""
import sys, itertools, math, subprocess, os, json, time
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *
from zmlib import Z
from ortools.sat.python import cp_model

base, Tmax, mstar, tl, outfn = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
noBB = len(sys.argv) > 6 and sys.argv[6] == "1"
evalms = [int(a) for a in sys.argv[7].split(",")] if len(sys.argv) > 7 else [8, 12, 16, 24, 32, 48, 64]
SK = "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p/skel/skfilter"


def skel_weight(l, g, m):
    t = len(l)
    if m < t:
        return 0
    poly = [1] + [0] * (m - t)
    for gk in g:
        wk = W[gk]
        new = [0] * (m - t + 1)
        for i, c in enumerate(poly):
            if c:
                p = c
                for k in range(i, m - t + 1):
                    new[k] += p
                    p *= wk
        poly = new
    return math.prod(W[a] for a in l) * poly[m - t]


def enc(l, g):
    return " ".join(map(str, [len(l)] + list(l) + list(g)))


with open(base) as fh:
    fam = [(tuple(LET.index(c) for c in l), tuple(LET.index(c) for c in g)) for l, g in json.load(fh)["chosen"]]
T0 = max(len(l) for l, _ in fam)
for t in range(T0 + 1, Tmax + 1):
    t0 = time.time()
    marks = [g for g in itertools.product([0, 5], repeat=t + 1) if not (noBB and any(g[i] == 0 == g[i + 1] for i in range(t)))]
    cands = [(l, g) for l in itertools.product([1, 2, 3, 4], repeat=t) for g in marks]
    inp = [str(len(fam))] + [enc(*f) for f in fam] + [str(len(cands))] + [enc(*c) for c in cands]
    out = subprocess.run([SK, "0"], input="\n".join(inp), capture_output=True, text=True, check=True).stdout
    keep = [cands[int(s)] for s in out.split()]
    inp = [str(len(keep))] + [enc(*c) for c in keep]
    out = subprocess.run([SK, "1"], input="\n".join(inp), capture_output=True, text=True, check=True).stdout
    pr = [tuple(map(int, ln.split())) for ln in out.split("\n") if ln.strip()]
    md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in keep]
    for p, q in pr:
        md.AddBoolOr([x[p].Not(), x[q].Not()])
    wts = [skel_weight(l, g, mstar) for l, g in keep]
    if not keep:
        print(f"t={t}: no compatible candidates"); continue
    sc = 10 ** 15 / max(wts)
    md.Maximize(sum(int(round(w * sc)) * x[k] for k, w in enumerate(wts)))
    sv = cp_model.CpSolver(); sv.parameters.num_workers = int(os.environ.get("TP_WORKERS", "12"))
    sv.parameters.max_time_in_seconds = tl
    st = sv.Solve(md)
    add = [keep[k] for k in range(len(keep)) if sv.Value(x[k])] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else []
    fam += add
    print(f"t={t}: cands {len(cands)} compatible {len(keep)} conflicts {len(pr)} {sv.StatusName(st)} added {len(add)} "
          f"({time.time()-t0:.0f}s)", flush=True)
    for m in evalms:
        Wm = sum(skel_weight(l, g, m) for l, g in fam)
        print(f"   m={m} rate={math.exp(math.log(Wm)/m):.6f} W/target^m={math.exp(math.log(Wm)-m*math.log(TARGET)):.6f} W/Z={Wm/Z(m):.6f}", flush=True)
    with open(outfn, "w") as fh:
        json.dump({"chosen": [["".join(LET[a] for a in l), "".join(LET[a] for a in g)] for l, g in fam],
                   "W": {str(m): str(sum(skel_weight(l, g, m) for l, g in fam)) for m in evalms}}, fh)
