"""Order-isomorphic (skeleton + gap-marker) families on H_6^m.
A marked skeleton P = (light letters l_1..l_t in {A,V,H,D}; gap markers g_0..g_t in {B,N}).
It generates, for every m >= t, all H-words: g_0^* l_1 g_1^* ... l_t g_t^* of length m.
A family of marked skeletons is a valid code for EVERY m iff no pair (incl. a skeleton with itself at two
placements) can produce two distinct confusable words -- checked exactly by skel/skconf (2-tape BFS).
We pick the family by max-weight independent set (CP-SAT) for a chosen design length m*.
usage: p12_skeleton_mwis.py Tmax mstar tl [eval m list] [--vh-pair-only]"""
import sys, itertools, math, subprocess, os, json
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *
from ortools.sat.python import cp_model

Tmax = int(sys.argv[1]); mstar = int(sys.argv[2]); tl = float(sys.argv[3])
evalms = [int(a) for a in sys.argv[4].split(",")] if len(sys.argv) > 4 else [mstar]
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p/skel"


def skel_weight(l, g, m):
    t = len(l)
    if m < t:
        return 0
    # sum over gap lengths of prod w(g_k)^{n_k}, sum n_k = m - t  (polynomial product)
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


cands = []
for t in range(Tmax + 1):
    for l in itertools.product([1, 2, 3, 4], repeat=t):
        for g in itertools.product([0, 5], repeat=t + 1):
            cands.append((l, g))
inp = [str(len(cands))]
for l, g in cands:
    inp.append(" ".join(map(str, [len(l)] + list(l) + list(g))))
out = subprocess.run([HERE + "/skconf"], input="\n".join(inp), capture_output=True, text=True, check=True).stdout
pairs = [tuple(map(int, ln.split())) for ln in out.split("\n") if ln.strip()]
selfbad = {p for p, q in pairs if p == q}
good = [i for i in range(len(cands)) if i not in selfbad]
print(f"candidates {len(cands)} self-consistent {len(good)} conflict pairs {len(pairs)}", flush=True)
gi = {c: k for k, c in enumerate(good)}
md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in good]
for p, q in pairs:
    if p != q and p in gi and q in gi:
        md.AddBoolOr([x[gi[p]].Not(), x[gi[q]].Not()])
wts = [skel_weight(*cands[i], mstar) for i in good]
scale = 10 ** 15 / max(wts)
md.Maximize(sum(int(round(w * scale)) * x[k] for k, w in enumerate(wts)))
sv = cp_model.CpSolver(); sv.parameters.num_workers = int(os.environ.get("TP_WORKERS", "12"))
sv.parameters.max_time_in_seconds = tl
st = sv.Solve(md)
assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
chosen = [cands[good[k]] for k in range(len(good)) if sv.Value(x[k])]
print("status", sv.StatusName(st), "chosen", len(chosen))
res = {}
for m in evalms:
    Wm = sum(skel_weight(l, g, m) for l, g in chosen)
    res[m] = Wm
    print(f"m={m} W={Wm} rate={math.exp(math.log(Wm) / m):.6f} ratio_to_target^m={math.exp(math.log(Wm) - m * math.log(TARGET)):.6g}", flush=True)
fn = f"/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p/skel_T{Tmax}_m{mstar}.json"
with open(fn, "w") as fh: json.dump({"chosen": [["".join(LET[a] for a in l), "".join(LET[a] for a in g)] for l, g in chosen],
           "W": {str(k): str(v) for k, v in res.items()}}, fh)
for l, g in sorted(chosen, key=lambda c: -skel_weight(*c, mstar))[:40]:
    print("".join(LET[a] for a in l) or "-", "".join(LET[a] for a in g))
