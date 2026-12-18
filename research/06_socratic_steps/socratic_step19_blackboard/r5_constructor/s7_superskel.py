"""Seat C builder step 7: SUPER-skeletons = marked skeletons over the zone graph S_m (super-letters = zone
skeletons, super-fillers B' = 'B', N' = 'N' (all-B / all-N zone words, mutually adjacent), super-lights = other zone
vertices).  A super-skeleton family is a k-zone code (zone length m) for every k at once (padding at super level).
usage: s7_superskel.py L m NL1 T1 NL2 T2 kstar tl workers evalks(comma) [export_k]"""
import sys, os, time, math, itertools, subprocess, tempfile, pickle, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from s5_hier import level1, rate
from sk_lib import hpoly, dominate, TARGET
from ortools.sat.python import cp_model

L, m, NL1, T1, NL2, T2, kstar = map(int, sys.argv[1:8]); tl = float(sys.argv[8]); wk = int(sys.argv[9])
evalks = [int(x) for x in sys.argv[10].split(",")]; export_k = int(sys.argv[11]) if len(sys.argv) > 11 else None
G = level1(L, m)
lab = [l[0] for l in G["labels"]]
iB, iN = lab.index("B"), lab.index("N")
fw = np.array([float(x) for x in G["w"]])
order = [int(i) for i in np.argsort(-fw) if i not in (iB, iN)]
alpha = [iB, iN] + order[:max(NL1, NL2)]
Aadj = G["F"][np.ix_(alpha, alpha)].astype(np.uint8)
assert Aadj[0, 1] and Aadj[0, 0] and Aadj[1, 1]
lightsets = {}
cands = []
for t in range(T2 + 1):
    nl = NL1 if t <= T1 else NL2
    if t > T1 and t > T2:
        break
    for l in itertools.product(range(2, 2 + nl), repeat=t):
        for g in itertools.product([0, 1], repeat=t + 1):
            cands.append((l, g))
print(f"L={L} m={m}: alphabet {len(alpha)}  candidates {len(cands)}", flush=True)
t0 = time.time()
tmp = os.environ.get("TMPDIR", tempfile.gettempdir()); d = tempfile.mkdtemp(dir=tmp)
exe, inp, out = os.path.join(d, "ssc"), os.path.join(d, "in.txt"), os.path.join(d, "out.bin")
try:
    subprocess.run(["gcc", "-O2", "-fopenmp", "-o", exe, "ss_conf.c"], check=True)
    with open(inp, "w") as fh:
        fh.write(f"{len(alpha)}\n" + " ".join(map(str, Aadj.reshape(-1).tolist())) + f"\n{len(cands)}\n")
        for l, g in cands:
            fh.write(" ".join(map(str, [len(l)] + list(l) + list(g))) + "\n")
    subprocess.run([exe, inp, out], check=True, env=dict(os.environ, OMP_NUM_THREADS=str(wk)))
    M = np.fromfile(out, dtype=np.uint8).reshape(len(cands), len(cands))
finally:
    for f in (exe, inp, out):
        if os.path.exists(f):
            os.remove(f)
    os.rmdir(d)
print(f" conflict lengths done {time.time()-t0:.0f}s", flush=True)
aw = [G["w"][a] for a in alpha]


def sweight(l, g, k):
    t = len(l)
    if k < t:
        return 0
    return math.prod(aw[x] for x in l) * hpoly([aw[x] for x in g], k - t)


T = np.array([len(l) for l, g in cands])
ok = np.nonzero((np.diag(M) > kstar) & (T <= kstar))[0]
A = M[np.ix_(ok, ok)] <= kstar; np.fill_diagonal(A, False)
w = [sweight(*cands[i], kstar) for i in ok]
alive = dominate(A, w)
idx = np.nonzero(alive)[0]
A2 = A[np.ix_(idx, idx)]; w2 = [w[i] for i in idx]; ids = [int(ok[i]) for i in idx]
print(f" kstar={kstar}: self-feasible {len(ok)}, after domination {len(idx)}, edges {A2.sum()//2}", flush=True)
md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in w2]
for u, v in np.argwhere(np.triu(A2, 1)):
    md.AddBoolOr([x[u].Not(), x[v].Not()])
top = max(w2)
md.Maximize(sum((w2[i] * 10 ** 13 // top) * x[i] for i in range(len(w2))))
sv = cp_model.CpSolver(); sv.parameters.num_workers = wk; sv.parameters.max_time_in_seconds = tl
st = sv.Solve(md)
fam = [ids[i] for i in range(len(w2)) if sv.Value(x[i])]
print(f" MWIS {sv.StatusName(st)} family size {len(fam)}", flush=True)
famM = M[np.ix_(fam, fam)]
for k in evalks:
    valid = bool((np.diag(famM) > k).all() and (famM > k).sum() == len(fam) ** 2 - 0) if False else None
    sub = [f for f in fam if T[f] <= k]
    sm = M[np.ix_(sub, sub)]
    valid = bool((sm > k).all())
    Wk = sum(sweight(*cands[f], k) for f in sub)
    print(f"  k={k} (n={m*k}): valid={valid} W={Wk} rate={rate(Wk, m*k):.6f} (target {TARGET})", flush=True)
nm = lambda c: (lab[alpha[c]])
for f in sorted(fam, key=lambda f: -sweight(*cands[f], kstar))[:30]:
    l, g = cands[f]
    print("   ", " ".join([f"[{nm(g[0])}]"] + [f"{nm(l[i])} [{nm(g[i+1])}]" for i in range(len(l))]), f"{float(sweight(l, g, kstar))/float(top):.4g}")
with open(f"ss_L{L}_m{m}_k{kstar}.pkl", "wb") as fh:
    pickle.dump({"fam": [([lab[alpha[c]] for c in cands[f][0]], [lab[alpha[c]] for c in cands[f][1]]) for f in fam]}, fh)
if export_k:
    k = export_k
    lines = []
    for f in fam:
        l, g = cands[f]; t = len(l)
        if t > k:
            continue
        for comp in itertools.product(range(k - t + 1), repeat=t + 1):
            if sum(comp) != k - t:
                continue
            wd = []
            for i in range(t + 1):
                wd += [lab[alpha[g[i]]]] * comp[i]
                if i < t:
                    wd.append(lab[alpha[l[i]]])
            lines.append(" || ".join(wd))
    Wk = sum(sweight(*cands[f], k) for f in fam if T[f] <= k)
    with open(f"hss_L{L}_m{m}_k{k}.txt", "w") as fh:
        fh.write(f"# H6 super-skeleton code: {k} zones of length {m}, levels<={L}, builder W={Wk}\n" + "\n".join(lines) + "\n")
    print(f" exported {len(lines)} entries", flush=True)
