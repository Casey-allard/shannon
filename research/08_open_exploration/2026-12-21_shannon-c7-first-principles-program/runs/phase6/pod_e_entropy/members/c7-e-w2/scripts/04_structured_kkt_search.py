"""Phase 6 (1): systematic structured-support KKT search at s=3/5, n=2 and n=3.

Screening: numeric KKT solve W_SS p=m1; accept p>0 and off-support slack>=-1e-9.
All accepted supports are re-solved EXACTLY over Q, checked positivity/offslack,
and TRMI/RENYI(3/2) are evaluated with 70-digit Decimal / float.
Families:
 n=2: all unions of point-group B2 orbits (1024); all unions of cosets of each
      elementary translation line subgroup; all supports size <=3; 5000 random
      size-4 supports; single-state perturbations +/-1 of known S20; full V.
 n=3: all single-state additions/removals around p* (S87), S62, S65; random
      unions of point-group orbits (500); random unions of cosets of translation
      lines (300); random subsets (300); full V.
"""
import itertools, json, math, re, sys, time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verification_lib import neighbors, kkt_solve, stats
HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
S = F(3, 5); s = float(S)

def Wmat(n):
    W1 = np.zeros((7, 7))
    for i in range(7): W1[i, i] = 1; W1[i, (i + 1) % 7] = s; W1[i, (i - 1) % 7] = s
    W = W1
    for _ in range(n - 1): W = np.kron(W, W1)
    return W

def kkt_numeric(W, supp, tol=1e-9):
    Slist = list(supp); k = len(Slist)
    if k == 0: return None
    Wss = W[np.ix_(Slist, Slist)]
    A = np.zeros((k + 1, k + 1)); b = np.zeros(k + 1)
    A[:k, :k] = Wss; A[:k, k] = -1.0; A[k, :k] = 1.0; b[k] = 1.0
    try: sol = np.linalg.solve(A, b)
    except np.linalg.LinAlgError: return None
    ps = sol[:k]; m = sol[k]
    if ps.min() <= 1e-11: return None
    pf = np.zeros(W.shape[0]); pf[Slist] = ps
    Wp = W @ pf
    outside = [i for i in range(W.shape[0]) if i not in set(Slist)]
    if outside and (Wp[outside] - m).min() < -tol: return None
    return m

def add_candidate(supp, tag, n, nbr, accepted, seen):
    key = tuple(sorted(supp))
    if key in seen: return
    seen.add(key)
    sol = kkt_solve(n, S, list(key), nbr)
    if sol is None: return
    if sol["min_off_support_slack"] is not None and sol["min_off_support_slack"] < 0: return
    st = stats(n, S, sol["p"], nbr)
    if st.get("TRMI_ratio_Delta_over_I_over_n") is None: return
    st.update({"support": list(key), "support_size": len(key),
               "m_exact": str(sol["m"]), "m_float": float(sol["m"]),
               "on_support_max_residual": str(sol["on_support_max_residual"]),
               "off_support_min_slack": (str(sol["min_off_support_slack"]) if sol["min_off_support_slack"] is not None else None),
               "tag": tag})
    accepted.append(st)

def orbits_of_group(n, gens):
    N = 7 ** n
    ws = [tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n)) for idx in range(N)]
    idx = {w: i for i, w in enumerate(ws)}
    unseen = set(range(N)); orbs = []
    while unseen:
        i = next(iter(unseen)); orb = {i}; frontier = [i]
        while frontier:
            u = frontier.pop()
            w = ws[u]
            for g in gens:
                w2 = tuple((w[t] + g[t]) % 7 for t in range(n))
                v = idx[w2]
                if v not in orb: orb.add(v); frontier.append(v)
        orbs.append(sorted(orb)); unseen -= orb
    return orbs

def point_group_orbits(n):
    N = 7 ** n
    ws = [tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n)) for idx in range(N)]
    idx = {w: i for i, w in enumerate(ws)}
    perms = []
    for perm in itertools.permutations(range(n)):
        for signs in itertools.product((1, -1), repeat=n):
            p = np.zeros(N, dtype=int)
            for i, w in enumerate(ws):
                p[i] = idx[tuple((signs[k] * w[perm[k]]) % 7 for k in range(n))]
            perms.append(p)
    unseen = set(range(N)); orbs = []
    while unseen:
        i = next(iter(unseen)); orb = {int(p[i]) for p in perms}
        orbs.append(sorted(orb)); unseen -= orb
    return orbs

out = {"s": "3/5", "n2": {}, "n3": {}}
rng = np.random.default_rng(20261226)

# ================= n=2 =================
n = 2; N = 49; W = Wmat(2); nbr = neighbors(2)[2]
accepted = []; seen = set(); t0 = time.time()
# point-group union supports
pg = point_group_orbits(2)
print("n2 point-group orbit sizes", [len(o) for o in pg], flush=True)
for mask in range(1, 1 << len(pg)):
    supp = []
    for j in range(len(pg)):
        if mask >> j & 1: supp += pg[j]
    if kkt_numeric(W, supp) is not None:
        add_candidate(supp, "pg_union", 2, nbr, accepted, seen)
# translation line coset unions (all 8 projective lines)
lines = []
for a in range(7):
    for b in range(7):
        if a == 0 and b == 0: continue
        # canonical line
        if next((x for x in range(1, 7) if (a * x) % 7 in (0, 1) or (b * x) % 7 in (0, 1)), None) is None: pass
        g = tuple((a * 1, b * 1))
        # use representative with first nonzero=1
        if a != 0:
            inv = pow(a, -1, 7); key = (1, (b * inv) % 7)
        else:
            key = (0, 1)
        if key not in lines: lines.append(key)
for line in lines:
    gens = [line]
    orbs = orbits_of_group(2, gens)
    # orbs should be 7 cosets of size7
    for mask in range(1, 1 << len(orbs)):
        supp = []
        for j in range(len(orbs)):
            if mask >> j & 1: supp += orbs[j]
        if kkt_numeric(W, supp) is not None:
            add_candidate(supp, f"line_union_{line}", 2, nbr, accepted, seen)
# all supports size <=3
for k in [1, 2, 3]:
    for supp in itertools.combinations(range(N), k):
        if kkt_numeric(W, list(supp)) is not None:
            add_candidate(supp, f"small_{k}", 2, nbr, accepted, seen)
# random size4 supports
for t in range(3000):
    supp = sorted(rng.choice(N, size=4, replace=False).tolist())
    if kkt_numeric(W, supp) is not None:
        add_candidate(supp, "random4", 2, nbr, accepted, seen)
# known S20 perturbations and full
n2dat = json.loads((ROOT / "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
S20 = min(n2dat, key=lambda e: abs(e["s"] - 0.6))["support"]
for tag, base in [("S20", S20)]:
    add_candidate(base, tag, 2, nbr, accepted, seen)
    for x in base:
        add_candidate([v for v in base if v != x], tag + "_rem", 2, nbr, accepted, seen)
    for x in range(N):
        if x not in base: add_candidate(base + [x], tag + "_add", 2, nbr, accepted, seen)
add_candidate(list(range(N)), "full", 2, nbr, accepted, seen)

out["n2"] = {"n_tested_exact_KKT": len(accepted),
             "n_TRMI_violations": sum(1 for r in accepted if not r["TRMI_holds"]),
             "min_TRMI_ratio": min((r["TRMI_ratio_Delta_over_I_over_n"] for r in accepted), default=None),
             "min_ratio_support": min(accepted, key=lambda r: r["TRMI_ratio_Delta_over_I_over_n"]) if accepted else None,
             "support_size_distribution": {str(k): sum(1 for r in accepted if r["support_size"] == k) for k in sorted(set(r["support_size"] for r in accepted))},
             "time": time.time() - t0}
print("n2 done: exactKKT", len(accepted), "viol", out["n2"]["n_TRMI_violations"], "min", out["n2"]["min_TRMI_ratio"], "time", out["n2"]["time"], flush=True)

# ================= n=3 =================
n = 3; N = 343; W = Wmat(3); nbr = neighbors(3)[2]
accepted3 = []; seen3 = set(); t0 = time.time()
# load known supports p*, S62, S65
import ast
prior = ROOT / "research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
tree = ast.parse(prior.read_text()); S87 = N87 = None
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id == "S87": S87 = ast.literal_eval(node.value)
        if node.targets[0].id == "N87": N87 = ast.literal_eval(node.value)
w6 = (ROOT / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S62 = json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`', w6, re.S).group(1))
S65 = json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`', w6, re.S).group(1))
bases = [("pstar", S87), ("S62", S62), ("S65", S65)]
for name, base in bases:
    add_candidate(base, name, 3, nbr, accepted3, seen3)
    for x in base:
        supp = [v for v in base if v != x]
        if kkt_numeric(W, supp) is not None:
            add_candidate(supp, name + "_rem", 3, nbr, accepted3, seen3)
    for x in range(N):
        if x not in base:
            supp = base + [x]
            if kkt_numeric(W, supp) is not None:
                add_candidate(supp, name + "_add", 3, nbr, accepted3, seen3)
print("n3 base perturbations done exact", len(accepted3), "time", time.time() - t0, flush=True)
# random point-group orbit unions (sample masks)
pg3 = point_group_orbits(3)
print("n3 pg orbits", len(pg3), "sizes", [len(o) for o in pg3], flush=True)
for t in range(400):
    mask = rng.integers(0, 2, size=len(pg3))
    supp = []
    for j in range(len(pg3)):
        if mask[j]: supp += pg3[j]
    if not supp: continue
    if len(supp) > 250: continue
    if kkt_numeric(W, supp) is not None:
        add_candidate(supp, "pg_union_random", 3, nbr, accepted3, seen3)
# translation line cosets random unions (lines in Z7^3; sample 30 lines)
lines3 = []
while len(lines3) < 30:
    v = tuple(int(x) for x in rng.integers(0, 7, size=3))
    if v == (0, 0, 0): continue
    if v not in lines3: lines3.append(v)
for line in lines3:
    orbs = orbits_of_group(3, [line])
    for t in range(8):
        picks = rng.integers(0, 2, size=len(orbs))
        supp = []
        for j in range(len(orbs)):
            if picks[j]: supp += orbs[j]
        if not supp: continue
        if kkt_numeric(W, supp) is not None:
            add_candidate(supp, "line_union_random", 3, nbr, accepted3, seen3)
# random subsets
for t in range(200):
    k = int(rng.integers(3, 150))
    supp = sorted(rng.choice(N, size=min(k, N), replace=False).tolist())
    if kkt_numeric(W, supp) is not None:
        add_candidate(supp, "random_subset", 3, nbr, accepted3, seen3)
add_candidate(list(range(N)), "full", 3, nbr, accepted3, seen3)
out["n3"] = {"n_tested_exact_KKT": len(accepted3),
             "n_TRMI_violations": sum(1 for r in accepted3 if not r["TRMI_holds"]),
             "min_TRMI_ratio": min((r["TRMI_ratio_Delta_over_I_over_n"] for r in accepted3), default=None),
             "min_ratio_support": min(accepted3, key=lambda r: r["TRMI_ratio_Delta_over_I_over_n"]) if accepted3 else None,
             "support_size_distribution": {str(k): sum(1 for r in accepted3 if r["support_size"] == k) for k in sorted(set(r["support_size"] for r in accepted3))},
             "time": time.time() - t0}
print("n3 done: exactKKT", len(accepted3), "viol", out["n3"]["n_TRMI_violations"], "min", out["n3"]["min_TRMI_ratio"], "time", out["n3"]["time"], flush=True)
out["summary"] = {"total_exact_KKT": len(accepted) + len(accepted3),
                  "total_TRMI_violations": out["n2"]["n_TRMI_violations"] + out["n3"]["n_TRMI_violations"],
                  "note": "structured-support KKT search at s=3/5; all accepted points exact rational over Q, off-support slack>=0. No global claim."}
(OUT / "04_structured_kkt_search.json").write_text(json.dumps(out, indent=2, default=str))
print("wrote", OUT / "04_structured_kkt_search.json", out["summary"], flush=True)
