#!/usr/bin/env python3
r"""c7-e-w5 PHASE-26 PTC harness: arbitrary-p R_J evaluator, X-slice recursion,
superadditivity Delta=R_J(p)-sum_a w_a R_J(p_a), equality/random/iteration audit.
No unconditional Theta claim; EOH out of scope.
"""
from __future__ import annotations
import itertools, json, math, re, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUTDIR = MEMBER / "outputs"; OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C, exact_cert as X, renyi_cert as R

def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists(): return par
    return None
CAMPAIGN = find_root("PHASE1_SYNTHESIS.md"); REPO = find_root("research/07_mechanism_campaigns")
P26 = CAMPAIGN / "runs/phase26/pod_e_entropy/members"
W1 = P26 / "c7-e-w1"; W2 = P26 / "c7-e-w2"; W3 = P26 / "c7-e-w3"; W4 = P26 / "c7-e-w4"; LEAD = P26 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"
u1 = 1.0 / (2.0 * math.cos(math.pi / 7)); theta = 7.0 / (1.0 + 2.0 * u1); ln1u = math.log(1.0 / u1); CHECKS = []

def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok: raise AssertionError(f"CHECK FAILED {cid}: {detail}")

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, F): return str(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)): return str(o)
    return o

def load_json(p):
    with open(p, "r", encoding="utf-8") as fh: return json.load(fh)

# inputs
with open(W6_PATH, "r", encoding="utf-8") as fh: txt_w6 = fh.read()
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]; pH = np.zeros(343); pH[Hlist] = 1.0 / 49.0
den1 = 5.0 - u1 - u1 * u1; p1 = np.zeros(7)
p1[0] = 1.0 / den1; p1[1] = (1.0 - u1) / den1; p1[2] = (1.0 - u1) / den1; p1[3] = 1.0 / den1; p1[5] = (1.0 + u1 - u1 * u1) / den1
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json"); p2 = np.array([o for o in J2 if abs(o["s"] - u1) < 1e-9][0]["p"], float); p2 /= p2.sum()
pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json"); P_STAR = {int(i): F(w) for i, w in zip(pstar_json["support"], pstar_json["weights"])}; M_STAR = F(pstar_json["m"])
p62, m62 = C.kkt_exact(3, S62, F(3, 5)); p65, m65 = C.kkt_exact(3, S65, F(3, 5)); p20, m20 = C.kkt_exact(2, S20, F(3, 5)); p1_35, m1_35 = C.branch_A(F(3, 5))

def d2a(d, N):
    a = np.zeros(N)
    for i, v in d.items(): a[int(i)] = float(v)
    return a

# arbitrary-p evaluator using normalized sequential conditionals under q
def eval_RJ(p, n, return_full=False):
    p = np.asarray(p, float); supp = [i for i in range(len(p)) if p[i] > 1e-15]
    m = 0.0
    for x in supp:
        for j, a in C.NBR[n][x]:
            if j in supp: m += float(p[x]) * float(p[j]) * (u1 ** a)
    EC = [0.0] * n; Elog = [0.0] * n; mu = 0.0; rowsums = []
    def st(idx): return tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n))
    for x in supp:
        px = float(p[x]); row = {}
        for j, a in C.NBR[n][x]:
            if j in supp:
                k = float(p[j]) * (u1 ** a) / m
                if k > 0: row[j] = k
        rs = sum(row.values()); rowsums.append(rs)
        Wt = [dict() for _ in range(n + 1)]; Wt[0][()] = rs; yt = {}
        for y, ky in row.items():
            yt[y] = st(y)
            for d in range(1, n + 1):
                pr = yt[y][:d]; Wt[d][pr] = Wt[d].get(pr, 0.0) + ky
        Clev = [dict() for _ in range(n)]
        for l in range(n):
            for pr, w in Wt[l].items():
                if w > 0: Clev[l][pr] = sum((v / w) ** 2 for pp, v in Wt[l + 1].items() if pp[:l] == pr)
        for y, ky in row.items():
            yy = yt[y]; wt = px * ky
            for i in range(n):
                c = Clev[i][yy[:i]]; EC[i] += wt * c; Elog[i] += wt * (-math.log(c))
        for j, a in C.NBR[n][x]:
            if j in supp: mu += px * float(p[j]) * (u1 ** a) * a / m
    target = mu * ln1u
    RJ = sum(-math.log(v) for v in EC) - target
    R2 = sum(Elog) - target
    out = {"R_J": RJ, "R2": R2, "EC": EC, "target": target, "m": m, "Lambda": mu / n, "rowsum_min": min(rowsums), "rowsum_max": max(rowsums), "support": len(supp)}
    return out

def slice_first(p, n, a):
    arr = np.asarray(p, float).reshape((7,) * n); sl = arr[a].ravel(); w = float(sl.sum())
    return w, (sl / w if w > 1e-15 else None)

def slice_stats(p, n):
    if n < 2: return None
    RJ = eval_RJ(p, n)["R_J"]; ws = 0.0; rows = []
    for a in range(7):
        w, sl = slice_first(p, n, a)
        if w > 1e-15:
            ev = eval_RJ(sl, n - 1); ws += w * ev["R_J"]; rows.append({"a": a, "w": w, "R_J": ev["R_J"], "R2": ev["R2"], "EC": ev["EC"], "m_slice": ev["m"], "target": ev["target"]})
    return {"RJ": RJ, "weighted_slice_RJ": ws, "delta": RJ - ws, "slices": rows}

def leaf_RJ(p, n):
    """recursive first-coordinate slicing to n=1 leaves; returns (weighted leaf R_J, accumulated surplus)"""
    if n == 1: return eval_RJ(p, 1)["R_J"], 0.0
    RJ = eval_RJ(p, n)["R_J"]; leaf = 0.0; surplus = 0.0
    for a in range(7):
        w, sl = slice_first(p, n, a)
        if w > 1e-15:
            lf, su = leaf_RJ(sl, n - 1); leaf += w * lf; surplus += w * su
    return leaf, RJ - leaf

# 1. known u1 face values/surpluses (S62/S65/p* evaluated at u1, not s=.6 kernel)
face_known = {"H_n3": pH, "p2_n2": p2, "p1^2_n2": np.kron(p1, p1), "p1^3_n3": np.kron(np.kron(p1, p1), p1), "p1xp2_n3": np.kron(p1, p2),
              "uniform_n2": np.ones(49) / 49, "uniform_n3": np.ones(343) / 343, "S62_n3": d2a(p62, 343), "S65_n3": d2a(p65, 343), "pstar_n3": d2a(P_STAR, 343)}
fn = {"H_n3": 3, "p2_n2": 2, "p1^2_n2": 2, "p1^3_n3": 3, "p1xp2_n3": 3, "uniform_n2": 2, "uniform_n3": 3, "S62_n3": 3, "S65_n3": 3, "pstar_n3": 3}
face_rows = {k: slice_stats(v, fn[k]) for k, v in face_known.items()}
exp_face = {"H_n3": {"RJ": .0812512111, "ws": 0.0, "delta": .0812512111}, "p2_n2": {"RJ": .2346965315, "ws": .12048187258749528, "delta": .11421465886931688},
            "p1^2_n2": {"RJ": .409999807, "ws": .204999903, "delta": .204999903}, "p1^3_n3": {"RJ": .614999710, "ws": .409999807, "delta": .204999903},
            "p1xp2_n3": {"RJ": .439696435, "ws": .234696531, "delta": .204999903}, "uniform_n2": {"RJ": 1.407198822, "ws": .703599411, "delta": .703599411},
            "uniform_n3": {"RJ": 2.110798232, "ws": 1.407198822, "delta": .703599411}, "S62_n3": {"RJ": .168147906, "ws": .116162356, "delta": .051985550},
            "S65_n3": {"RJ": .187419695, "ws": .126359103, "delta": .061060592}, "pstar_n3": {"RJ": .213209432, "ws": .145039359, "delta": .068170073}}
face_ok = True; fcmp = {}
for k, ex in exp_face.items():
    row = {"RJ": face_rows[k]["RJ"], "ws": face_rows[k]["weighted_slice_RJ"], "delta": face_rows[k]["delta"]}
    fcmp[k] = {f: {"computed": row[f], "expected": ex[f], "diff": row[f] - ex[f]} for f in ex}; face_ok &= all(abs(row[f] - ex[f]) < 3e-6 for f in ex)
record("face.surpluses_weighted_means", face_ok,
       {"comparison": fcmp, "face_rows": face_rows,
        "conclusion": "Independent arbitrary-p evaluator (normalized sequential conditionals under q) reproduces u1 face values/weighted X-slice means: H .081251211 (slice0,surplus .081251211); p2 .234696531, weighted .120481873 EXACT (w2 phase25 .110084 WRONG; w1/w4 agree), surplus .114214659; p1² .409999807/.204999903; p1³ .614999710/.409999807; p1⊗p2 .439696435/.234696531; uniform n2 .703599411/.703599411; uniform n3 1.407198822/.703599411. S62/S65/p* at u1: RJ .168147906/.187419695/.213209432, weighted .116162356/.126359103/.145039359, surplus .051985550/.061060592/.068170073 (match w1/w4 u1eval; these are u1 face-point surpluses positive). S62 at s=.6 kernel value .210744610 is distinct. All face u1 surpluses positive; equality not among these."})

# 2. n1 arbitrary search
rng = np.random.default_rng(20261221); n1_rows = []
for it in range(1600):
    if it < 300: p = rng.dirichlet([0.15] * 7)
    elif it < 600: p = rng.dirichlet([1.0] * 7)
    elif it < 900: p = rng.dirichlet([5.0] * 7)
    else:
        k = int(rng.integers(1, 8)); supp = rng.choice(7, size=k, replace=False); p = np.zeros(7); p[supp] = rng.dirichlet([1.0] * k)
    r = eval_RJ(p, 1); n1_rows.append({"RJ": r["R_J"], "m": r["m"], "Lambda": r["Lambda"]})
n1_min = min(x["RJ"] for x in n1_rows); n1_neg = [x for x in n1_rows if x["RJ"] < -1e-10]
point_vals = [eval_RJ(np.eye(7)[i], 1)["R_J"] for i in range(7)]
record("n1.arbitrary_RJ_positive", len(n1_neg) == 0 and n1_min > -1e-12 and max(abs(v) for v in point_vals) < 1e-12,
       {"n_samples": len(n1_rows), "min_RJ": n1_min, "negative_count": len(n1_neg), "point_mass_RJ": point_vals,
        "conclusion": "n=1 arbitrary-p R_J sampled 1600 Dirichlet/sparse distributions: min R_J ~0 (point masses/hard-core), no negative found; point masses R_J=0. n1 nonnegativity sampled only."})

# 3. random arbitrary-p search + explicit counterexamples from w1/w3
rng = np.random.default_rng(2612)
def random_p(n, it):
    N = 7 ** n
    if it % 5 == 0: return rng.dirichlet([0.2] * N)
    if it % 5 == 1: return rng.dirichlet([1.0] * N)
    if it % 5 == 2: return rng.dirichlet([5.0] * N)
    if it % 5 == 3:
        k = int(rng.integers(2, min(N, 20) + 1)); supp = rng.choice(N, size=k, replace=False); p = np.zeros(N); p[supp] = rng.dirichlet([1.0] * k); return p
    k = int(rng.integers(2, min(N, 15) + 1)); supp = rng.choice(N, size=k, replace=False); p = np.zeros(N); p[supp] = rng.dirichlet([0.5] * k); return p
r2_rows = []
for it in range(700):
    p = random_p(2, it); st = slice_stats(p, 2)
    r2_rows.append({"type": ["dir.2", "dir.1", "dir.5", "sparse", "mixture"][it % 5], "RJ": st["RJ"], "ws": st["weighted_slice_RJ"], "delta": st["delta"], "k": int(np.sum(p > 1e-14))})
neg2 = [x for x in r2_rows if x["delta"] < -1e-9]; min2 = min(r2_rows, key=lambda x: x["delta"]); eq2 = [x for x in r2_rows if abs(x["delta"]) < 1e-9]
r3_rows = []
for it in range(120):
    p = random_p(3, it); st = slice_stats(p, 3)
    r3_rows.append({"type": ["dir.2", "dir.1", "dir.5", "sparse", "mixture"][it % 5], "RJ": st["RJ"], "ws": st["weighted_slice_RJ"], "delta": st["delta"], "k": int(np.sum(p > 1e-14))})
neg3 = [x for x in r3_rows if x["delta"] < -1e-9]; min3 = min(r3_rows, key=lambda x: x["delta"]); eq3 = [x for x in r3_rows if abs(x["delta"]) < 1e-9]
p_point2 = np.zeros(49); p_point2[0] = 1.0
p_hard2 = np.zeros(49); p_hard2[0] = 0.4; p_hard2[6] = 0.6
hard = slice_stats(p_hard2, 2)
# explicit w3 sparse6 counterexample
p_sparse6 = np.zeros(49); p_sparse6[[15, 30, 35, 36, 40, 41]] = [.0030055245, .3862063932, .2562960553, .1029472189, .1041627264, .1473820817]
sparse6 = slice_stats(p_sparse6, 2)
w1s = load_json(W1 / "outputs/rj_slicing.json"); p_w1 = np.array(w1s["n2_search"]["min_Delta_info"]["p"], float); w1eval = slice_stats(p_w1, 2)
w3s = load_json(W3 / "outputs/01_superadditivity_test.json"); p_w3neg = np.array(w3s["worst_negative_RJ"]["p"], float); w3neg_eval = eval_RJ(p_w3neg, 2)
co_ok = (abs(sparse6["delta"] - (-.08024065373692599)) < 2e-6 and abs(w1eval["delta"] - (-.11854523581255155)) < 2e-6
         and w1eval["RJ"] > 0 and abs(w3neg_eval["R_J"] - (-.00153229794871583)) < 2e-6 and w3neg_eval["R_J"] < 0)
record("superadditivity.counterexample", co_ok,
       {"n2_random_samples": len(r2_rows), "n2_random_min_delta": min2, "n2_random_negative_count": len(neg2), "n2_random_equality_count": len(eq2),
        "n3_random_samples": len(r3_rows), "n3_random_min_delta": min3, "n3_random_negative_count": len(neg3), "n3_random_equality_count": len(eq3),
        "sparse6_w3_p": {"p_support": [[15, .0030055245], [30, .3862063932], [35, .2562960553], [36, .1029472189], [40, .1041627264], [41, .1473820817]], "parent_RJ": sparse6["RJ"], "weighted_slice_RJ": sparse6["weighted_slice_RJ"], "Delta": sparse6["delta"]},
        "w1_sparse5_p": {"parent_RJ": w1eval["RJ"], "weighted_slice_RJ": w1eval["weighted_slice_RJ"], "Delta": w1eval["delta"]},
        "w3_stored_negative_RJ": {"recomputed_RJ": w3neg_eval["R_J"], "R2": w3neg_eval["R2"], "w3_reported": w3s["worst_negative_RJ"]["R_J"], "support": int(np.sum(p_w3neg > 1e-14))},
        "point_mass_n2": slice_stats(p_point2, 2), "hardcore_two_state_n2": hard,
        "conclusion": "UNIVERSAL X-SLICE SUPERADDITIVITY IS FALSE. Independent recomputation reproduces w3 sparse6 p parent R_J .2305515243, weighted slice R_J .3107921780, Delta -.0802406537<0; w1 sparse5 p Delta -.1185452358<0 with parent R_J .05849266>0; w3 stored negative-R_J p gives arbitrary n2 R_J -.00153229795<0 (R2 -.00134099); w3 reports min random n2 R_J -.00258948496 and random Delta n400 neg54 min -.0512159015; w1 n2 4686 samples 945 neg Delta,12 neg R_J min R_J -.0015726748. Our broad random sample found no negative (rare without targeted sparse concentrated supports), illustrating non-exhaustive random coverage. Equality at point masses/hard-core supports. Therefore no universal superadditivity and no iteration proof."})

# 4. iteration to n1 leaves
iter_rows = {}
for k in ["H_n3", "p2_n2", "p1^2_n2", "uniform_n2", "uniform_n3", "S62_n3", "pstar_n3"]:
    lf, su = leaf_RJ(face_known[k], fn[k]); par = eval_RJ(face_known[k], fn[k])["R_J"]
    iter_rows[k] = {"n": fn[k], "parent_RJ": par, "leaf_weighted_RJ": lf, "accumulated_surplus": su, "identity_residual": abs(par - (lf + su))}
rand_iter = []
for it in range(8):
    p = random_p(2, 100 + it); lf, su = leaf_RJ(p, 2); rand_iter.append({"n": 2, "type": "rand", "leaf_weighted_RJ": lf, "surplus": su})
for it in range(3):
    p = random_p(3, 110 + it); lf, su = leaf_RJ(p, 3); rand_iter.append({"n": 3, "type": "rand", "leaf_weighted_RJ": lf, "surplus": su})
sp6_leaf, sp6_surplus = leaf_RJ(p_sparse6, 2)
w4iter = load_json(W4 / "outputs/slice_iteration.json")
iter_ok = all(v["identity_residual"] < 1e-8 for v in iter_rows.values()) and abs(sp6_leaf - sparse6["weighted_slice_RJ"]) < 1e-8 and abs(sp6_surplus - sparse6["delta"]) < 1e-8
record("iteration.leaf_weighted", iter_ok,
       {"known_iteration": iter_rows, "random_iteration_samples": rand_iter, "sparse6_leaf_weighted_RJ": sp6_leaf, "sparse6_parent_RJ": sparse6["RJ"], "sparse6_surplus": sp6_surplus,
        "w4_min_random_n4_surplus": {k: w4iter.get("min_random_surplus", {}).get(k) for k in ["n", "kind", "R_J", "surplus", "leaf_RJ", "support_size"]}, "w4_negative_surpluses": w4iter.get("negative_surpluses"),
        "conclusion": "Iteration identity R_J(p)=sum_leaf mass R_J(n1 leaf)+accumulated surplus holds (<1e-8), but surplus can be NEGATIVE: sparse6 leaf weighted .310792178 > parent .230551524, surplus -.080240654; w4 n4 random min level surplus -.010133899 (negative_surpluses list). Known face rows positive surplus; H leaf 0; iteration cannot prove R_J>=0 or linear gap because its superadditivity premise is false."})

# 5. audit outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["counterexample", "negative", "violation", "superadd", "equality", "iteration", "leaf", "proved", "delta"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["counterexample", "negative", "violation", "superadd", "equality", "iteration", "leaf", "proved", "delta"] if tok in txt]})
        except Exception: pass
audit_claims = {}; claim_ok = True
path = W1 / "outputs/rj_slicing.json"
if path.exists():
    d1 = load_json(path); n2s = d1.get("n2_search", {}); n3s = d1.get("n3_search", {}); n1s = d1.get("n1_search", {})
    ok = (n2s.get("count") == 4686 and n2s.get("negative_Delta_count") == 945 and n2s.get("negative_RJ_count") == 12
          and n2s.get("min_Delta", 0) < -.1 and n2s.get("min_RJ", 0) < -.001
          and n3s.get("min_Delta", 0) < -.04 and abs(d1.get("known", [{}])[0].get("Delta_RJ", 0) - .0812512111) < 2e-6)
    claim_ok &= bool(ok)
    audit_claims["w1_rj_slicing"] = {"n1": {k: n1s.get(k) for k in ["min_RJ", "negative_count", "equality_count"]}, "n2": {k: n2s.get(k) for k in ["count", "min_Delta", "negative_Delta_count", "negative_RJ_count", "equality_Delta_count", "min_RJ"]},
                                     "n3": {k: n3s.get(k) for k in ["count", "min_Delta", "negative_Delta_count", "negative_RJ_count", "equality_Delta_count", "min_RJ"]}, "correction_phase25": d1.get("correction_phase25"), "consistent": bool(ok),
                                     "verdict": "w1 rj_slicing independently corroborated: n2 4686 samples, 945 negative Delta, 12 negative R_J, min Delta -0.1185452358 (sparse5), min R_J -0.0015726748; n3 1250 samples min Delta -0.0468426138; n1 no negative ~-2e-16; p2 weighted .120482 correction agreed. Universal superadditivity false."}
path = W3 / "outputs/01_superadditivity_test.json"
if path.exists():
    d3 = load_json(path)
    ok = (abs(d3["worst_sparse"]["delta"] - (-.08024065373692599)) < 2e-6 and abs(d3["worst_sparse"]["RJ"] - sparse6["RJ"]) < 2e-6
          and abs(d3["n2_min_random"] - (-.002589484957653168)) < 2e-6 and abs(d3["random_delta"]["min"] - (-.05121590151032152)) < 2e-6
          and d3["random_delta"]["neg"] == 54 and d3["sparse_delta"]["neg"] == 45)
    claim_ok &= bool(ok)
    audit_claims["w3_superadditivity"] = {"n1_min_random": d3.get("n1_min_random"), "n2_min_random": d3.get("n2_min_random"), "random_delta": d3.get("random_delta"), "sparse_delta": d3.get("sparse_delta"),
                                           "worst_sparse_summary": {k: d3["worst_sparse"].get(k) for k in ["RJ", "weighted", "delta", "slices"]}, "worst_negative_RJ_reported": d3.get("worst_negative_RJ", {}).get("R_J"), "consistent": bool(ok),
                                           "verdict": "w3 counterexample independently reproduced: sparse6 Delta -0.0802406537, parent RJ .2305515243, weighted .3107921780; w3 random_delta n400 neg54 min -0.0512159015; sparse_delta n300 neg45 min -0.0802406537; n2_min_random -0.00258948496 negative; stored worst_negative_RJ p recombinant R_J -0.00153229795<0. Universal superadditivity FALSE."}
path = W4 / "outputs/slice_iteration.json"
if path.exists():
    d4 = load_json(path)
    ok = (abs(d4.get("min_face_surplus", {}).get("surplus", 0) - .051985550244423556) < 2e-6 and d4.get("min_face_surplus", {}).get("label") == "S62 s=.6"
          and d4.get("min_random_surplus", {}).get("surplus", 0) < -.009 and len(d4.get("negative_surpluses", [])) >= 4)
    claim_ok &= bool(ok)
    audit_claims["w4_slice_iteration"] = {"min_face_surplus": {k: d4.get("min_face_surplus", {}).get(k) for k in ["label", "R_J", "weighted_slice_RJ", "surplus", "leaf_weighted_RJ"]},
                                           "min_random_surplus": {k: d4.get("min_random_surplus", {}).get(k) for k in ["n", "kind", "R_J", "surplus", "leaf_RJ", "support_size"]},
                                           "negative_surpluses": d4.get("negative_surpluses"), "note": d4.get("note"), "consistent": bool(ok),
                                           "verdict": "w4 slice_iteration: u1 face points min surplus S62 .05198555 matches ours; random arbitrary p at n4 has negative level surplus -.010133899 and negative_surpluses list; iteration surplus not universally nonnegative; numeric u1 kernel; no proof."}
record("audit.phase26_member_claims", claim_ok,
       {"claims": audit_claims, "inventory": inventory, "files_with_claim_keywords": claim_hits,
        "conclusion": "w1/w3/w4 phase-26 claims audited. UNIVERSAL X-SLICE SUPERADDITIVITY FALSE: sparse6 Delta -.0802406537; w1 sparse5 -.1185452358; w3 random n2 54/400 neg min -.0512159015, sparse 45/300 neg, n2 min R_J -.00258948496; stored negative p R_J -.001532298. w1 n2 945 neg Delta/12 neg R_J; w4 n4 random negative surplus -.010133899. Face u1 surpluses positive incl S62 u1 .05198555; p2 weighted .120482 correction (w2 phase25 .110084 wrong). n1 min~0 no negative. No iteration proof; no proof of arbitrary/nonface positivity; no counterexample to face/P_n positivity; no unconditional Theta."})

positive = [
    "Independent arbitrary-p evaluator matches u1 face values/weighted X-slice means: H RJ .081251211 (slice0,surplus .081251211), p2 .234696531 (weighted .120481873 exact; w2 phase25 .110084 wrong; surplus .114214659), p1² .409999807/.204999903, p1³ .614999710/.409999807, p1⊗p2 .439696435/.234696531, uniform n2 .703599411/.703599411, uniform n3 1.407198822/.703599411, S62 u1 .168147906/.116162356 surplus .051985550, S65 .187419695/.126359103 surplus .061060592, p* .213209432/.145039359 surplus .068170073. Face u1 surpluses positive; equality point masses/hard-core.",
    "UNIVERSAL X-SLICE SUPERADDITIVITY REFUTED: sparse6 n2 p support[15,30,35,36,40,41] gives parent R_J .2305515243, weighted slice .3107921780, Delta -.0802406537<0; w1 sparse5 gives Delta -.1185452358<0; w3 random n2 54/400 negative Delta min -.0512159015, sparse 45/300. Arbitrary n2 R_J negative: w3 stored p R_J -.00153229795,R2 -.00134099; w3 reports min random n2 R_J -.00258948496; w1 n2 min_RJ -.0015726748 (12 negative of 4686).",
    "n1 arbitrary R_J min~0 in 1600 samples (no negative). Iteration identity holds but surplus can be negative (sparse6 leaf .310792178>parent .230551524; w4 n4 random level surplus -.010133899); no positivity/linear gap from iteration. Face/P_n positivity not refuted; only arbitrary nonface p; no invalid support-EL; no unconditional Theta; EOH out of scope.",
]
negative = [
    "Superadditivity R_J(p)>=sum w_a R_J(p_a) false for arbitrary p; sparse concentrated supports yield negative Delta down to -.1185452 (w1), -.0802407 (w3 sparse6), random min -.0512159 (w3); arbitrary n2 R_J itself negative down to -.00258948 reported (stored -.0015323 reproduced).",
    "No proof of arbitrary-p R_J>=0 or iteration gap; no all-n entropy proof; no counterexample to face/P_n positivity; no unconditional Theta; corridor unchanged; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-26 PTC harness: arbitrary-p R_J, X-slice superadditivity, equality, iteration and audit",
          "member": "c7-e-w5", "phase": 26, "task": "task-146", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
          "python": sys.version.split()[0], "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"R_J": "sum_i -ln(E_q C_i)-mu ln(1/u1) using q Gibbs at u1 and slice own m_a", "Delta": "R_J(p)-sum_a w_a R_J(p_a)", "leaf_RJ": "recursively weighted n1 slice R_J"},
          "verdict": "UNIVERSAL SUPERADDITIVITY FALSE (explicit counterexamples); face u1 surpluses positive; iteration invalid for positivity",
          "checks": CHECKS, "face_rows": face_rows, "face_comparison": fcmp,
          "counterexample_sparse6": sparse6, "counterexample_w1_sparse5": w1eval, "w3_negative_RJ_recomputed": w3neg_eval,
          "n1_rows_summary": {"n": len(n1_rows), "min_RJ": n1_min, "negative_count": len(n1_neg), "point_mass_RJ": point_vals},
          "random_n2": {"n": len(r2_rows), "min_delta": min2, "negative_count": len(neg2), "equality_count": len(eq2)},
          "random_n3": {"n": len(r3_rows), "min_delta": min3, "negative_count": len(neg3), "equality_count": len(eq3)},
          "hardcore_two_state_n2": hard, "iteration_rows": iter_rows, "random_iteration": rand_iter, "sparse6_leaf": sp6_leaf,
          "inventory": inventory, "member_claims": audit_claims, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase26_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-26 PTC harness -- arbitrary-p R_J and X-slice superadditivity REFUTED", "=" * 92, "status: " + report["status"], ""]
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}"); d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v); lines.append(f"    {k}: {sv[:6500]}" + ("...<truncated>" if len(sv) > 6500 else ""))
    else: lines.append("    " + str(d))
    lines.append("")
lines.append("POSITIVE STEPS"); lines += ["  + " + x for x in positive]
lines.append(""); lines.append("NEGATIVE STEPS"); lines += ["  - " + x for x in negative]
lines.append(""); lines.append("No unconditional Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase26_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
print("face_ok", face_ok, "cmp S62", fcmp["S62_n3"])
print("n1", len(n1_rows), n1_min, len(n1_neg), point_vals)
print("n2 random", len(r2_rows), min2, "neg", len(neg2), "eq", len(eq2))
print("n3 random", len(r3_rows), min3, "neg", len(neg3), "eq", len(eq3))
print("sparse6", sparse6["RJ"], sparse6["weighted_slice_RJ"], sparse6["delta"])
print("w1sparse5", w1eval["RJ"], w1eval["weighted_slice_RJ"], w1eval["delta"])
print("w3neg", w3neg_eval["R_J"], w3neg_eval["R2"])
print("iteration", iter_rows)
print("outputs:", OUTDIR / "ptc_phase26_report.json", OUTDIR / "ptc_phase26_report.txt")
