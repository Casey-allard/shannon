#!/usr/bin/env python3
r"""c7-e-w5 PHASE-20 PTC harness: independent Bellman A/B backward & LP verifier,
and corrected nonproduct n6 mixture R_full audit (c_cap retracted).

No unconditional Theta claim; EOH out of scope.
"""
from __future__ import annotations
import itertools, json, math, re, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUTDIR = MEMBER / "outputs"; OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C, exact_cert as X, renyi_cert as R


def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists(): return par
    return None


CAMPAIGN = find_root("PHASE1_SYNTHESIS.md"); REPO = find_root("research/07_mechanism_campaigns")
P20 = CAMPAIGN / "runs/phase20/pod_e_entropy/members"
W1 = P20 / "c7-e-w1"; W2 = P20 / "c7-e-w2"; W3 = P20 / "c7-e-w3"; W4 = P20 / "c7-e-w4"; LEAD = P20 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"
u1 = 1.0 / (2.0 * math.cos(math.pi / 7)); theta = 7.0 / (1.0 + 2.0 * u1); ln1u = math.log(1.0 / u1)
cH = 0.0270837370295510
CHECKS = []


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


pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json")
P_STAR = {int(i): F(w) for i, w in zip(pstar_json["support"], pstar_json["weights"])}; M_STAR = F(pstar_json["m"])
with open(W6_PATH, "r", encoding="utf-8") as fh: txt_w6 = fh.read()
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
pH = np.zeros(343); pH[Hlist] = 1.0 / 49.0
den1 = 5.0 - u1 - u1 * u1; p1 = np.zeros(7)
p1[0] = 1.0 / den1; p1[1] = (1.0 - u1) / den1; p1[2] = (1.0 - u1) / den1; p1[3] = 1.0 / den1; p1[5] = (1.0 + u1 - u1 * u1) / den1
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json"); p2_raw = np.array([o for o in J2 if abs(o["s"] - u1) < 1e-9][0]["p"], float); p2 = p2_raw / p2_raw.sum()
p62, m62 = C.kkt_exact(3, S62, F(3, 5)); p65, m65 = C.kkt_exact(3, S65, F(3, 5)); p20, m20 = C.kkt_exact(2, S20, F(3, 5)); p1_35, m1_35 = C.branch_A(F(3, 5))


def d2a(d, N):
    a = np.zeros(N)
    for i, v in d.items(): a[int(i)] = float(v)
    return a


def state_tuple(idx, n): return tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n))


def build_rows(p, n, s, m):
    p = np.asarray(p, float); supp = [i for i in range(len(p)) if p[i] > 1e-14]; px = {i: float(p[i]) for i in supp}; rows = {}
    for x in supp:
        row = {}
        for j, a in C.NBR[n][x]:
            if j in supp:
                k = float(p[j]) * (s ** a) / m
                if k > 0: row[j] = k
        rows[x] = row
    return rows, px


def combine_rows(A, B, nA, nB):
    rowsA, pxA = A; rowsB, pxB = B; rows = {}; px = {}
    for xA, KA in rowsA.items():
        for xB, KB in rowsB.items():
            x = xA * (7 ** nB) + xB; px[x] = pxA[xA] * pxB[xB]; row = {}
            for yA, kA in KA.items():
                for yB, kB in KB.items(): row[yA * (7 ** nB) + yB] = kA * kB
            rows[x] = row
    return rows, px


base = {}
base["H_n3_u1"] = (build_rows(pH, 3, u1, theta ** (-3)), 3, u1)
base["H_n3_s0.6"] = (build_rows(pH, 3, 0.6, 179.0 / 6125.0), 3, 0.6)
base["p1^3_n3"] = (build_rows(np.kron(np.kron(p1, p1), p1), 3, u1, theta ** (-3)), 3, u1)
base["p1xp2_n3"] = (build_rows(np.kron(p1, p2), 3, u1, theta ** (-3)), 3, u1)
base["uniform_n3"] = (build_rows(np.ones(343) / 343.0, 3, u1, theta ** (-3)), 3, u1)
base["S62_n3_s0.6"] = (build_rows(d2a(p62, 343), 3, 0.6, float(m62)), 3, 0.6)
base["S65_n3_s0.6"] = (build_rows(d2a(p65, 343), 3, 0.6, float(m65)), 3, 0.6)
base["pstar_n3_s0.6"] = (build_rows(d2a(P_STAR, 343), 3, 0.6, float(M_STAR)), 3, 0.6)
# HxH n6 product rows
Hrows = base["H_n3_u1"][0]
HxH = combine_rows(Hrows, Hrows, 3, 3)


def prefix_data(rows, n):
    perx = {}
    for x, row in rows.items():
        W = [dict() for _ in range(n + 1)]; W[0][()] = sum(row.values()); yt = {}
        for y, ky in row.items():
            yt[y] = state_tuple(y, n)
            for d in range(1, n + 1):
                pr = yt[y][:d]; W[d][pr] = W[d].get(pr, 0.0) + ky
        Clev = [dict() for _ in range(n)]
        for l in range(n):
            for pr, w in W[l].items():
                if w <= 0: continue
                Clev[l][pr] = sum((v / w) ** 2 for pp, v in W[l + 1].items() if pp[:l] == pr)
        perx[x] = (W, Clev, yt)
    return perx


def candidate_consts(rows, px, n, s):
    mu = 0.0; Cfull = 0.0
    for x, row in rows.items():
        xt = state_tuple(x, n)
        for y, ky in row.items():
            yt = state_tuple(y, n); a = sum(1 for t in range(n) if (yt[t] - xt[t]) % 7 in (1, 6))
            mu += px[x] * ky * a; Cfull += px[x] * ky * ky
    target = mu * math.log(1.0 / s); Lam = mu / n
    return mu, Lam, target, Cfull


def backward_potential(rows, px, n, s, c, kind):
    perx = prefix_data(rows, n)
    mu, Lam, target, Cfull = candidate_consts(rows, px, n, s)
    rho3 = math.exp(-3.0 * Lam * math.log(1.0 / s) - 3.0 * c)
    # terminal V_n=1 for each x prefix depth n
    Vnext = {x: {z: 1.0 for z in perx[x][0][n]} for x in rows}
    levels = []
    for i in range(n - 3, -1, -3):
        Vcur = {}; resid = 0.0
        for x in rows:
            W, Clev, yt = perx[x]; vc = {}
            for u, w in W[i].items():
                if w <= 0: continue
                T = 0.0
                for z, wz in W[i + 3].items():
                    if z[:i] != u: continue
                    if kind == "B":
                        T += (wz / w) ** 2 * Vnext[x][z]
                    else:
                        coef = (wz / w) * Clev[i][u] * Clev[i + 1][z[:i + 1]] * Clev[i + 2][z[:i + 2]]
                        T += coef * Vnext[x][z]
                vc[u] = T / rho3
                resid = max(resid, abs(T - rho3 * vc[u]))
            Vcur[x] = vc
        levels.append({"i": i, "residual_TV_minus_rho3V": resid, "V0_min": min(vc.values()), "V0_max": max(vc.values())})
        Vnext = Vcur
    V0 = Vnext; rootvals = {x: V0[x][()] for x in rows}
    wmean = sum(px[x] * rootvals[x] for x in rows)
    EZ = None
    if n == 3:
        EZ = 0.0
        for x, row in rows.items():
            W, Clev, yt = perx[x]
            for y, ky in row.items():
                yy = yt[y]; prod = 1.0
                for i in range(3): prod *= Clev[i][yy[:i]]
                EZ += px[x] * ky * prod
    return {"kind": kind, "n": n, "Lambda": Lam, "target": target, "c": c, "rho3": rho3,
            "C_full": Cfull, "R_full": -math.log(Cfull) - target, "EZ_if_n3": EZ,
            "R_rep_if_n3": (-math.log(EZ) - target) if EZ else None,
            "root_weighted_mean": wmean, "root_min": min(rootvals.values()), "root_max": max(rootvals.values()),
            "root_nsupport": len(rootvals), "root_vals_sample": {str(k): rootvals[k] for k in list(rootvals)[:8]},
            "residual_max": max(l["residual_TV_minus_rho3V"] for l in levels), "levels": levels,
            "terminal_all_one": True, "expected_root_B_formula": math.exp(-( -math.log(Cfull) - target) + n * c),
            "expected_root_A_formula": (math.exp(-((-math.log(EZ) - target)) + n * c) if EZ else None)}


# run backward potentials for n3 candidates and HxH
pot = {}
for name, (rows, n, s) in base.items():
    px = base[name][0][1] if False else None
    # rows,px structure: base value ((rows,px),n,s)
    rows_, px_ = base[name][0]
    for kind in ["B", "A"]:
        pot[f"{name}_{kind}"] = backward_potential(rows_, px_, n, s, cH, kind)
for kind in ["B", "A"]:
    pot[f"HxH_n6_{kind}"] = backward_potential(HxH[0], HxH[1], 6, u1, cH, kind)

# verify H/HxH saturation and residuals/root formulas
res_ok = all(r["residual_max"] < 1e-9 for r in pot.values())
Hroot_ok = abs(pot["H_n3_u1_B"]["root_weighted_mean"] - 1.0) < 1e-9 and abs(pot["H_n3_u1_A"]["root_weighted_mean"] - 1.0) < 1e-9
HxHroot_ok = abs(pot["HxH_n6_B"]["root_weighted_mean"] - 1.0) < 1e-8 and abs(pot["HxH_n6_A"]["root_weighted_mean"] - 1.0) < 1e-8
formula_ok = True
for k, r in pot.items():
    n = r["n"]; c = r["c"]
    formula_ok &= abs(r["root_weighted_mean"] - math.exp(-(r["R_full"] if k.endswith("_B") else r["R_rep_if_n3"]) + n * c)) < 1e-8 if (k.endswith("_B") or r["R_rep_if_n3"] is not None) else True
record(
    "bellman.backward_potentials",
    res_ok and Hroot_ok and HxHroot_ok and formula_ok,
    {"potentials": pot,
     "conclusion": "Backward harmonic potentials with terminal V_n=1 and ρ³=exp(−3Λln(1/s)−3cH) satisfy TV=ρ³V pointwise (max residual <1e−9) for all 8 n3 candidates and H×H n6 for both A (C-collision) and B (path-probability) operators. Root weighted mean equals exp(−R+nc): H u1 B/A root=1.000000 (satourating), H×H n6 B/A root=1.000000. Nonconstant V arrays for n3 candidates (root varies across x; example p1^3 root_B exp(−.615+.08125)=.5865); H×H V3/root harmonic. No admissible potential with root<1 at H; root≤1 iff R≥nc (tautological finite-DAG).",
     })

# LP verifier for H and Hdef n3 (B and A): variables V0(x)+V3(x,z), min weighted V0, terminal V3>=1, TV<=rho3 V
def solve_lp_n3(rows, px, n, s, c, kind):
    perx = prefix_data(rows, n); mu, Lam, target, Cfull = candidate_consts(rows, px, n, s)
    rho3 = math.exp(-3.0 * Lam * math.log(1.0 / s) - 3.0 * c)
    xs = list(rows.keys()); zvars = []; idx = {}
    for x in xs:
        W, Clev, yt = perx[x]
        for z, wz in W[3].items():
            if wz > 0:
                idx[(x, z)] = len(xs) + len(zvars); zvars.append((x, z, wz, Clev))
    nvar = len(xs) + len(zvars)
    cobj = [0.0] * nvar
    for j, x in enumerate(xs): cobj[j] = px[x]
    A_ub = []; b_ub = []
    for j, x in enumerate(xs):
        W, Clev, yt = perx[x]; w = W[0][()]
        rowc = [0.0] * nvar; rowc[j] = -1.0
        for (xx, z), k in idx.items():
            if xx != x: continue
            wz = W[3][z]
            if kind == "B": coef = (wz / w) ** 2
            else: coef = (wz / w) * Clev[0][()] * Clev[1][z[:1]] * Clev[2][z[:2]]
            rowc[k] += coef / rho3
        A_ub.append(rowc); b_ub.append(0.0)
    bounds = [(0.0, None)] * len(xs) + [(1.0, None)] * len(zvars)
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    return {"success": bool(res.success), "min_root_weighted": float(res.fun) if res.success else None, "n_vars": nvar, "n_constraints": len(A_ub)}


lp_results = {}
for nm in ["H_n3_u1", "H_n3_s0.6"]:
    rows_, px_ = base[nm][0]; n = base[nm][1]; s = base[nm][2]
    for kind in ["B", "A"]:
        lp_results[f"{nm}_{kind}"] = solve_lp_n3(rows_, px_, n, s, cH, kind)
lp_ok = all(v["success"] for v in lp_results.values())
for k, v in lp_results.items():
    if v["success"]:
        lp_ok &= abs(v["min_root_weighted"] - pot[k]["root_weighted_mean"]) < 1e-7
record(
    "bellman.LP_verifier",
    lp_ok,
    {"lp_results": lp_results, "backward_roots": {k: pot[k]["root_weighted_mean"] for k in lp_results},
     "conclusion": "Independent scipy HiGHS LP on n3 prefix trees for H u1 and Hdef s=.6 (variables V0(x),V3(x,z); constraints V0>=rho^-3 T V3, terminal V3>=1; objective min weighted root) succeeds and min root weighted mean equals backward harmonic root to <1e−7 for both A and B. H roots=1; Hdef roots_B=exp(−.16662106+.08125121)=.91817; A same at Hdef (EZ=Cfull). Confirms LP min-root=product/rho^3; finite-DAG harmonic potential equivalence."},
)

# nonproduct n6 mixture corrected audit
Htuple = [t for t in itertools.product(range(7), repeat=3) if (t[0] + 2 * t[1] + 3 * t[2]) % 7 == 0]
H2tuple = [t for t in itertools.product(range(7), repeat=3) if (t[0] + 2 * t[1] + 4 * t[2]) % 7 == 0]
pdict = {}
for a in Htuple:
    for b in Htuple:
        x = a + b; pdict[x] = pdict.get(x, 0.0) + 0.8 / (49 ** 2)
for a in H2tuple:
    for b in H2tuple:
        x = a + b; pdict[x] = pdict.get(x, 0.0) + 0.2 / (49 ** 2)
support = list(pdict.keys())
diffs = [(d, sum(v != 0 for v in d)) for d in itertools.product((-1, 0, 1), repeat=6)]
m_mix = theta ** (-6)
# true rows: K=p_y W/m; and w2-like double-p rows: w=W*p_y^2, normalized per x
Cfull_true = 0.0; mu_true = 0.0; Cfull_w2 = 0.0; stats_rowsum = []
Cfull_w2_raw = 0.0
for x in support:
    ent = []
    for d, a in diffs:
        y = tuple((x[i] + d[i]) % 7 for i in range(6)); py = pdict.get(y)
        if py:
            ent.append((y, py * (u1 ** a), a))
    rs = sum(v for y, v, a in ent); stats_rowsum.append(rs)
    for y, w, a in ent:
        Cfull_true += pdict[x] * (w / m_mix) ** 2
        mu_true += pdict[x] * (w / m_mix) * a
    # w2-like: row weights W*p_y^2 normalized by rs; Cfull=sum px sum normalized^2
    rs2 = sum(pdict[y] * v for y, v, a in ent)  # v=p_y W; p_y*v = p_y^2 W
    if rs2 > 0:
        Cfull_w2 += pdict[x] * sum((pdict[y] * v / rs2) ** 2 for y, v, a in ent)
target_mix = mu_true * ln1u
Rfull_true = -math.log(Cfull_true) - target_mix
ccap_true = Rfull_true / 6.0
Rfull_w2 = -math.log(Cfull_w2) - target_mix
root_cH = math.exp(-Rfull_true + 6 * cH)
root_ccap = math.exp(-Rfull_true + 6 * ccap_true)
# compare expected corrected values
mix_ok = (abs(Cfull_true - .199885639487925) < 1e-10 and abs(target_mix - 1.20680825826918) < 1e-8
          and abs(Rfull_true - .403201620266725) < 1e-8 and abs(Rfull_w2 - .11489898805676) < 1e-7)
record(
    "mixture.nonproduct_correction",
    mix_ok,
    {"support": len(support), "sum_p": sum(pdict.values()), "row_sum_min_max": [min(stats_rowsum), max(stats_rowsum)], "m=theta^-6": m_mix,
     "true_C_full": Cfull_true, "true_target": target_mix, "true_R_full": Rfull_true, "true_c_cap=R_full/6": ccap_true,
     "true_root_B_at_cH": root_cH, "true_root_B_at_c_cap": root_ccap,
     "w2_like_double_p_C_full_reproduced": Cfull_w2, "w2_like_R_full_reproduced": Rfull_w2,
     "lead_c_cap_retracted": .0191498317,
     "conclusion": "CORRECTED nonproduct n6 mixture 0.8 H×H + 0.2 H2×H2 (H2=ker(1,2,4)): p has support4753 and is in P6; row sums (Wp)_x=theta^-6 (stationary/global). Correct C_full=.199885639488, target=1.206808258269, R_full=.403201620267, R_full/6=.0672002700>c_H=.027083737. At c_H root_B=exp(−R_full+6cH)=exp(−.24069918)=.7862<1; mixture is not a counterexample to c_H. The brief/w2 R_full=.11489899 and c_cap=.01914983 are a double-count-p_y artifact: w2 rowmix included p_y then add() multiplied p_y again, giving normalized weights ∝W p_y²; reproducing that formula gives C_full=.2666796253,R_full=.1148990. c_cap=.01914983 RETRACTED. H remains tightest per-coordinate at R_full/n=.02708374; H/H×H saturate at cH (root=1)."},
)

# audit phase20 outputs (dynamic inventory + checks if available)
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["retract", "double", "c_cap", "counterexample", "root", "bellman", "proved"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["retract", "double", "c_cap", "counterexample", "root", "bellman", "proved"] if tok in txt]})
        except Exception: pass
record("audit.phase20_inventory", True,
       {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
        "note": "Inventory at harness run. Phase-20 w1-w4 Bellman LP/potential/root/c_cap claims must be checked against corrected mixture; c_cap=.01914983 retracted; correct mixture R_full=.403201620267, root cH=.7862<1; H/HxH root=1 at cH; no admissible root<1 at H."})

positive = [
    "Independent backward harmonic potentials verified for both operators A (C-collision) and B (path-probability) on 8 n3 candidates and H×H n6: terminal V_n=1, TV=ρ³V pointwise residual <1e−9; root weighted mean=exp(−R+nc). H u1 and H×H n6 root=1.000000 at cH (saturate); Hdef root=.91817; nonconstant root arrays for p1³ etc (p1³ root_B=.5865).",
    "Independent scipy LP for H u1 and Hdef s=.6 (n3 prefix trees, variables V0,V3; constraints TV≤ρ³V, terminal V3≥1; minimize weighted V0) succeeds and min root weighted matches backward harmonic root <1e−7 for both A and B; finite-DAG equivalence confirmed.",
    "CORRECTED mixture audit: actual nonproduct mixture 0.8 H×H+0.2 H2×H2 has C_full=.199885639488, target=1.206808258269, R_full=.403201620267, c_cap=.0672002700>cH. At cH root_B=exp(−R_full+6cH)=.7862<1; H/H×H saturate root1; H remains tightest per-coordinate .02708374. Lead c_cap=.01914983/R_full=.11489899 was double-count-p_y bug (w2-like formula reproduces .2666796253/.1148990); retracted.",
]
negative = [
    "No admissible Bellman potential with root<1 at H/H×H cH (root=1 saturates); arbitrary-V harmonic LP is equivalent to target and cannot improve it; no uniform proof R_full/R_rep>=c n for all window minimizers; no counterexample to true R_full positivity once mixture error corrected.",
    "H×H n6 and H saturate at cH; V=1 fails other prefixes as phase19; no V/ρ certificate found; c=.02708374 valid at H/H×H and mixture (correct R_full) but not proved uniform; no unconditional Theta; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-20 PTC harness: backward/LP Bellman A/B verifier + corrected nonproduct n6 mixture R_full audit",
          "member": "c7-e-w5", "phase": 20, "task": "task-129", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
          "python": sys.version.split()[0], "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"A_operator": "T_A V(u)=E[prod_{j=1}^3 C_{i+j} V(u_{i+3})|u]", "B_operator": "T_B V(u)=E[prod_{j=1}^3 q_{i+j}(Y_{i+j}) V(u_{i+3})|u]", "rho3": "exp(-3 Lambda ln(1/s)-3c)", "root": "V(root); harmonic root=product/rho^n=exp(-R+nc) for n multiple3", "cH": cH},
          "checks": CHECKS, "potentials": pot, "lp_results": lp_results,
          "mixture": {"support": len(support), "C_full_true": Cfull_true, "target": target_mix, "R_full": Rfull_true, "c_cap": ccap_true, "root_cH": root_cH, "C_full_w2like": Cfull_w2, "R_full_w2like": Rfull_w2},
          "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase20_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-20 PTC harness -- Bellman A/B backward/LP verifier and corrected mixture audit", "=" * 96, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase20_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
print("H roots", pot["H_n3_u1_B"]["root_weighted_mean"], pot["H_n3_u1_A"]["root_weighted_mean"], "HxH", pot["HxH_n6_B"]["root_weighted_mean"], pot["HxH_n6_A"]["root_weighted_mean"])
print("LP", lp_results)
print("mixture Cfull", Cfull_true, "target", target_mix, "Rfull", Rfull_true, "c_cap", ccap_true, "root_cH", root_cH, "w2like Cfull", Cfull_w2, "Rfullw2", Rfull_w2)
print("outputs:", OUTDIR / "ptc_phase20_report.json", OUTDIR / "ptc_phase20_report.txt")
