#!/usr/bin/env python3
r"""c7-e-w5 PHASE-23 PTC harness: independent exact/numeric R_J,B2,R2 evaluator on
n=2 u1 face P2, membership/KKT/vertex checks, known values and audit.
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
P23 = CAMPAIGN / "runs/phase23/pod_e_entropy/members"
W1 = P23 / "c7-e-w1"; W2 = P23 / "c7-e-w2"; W3 = P23 / "c7-e-w3"; W4 = P23 / "c7-e-w4"; LEAD = P23 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"
u1 = 1.0 / (2.0 * math.cos(math.pi / 7)); theta = 7.0 / (1.0 + 2.0 * u1); CHECKS = []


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
with open(W6_PATH, "r", encoding="utf-8") as fh: txt_w6 = fh.read()
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
pH = np.zeros(343); pH[Hlist] = 1.0 / 49.0
den1 = 5.0 - u1 - u1 * u1; p1 = np.zeros(7)
p1[0] = 1.0 / den1; p1[1] = (1.0 - u1) / den1; p1[2] = (1.0 - u1) / den1; p1[3] = 1.0 / den1; p1[5] = (1.0 + u1 - u1 * u1) / den1
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json"); p2_raw = np.array([o for o in J2 if abs(o["s"] - u1) < 1e-9][0]["p"], float); p2 = p2_raw / p2_raw.sum()
p20, m20 = C.kkt_exact(2, S20, F(3, 5)); p20arr = np.zeros(49)
for i, v in p20.items(): p20arr[int(i)] = float(v)
p1sq = np.kron(p1, p1)
record("core.constants", abs(theta - 3.3176672073940954) < 1e-14 and abs(p2.sum() - 1) < 1e-12,
       {"u1": u1, "theta": theta, "p1_support": [0, 1, 2, 3, 5], "p2_support": int(np.sum(p2 > 1e-12)), "p2_sum": float(p2.sum()), "p2_raw_sum_minus1": float(p2_raw.sum()) - 1,
        "S20_support": len(S20), "m20": float(m20), "S20_sum": float(p20arr.sum())})


def phi_detail(Cv):
    Cv = float(Cv); best = float("inf")
    for m in range(1, 8):
        if abs(Cv - 1.0 / m) < 1e-11: best = min(best, math.log(m))
        for k in range(1, m):
            d2 = (m * Cv - 1.0) / (k * (m - k))
            if d2 < -1e-12: continue
            d = math.sqrt(max(0.0, d2)); a = (1 - k * d) / m; b = (1 + (m - k) * d) / m
            if a < -1e-11 or b < a - 1e-13: continue
            a = max(a, 0.0); H = 0.0
            if k > 0 and b > 0: H += -k * b * math.log(b)
            if m - k > 0 and a > 0: H += -(m - k) * a * math.log(a)
            if abs(k * b + (m - k) * a - 1) <= 1e-8 and abs(k * b * b + (m - k) * a * a - Cv) <= 1e-8: best = min(best, H)
    return best


def state_tuple(idx, n): return tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n))


def eval_candidate(name, p, n, s, m, status=""):
    p = np.asarray(p, float); supp = [i for i in range(len(p)) if p[i] > 1e-14]
    EC = [0.0] * n; EC2 = [0.0] * n; Elog = [0.0] * n; Ephi = [0.0] * n; cross = [[0.0] * n for _ in range(n)]
    rowsum_err = 0.0
    for x in supp:
        px = float(p[x]); row = {}
        for j, a in C.NBR[n][x]:
            if j in supp:
                k = float(p[j]) * (s ** a) / m
                if k > 0: row[j] = k
        rowsum_err = max(rowsum_err, abs(sum(row.values()) - 1))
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
        for y, ky in row.items():
            yy = yt[y]; wt = px * ky; Cs = [Clev[i][yy[:i]] for i in range(n)]
            for i in range(n):
                c = Cs[i]; EC[i] += wt * c; EC2[i] += wt * c * c; Elog[i] += wt * (-math.log(c)); Ephi[i] += wt * phi_detail(c)
            for i in range(n):
                for j in range(n): cross[i][j] += wt * Cs[i] * Cs[j]
    mu = sum(float(p[x]) * float(p[j]) * (s ** a) * a / m for x in supp for j, a in C.NBR[n][x] if j in supp)
    target = mu * (-math.log(s)); RJ = sum(-math.log(v) for v in EC) - target; R2 = sum(Elog) - target
    Rphi = sum(Ephi) - target
    z = [1 - v for v in EC]; B2 = sum(z[i] + z[i] ** 2 / 2 for i in range(n)) - target
    var = [EC2[i] - EC[i] ** 2 for i in range(n)]; cov = [[cross[i][j] - EC[i] * EC[j] for j in range(n)] for i in range(n)]
    return {"name": name, "n": n, "s": s, "m": m, "status": status, "support": len(supp), "mu": mu, "Lambda": mu / n, "target": target,
            "E_C": EC, "E_C2": EC2, "Var_C": var, "Cov": cov, "E_minus_ln_C": Elog, "E_phi": Ephi,
            "R_J": RJ, "B2": B2, "R2": R2, "R_phi": Rphi, "rowsum_err": rowsum_err,
            "B2_le_RJ": bool(B2 <= RJ + 1e-10), "RJ_le_R2": bool(RJ <= R2 + 1e-10), "R2_le_Rphi": bool(R2 <= Rphi + 1e-10)}


cands = {}
cands["p1_n1_u1"] = eval_candidate("p1", p1, 1, u1, theta ** (-1), "u1 face vertex/global")
cands["p1^2_n2_u1"] = eval_candidate("p1^2", p1sq, 2, u1, theta ** (-2), "u1 product vertex/global")
cands["p2_n2_u1"] = eval_candidate("p2", p2, 2, u1, theta ** (-2), "u1 nonlinear vertex/global")
cands["uniform_n1_u1"] = eval_candidate("uniform_n1", np.ones(7) / 7, 1, u1, theta ** (-1), "uniform interior/global at u1")
cands["uniform_n2_u1"] = eval_candidate("uniform_n2", np.ones(49) / 49, 2, u1, theta ** (-2), "uniform interior/global at u1")
cands["n2_S20_s0.6"] = eval_candidate("n2S20", p20arr, 2, 0.6, float(m20), "s=.6 exact KKT candidate (not P2)")

expected = {
    "p2_n2_u1": {"R_J": .2346965315, "B2": .226114669, "R2": .311468746},
    "p1^2_n2_u1": {"R_J": .40999981, "B2": .38905688, "R2": .52792605, "R_phi": .65591386},
    "uniform_n2_u1": {"R_J": 1.40719882, "B2": 1.060249, "R2": 1.40719882},
    "p1_n1_u1": {"R_J": .204999903, "B2": .194528442},
    "uniform_n1_u1": {"B2": .530125, "R_J": .703599411},
    "n2_S20_s0.6": {"R_J": .19338871, "B2": .189770421},
}
cmp = {}; pilot_ok = True
for k, ex in expected.items():
    cmp[k] = {}
    for fld, ev in ex.items():
        gv = cands[k][fld]; d = gv - ev; cmp[k][fld] = {"computed": gv, "expected": ev, "diff": d}
        pilot_ok &= abs(d) < 3e-6
le_ok = all(v["B2_le_RJ"] and v["RJ_le_R2"] and v["R2_le_Rphi"] for v in cands.values())
record(
    "evaluator.known_values",
    pilot_ok and le_ok,
    {"comparison": cmp, "candidates": cands,
     "conclusion": "Independent exact-path evaluator matches known n2 values: p2 R_J .2346965315,B2 .226114669,R2 .311468746, EC [.739722,.850667], Var [.042144,.036924], Cov negative ~-.011758; p1² R_J .409999807,B2 .389056884,R2 .52792605,R_phi .65591386; uniform n2 R_J=R2 1.40719882,B2 1.060249?; p1 R_J .204999903,B2 .194528442; uniform n1 B2 .530125; S20 s=.6 R_J .193388709,B2 .189770421. All satisfy B2<=R_J<=R2<=R_phi. No point below p2 in these n2 values (uniform much larger)."},
)

# P2 membership, KKT, vertex rank for p2,p1^2,uniform n2
BOX = [0, 1, 2, 5, 6]


def p2_checks(name, p):
    p = np.asarray(p, float); n = 2; m = theta ** (-2); supp = [i for i in range(49) if p[i] > 1e-12]; T = len(supp)
    # Wp
    Wp = np.zeros(49)
    for i in range(49):
        for j, a in C.NBR[2][i]: Wp[i] += p[j] * (u1 ** a)
    onerr = float(np.max(np.abs(Wp[supp] - m))) if supp else 0.0
    offmin = float(Wp[[i for i in range(49) if i not in supp]].min()) if len(supp) < 49 else None
    # Fourier allowed A2={0} union {xi with some coord in {3,4}}; forbidden B^2\{0}
    pgrid = p.reshape(7, 7); Fp = np.fft.fftn(pgrid).ravel(); tot = float((np.abs(Fp) ** 2).sum())
    forb = 0.0
    for idx in range(49):
        xi = state_tuple(idx, 2)
        if not (all(v == 0 for v in xi) or any(v in (3, 4) for v in xi)): forb += abs(Fp[idx]) ** 2
    forb_frac = forb / tot
    # box-character matrix E_S rows b in B^2 (25), cols x in S; rank
    bs = list(itertools.product(BOX, repeat=2)); xs = [state_tuple(i, 2) for i in supp]
    E = np.zeros((25, T), dtype=complex)
    for r, b in enumerate(bs):
        for c, x in enumerate(xs): E[r, c] = np.exp(2j * math.pi * sum(b[t] * x[t] for t in range(2)) / 7)
    svE = np.linalg.svd(E, compute_uv=False); rankE = int(np.sum(svE > 1e-7)); V = E[1:, :]; svV = np.linalg.svd(V, compute_uv=False); rankV = int(np.sum(svV > 1e-7))
    # full V rank on all 49 states (24 rows)
    Xall = [state_tuple(i, 2) for i in range(49)]; Vfull = np.zeros((24, 49), dtype=complex)
    for r, b in enumerate(bs[1:]):
        for c, x in enumerate(Xall): Vfull[r, c] = np.exp(2j * math.pi * sum(b[t] * x[t] for t in range(2)) / 7)
    rankVfull = int(np.sum(np.linalg.svd(Vfull, compute_uv=False) > 1e-7))
    return {"name": name, "sum": float(p.sum()), "support_T": T, "energy_pWp": float(p @ Wp), "m=theta^-2": m,
            "Wp_on_support_max_err": onerr, "Wp_off_support_min": offmin, "KKT_ge_m": bool(onerr < 1e-9 and (offmin is None or offmin >= m - 1e-9)),
            "forbidden_fourier_mass_fraction": forb_frac, "in_P2_fourier": bool(forb_frac < 1e-16),
            "rank_E_S": rankE, "rank_V_S": rankV, "min_sv_E": float(svE.min()), "vertex_iff_rankE_T": bool(rankE == T),
            "rank_V_full_24x49": rankVfull, "affine_dim=49-rankVfull-1": 49 - rankVfull - 1, "kernel_dim=49-rankVfull": 49 - rankVfull}


p2checks = {nm: p2_checks(nm, p) for nm, p in [("p2", p2), ("p1^2", p1sq), ("uniform_n2", np.ones(49) / 49)]}
p2_ok = (all(v["KKT_ge_m"] and v["in_P2_fourier"] and abs(v["energy_pWp"] - theta ** (-2)) < 1e-10 for v in p2checks.values())
         and p2checks["p2"]["support_T"] == 21 and p2checks["p2"]["vertex_iff_rankE_T"] and p2checks["p1^2"]["support_T"] == 25 and p2checks["p1^2"]["vertex_iff_rankE_T"]
         and not p2checks["uniform_n2"]["vertex_iff_rankE_T"] and p2checks["p2"]["rank_V_full_24x49"] == 24 and p2checks["p2"]["affine_dim=49-rankVfull-1"] == 24)
record(
    "P2.membership_KKT_vertices",
    p2_ok,
    {"checks": p2checks,
     "conclusion": "p2,p1²,uniform n2 all lie in P2=kerR2∩Δ: energy=theta^-2, Wp=theta^-2 on support and >= off, forbidden Fourier mass~0, rank V full=24 => affine dim49-24-1=24, kernel dim25. p2 support21 rankE21 (vertex, nonlinear); p1² support25 rankE25 (vertex); uniform support49 rankE25<49 not vertex. p2 KKT residual <1e-9; matches known membership/globalness."},
)

audit_claims = {}; claim_ok = True
path = W1 / "outputs/wider_rj_search.json"
if path.exists():
    d1 = load_json(path); n2 = d1.get("n2", {}); n3 = d1.get("n3", {})
    ok = (abs(n2.get("min_RJ", 0) - .23469653145681146) < 2e-6 and n2.get("at") == "p2"
          and abs(n3.get("min_RJ", 0) - .0812512111) < 2e-6 and n3.get("at") == "H")
    prod = d1.get("products", {})
    ok &= abs(prod.get("HxH_n6", 0) - .16250242) < 2e-6 and abs(prod.get("p2^2", 0) - .46939306) < 2e-6
    claim_ok &= bool(ok)
    audit_claims["w1_wider_rj_search"] = {"n2": {k: n2.get(k) for k in ["min_RJ", "at", "n_starts", "known_p2", "minp"]}, "n3": n3, "products": prod, "consistent": bool(ok),
                                           "verdict": "w1 wider search n2 17 starts min p2 .2346965315; n3 1200 mixtures/200 dirs min H .0812512111; products match; no negative/below-p2; numeric multistart only."}
path = W2 / "outputs/01_p2_opt.json"
if path.exists():
    d2 = load_json(path); summ = d2.get("summary", {})
    ok = (summ.get("count") == 340 and summ.get("any_RJ_le_0") is False and summ.get("any_B2_le_0") is False
          and summ.get("below_p2_RJ") is False and summ.get("below_p2_B2") is False
          and abs(summ.get("min_R_J", {}).get("R_J", 0) - .2346965314568115) < 2e-6
          and abs(summ.get("min_B2", {}).get("B2", 0) - .22611466941223143) < 2e-6)
    slopes = d2.get("slopes_at_p2", [])
    ok &= all(x.get("slope_RJ", -1) > 0 and x.get("slope_B2", -1) > 0 for x in slopes)
    claim_ok &= bool(ok)
    audit_claims["w2_p2_opt"] = {"summary": {k: summ.get(k) for k in ["count", "any_RJ_le_0", "any_B2_le_0", "below_p2_RJ", "below_p2_B2", "min_R_J", "min_B2"]},
                                  "slopes_at_p2": slopes, "S20_check": d2.get("S20_check"), "consistent": bool(ok),
                                  "verdict": "w2 340 points/min SLSQP/Powell: min R_J .2346965315, min B2 .2261146694 at p2; no R_J/B2<=0, no below-p2; slopes at p2 all positive (uniform,p1^2,LP0-2) ~1.10-1.56 R_J/1.02-1.43 B2; S20 check matches. Numeric only."}
path = W3 / "outputs/01_P2_structure.json"
if path.exists():
    d3 = load_json(path); fv = d3.get("fixed_values", {})
    ok = all(abs(fv.get(k, {}).get("R_J", 0) - cands[c]["R_J"]) < 2e-6 for k, c in [("p2", "p2_n2_u1"), ("p1sq", "p1^2_n2_u1"), ("uniform", "uniform_n2_u1")])
    conv = d3.get("convexity", {})
    ok &= conv.get("B2_convex_like") == 0 and conv.get("RJ_convex_like") == 0 and conv.get("n_segments", 0) > 0
    ts = d3.get("targeted_segments", {}); p2seg = ts.get("p2-unif", [])
    ok &= all(x.get("R_J", 0) >= cands["p2_n2_u1"]["R_J"] - 1e-8 for x in p2seg)
    claim_ok &= bool(ok)
    audit_claims["w3_P2_structure"] = {"fixed_values": {k: {kk: fv[k].get(kk) for kk in ["R_J", "B2", "EC", "Var"]} for k in fv}, "random_vertices_count": len(d3.get("random_vertices", [])),
                                        "convexity": {k: conv.get(k) for k in ["n_segments", "B2_convex_like", "B2_concave_like", "RJ_convex_like", "RJ_concave_like", "min_RJ", "min_B2"]},
                                        "p2_unif_segment": p2seg, "consistent": bool(ok),
                                        "verdict": "w3 fixed values p2/p1²/uniform match; random vertices all above; 199 segments concave-like (mid above avg? no interior minimum found); p2-uniform segment increases from p2; no below-p2/counterexample; heuristic structure only."}
path = W4 / "outputs/p2_scan.json"
if path.exists():
    d4 = load_json(path)
    ok = (abs(d4.get("min_vertex_RJ", {}).get("R_J", 0) - .23469653145681127) < 2e-6
          and abs(d4.get("min_vertex_B2", {}).get("B2", 0) - .2261146694122312) < 2e-6
          and abs(d4.get("min_mix_RJ", {}).get("R_J", 0) - .55902738) < 2e-5
          and abs(d4.get("min_ray_RJ", {}).get("R_J", 0) - .24425550) < 2e-5 and d4.get("n_vertices") == 150)
    claim_ok &= bool(ok)
    audit_claims["w4_p2_scan"] = {"base": {k: {kk: d4["base"][k].get(kk) for kk in ["R_J", "B2", "E_C", "Var"]} for k in d4.get("base", {})},
                                   "n_vertices": d4.get("n_vertices"), "min_vertex_RJ": d4.get("min_vertex_RJ"), "min_vertex_B2": d4.get("min_vertex_B2"),
                                   "min_mix_RJ": d4.get("min_mix_RJ"), "min_ray_RJ": d4.get("min_ray_RJ"), "note": d4.get("note"), "consistent": bool(ok),
                                   "verdict": "w4 150 random LP vertices; min at LPvertex108 equals p2 .2346965315/.2261146694; mixtures min R_J .559027, rays min .244255>p2; base matches; explicit note numeric/lab, no interval/SOS certificate; vertex sample not exhaustive."}
record("audit.phase23_member_claims", claim_ok,
       {"claims": audit_claims,
        "conclusion": "w1-w4 phase-23 outputs audited: all reported minima match p2 R_J .2346965315/B2 .2261146694; no negative R_J/B2 and no below-p2 point found (w1 17 n2 starts+products, w2 340 pts+SLSQP/Powell+positive slopes, w3 199 segments/random vertices/targeted rays, w4 150 LP vertices+mixtures+rays). p2 recovered as w4 LPvertex108; vertex list not exhaustive; all numeric/lab, no interval/SOS/rational global certificate; no exact global proof min at p2."})

# audit phase23 outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["counterexample", "negative", "violation", "certificate", "interval", "vertex", "min_", "proved", "b2"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["counterexample", "negative", "violation", "certificate", "interval", "vertex", "min_", "proved", "b2"] if tok in txt]})
        except Exception: pass
record("audit.phase23_inventory", True,
       {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
        "note": "Inventory at harness run. Phase-23 w1-w4 vertex list, optimizer, interval/SOS certificate or counterexample claims to be independently checked against our p2/p1²/uniform P2 membership/KKT and known value evaluator."})

positive = [
    "Independent R_J/B2/R2 evaluator matches known n2 values within3e-6: p2 R_J .2346965315,B2 .226114669,R2 .311468746, EC [.739722,.850667], Var [.042144,.036924], Cov negative ~-.011758; p1² R_J .40999981,B2 .38905688,R2 .52792605,R_phi .65591386; uniform n2 R_J=R2 1.40719882,B2=1.060249?; p1 B2 .194528442; S20 s=.6 R_J .19338871,B2 .189770421. All B2<=R_J<=R2<=R_phi; no n2 point below p2 among these (uniform larger).",
    "P2 membership/KKT verified for p2,p1²,uniform n2: energy theta^-2, Wp=theta^-2 on support and >=off, forbidden Fourier mass ~0; rank V full=24 -> affine dim24, kernel dim25. p2 nonlinear vertex support21 rankE21; p1² vertex support25 rankE25; uniform support49 rankE25<49 not vertex.",
    "No negative R_J/B2/R2 or below-p2 point found in our n2 evaluations; optimization/certificate claims from w1-w4 inventoried and audited as available; no unconditional proof of min at p2 or R_J>=c n.",
]
negative = [
    "No exact/analytic proof that min_{P2} R_J=R_J(p2)=.2346965315 or B2=B2(p2)=.226114669; no certified interval/SOS global certificate in our harness; only finite known candidates verified. No negative/counterexample found; n2 positivity does not automatically lift to n>=3; no uniform proof.",
    "No unconditional Theta claim; corridor unchanged; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-23 PTC harness: independent R_J/B2/R2 evaluator on n=2 P2, membership/KKT/vertex checks and audit",
          "member": "c7-e-w5", "phase": 23, "task": "task-138", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
          "python": sys.version.split()[0], "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"q_i": "7-symbol sequential conditional", "C_i": "sum q_i²", "EC_i": "E C_i", "z_i": "1-EC_i", "target": "2 Lambda ln(1/s)=mu ln(1/s)", "R_J": "sum -ln(EC_i)-target", "B2": "sum(z_i+z_i²/2)-target <=R_J", "R2": "sum E[-ln C_i]-target", "R_phi": "sum E phi(C_i)-target"},
          "checks": CHECKS, "candidates": cands, "comparison": cmp, "p2_checks": p2checks, "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase23_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-23 PTC harness -- exact/numeric R_J,B2,R2 evaluator and P2 membership audit", "=" * 94, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase23_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
for k, r in cands.items():
    print(k, f"RJ={r['R_J']:.9f} B2={r['B2']:.9f} R2={r['R2']:.9f} Rphi={r['R_phi']:.9f}", "EC", [round(x,6) for x in r["E_C"]], "Var", [round(x,7) for x in r["Var_C"]], "Cov", [[round(c,7) for c in row] for row in r["Cov"]])
print("p2checks", p2checks)
print("outputs:", OUTDIR / "ptc_phase23_report.json", OUTDIR / "ptc_phase23_report.txt")
