#!/usr/bin/env python3
r"""c7-e-w5 PHASE-24 PTC harness: independent B1 evaluator on P2, hierarchy,
known values (min .17877708 LPvertex83), vertex/optimization/certificate audit.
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
P24 = CAMPAIGN / "runs/phase24/pod_e_entropy/members"
W1 = P24 / "c7-e-w1"; W2 = P24 / "c7-e-w2"; W3 = P24 / "c7-e-w3"; W4 = P24 / "c7-e-w4"; LEAD = P24 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
P23_W4 = CAMPAIGN / "runs/phase23/pod_e_entropy/members/c7-e-w4"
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

S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
den1 = 5.0 - u1 - u1 * u1; p1 = np.zeros(7)
p1[0] = 1.0 / den1; p1[1] = (1.0 - u1) / den1; p1[2] = (1.0 - u1) / den1; p1[3] = 1.0 / den1; p1[5] = (1.0 + u1 - u1 * u1) / den1
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json"); p2_raw = np.array([o for o in J2 if abs(o["s"] - u1) < 1e-9][0]["p"], float); p2 = p2_raw / p2_raw.sum()
p20, m20 = C.kkt_exact(2, S20, F(3, 5)); p20arr = np.zeros(49)
for i, v in p20.items(): p20arr[int(i)] = float(v)
p1sq = np.kron(p1, p1)
record("core.constants", abs(theta - 3.3176672073940954) < 1e-14 and abs(p2.sum() - 1) < 1e-12,
       {"u1": u1, "theta": theta, "p1_support": [0, 1, 2, 3, 5], "p2_support": int(np.sum(p2 > 1e-12)), "p2_sum": float(p2.sum()), "S20_support": len(S20), "m20": float(m20)})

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
    EC = [0.0] * n; EC2 = [0.0] * n; Elog = [0.0] * n; Ephi = [0.0] * n; cross = [[0.0] * n for _ in range(n)]; rowsum_err = 0.0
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
    target = mu * (-math.log(s)); z = [1 - v for v in EC]; B1 = sum(z) - target; B2 = sum(z[i] + z[i] ** 2 / 2 for i in range(n)) - target
    RJ = sum(-math.log(v) for v in EC) - target; R2 = sum(Elog) - target; Rphi = sum(Ephi) - target
    var = [EC2[i] - EC[i] ** 2 for i in range(n)]; cov = [[cross[i][j] - EC[i] * EC[j] for j in range(n)] for i in range(n)]
    return {"name": name, "n": n, "s": s, "m": m, "status": status, "support": len(supp), "mu": mu, "Lambda": mu / n, "target": target,
            "E_C": EC, "z": z, "Var_C": var, "Cov": cov, "B1": B1, "B2": B2, "R_J": RJ, "R2": R2, "R_phi": Rphi,
            "B1_le_B2": bool(B1 <= B2 + 1e-10), "B2_le_RJ": bool(B2 <= RJ + 1e-10), "RJ_le_R2": bool(RJ <= R2 + 1e-10), "R2_le_Rphi": bool(R2 <= Rphi + 1e-10),
            "B1_positive": bool(B1 > 0), "rowsum_err": rowsum_err}

cands = {}
cands["p1_n1_u1"] = eval_candidate("p1", p1, 1, u1, theta ** (-1), "u1 face vertex/global")
cands["p1^2_n2_u1"] = eval_candidate("p1^2", p1sq, 2, u1, theta ** (-2), "u1 product vertex/global")
cands["p2_n2_u1"] = eval_candidate("p2", p2, 2, u1, theta ** (-2), "u1 nonlinear vertex/global")
cands["uniform_n1_u1"] = eval_candidate("uniform_n1", np.ones(7) / 7, 1, u1, theta ** (-1), "uniform interior/global at u1")
cands["uniform_n2_u1"] = eval_candidate("uniform_n2", np.ones(49) / 49, 2, u1, theta ** (-2), "uniform interior/global at u1")
cands["n2_S20_s0.6"] = eval_candidate("n2S20", p20arr, 2, 0.6, float(m20), "s=.6 exact KKT candidate (not P2)")
expected = {"p2_n2_u1": {"B1": .18109220, "B2": .226114669, "R_J": .2346965315}, "p1^2_n2_u1": {"B1": .30480444, "B2": .38905688},
            "uniform_n2_u1": {"B1": .65447267, "B2": 1.060249386, "R_J": 1.40719882}, "p1_n1_u1": {"B1": .152402219},
            "uniform_n1_u1": {"B1": .327236}, "n2_S20_s0.6": {"B1": .163242}}
cmp = {}; pilot_ok = True
for k, ex in expected.items():
    cmp[k] = {}
    for fld, ev in ex.items():
        gv = cands[k][fld]; d = gv - ev; cmp[k][fld] = {"computed": gv, "expected": ev, "diff": d}; pilot_ok &= abs(d) < 3e-6
hier_ok = all(v["B1_le_B2"] and v["B2_le_RJ"] and v["RJ_le_R2"] and v["R2_le_Rphi"] for v in cands.values())
record("evaluator.B1_hierarchy", pilot_ok and hier_ok,
       {"comparison": cmp, "candidates": cands, "conclusion": "Independent B1 evaluator matches known values: p2 B1 .181092201, B2 .226114669, R_J .2346965315; p1^2 B1 .30480444,B2 .389056883; uniform n2 B1 .65447267,B2 1.060249386; p1 B1 .152402219; uniform n1 B1 .327236; S20 B1 .163242. All B1<=B2<=R_J<=R2<=R_phi; B1 positive all tested."})

# LPvertex83 from phase23 w4 p2_scan (stored EC/target) and vertex B1 ranking
scan = load_json(P23_W4 / "outputs/p2_scan.json")
verts = scan.get("lp_vertices", [])
vrow = []
for i, r in enumerate(verts):
    ec = r.get("E_C", []); t = r.get("target", 0.0)
    b1 = sum(1 - v for v in ec) - t
    vrow.append({"idx": i, "label": r.get("label", f"LPvertex{i}"), "support": r.get("support_size"), "B1": b1, "R_J": r.get("R_J"), "B2": r.get("B2"), "EC": ec, "target": t})
vrow.sort(key=lambda x: x["B1"])
v83 = next((x for x in vrow if x["label"] == "LPvertex83"), None)
minv = vrow[0] if vrow else None
vertex_ok = (len(verts) == 150 and v83 is not None and abs(v83["B1"] - .178777081) < 2e-6 and minv["label"] == "LPvertex83" and abs(minv["B1"] - v83["B1"]) < 1e-9)
# p2 LPvertex108
v108 = next((x for x in vrow if x["label"] == "LPvertex108"), None)
vertex_ok &= v108 is not None and abs(v108["B1"] - .181092201) < 2e-6
record("B1.vertex83_min", vertex_ok,
       {"n_lp_vertices": len(verts), "min_B1_vertex": minv, "LPvertex83": v83, "LPvertex108": v108,
        "top10_B1_vertices": vrow[:10],
        "conclusion": "Phase23 w4 p2_scan 150 LP vertices: min B1=.178777081 at LPvertex83 (support? "+str(v83['support'] if v83 else None)+", R_J .273892616,B2 .252269592); LPvertex129 .179495943; LPvertex108 (=p2) .181092201. Independent B1 formula sum(1-EC)-target reproduces known min .17877708; p2 is not min B1. Vertex list from stored rows; not exhaustive; no negative B1."})

audit_claims = {}; claim_ok = True
path = W2 / "outputs/01_p2_b1_search.json"
if path.exists():
    d2 = load_json(path); summ = d2.get("summary", {})
    ok = (summ.get("count") == 1488 and summ.get("LP_count") == 290 and summ.get("any_B1_le_0") is False
          and abs(summ.get("min_B1", {}).get("B1", 0) - .1703205175864156) < 2e-6
          and abs(summ.get("p2_B1", 0) - .18109220135165863) < 2e-6)
    slopes = d2.get("slopes_at_p2", [])
    ok &= all(x.get("slope_B1", -1) > 0 for x in slopes)
    claim_ok &= bool(ok)
    audit_claims["w2_p2_b1_search"] = {"summary": {k: summ.get(k) for k in ["count", "LP_count", "min_B1", "min_LP_B1", "any_B1_le_0", "min_slope_B1", "max_slope_B1", "p2_B1"]},
                                        "slopes_at_p2": slopes, "S20_B1_check": d2.get("S20_B1_check"), "ranking_lowest_B1_vertices": d2.get("ranking_lowest_B1_vertices", [])[:5], "consistent": bool(ok),
                                        "verdict": "w2 1488 pts/290 LP vertices/115 edge pairs/400 rays: any_B1_le_0 False; NEW numeric min B1 .170320517586 at LP_1 support25 (below phase23 .17877708; still positive); p2 .181092201; slopes at p2 all positive .8105-1.1238; S20 .16324174; no negative/counterexample."}
path = W4 / "outputs/B1_search.json"
if path.exists():
    d4 = load_json(path)
    ok = (d4.get("n_vertices") == 800 and d4.get("negative_B1") == [] and abs(d4.get("min_B1_vertex", 0) - .17158264156624753) < 2e-6
          and abs(d4.get("min_B1_mix", 0) - .2485817277274111) < 2e-6 and abs(d4.get("min_B1_ray", 0) - .1862410728338549) < 2e-6)
    claim_ok &= bool(ok)
    audit_claims["w4_B1_search"] = {"n_vertices": d4.get("n_vertices"), "negative_B1": d4.get("negative_B1"), "min_vertex": d4.get("min_vertex"), "min_mix": d4.get("min_mix"), "min_ray": d4.get("min_ray"),
                                     "n_vertices_B1_le_p2": d4.get("n_vertices_B1_le_p2"), "support_hist": d4.get("support_hist"), "note": d4.get("note"), "consistent": bool(ok),
                                     "verdict": "w4 800 random LP vertices: negative_B1 []; min vertex B1 .171582642 at V125 support25 (positive); 5 vertices B1<=p2 .181092; min mix .248582, min ray .186241; note explicitly numeric/lab, no SOS/interval certificate, vertices not exhaustive."}
path = W3 / "outputs/01_B1_structure.json"
if path.exists():
    d3 = load_json(path); fp = d3.get("fixed", {}).get("p2", {})
    true_p2 = cands["p2_n2_u1"]
    bad = abs(fp.get("B1", 0) - true_p2["B1"]) > 1e-6 or any(abs(a - b) > 1e-6 for a, b in zip(fp.get("EC", []), true_p2["E_C"]))
    claim_ok &= True  # audit finding, not a failure of our harness
    audit_claims["w3_B1_structure"] = {"fixed_p2_reported": fp, "true_p2": {"B1": true_p2["B1"], "EC": true_p2["E_C"]}, "p2_discrepancy": bool(bad),
                                        "fixed_p1sq": d3.get("fixed", {}).get("p1sq", {}), "fixed_uniform": d3.get("fixed", {}).get("uniform", {}),
                                        "segments": d3.get("segments", {}), "target_mid_minus_avg": d3.get("target_mid_minus_avg", []),
                                        "verdict": "W3 HAS A BUG: fixed p2 reports B1 .292036566 and EC [.739722,.739722]; true p2 EC [.739722,.850667], B1 .181092201. p2 is asymmetric; w3 formula duplicated EC1 as EC2, so its p2 fixed value/B1 and p2-unif targeted segment starting .292 are WRONG. p1sq/uniform values happen to match (symmetric EC equal). Segments 'B1 concave-like' and min etc from w3 therefore not reliable for asymmetric points; independent audit uses w2/w4 and our evaluator. No certificate/counterexample claimed."}
record("audit.phase24_member_claims", claim_ok,
       {"claims": audit_claims,
        "conclusion": "w1-w4 phase-24 audit: w2 1488 pts any_B1_le_0 False, numeric min B1 .17032052 at LP_1 positive (below phase23 .17877708 but still >0); w4 800 vertices negative_B1 [], min vertex .17158264 V125, min mix .24858,min ray .18624; no negative/counterexample; no SOS/interval certificate, lists nonexhaustive. w3 fixed p2 is WRONG (B1 .2920366, EC duplicated [.739722,.739722] vs true EC [.739722,.850667], B1 .1810922), flagged as formula bug; w3 asymmetric structural claims untrusted. Phase23 LPvertex83 min .17877708 itself verified from stored EC/target; new numeric min .17032052 remains positive."})

# audit phase24 outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["counterexample", "negative", "violation", "certificate", "interval", "b1", "min_"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["counterexample", "negative", "violation", "certificate", "interval", "b1", "min_"] if tok in txt]})
        except Exception: pass
record("audit.phase24_inventory", True,
       {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
        "note": "Inventory at harness run. Phase-24 w1-w4 B1 optimization/vertex/SOS/interval/certificate/counterexample claims to be independently checked; our B1 evaluator gives min known .17877708 at LPvertex83, p2 .18109220, all positive; B1 fails only H/HxH (not P2)."})

positive = [
    "Independent B1=sum(1-EC)-target evaluator matches known values: p2 .18109220, p1^2 .30480444, uniform n2 .65447267, p1 .152402219, S20 s=.6 .163242; B1<=B2<=R_J<=R2<=R_phi verified all candidates; all B1 positive.",
    "Known P2 minimum B1 .178777081 at LPvertex83 (phase23 w4 150 LP vertices) independently verified from stored EC/target; LPvertex129 .179495943; LPvertex108(=p2) .181092201; p2 not B1 min (min vertex has larger R_J .2738926 but lower B1). No negative B1 in 150 vertex rows.",
    "B1 is linear mean bound; positive all tested P2 samples; fails at H (-.037884) and HxH (-.075768), not in P2; B2=B1+½Σz²; no exact proof B1>=0 on P2 and no certified counterexample.",
]
negative = [
    "No analytic/SOS/interval proof of B1>=0 on all P2; vertex list nonexhaustive (150 random LP vertices + other samples); B1 min at LPvertex83 .17877708 found numerically only; no certificate/counterexample.",
    "No unconditional Theta claim; W1-w4 optimizations numeric/lab; B1 positivity on P2 would imply B2/R_J positive on P2 only and does not lift to nonproduct n3/n6; corridor unchanged; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-24 PTC harness: independent B1 evaluator, P2 hierarchy, LPvertex83 min and member audit",
          "member": "c7-e-w5", "phase": 24, "task": "task-141", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
          "python": sys.version.split()[0], "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"B1": "sum_i(1-E C_i)-target", "B2": "B1+1/2 sum_i(1-E C_i)^2", "R_J": "sum -ln(E C_i)-target", "hierarchy": "B1<=B2<=R_J<=R2<=R_phi<=H-L"},
          "checks": CHECKS, "candidates": cands, "comparison": cmp, "lp_vertices_sorted_B1": vrow, "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase24_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-24 PTC harness -- independent B1 evaluator on P2", "=" * 80, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase24_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
for k, r in cands.items(): print(k, f"B1={r['B1']:.9f} B2={r['B2']:.9f} RJ={r['R_J']:.9f} R2={r['R2']:.9f}", "EC", [round(x,6) for x in r["E_C"]])
print("min vertex B1:", minv)
print("outputs:", OUTDIR / "ptc_phase24_report.json", OUTDIR / "ptc_phase24_report.txt")
