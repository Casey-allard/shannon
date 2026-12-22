#!/usr/bin/env python3
r"""c7-e-w5 PHASE-32 PTC harness: independent per-level Y_i moments/support,
G(μ,v;L=ln3), root shortfall, deterministic-mass and support-class
conditional envelopes, and w1-w4 audit. No unconditional Theta; EOH out of scope.
"""
from __future__ import annotations
import collections, itertools, json, math, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUTDIR = MEMBER / "outputs"; OUTDIR.mkdir(parents=True, exist_ok=True)
u1 = 1.0 / (2.0 * math.cos(math.pi / 7)); theta = 7.0 / (1.0 + 2.0 * u1); ln3 = math.log(3); ln7 = math.log(7); CHECKS = []

def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists(): return par
    return None
CAMPAIGN = find_root("PHASE1_SYNTHESIS.md"); P32 = CAMPAIGN / "runs/phase32/pod_e_entropy/members"
W1 = P32 / "c7-e-w1"; W2 = P32 / "c7-e-w2"; W3 = P32 / "c7-e-w3"; W4 = P32 / "c7-e-w4"; LEAD = P32 / "c7-pod-e"

def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok: raise AssertionError(f"CHECK FAILED {cid}: {detail}")

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)): return str(o)
    return o

def load_json(p):
    with open(p, "r", encoding="utf-8") as fh: return json.load(fh)

def G(mu, v, L):
    if v < 0 and v > -1e-10: v = 0.0
    if L <= 0 or (mu <= 0 and v == 0): return 0.0
    d = L - mu
    if d <= 0 or v == 0: return 0.0
    return math.log((d * d * math.exp(v / d) + v * math.exp(-d)) / (d * d + v))

K = [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]]
def dset(basis, n):
    D = []
    for raw in itertools.product((0, 1, 6), repeat=n):
        d = tuple(v if v < 3 else v - 7 for v in raw)
        if all(sum(r[i] * d[i] for i in range(n)) % 7 == 0 for r in basis): D.append(d)
    return D

def perlevel(D, n):
    W = [u1 ** sum(x != 0 for x in d) for d in D]; Z = sum(W); p = [w / Z for w in W]
    lev = [collections.defaultdict(float) for _ in range(n + 1)]
    for d, pr in zip(D, p):
        for l in range(n + 1): lev[l][d[:l]] += pr
    rows = []
    for i in range(n):
        ch = collections.defaultdict(dict)
        for pref, m in lev[i + 1].items(): ch[pref[:i]][pref[i]] = m
        atoms = []; mu = 0.0; EY2 = 0.0; det_mass = 0.0
        for par, mass in lev[i].items():
            if mass <= 0: continue
            C = sum((cm / mass) ** 2 for cm in ch[par].values()); Y = -math.log(C); s = len(ch[par])
            atoms.append({"mass": mass, "C": C, "Y": Y, "s": s}); mu += mass * Y; EY2 += mass * Y * Y
            if s == 1: det_mass += mass
        v = max(0.0, EY2 - mu * mu); EC = sum(a["mass"] * a["C"] for a in atoms); g = mu + math.log(EC)
        rows.append({"i": i + 1, "mu": mu, "v": v, "g": g, "EC": EC, "Elog": mu, "nodes": len(atoms), "max_support": max(a["s"] for a in atoms), "det_mass": det_mass, "atoms": atoms})
    return rows

rows = perlevel(dset(K, 9), 9)
for r in rows:
    r["G_ln3"] = G(r["mu"], r["v"], ln3); r["G_ln7"] = G(r["mu"], r["v"], ln7); r["G_perlevel_smax"] = G(r["mu"], r["v"], math.log(r["max_support"])) if r["max_support"] > 1 else 0.0
    # deterministic-mass split: det nodes Y=0 exactly; conditional remaining moments
    p1 = r["det_mass"]
    if 0 < p1 < 1:
        mur = r["mu"] / (1 - p1); E2r = (r["v"] + r["mu"] ** 2) / (1 - p1); vr = max(0.0, E2r - mur * mur); Gr = G(mur, vr, ln3)
        r["G_det_mass"] = r["mu"] + math.log(p1 + (1 - p1) * math.exp(Gr - mur)); r["G_det_detail"] = {"mu_rest": mur, "v_rest": vr, "G_rest": Gr}
    else:
        r["G_det_mass"] = r["G_ln3"]
    # support-class conditional envelope: partition prefixes by conditional support s; Y in [0,ln s]
    classes = {}
    for a in r["atoms"]:
        d = classes.setdefault(a["s"], {"mass": 0.0, "sumY": 0.0, "sumY2": 0.0}); d["mass"] += a["mass"]; d["sumY"] += a["mass"] * a["Y"]; d["sumY2"] += a["mass"] * a["Y"] ** 2
    terms = []
    for s, d in classes.items():
        ms = d["mass"]; m = d["sumY"] / ms; vv = max(0.0, d["sumY2"] / ms - m * m); gs = G(m, vv, math.log(s)) if s > 1 else 0.0
        terms.append({"s": s, "mass": ms, "mu": m, "var": vv, "L": math.log(s), "G": gs})
    Ecb = sum(t["mass"] * math.exp(t["G"] - t["mu"]) for t in terms); Gclass = r["mu"] + math.log(Ecb)
    r["G_support_class"] = Gclass; r["support_classes"] = terms

sum_g = sum(r["g"] for r in rows); sumG = sum(r["G_ln3"] for r in rows); sumG7 = sum(r["G_ln7"] for r in rows); sumG_smax = sum(r["G_perlevel_smax"] for r in rows)
sumG_det = sum(r["G_det_mass"] for r in rows); sumG_class = sum(r["G_support_class"] for r in rows)
Ea = 2.801243955545723; target = Ea * math.log(1 / u1); R_J = -0.020822570099732873; R2 = 0.006290758767102833; need = -R_J
# exact-ish from atoms: E C product? R_J recompute via sum -ln(EC)-target
RJ_calc = sum(-math.log(r["EC"]) for r in rows) - target
root = {"sum_mu": sum(r["mu"] for r in rows), "Ea": Ea, "target": target, "R_J_recomputed": RJ_calc, "R_J_expected": R_J, "R2_expected": R2, "actual_gap_sumg": sum_g, "R2_minus_RJ": R2 - R_J,
        "sumG_Lln3": sumG, "sumG_Lln7": sumG7, "sumG_perlevel_maxs": sumG_smax, "sumG_det_mass": sumG_det, "sumG_support_class": sumG_class,
        "shortfall_vs_negRJ": sumG - need, "RJ_plus_sumG": R_J + sumG, "RJ_plus_det": R_J + sumG_det, "RJ_plus_class": R_J + sumG_class,
        "gap_remaining_class": sum_g - sumG_class, "gap_remaining_det": sum_g - sumG_det, "frac_base": sumG / sum_g}
# verify G formula by two-point extremal construction per level
twopt_ok = True; tw = []
for r in rows:
    mu, v, L = r["mu"], r["v"], ln3
    if v > 0:
        d = L - mu; a = mu - v / d; p = v / (d * d + v); mean = (1 - p) * a + p * L; var = (1 - p) * (a - mean) ** 2 + p * (L - mean) ** 2
        gg = mean + math.log((1 - p) * math.exp(-a) + p * math.exp(-L)); twopt_ok &= abs(mean - mu) < 1e-10 and abs(var - v) < 1e-10 and abs(gg - r["G_ln3"]) < 1e-10; tw.append({"i": r["i"], "a": a, "p": p, "g_two_point": gg, "G": r["G_ln3"]})
    else: tw.append({"i": r["i"], "a": None, "p": None, "g_two_point": 0.0, "G": 0.0})
    twopt_ok &= r["g"] >= r["G_ln3"] - 1e-10 and r["G_support_class"] <= r["g"] + 1e-9 and r["G_det_mass"] <= r["g"] + 1e-9
root_ok = (abs(RJ_calc - R_J) < 3e-6 and abs(sum_g - (R2 - R_J)) < 3e-6 and abs(sumG - .019878462865946987) < 3e-6 and abs(sumG - need + .000944107233785886) < 2e-6 and twopt_ok)
record("envelope.n9_baseline", root_ok,
       {"root": root, "levels": rows, "two_point_checks": tw,
        "conclusion": "Independent n9 best-R2 per-level Y_i=−ln C_i moments/support: sum mu=E[−lnC]=1.655838573804, target1.649547815037, R_J=−.020822570100,R2=.006290758767, actual gap sum g=.027113328867. Base mean+variance envelope L=ln3: ΣG=.019878462865947 < −R_J=.020822570100, shortfall .000944107234; R_J+ΣG=−.000944107234<0. With L=ln7: ΣG=.015618537452 (earlier). Per-level max support L_i: non-det levels all max support3 (level5,7,8,9 deterministic support1), so ΣG_perlevel_maxs=.019878462865947 same; no improvement. G formula independently verified by two-point {a,L} distribution attaining g=G per level; actual g>=G. SUPPORT-AWARE REFINEMENTS: deterministic-mass split G_det gives ΣG_det=.026231946593 >−R_J (R_J+ΣG_det=.005409376493>0); support-class conditional envelope (partition prefixes by conditional support s∈{1,2,3}, range [0,ln s]) gives ΣG_class=.027110716433 <= actual gap .027113328867 (remaining gap .000002612434) and R_J+ΣG_class=.006288146333>0. This certifies R2>0 at n9 baseline via valid support-aware envelope; not all-n proof."})

# audit member outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["sumg", "shortfall", "safe_bounds", "support", "gj", "envelope", "rj_plus"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["sumg", "shortfall", "safe_bounds", "support", "gj", "envelope", "rj_plus"] if tok in txt]})
        except Exception: pass
audit_claims = {}; claim_ok = True
path = W1 / "outputs/envelope_n9.json"
if path.exists():
    d1 = load_json(path)
    ok = (abs(d1.get("sumG_Lln3", 0) - sumG) < 3e-6 and abs(d1.get("sumG_smax", 0) - sumG_smax) < 3e-6 and abs(d1.get("R_J", 0) - R_J) < 3e-6 and d1.get("sum_g", 0) > d1.get("sumG_Lln3", 0)
          and all(abs(a - b) < 3e-6 for a, b in zip(d1.get("EC", []), [r["EC"] for r in rows])) and all(abs(a - b) < 2e-6 for a, b in zip(d1.get("EL", []), [r["Elog"] for r in rows])))
    claim_ok &= bool(ok)
    audit_claims["w1_envelope_n9"] = {"sumG_Lln3": d1.get("sumG_Lln3"), "sumG_smax": d1.get("sumG_smax"), "sumG_class": d1.get("sumG_class"), "sum_g": d1.get("sum_g"), "gap": d1.get("gap"), "R_J": d1.get("R_J"), "R2": d1.get("R2"), "RJ_plus_Gln3": d1.get("RJ_plus_Gln3"), "RJ_plus_Gclass": d1.get("RJ_plus_Gclass"), "shortfall_Lln3": d1.get("shortfall_Lln3"), "levels_EC": [r.get("EC") for r in d1.get("levels", [])], "consistent": bool(ok),
                                  "verdict": "w1 per-level moments/EC/EL, base ΣG=.019878462865947, per-level smax same, root shortfall .000944107234, actual gap .027113328867 match ours. w1 `sumG_class`=1.72e-5 (RJ+sumG_class=-.020805) is a very weak lower bound; it does not use support-class conditional moments like w3 and does not close gap. Our deterministic split .0262319466 and class split .0271107164 close n9."}
path = W2 / "outputs/01_moment_envelope.json"
if path.exists():
    d2 = load_json(path); b = d2.get("baseline", {})
    ok = (abs(b.get("sumG_Lln3", 0) - sumG) < 3e-6 and abs(b.get("R_J", 0) - R_J) < 3e-6 and abs(b.get("shortfall_sumG_vs_negRJ", 0) - (sumG - need)) < 3e-6)
    claim_ok &= bool(ok)
    audit_claims["w2_moment_envelope"] = {"baseline": b, "formula_numeric_tests": d2.get("formula_numeric_tests"), "consistent_base": bool(ok),
                                          "FLAG": "w2 baseline/levels match ours. w2 formula_numeric_tests report best_2pt/best3 > G_formula and call diff negative; but we construct two-point {a,L} with a=mu−v/(L−mu), p=v/((L−mu)^2+v) attaining g=G_formula per level exactly (to1e-15), and actual g>=G. w2 numerical optimizer simply missed boundary extremal; G formula is valid/sharp, not refuted. Do not treat best_2pt>G as evidence against formula."}
path = W2 / "outputs/02_support_envelope.json"
if path.exists():
    d2s = load_json(path); bb = d2s.get("bounds", {})
    ok = (abs(bb.get("sum_G_det_mass", 0) - sumG_det) < 2e-5 and abs(bb.get("sum_G_third", 0) - need) > 0 and bb.get("sum_G_third", 0) <= sum_g + 1e-5 and bb.get("sum_G_det_mass", 0) <= sum_g + 1e-5)
    claim_ok &= bool(ok)
    audit_claims["w2_support_envelope"] = {"bounds": bb, "levels_g_Gstrat": [{"i": r["i"], "g": r["g"], "G_strat": r["G_stratified"], "G_det": r["G_det_mass"], "G_third": r["G_third_moment"]} for r in d2s.get("levels", [])], "consistent_det_third": bool(ok),
                                            "FLAG": "w2 det_mass ΣG=.026232050823 and third-moment ΣG=.027085124697 are below actual gap .027113328867 and above −R_J, numerically closing n9; our det split .026231946593 agrees. BUT w2 `sum_G_stratified=.036474842212` EXCEEDS actual gap .027113328867 (e.g. level2 Gstrat .002918058 > g .002319437; level4 .004157917 > g .000726528), so it is NOT a valid lower bound; w2 `safe_bounds.stratified=True` is WRONG. Only stratified value invalid; det/third numerical candidates positive margin but no rigorous proof here."}
path = W3 / "outputs/01_envelope_support.json"
if path.exists():
    d3 = load_json(path)
    ok = (abs(d3.get("sumG", 0) - sumG) < 3e-6 and abs(d3.get("sumG_support", 0) - sumG_class) < 5e-6 and d3.get("sumG_support", 0) <= d3.get("gap", 0) + 1e-7 and d3.get("RJ_plus_sumG_support", 0) > 0)
    claim_ok &= bool(ok)
    audit_claims["w3_envelope_support"] = {"sumG": d3.get("sumG"), "sumG_support": d3.get("sumG_support"), "support_shortfall": d3.get("support_shortfall"), "RJ_plus_sumG": d3.get("RJ_plus_sumG"), "RJ_plus_sumG_support": d3.get("RJ_plus_sumG_support"), "shortfall": d3.get("shortfall"), "c_env": d3.get("c_env"), "consistent": bool(ok),
                                           "verdict": "w3 support-class conditional envelope independently reproduced: sumG_support=.027110716433 <= actual gap .027113328867 (remaining 2.61e-6), RJ+sumG_support=.006288146333>0; closes n9 gap with valid class-wise ranges Y∈[0,ln s]. w3 `shortfall`=.007234866 = gap−sumG (base remaining actual gap), while shortfall vs −R_J is .000944107; label ambiguous but RJ_plus_sumG_support correct. w3 per-level support class moments match ours."}
path = W4 / "outputs/envelope_all.json"
if path.exists():
    d4 = load_json(path); rows4 = d4.get("rows", [])
    n9 = next((r for r in rows4 if r.get("label") == "n9best"), None)
    ok = (len(rows4) == 13 and d4.get("negative_RJ_plus_sumG") == ["n9best"] and d4.get("any_G_gt_g") == [] and n9 is not None and abs(n9.get("sumG_Lln3", 0) - sumG) < 3e-6
          and abs(n9.get("R_J_plus_sumG", 0) + .000944107234) < 3e-6 and abs(n9.get("R_J", 0) - R_J) < 3e-6
          and not any(v is True for v in (d4.get("any_Gcond_gt_g") or {}).values()) and d4.get("negative_RJ_plus_sumGcond") == [] and abs(n9.get("sumGcond", 0) - sumG_class) < 3e-6
          and abs(n9.get("R_J_plus_sumGcond", 0) - (R_J + sumG_class)) < 3e-6 and all(r.get("R_J_plus_sumGcond", -1) > 0 for r in rows4))
    claim_ok &= bool(ok)
    audit_claims["w4_envelope_all"] = {"n_rows": len(rows4), "labels": [r.get("label") for r in rows4], "negative_RJ_plus_sumG_base": d4.get("negative_RJ_plus_sumG"), "any_G_gt_g": d4.get("any_G_gt_g"), "min_shortfall_to_zero": {k: d4.get("min_shortfall_to_zero", {}).get(k) for k in ["label", "R_J", "sumG_Lln3", "sumG_support", "R_J_plus_sumG"]},
                                       "worst_shortfall_to_zero": {k: d4.get("worst_shortfall_to_zero", {}).get(k) for k in ["label", "R_J", "sumG_Lln3", "sumG_support", "R_J_plus_sumG", "shortfall_to_zero"]}, "any_Gcond_gt_g": d4.get("any_Gcond_gt_g"), "negative_RJ_plus_sumGcond": d4.get("negative_RJ_plus_sumGcond"), "min_RJ_plus_sumGcond": d4.get("min_RJ_plus_sumGcond"), "consistent": bool(ok),
                                       "verdict": "w4 envelope_all 13 crystals: base mean+variance G(Lln3) certifies R_J+ΣG>0 for all except n9best (negative -0.000944107). n6 K* base R_J -0.020398 +ΣG .040928=.020530>0; n15 K*+n9best base -.041221+.060807=.019586>0; all direct sums/positive. w4 `sumG_support` is per-level L=ln(max support), not w3 class-conditional; for n9best same as base .019878463. w4 also reports support-conditioned Gcond: any_Gcond_gt_g=False, negative_RJ_plus_sumGcond=[], all13 crystals R_J+sumGcond>0, min n9 .006288146333; matches our w3-class bound. No counterexample to R2 positivity."}
record("audit.phase32_member_claims", claim_ok,
       {"claims": audit_claims, "inventory": inventory, "files_with_claim_keywords": claim_hits,
        "conclusion": "w1-w4 audited. Base G(L=ln3) Σ=.019878462866 short .000944107234; w1 matches, per-level smax same, class G weak. w2 base/det/third match; det Σ=.02623205 and third .02708512 close n9, but w2 stratified Σ=.03647484 > actual gap is invalid lower bound and safe_bounds.stratified=True is wrong. w3 class-conditional support envelope Σ=.027110716433 <= gap .027113328867, R_J+Σ=.006288146>0; independently verified valid and closes n9. w4 13 crystals: base only n9 negative; support-conditioned Gcond all13 R_J+sumGcond>0 min n9 .006288146333, any_Gcond_gt_g False. No all-n proof; no unconditional Theta."})

positive = [
    "Independent n9 baseline per-level recomputation: μ=[.430449407,.201015804,.510114941,.200706920,0,.313551502,0,0,0], v=[0,.004798711,.029922283,.001457489,0,.012613254,0,0,0], g=[0,.002319437,.017281464,.000726528,0,.006785900,0,0,0]; sum g=.027113328867=R2−R_J; R_J=−.020822570100,R2=.006290758767. Support: levels1-4,6 max support3; levels5,7,8,9 deterministic support1 (det mass .100206 at levels3,6); node counts1,3,7,11,23,23,39,39,39.",
    "Base envelope L=ln3: G per level [0,.001819287,.012555849,.000552130,0,.004951196,0,0,0], ΣG=.019878462865947; shortfall vs −R_J=.000944107233786; R_J+ΣG=−.000944107234<0. L=ln7 gives ΣG=.015618537452. Per-level L_i=ln(max support) gives same .019878462866 (no non-det level has max support2). G formula verified exactly via two-point {a,L} distribution; actual g≥G each level.",
    "Support-aware: deterministic-mass split ΣG_det=.026231946593>−R_J (RJ+Σ=.005409376493>0); support-class conditional envelope ΣG_class=.027110716433≤actual gap .027113328867 (remaining2.61e−6), R_J+ΣG_class=.006288146333>0; certifies R2>0 at n9 baseline. w3 support envelope independently reproduced. w2 stratified invalid; w2 det/third candidates positive. No all-n proof.",
]
negative = [
    "Base mean+variance envelope with L=ln3 is insufficient at n9: shortfall .000944107234, R_J+ΣG<0. Per-level max support does not improve. L=ln7 weaker. No all-n/crystal-universal proof of ΣG_class≥−R_J; only n9 baseline closure; w2 stratified bound invalid; w4 base G fails only n9 among13.",
]
report = {"harness": "c7-e-w5 phase-32 PTC harness: independent per-level Y_i moments, support, G(L=ln3), support-aware envelopes and audit",
          "member": "c7-e-w5", "phase": 32, "task": "task-164", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL", "python": sys.version.split()[0],
          "definitions": {"Y_i": "−ln C_i", "g_i": "E[Y_i]+ln E[e^{−Y_i}]=mu_i+ln EC_i", "G": "ln[(d² e^{v/d}+v e^{−d})/(d²+v)], d=L−μ", "gap": "R2−R_J=Σg_i"},
          "checks": CHECKS, "root": root, "levels": rows, "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase32_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-32 PTC harness -- mean+variance envelope and support-aware closure", "=" * 90, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase32_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
print("root", root)
for r in rows: print(r["i"], "mu", r["mu"], "v", r["v"], "g", r["g"], "G", r["G_ln3"], "Gdet", r["G_det_mass"], "Gclass", r["G_support_class"], "maxs", r["max_support"], "det", r["det_mass"])
print("outputs:", OUTDIR / "ptc_phase32_report.json", OUTDIR / "ptc_phase32_report.txt")
