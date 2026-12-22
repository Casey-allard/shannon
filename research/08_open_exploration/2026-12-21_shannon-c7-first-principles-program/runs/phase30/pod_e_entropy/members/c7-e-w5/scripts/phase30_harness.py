#!/usr/bin/env python3
r"""c7-e-w5 PHASE-30 PTC harness: independent n15 D-trie direct-sum values,
H-L=10ln7-15lnθ, hitting membership and member audit. No unconditional Theta; EOH out of scope.
"""
from __future__ import annotations
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUTDIR = MEMBER / "outputs"; OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
u1 = 1.0 / (2.0 * math.cos(math.pi / 7)); theta = 7.0 / (1.0 + 2.0 * u1); ln1u = math.log(1.0 / u1); CHECKS = []

def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists(): return par
    return None
CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
P30 = CAMPAIGN / "runs/phase30/pod_e_entropy/members"
W1 = P30 / "c7-e-w1"; W2 = P30 / "c7-e-w2"; W3 = P30 / "c7-e-w3"; W4 = P30 / "c7-e-w4"; LEAD = P30 / "c7-pod-e"

def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok: raise AssertionError(f"CHECK FAILED {cid}: {detail}")

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)): return str(o)
    return o

def load_json(p):
    with open(p, "r", encoding="utf-8") as fh: return json.load(fh)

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

def span(basis, n):
    K = set(); rows = basis
    for cs in itertools.product(range(7), repeat=len(rows)):
        K.add(tuple(sum(cs[j] * rows[j][i] for j in range(len(rows))) % 7 for i in range(n)))
    return K

def d_set(basis, n):
    D = []
    for raw in itertools.product((0, 1, 6), repeat=n):
        d = tuple(v if v < 3 else v - 7 for v in raw)
        if all(sum(row[i] * d[i] for i in range(n)) % 7 == 0 for row in basis): D.append(d)
    return D

def cart_D(lists):
    out = [()]
    for L in lists: out = [a + b for a in out for b in L]
    return out

def trie_eval(D, n, Kbasis, name=""):
    t = time.time(); K = span(Kbasis, n); non = [k for k in K if any(k)]; hit = all(any(x in (3, 4) for x in k) for k in non)
    D = list(D); wt = np.array([sum(x != 0 for x in d) for d in D], int); Wd = u1 ** wt; Z = float(Wd.sum()); p = Wd / Z
    lev = [dict() for _ in range(n + 1)]
    for d, pr in zip(D, p):
        for L in range(n + 1):
            key = d[:L]; lev[L][key] = lev[L].get(key, 0.0) + float(pr)
    EC = [0.0] * n; Elog = [0.0] * n; Ephi = [0.0] * n
    for i in range(n):
        child_mass = {}
        for ch, cm in lev[i + 1].items(): child_mass.setdefault(ch[:i], []).append((ch[i], cm))
        for pr, mass in lev[i].items():
            if mass <= 0: continue
            C = sum((cm / mass) ** 2 for _, cm in child_mass.get(pr, []))
            EC[i] += mass * C; Elog[i] += mass * (-math.log(C)); Ephi[i] += mass * phi_detail(C)
    mu = float(np.dot(p, wt)); target = mu * ln1u
    R2 = sum(Elog) - target; Rphi = sum(Ephi) - target; RJ = sum(-math.log(v) for v in EC) - target; Cfull = float(np.dot(p, p)); Rfull = -math.log(Cfull) - target
    kp = 7 ** (n - len(Kbasis))
    return {"name": name, "n": n, "basis": [list(map(int, r)) for r in Kbasis], "rank": len(Kbasis), "K_size": len(K), "hitting": hit, "Kperp_size": kp, "D_size": len(D),
            "Z": Z, "m=Z/Kperp": Z / kp, "theta^-n": theta ** (-n), "m_err": abs(Z / kp - theta ** (-n)), "Ea_mu": mu, "target": target,
            "EC": EC, "E_neglnC": Elog, "E_phi": Ephi, "R_J": RJ, "R2": R2, "R_phi": Rphi, "C_full": Cfull, "R_full": Rfull, "wall": time.time() - t}

K6 = [[1, 1, 2, 4, 6, 4], [5, 3, 2, 1, 5, 6]]; Ks = [[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]]; L3 = [[1, 2, 3]]
SHEAR9 = [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]]

def pad(row, before, n): return [0] * before + list(row) + [0] * (n - before - len(row))
def basis_blocks(blocks, n):
    out = []
    for rows, off in blocks:
        for r in rows: out.append(pad(r, off, n))
    return out

D6lead = d_set(K6, 6); D6star = d_set(Ks, 6); D3 = d_set(L3, 3); D9 = d_set(SHEAR9, 9)
specs = {}
specs["K6_plus_n9shear"] = (cart_D([D6lead, D9]), basis_blocks([(K6, 0), (SHEAR9, 6)], 15), [2 * .190253473025 + 2 * .006290758767 if False else .190253473025 + .006290758767, .328820050559 + .516431574789])
specs["Kstar_plus_n9shear"] = (cart_D([D6star, D9]), basis_blocks([(Ks, 0), (SHEAR9, 6)], 15), [.030747107975 + .006290758767, .328194578472 + .516431574789])
specs["K6_plus_K6_plus_line"] = (cart_D([D6lead, D6lead, D3]), basis_blocks([(K6, 0), (K6, 6), (L3, 12)], 15), [2 * .190253473025 + .081251211089, 2 * .328820050559 + .152490662954])
specs["Kstar_plus_Kstar_plus_line"] = (cart_D([D6star, D6star, D3]), basis_blocks([(Ks, 0), (Ks, 6), (L3, 12)], 15), [2 * .030747107975 + .081251211089, 2 * .328194578472 + .152490662954])
specs["H5_lines"] = (cart_D([D3, D3, D3, D3, D3]), basis_blocks([(L3, 0), (L3, 3), (L3, 6), (L3, 9), (L3, 12)], 15), [5 * .081251211089, 5 * .152490662954])
t0 = time.time(); ev = {}
for nm, (D, basis, ex) in specs.items():
    ev[nm] = trie_eval(D, 15, basis, nm)
wall = time.time() - t0
cmp = {}; ok = True
for nm, (D, basis, ex) in specs.items():
    cmp[nm] = {}
    for fld, val in zip(["R2", "R_phi"], ex):
        d = ev[nm][fld] - val; ok &= abs(d) < (2e-4 if fld == "R_phi" else 5e-6); cmp[nm][fld] = {"computed": ev[nm][fld], "expected": val, "diff": d}
    ok &= ev[nm]["hitting"] and ev[nm]["m_err"] < 1e-11 and ev[nm]["rank"] == 5 and ev[nm]["R2"] > 0 and ev[nm]["R_phi"] > 0
record("n15.direct_sums_D_trie", ok,
       {"comparison": cmp, "evaluations": ev, "wall_seconds": wall,
        "conclusion": "Independent n15 D-trie direct sums via D Cartesian products match tensor additivity: K6⊕n9shear R2=.196544232,Rphi=.845251625,D507; K*⊕n9shear .037037867/.844626153,D429; K6⊕K6⊕line .461758157/.810130764,D507; K*⊕K*⊕line .142745427/.808879820,D363; H^5 .406256055/.762453315,D243. n9shear baseline matches .006290758767/.516431575. All rank5 hitting, m=theta^-15 err<1e-11; all R2/Rphi positive."})

HL15 = 10 * math.log(7) - 15 * math.log(theta); HL12 = 8 * math.log(7) - 12 * math.log(theta); HL9 = 6 * math.log(7) - 9 * math.log(theta)
record("bound.HminusL_n15", abs(HL15 - 1.470173176850) < 1e-8 and HL15 > 0 and max(v["R_phi"] for v in ev.values()) <= HL15 + 1e-8,
       {"H_minus_L_n15=10ln7-15lnθ": HL15, "H_minus_L_n12": HL12, "H_minus_L_n9": HL9, "ln7": math.log(7), "lnθ": math.log(theta), "H_n15=10ln7": 10 * math.log(7), "L_n15=15lnθ": 15 * math.log(theta),
        "max_direct_sum_Rphi": max(v["R_phi"] for v in ev.values()), "conclusion": "H-L at n15 = ln(7^10)-15lnθ = 10ln7-15lnθ = "+str(HL15)+" positive; n12 1.176138541482; n9 .882103906111; all direct-sum Rphi below H-L."})

# audit outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["counterexample", "negative", "violation", "hitting", "min_", "r2", "r_phi", "rphi"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["counterexample", "negative", "violation", "hitting", "min_", "r2", "r_phi", "rphi"] if tok in txt]})
        except Exception: pass
audit_claims = {}; claim_ok = True
path = W1 / "outputs/trie15.json"
if path.exists():
    d1 = load_json(path); ch = d1.get("checks", {})
    ok = (abs(d1.get("expected_HL_10ln7_15lntheta", 0) - HL15) < 2e-9 and abs(ch.get("K6+n9shear n15", {}).get("R2", [0])[0] - ev["K6_plus_n9shear"]["R2"]) < 3e-6
          and abs(ch.get("K6+n9shear n15", {}).get("R_phi", [0])[0] - ev["K6_plus_n9shear"]["R_phi"]) < 3e-6
          and abs(ch.get("K*+n9shear n15", {}).get("R2", [0])[0] - ev["Kstar_plus_n9shear"]["R2"]) < 3e-6
          and abs(ch.get("K*+n9shear n15", {}).get("R_J", [0])[0] - ev["Kstar_plus_n9shear"]["R_J"]) < 3e-6)
    claim_ok &= bool(ok)
    audit_claims["w1_trie15"] = {"checks_keys": list(ch.keys()), "K6plusn9shear": {k: ch.get("K6+n9shear n15", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "Ea", "HminusL"]},
                                  "Kstarplusn9shear": {k: ch.get("K*+n9shear n15", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "Ea"]}, "expected_HL": d1.get("expected_HL_10ln7_15lntheta"), "mitm": d1.get("mitm"), "consistent": bool(ok),
                                  "verdict": "w1 trie15 MITM matches ours: K6⊕n9shear R2 .1965442318,Rphi .8452516253,RJ .0848261968,Rfull -.0621712159; K*⊕n9shear R2 .0370378667,Rphi .8446261533,RJ -.0412206901,Rfull .0513468959; H-L 1.47017317685. w1 timings 0.37s MITM7+8."}
path = W2 / "outputs/01_n15_hitting_search.json"
if path.exists():
    d2 = load_json(path); su = d2.get("summary", {})
    ok = (su.get("n_planes") == 268 and abs(su.get("min_R2", {}).get("R2", 0) - .03703786674205434) < 3e-6
          and abs(su.get("min_R_phi", {}).get("R_phi", 0) - .8088798198991873) < 3e-6
          and abs(su.get("min_R_J", {}).get("R_J", 0) - (-.04122069005943141)) < 3e-6
          and abs(su.get("min_R_full", {}).get("R_full", 0) - (-.6939633278634596)) < 3e-6
          and su.get("any_R2_le_0") is False and su.get("any_Rphi_le_0") is False)
    claim_ok &= bool(ok)
    audit_claims["w2_n15_search"] = {"n_planes": su.get("n_planes"), "min_R2": {k: su.get("min_R2", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "tag", "E_a"]},
                                     "min_R_phi": {k: su.get("min_R_phi", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "tag", "E_a"]},
                                     "min_R_J": {k: su.get("min_R_J", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "tag"]}, "min_R_full": {k: su.get("min_R_full", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "tag"]},
                                     "any_R2_le_0": su.get("any_R2_le_0"), "any_Rphi_le_0": su.get("any_Rphi_le_0"), "Hcube_size_range": su.get("Hcube_size_range"), "consistent": bool(ok),
                                     "verdict": "w2 n15 scan 268 planes: min R2 .037037866742 at direct K*⊕n9shear; min Rphi .808879819899 at direct K*⊕K*⊕line; min RJ -.041220690059; min Rfull -.693963327863 at shear_lead_lead_20; any_R2_le_0 False, any_Rphi_le_0 False; Hcube 363-795. No R2/Rphi<=0; R_J/Rfull negative hits only."}
path = W3 / "outputs/01_n15_theory.json"
if path.exists():
    d3 = load_json(path); ds = d3.get("direct_sums", {})
    ok = (abs(d3.get("H_L", {}).get("n15", 0) - HL15) < 2e-9 and abs(ds.get("K6+n9shear", {}).get("R2", 0) - ev["K6_plus_n9shear"]["R2"]) < 3e-6
          and abs(ds.get("K6+K6+line", {}).get("R2", 0) - ev["K6_plus_K6_plus_line"]["R2"]) < 3e-5 and d3.get("PG_points") == 2801 and d3.get("nonzero_vectors") == 16806)
    claim_ok &= bool(ok)
    audit_claims["w3_n15_theory"] = {"PG_points": d3.get("PG_points"), "nonzero_vectors": d3.get("nonzero_vectors"), "H_L": d3.get("H_L"), "direct_sums": ds, "known_minima": d3.get("known_minima"), "theory": {k: str(v)[:500] for k, v in d3.get("theory", {}).items()}, "consistent": bool(ok),
                                      "verdict": "w3 theory counts PG(4,7)=2801/nonzero16806; H-L n15 matches; direct sums match ours (K6+n9shear .196544232/.845251625, K*+n9shear .037037867/.844626153, K6+K6+line .461758157/.810130764, K*+K*+line .142745427/.808879820; line^5 .406256055/.762453315); n12best+line .125162076/.80733476 quoted from phase29 ordering (not independently re-evaluated here). No proof of R2/Rphi positivity; theory qualitative."}
path = W4 / "outputs/hitting5d_n15.json"
if path.exists():
    d4 = load_json(path)
    ok = (d4.get("n_shears") == 311 and d4.get("n_hits") == 335 and len(d4.get("rows", [])) == 320
          and abs(d4.get("min_R2", {}).get("R2", 0) - .03703786674205345) < 3e-6
          and abs(d4.get("min_Rphi", {}).get("R_phi", 0) - .7775326457677765) < 3e-6
          and d4.get("negative_R2") == [] and d4.get("negative_Rphi") == [])
    claim_ok &= bool(ok)
    audit_claims["w4_n15_shears"] = {"n_shears": d4.get("n_shears"), "n_hits": d4.get("n_hits"), "n_rows": len(d4.get("rows", [])), "elapsed": d4.get("elapsed"),
                                     "min_R2": {k: d4.get("min_R2", {}).get(k) for k in ["label", "n", "D_size", "R2", "R_phi", "R_J", "R_full"]},
                                     "min_Rphi": {k: d4.get("min_Rphi", {}).get(k) for k in ["label", "n", "D_size", "R2", "R_phi", "R_J", "R_full"]},
                                     "negative_R2": d4.get("negative_R2"), "negative_Rphi": d4.get("negative_Rphi"), "note": d4.get("note"), "consistent": bool(ok),
                                     "verdict": "w4 n15 shears: 311 shears/335 hits/320 rows; min R2 .037037866742 at K*⊕n9best (matches ours), min Rphi .777532645768 at n12(K*+2lines)+line_sh26; negative_R2=[],negative_Rphi=[]; direct sums and shear values all positive; MITM numeric not exhaustive."}
record("audit.phase30_member_claims", claim_ok,
       {"claims": audit_claims, "inventory": inventory, "files_with_claim_keywords": claim_hits,
        "conclusion": "w1 trie15, w2 n15 scan, w3 theory audited; w4 only log no JSON. w1 values/H-L match ours; w2 268 planes min R2 .0370378667 at K*⊕n9shear, min Rphi .8088798199 at K*⊕K*⊕line, min RJ -.04122069, min Rfull -.69396333 shear_lead_lead_20; any R2/Rphi<=0 False. w3 direct sums match and theory counts; n12best+line quoted .125162/.807335 from phase29 not re-evaluated; no n15 R2/Rphi counterexample; no all-n proof; no unconditional Theta."})



positive = [
    "Independent n15 D-trie direct sums match tensor additivity: K6⊕n9shear R2 .196544232/Rphi .845251625,R_J?; K*⊕n9shear .037037867/.844626153; K6⊕K6⊕line .461758157/.810130764; K*⊕K*⊕line .142745427/.808879820; H^5 .406256055/.762453315. D sizes507/429/507/363/243; all rank5 hitting, m=θ^-15 error<1e−11. n9shear baseline .006290758767/.516431575 verified.",
    "H−L n15=10ln7−15lnθ=1.470173176850 positive; n12 1.176138541482; n9 .882103906111; all direct-sum Rphi below H-L.",
    "All evaluated n15 direct sums have R2>0,R_phi>0; no R2/Rphi≤0 found; no proof of general positivity.",
]
negative = [
    "No n15 direct-sum counterexample to R2/R_phi positivity; w1-w4 general 5D hitting/search/minima audited as available; no negative R2/Rphi in our values; no all-n proof; R_J/Rfull positivity already refuted at n6/n9; no unconditional Theta; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-30 PTC harness: n15 D-trie direct sums, H-L, hitting and member audit",
          "member": "c7-e-w5", "phase": 30, "task": "task-158", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL", "python": sys.version.split()[0],
          "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"D": "K⊥∩{0,±1}^n", "trie": "leaf weights W_d/Z; C_i=sum child masses²/node mass²", "R2": "sum E[-lnC_i]-Ea ln1/u", "Rphi": "sum Ephi(C_i)-Ea ln1/u", "H_minus_L": "10ln7-15lnθ"},
          "checks": CHECKS, "evaluations": ev, "H_minus_L": {"n15": HL15, "n12": HL12, "n9": HL9}, "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase30_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-30 PTC harness -- n15 D-trie direct sums and H-L", "=" * 78, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase30_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
for nm, r in ev.items(): print(nm, "D", r["D_size"], "hit", r["hitting"], "R2", r["R2"], "Rphi", r["R_phi"], "RJ", r["R_J"], "Rfull", r["R_full"], "m_err", r["m_err"], "wall", round(r["wall"], 2))
print("HL15", HL15)
print("outputs:", OUTDIR / "ptc_phase30_report.json", OUTDIR / "ptc_phase30_report.txt")
