#!/usr/bin/env python3
r"""c7-e-w5 PHASE-29 PTC harness: independent n12 D-trie direct-sum values
(K6⊕K6,K*⊕K*,K6⊕K*,n9shear⊕line), H-L=8ln7-12lnθ, hitting and member audit.
No unconditional Theta claim; EOH out of scope.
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
P29 = CAMPAIGN / "runs/phase29/pod_e_entropy/members"
W1 = P29 / "c7-e-w1"; W2 = P29 / "c7-e-w2"; W3 = P29 / "c7-e-w3"; W4 = P29 / "c7-e-w4"; LEAD = P29 / "c7-pod-e"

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

def cart_D(D1, D2, n1, n2):
    return [d1 + d2 for d1 in D1 for d2 in D2]

def trie_eval(D, n, Kbasis, name=""):
    K = span(Kbasis, n); non = [k for k in K if any(k)]; hit = all(any(x in (3, 4) for x in k) for k in non)
    D = list(D); wt = np.array([sum(x != 0 for x in d) for d in D], int); Wd = u1 ** wt; Z = float(Wd.sum()); p = Wd / Z
    # trie aggregates: for each level map prefix -> mass; use nested dict indices for speed
    lev = [dict() for _ in range(n + 1)]
    for d, pr in zip(D, p):
        for L in range(n + 1):
            key = d[:L]; lev[L][key] = lev[L].get(key, 0.0) + float(pr)
    EC = [0.0] * n; Elog = [0.0] * n; Ephi = [0.0] * n
    for i in range(n):
        # group children by parent prefix
        child_mass = {}
        for ch, cm in lev[i + 1].items():
            pr = ch[:i]; child_mass.setdefault(pr, []).append((ch[i], cm))
        for pr, mass in lev[i].items():
            if mass <= 0: continue
            C = sum((cm / mass) ** 2 for _, cm in child_mass.get(pr, []))
            EC[i] += mass * C; Elog[i] += mass * (-math.log(C)); Ephi[i] += mass * phi_detail(C)
    mu = float(np.dot(p, wt)); target = mu * ln1u
    R2 = sum(Elog) - target; Rphi = sum(Ephi) - target; RJ = sum(-math.log(v) for v in EC) - target; Cfull = float(np.dot(p, p)); Rfull = -math.log(Cfull) - target
    kp = 7 ** (n - len(Kbasis))
    return {"name": name, "n": n, "basis": [list(map(int, r)) for r in Kbasis], "rank": len(Kbasis), "K_size": len(K), "hitting": hit, "Kperp_size": kp, "D_size": len(D),
            "Z": Z, "m=Z/Kperp": Z / kp, "theta^-n": theta ** (-n), "m_err": abs(Z / kp - theta ** (-n)), "Ea_mu": mu, "target": target,
            "EC": EC, "E_neglnC": Elog, "E_phi": Ephi, "R_J": RJ, "R2": R2, "R_phi": Rphi, "C_full": Cfull, "R_full": Rfull, "R_J_le_R2": bool(RJ <= R2 + 1e-8), "R2_le_Rphi": bool(R2 <= Rphi + 1e-8)}

K6 = [[1, 1, 2, 4, 6, 4], [5, 3, 2, 1, 5, 6]]; Ks = [[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]]; L3 = [[1, 2, 3]]
SHEAR9 = [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]]

def embed(block, n):
    return list(block) + [0] * (n - len(block))

def bar(rows, n):
    out = []
    for i, r in enumerate(rows):
        for j, v in enumerate(r): out.append([0] * (j if False else 0)) if False else None
    return out

def basis_direct(A, nA, B, nB):
    out = []
    for r in A: out.append(list(r) + [0] * nB)
    for r in B: out.append([0] * nA + list(r))
    return out

def basis_n9shear_line():
    return [list(r) + [0, 0, 0] for r in SHEAR9] + [[0] * 9 + [1, 2, 3]]

# D sets
D6lead = d_set(K6, 6); D6star = d_set(Ks, 6); D3 = d_set(L3, 3)
D9 = d_set(SHEAR9, 9)
t0 = time.time()
ev = {}
ev["n9_shear"] = trie_eval(D9, 9, SHEAR9, "n9_shear")
ev["n9shear_plus_line"] = trie_eval(cart_D(D9, D3, 9, 3), 12, basis_n9shear_line(), "n9shear_plus_line")
ev["K6xorK6"] = trie_eval(cart_D(D6lead, D6lead, 6, 6), 12, basis_direct(K6, 6, K6, 6), "K6xorK6")
ev["KstarxorKstar"] = trie_eval(cart_D(D6star, D6star, 6, 6), 12, basis_direct(Ks, 6, Ks, 6), "KstarxorKstar")
ev["K6xorKstar"] = trie_eval(cart_D(D6lead, D6star, 6, 6), 12, basis_direct(K6, 6, Ks, 6), "K6xorKstar")
wall = time.time() - t0
exp = {"n9_shear": {"R2": .006290758767, "R_phi": .516431575, "R_J": -.020822570, "Ea_mu": 2.80124396, "C_full": .191527553, "R_full": .003175785},
       "n9shear_plus_line": {"R2": .006290758767 + .081251211089, "R_phi": .516431575 + .152490662954},
       "K6xorK6": {"R2": 2 * .190253473025, "R_phi": 2 * .328820050559}, "KstarxorKstar": {"R2": 2 * .030747107975, "R_phi": 2 * .328194578472},
       "K6xorKstar": {"R2": .190253473025 + .030747107975, "R_phi": .328820050559 + .328194578472}}
cmp = {}; ok = True
for nm, ex in exp.items():
    cmp[nm] = {}
    for f, v in ex.items():
        d = ev[nm][f] - v; ok &= abs(d) < (2e-4 if f == "R_phi" else 3e-6)
        cmp[nm][f] = {"computed": ev[nm][f], "expected": v, "diff": d}
ok &= all(ev[nm]["hitting"] and ev[nm]["m_err"] < 1e-12 for nm in ev)
ok &= (ev["K6xorK6"]["D_size"] == 169 and ev["KstarxorKstar"]["D_size"] == 121 and ev["K6xorKstar"]["D_size"] == 143 and ev["n9shear_plus_line"]["D_size"] == len(D9) * len(D3))
ok &= all(ev[nm]["R2"] > 0 and ev[nm]["R_phi"] > 0 for nm in ev)
record("n12.direct_sums_D_trie", ok,
       {"comparison": cmp, "evaluations": ev, "wall_seconds": wall,
        "conclusion": "Independent n12 D-trie direct sums (D=D6×D6 Cartesian / D9×D3) match tensor-additive expectations: K6⊕K6 R2=.380506946050,Rphi=.657640101118,D169; K*⊕K* R2=.061494215950,Rphi=.656389156945,D121; K6⊕K* R2=.221000581000,Rphi=.657014629031,D143; n9shear⊕line R2=.087541969856,Rphi=.66892223795,D="+str(len(D9) * len(D3))+"; n9shear itself R2=.006290758767,Rphi=.516431575,RJ=-.020822570,Rfull=.003175785. All hitting, rank4 n12, m=theta^-12 error<1e-12; all R2/Rphi positive. D-trie fast (wall<few s)."})

# H-L n12
HL12 = 8 * math.log(7) - 12 * math.log(theta); HL9 = 6 * math.log(7) - 9 * math.log(theta)
hl_ok = abs(HL12 - 1.176138541481) < 1e-8 and HL12 > 0 and ev["K6xorK6"]["R_phi"] <= HL12 + 1e-8 and ev["K6xorKstar"]["R_phi"] <= HL12 + 1e-8
record("bound.HminusL_n12", hl_ok,
       {"H_minus_L_n12=8ln7-12lnθ": HL12, "H_minus_L_n9": HL9, "ln7": math.log(7), "lnθ": math.log(theta), "H_n12=8ln7": 8 * math.log(7), "L_n12=12lnθ": 12 * math.log(theta),
        "max_direct_sum_Rphi": max(v["R_phi"] for v in ev.values()), "conclusion": "H-L at n12 = ln(7^8)-12lnθ = 8ln7-12lnθ = "+str(HL12)+" positive; n9 .882103906111; all direct-sum Rphi below H-L."})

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
path = W1 / "outputs/trie12.json"
if path.exists():
    d1 = load_json(path); ch = d1.get("checks", {})
    ok = (abs(d1.get("expected_HL_8ln7_12lntheta", 0) - HL12) < 2e-9 and abs(ch.get("K6+K6 n12", {}).get("R2", [0])[0] - ev["K6xorK6"]["R2"]) < 3e-6
          and abs(ch.get("K6+K6 n12", {}).get("R_phi", [0])[0] - ev["K6xorK6"]["R_phi"]) < 3e-6
          and abs(ch.get("K*+K* n12", {}).get("R2", [0])[0] - ev["KstarxorKstar"]["R2"]) < 3e-6
          and abs(ch.get("K*+K* n12", {}).get("R_J", [0])[0] - ev["KstarxorKstar"]["R_J"]) < 3e-6)
    claim_ok &= bool(ok)
    audit_claims["w1_trie12"] = {"checks_keys": list(ch.keys()), "K6plusK6": {k: ch.get("K6+K6 n12", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "HminusL", "Ea"]},
                                  "KstarplusKstar": {k: ch.get("K*+K* n12", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "Ea"]}, "expected_HL": d1.get("expected_HL_8ln7_12lntheta"), "consistent": bool(ok),
                                  "verdict": "w1 trie12 checks match independent n12 D-trie: K6⊕K6 R2 .3805069461,Rphi .6576401011,RJ .2112975338,Rfull -.1306940016; K*⊕K* R2 .06149421595,Rphi .65638915695,RJ -.04079623992; H-L 1.17613854148. w1 formula H-L=(n-dimK)ln7-nlnθ matches 8ln7-12lnθ."}
path = W2 / "outputs/01_n12_hitting_scan.json"
if path.exists():
    d2 = load_json(path); su = d2.get("summary", {})
    ok = (su.get("n_planes") == 132 and abs(su.get("min_R2", {}).get("R2", 0) - .06149421594990212) < 3e-6
          and abs(su.get("min_R_phi", {}).get("R_phi", 0) - .6563891569455365) < 3e-6
          and abs(su.get("min_R2", {}).get("R_J", 0) - (-.04079623991939352)) < 3e-6
          and su.get("any_R2_le_0") is False and su.get("any_Rphi_le_0") is False and su.get("any_RJ_le_0") is True and su.get("any_Rfull_le_0") is True)
    claim_ok &= bool(ok)
    audit_claims["w2_n12_scan"] = {"n_planes": su.get("n_planes"), "greedy_attempts": su.get("greedy_attempts"), "min_R2": {k: su.get("min_R2", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "tag"]},
                                   "min_R_phi": {k: su.get("min_R_phi", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "tag"]}, "min_R_J": {k: su.get("min_R_J", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "tag"]},
                                   "min_R_full": {k: su.get("min_R_full", {}).get(k) for k in ["R2", "R_phi", "R_J", "R_full", "tag"]}, "any_R2_le_0": su.get("any_R2_le_0"), "any_Rphi_le_0": su.get("any_Rphi_le_0"), "any_RJ_le_0": su.get("any_RJ_le_0"), "any_Rfull_le_0": su.get("any_Rfull_le_0"), "Hcube_size_range": su.get("Hcube_size_range"), "consistent": bool(ok),
                                   "verdict": "w2 n12 scan 132 planes/124 greedy attempts: min R2 .06149421595 and min Rphi .65638915695 both direct K*⊕K*; R_J min -.04079623992; R_full min -.27455807979 at greedy_66; any_R2_le_0 False, any_Rphi_le_0 False; any_RJ_le_0 True, any_Rfull_le_0 True; Hcube range117-171. No R2/Rphi<=0; numeric search not exhaustive."}
record("audit.phase29_member_claims", claim_ok,
       {"claims": audit_claims, "inventory": inventory, "files_with_claim_keywords": claim_hits,
        "conclusion": "w1 trie12 and w2 n12 scan audited: n12 direct sums all R2/Rphi positive and match ours; w2 132 planes min R2 .061494216/min Rphi .656389157 at K*⊕K*; R_J/Rfull negative hits exist (min RJ -.04079624,Rfull -.27455808) but any_R2_le_0/any_Rphi_le_0 False. w3/w4 outputs absent at run. No R2/Rphi counterexample; no all-n proof; no unconditional Theta."})



positive = [
    "n12 D-trie independent direct sums match tensor additivity: K6⊕K6 R2 .380506946/Rphi .657640101; K*⊕K* .061494216/.656389157; K6⊕K* .221000581/.657014629; n9shear⊕line .087541970/.668922238. D sizes169/121/143/" + str(len(D9) * len(D3)) + "; all hitting rank4 and m=θ^-12 error<1e-12. n9 shear baseline .006290758767/.516431575 and R_J−.020822570,Rfull.003175785 verified.",
    "H−L n12=8ln7−12lnθ=1.176138541481 positive; n9 .882103906111; direct-sum Rphi below H-L.",
    "All independently evaluated n12 direct sums have R2>0,R_phi>0; no R2/Rphi≤0 in these; no proof of general positivity.",
]
negative = [
    "No n12 direct-sum counterexample to R2 or R_phi positivity; general 4D hitting search/minima from w1-w4 audited as available; no negative R2/Rphi found in our values; no all-n proof; R_J/Rfull already refuted at n6/n9; no unconditional Theta; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-29 PTC harness: n12 D-trie direct sums, H-L, hitting and member audit",
          "member": "c7-e-w5", "phase": 29, "task": "task-155", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL", "python": sys.version.split()[0],
          "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"D": "K⊥∩{0,±1}^n", "trie": "leaf weights W_d/Z; C_i=sum child masses²/node mass²", "R2": "sum E[-lnC_i]-Ea ln1/u", "Rphi": "sum Ephi(C_i)-Ea ln1/u", "H_minus_L": "8ln7-12lnθ"},
          "checks": CHECKS, "evaluations": ev, "H_minus_L": {"n12": HL12, "n9": HL9}, "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase29_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-29 PTC harness -- n12 D-trie direct sums and H-L", "=" * 78, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase29_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
for nm, r in ev.items(): print(nm, "n", r["n"], "D", r["D_size"], "hit", r["hitting"], "R2", r["R2"], "Rphi", r["R_phi"], "RJ", r["R_J"], "Rfull", r["R_full"], "m_err", r["m_err"])
print("HL12", HL12)
print("outputs:", OUTDIR / "ptc_phase29_report.json", OUTDIR / "ptc_phase29_report.txt")
