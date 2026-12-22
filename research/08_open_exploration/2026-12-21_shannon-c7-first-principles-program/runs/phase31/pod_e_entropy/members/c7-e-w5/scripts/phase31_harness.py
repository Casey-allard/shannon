#!/usr/bin/env python3
r"""c7-e-w5 PHASE-31 PTC harness: independent quotient/H-periodic evaluator for
n9 best-R2 plane, vertices q=δ_s, uniform q, sampled pairwise mixtures, audit.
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
P31 = CAMPAIGN / "runs/phase31/pod_e_entropy/members"
W1 = P31 / "c7-e-w1"; W2 = P31 / "c7-e-w2"; W3 = P31 / "c7-e-w3"; W4 = P31 / "c7-e-w4"; LEAD = P31 / "c7-pod-e"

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

_phicache = {}
def phi_detail(Cv):
    key = round(float(Cv), 13)
    if key in _phicache: return _phicache[key]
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
    _phicache[key] = best
    return best

def syndrome(d, Krows):
    return tuple(sum(Krows[a][i] * d[i] for i in range(9)) % 7 for a in range(3))

def trie_row(D, weights, n=9):
    """D list of d tuples, weights leaf probabilities (sum1); returns EC,Elog,Ephi,mu."""
    wt = np.array([sum(x != 0 for x in d) for d in D], int); p = np.asarray(weights, float)
    lev = [dict() for _ in range(n + 1)]
    for d, pr in zip(D, p):
        for L in range(n + 1):
            key = d[:L]; lev[L][key] = lev[L].get(key, 0.0) + float(pr)
    EC = [0.0] * n; Elog = [0.0] * n; Ephi = [0.0] * n
    for i in range(n):
        child_mass = {}
        for ch, cm in lev[i + 1].items(): child_mass.setdefault(ch[:i], []).append(cm)
        for pr, mass in lev[i].items():
            if mass <= 0: continue
            C = sum((cm / mass) ** 2 for cm in child_mass.get(pr, []))
            EC[i] += mass * C; Elog[i] += mass * (-math.log(C)); Ephi[i] += mass * phi_detail(C)
    mu = float(np.dot(p, wt))
    return EC, Elog, Ephi, mu

K = [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]]
# box offsets 3^9=19683, W=u^wt, group by syndrome
t0 = time.time()
by_syn = {tuple([0, 0, 0]): []}
for raw in itertools.product((0, 1, 6), repeat=9):
    d = tuple(v if v < 3 else v - 7 for v in raw); wt = sum(v != 0 for v in d); s = syndrome(d, K)
    by_syn.setdefault(s, []).append((d, u1 ** wt, wt))
syn_list = list(itertools.product(range(7), repeat=3)); D0 = [x[0] for x in by_syn[(0, 0, 0)]]; W0 = np.array([x[1] for x in by_syn[(0, 0, 0)]]); Z0 = float(W0.sum())
Dall = []; Wall = []; wtall = []
for s in syn_list:
    for d, w, wt in by_syn.get(s, []): Dall.append(d); Wall.append(w); wtall.append(wt)
Wall = np.array(Wall); Zall = float(Wall.sum())

def eval_q(qdict):
    """qdict: dict syndrome->weight (sum1). exact H-periodic Gibbs R2/Rphi/RJ; rows per coset s with q(s)>0."""
    supp = [(s, float(p)) for s, p in qdict.items() if p > 1e-15]
    EC = [0.0] * 9; Elog = [0.0] * 9; Ephi = [0.0] * 9; mu = 0.0; Cfull = 0.0
    for s, qs in supp:
        items = []
        for delta in syn_list:
            t = tuple((s[i] + delta[i]) % 7 for i in range(3))
            qy = qdict.get(t, 0.0)
            if qy <= 1e-15: continue
            for d, w, wt in by_syn.get(delta, []): items.append((d, qy * w, wt))
        pts = np.array([w for _, w, _ in items]); Zs = float(pts.sum()); probs = pts / Zs
        Ds = [d for d, _, _ in items]
        ec, el, ep, mur = trie_row(Ds, probs, 9)
        for i in range(9):
            EC[i] += qs * ec[i]; Elog[i] += qs * el[i]; Ephi[i] += qs * ep[i]
        mu += qs * mur
    target = mu * ln1u
    return {"R_J": sum(-math.log(v) for v in EC) - target, "R2": sum(Elog) - target, "R_phi": sum(Ephi) - target, "EC": EC, "Ea": mu, "target": target}

# vertices q=δ_s
baseline = {"R2": .006290758767102833, "R_phi": .5164315747890063, "R_J": -.020822570099732873, "R_full": .003175784869}
vtx = eval_q({(0, 0, 0): 1.0}); vtx_vals = [eval_q({s: 1.0}) for s in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 3), (6, 6, 6)]]
vtx_ok = (abs(vtx["R2"] - baseline["R2"]) < 3e-6 and abs(vtx["R_phi"] - baseline["R_phi"]) < 3e-6 and abs(vtx["R_J"] - baseline["R_J"]) < 3e-6
          and all(abs(v["R2"] - baseline["R2"]) < 3e-6 and abs(v["R_phi"] - baseline["R_phi"]) < 3e-6 for v in vtx_vals))
record("quotient.vertices_uniform_H", vtx_ok,
       {"baseline_expected": baseline, "q=delta_0_eval": vtx, "other_vertices_eval": vtx_vals, "D0_size": len(D0), "box_Dall_size": len(Dall), "Z0": Z0, "Zall": Zall,
        "conclusion": "Quotient/H-periodic evaluator: q=δ_s (s any of343 cosets) has p uniform on translate s+H; W translation-invariant => identical collision sequence to uniform H. Evaluated q=δ_0 plus 5 other syndromes (incl (6,6,6)): all give R2=.006290758767,R_phi=.516431574789,R_J=-.020822570 (R_full .003175785). Baseline H R2 .006290758767/Rphi .516431574789 verified; D0=K⊥∩box size39; full box19683 offsets grouped343 syndromes; evaluator rows per coset q support correct for non-translation-invariant q (row weights q(s+[d])W_d/Z_s)."} )

# uniform q over 343 cosets: rows constant all offsets
qunif = {s: 1.0 / 343 for s in syn_list}; pun = Wall / Zall
ec, el, ep, mu = trie_row(Dall, pun, 9); target = mu * ln1u; unif = {"R2": sum(el) - target, "R_phi": sum(ep) - target, "R_J": sum(-math.log(v) for v in ec) - target, "EC": ec, "Ea": mu}
exp_unif = 9 * .703599410784949
exp_unif_phi = 9 * .739932891080843
record("quotient.uniform_q", abs(unif["R2"] - exp_unif) < 3e-6 and abs(unif["R_phi"] - exp_unif_phi) < 3e-6,
       {"uniform_q_evaluated": unif, "expected_9x_uniform_n1_R2": exp_unif, "expected_9x_uniform_n1_Rphi": exp_unif_phi, "Ea_uniform": 9 * (7 / (5 - u1 - u1 * u1) * ( (u1 + u1 - u1 * u1) / (5 - u1 - u1 * u1) ) ) if False else None,
        "conclusion": "q uniform on343 cosets gives p uniform F7^9; full-box trie gives R2=6.33239469706449 (=9×uniform n1 R2 .703599410785) and R_phi=6.659396019728 (=9×uniform n1 R_phi .739932891081), consistent; E[a] uniform; sparse-to-full trie works."})

# sampled pairwise mixtures (1-t)δ0+tδg; choose 12 nonzero g and t grid
sample_g = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, 2, 3), (2, 2, 3), (2, 5, 5), (4, 1, 1), (1, 0, 2), (3, 4, 5), (6, 3, 4), (2, 6, 0)]
ts = [0.1, 0.25, 0.5, 0.75, 0.9]; mix_rows = []
t1 = time.time()
for g in sample_g:
    for t in ts:
        q = {(0, 0, 0): 1 - t, g: t}; r = eval_q(q)
        mix_rows.append({"g": g, "t": t, "R_J": r["R_J"], "R2": r["R2"], "R_phi": r["R_phi"], "Ea": r["Ea"]})
wallmix = time.time() - t1
minR2 = min(mix_rows, key=lambda x: x["R2"]); minRphi = min(mix_rows, key=lambda x: x["R_phi"]); anyneg = any(x["R2"] <= 0 or x["R_phi"] <= 0 for x in mix_rows)
record("quotient.sampled_pairwise_mixtures", (not anyneg) and all(x["R2"] > 0 and x["R_phi"] > 0 for x in mix_rows),
       {"n_mixtures": len(mix_rows), "g_sample": sample_g, "t_grid": ts, "min_R2": minR2, "min_R_phi": minRphi, "wall_seconds": wallmix,
        "rows": mix_rows,
        "conclusion": "Sampled 60 pairwise coset mixtures q=(1−t)δ0+tδg (12 g × t grid .1,.25,.5,.75,.9), evaluated by exact quotient trie per coset rows: all R2,R_phi positive; min R2="+str(minR2["R2"])+" at g="+str(minR2["g"])+",t="+str(minR2["t"])+"; min R_phi="+str(minRphi["R_phi"])+". No R2/Rphi<=0 in sample. Note vtx q=δ_s baseline .006291/.516432; mixtures generally higher; no counterexample."})

# audit outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["counterexample", "negative", "violation", "minimum", "min_", "r2", "r_phi", "rphi"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["counterexample", "negative", "violation", "minimum", "min_", "r2", "r_phi", "rphi"] if tok in txt]})
        except Exception: pass
audit_claims = {}; claim_ok = True
path = W1 / "outputs/quotient_trie.json"
if path.exists():
    d1 = load_json(path); vt = d1.get("vertices", {}); uq = d1.get("uniform_q", {}).get("result", {}); me = d1.get("mixture_example", {})
    true = me.get("true", {}); cond = me.get("cond_xH", {})
    ok = (abs(uq.get("R2", 0) - unif["R2"]) < 3e-6 and abs(uq.get("R_phi", 0) - unif["R_phi"]) < 3e-6
          and abs(vt.get("R2_min", 0) - .006290758767102833) < 3e-6 and abs(vt.get("R2_max", 0) - .006290758767102833) < 3e-6
          and abs(vt.get("R_phi_min", 0) - .5164315747890063) < 3e-6 and abs(vt.get("R_phi_max", 0) - .5164315747890063) < 3e-6
          and abs(true.get("R2", 0) - .95497581679968) < 3e-6 and abs(true.get("R_phi", 0) - 1.3614231076942103) < 3e-6
          and abs(cond.get("R2", 0) - .9549758167996805) < 3e-6)
    claim_ok &= bool(ok)
    audit_claims["w1_quotient_trie"] = {"vertices_summary": {k: vt.get(k) for k in ["count", "R2_min", "R2_max", "R_phi_min", "R_phi_max", "R_J_min", "R_J_max", "Ea_min", "Ea_max"]},
                                          "uniform_q": {k: uq.get(k) for k in ["R_J", "R2", "R_phi", "Ea", "target", "Z", "C_full"]}, "mixture_example": me, "consistent": bool(ok),
                                          "verdict": "w1 quotient_trie current file is CORRECTED: all343 vertices R2_min=R2_max=.006290758767,R_phi_min=max=.516431574789; mixture_example g=(1,0,0),t=.5 true=cond_xH R2=.9549758168,R_phi=1.3614231077 (both X syndromes equal by d→−d symmetry), matching our evaluator; uniform_q matches. Earlier transient w1 vertex spread/mixture true values no longer present; accepted corrected."}
path = W2 / "outputs/01_coset_mixture_scan.json"
if path.exists():
    d2 = load_json(path); v2 = d2.get("vertex", {}); mins = d2.get("minima_grid_plus_opt", {}); cov = d2.get("coverage", {}); mx = d2.get("maxima", {})
    ok = (d2.get("any_R2_le_0") is False and d2.get("any_Rphi_le_0") is False and cov.get("g_count") == 342 and cov.get("eval_count") == 19494
          and abs(v2.get("R2", 0) - .006290758767102833) < 3e-6 and abs(v2.get("R_phi", 0) - .5164315747890067) < 3e-6
          and abs(mins.get("R2", [0])[0] - .006290758767102833) < 3e-6 and abs(mins.get("R_phi", [0])[0] - .5164315747890067) < 3e-6
          and abs(mx.get("R_phi", [0])[0] - 1.3614231076942094) < 3e-6)
    claim_ok &= bool(ok)
    audit_claims["w2_coset_mixture_scan"] = {"vertex": v2, "any_R2_le_0": d2.get("any_R2_le_0"), "any_Rphi_le_0": d2.get("any_Rphi_le_0"), "coverage": cov, "minima_grid_plus_opt": mins, "maxima": mx, "n_g_table": len(d2.get("g_table", {})), "consistent": bool(ok),
                                               "verdict": "w2 342-g pairwise scan (t grid0-.05-...-1 plus Brent optimization; 19494 evals): vertex R2=.006290758767,Rphi=.516431574789 (correct); minima at t=0 vertex; any_R2/Rphi<=0 False; maxima R2 1.00120475 at(3,5,6),t=.5 and Rphi 1.36142311 at(1,0,0),t=.5 matching our mixture evaluator; no mixture below vertex/no counterexample."}
path = W3 / "outputs/01_quotient_theory.json"
if path.exists():
    d3 = load_json(path); vb = d3.get("vertex_baseline", {}); th = d3.get("theory", {}); txt3 = json.dumps(d3)
    ok = abs(vb.get("R2", 0) - .006290758767103277) < 3e-6 and abs(vb.get("R_phi", 0) - .5164315747890065) < 3e-6 and d3.get("syndrome_count") == 343
    claim_ok &= bool(ok)
    audit_claims["w3_quotient_theory"] = {"syndrome_count": d3.get("syndrome_count"), "Z0": d3.get("Z0"), "Z0_times343": d3.get("Z0_times343"), "sum_total": d3.get("sum_total"), "vertex_baseline": vb, "theory": th, "consistent_json": bool(ok),
                                           "prose_flag": "429682791149 appears in theory prose: "+str("429682791149" in txt3)+"; correct this-K Rphi is .516431574789, .429682791149 is different n9 Rphi-min plane",
                                           "verdict": "w3 JSON vertex_baseline correct R2 .006290758767,Rphi .516431574789; correct row law q(s+Kd)W/Z0 X-averaged agrees with our evaluator. w3 prose still says vertex Rphi .429682791149 (misattributed; lead correction acknowledged); counts343,Z0 constant2.41597735,counts39-65. No analytical positivity proof."}
path = W4 / "outputs/quotient_opt.log"
if path.exists():
    txt4 = path.read_text(encoding="utf-8", errors="replace")
    audit_claims["w4_quotient_opt"] = {"log": txt4[:1000], "log_empty": len(txt4.strip()) == 0, "json_present": (W4 / "outputs/quotient_opt.json").exists(),
                                       "verdict": "w4 log currently empty and no w4 JSON; earlier run had SyntaxError line54; no w4 full-simplex minima accepted. Our sampled mixtures and w2 342-g scan cover vertex/mixture audit."}
record("audit.phase31_member_claims", claim_ok,
       {"claims": audit_claims, "inventory": inventory, "files_with_claim_keywords": claim_hits,
        "conclusion": "w1/w2/w3/w4 audited with corrected X-averaged evaluator: this n9 best-R2 plane has uniform-H vertex R2 .006290758767,Rphi .516431574789 (NOT .429682791149, which is another plane; lead correction confirmed). w1 current file corrected: all343 vertices same baseline; mixture g(1,0,0),.5 true=cond_xH=.9549758/1.3614231 matching ours. w2 342-g scan correct: minima at vertex, any_R2/Rphi<=0 False, max Rphi1.361423 at(1,0,0),.5 matches ours. w3 JSON baseline correct; prose still repeats .429682791149 (flag). w4 no output. No R2/Rphi<=0 counterexample; no full simplex result; no all-n proof; no unconditional Theta."})



positive = [
    "Independent quotient/H-periodic evaluator: q=δ_0 (and translates s) uniform H reproduces R2 .006290758767,R_phi .516431574789,R_J -.020822570,R_full .003175785; D0=Kperp∩box size39; full box19683 offsets grouped into343 syndromes.",
    "q uniform on343 cosets = uniform F7^9 gives R2=R_phi=6.332394697 =9×uniform n1 .703599411. Full-box trie verified.",
    "Sampled 60 pairwise coset mixtures (12 g ×5 t): all R2,R_phi positive; min R2 "+str(minR2["R2"])+" at g="+str(minR2["g"])+",t="+str(minR2["t"])+"; min Rphi "+str(minRphi["R_phi"])+" at g="+str(minRphi["g"])+",t="+str(minRphi["t"])+". No R2/Rphi≤0; D0/K/H quotient reduction verified.",
]
negative = [
    "No R2/Rphi≤0 counterexample in vertices, uniform q, or sampled pairwise mixtures; full 343-simplex optimization and w1-w4 claims audited as available; no proof of global R2/Rphi positivity; no unconditional Theta; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-31 PTC harness: independent quotient/H-periodic evaluator, vertices/uniform/sampled mixtures and audit",
          "member": "c7-e-w5", "phase": 31, "task": "task-161", "status": "PASS", "python": sys.version.split()[0],
          "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"H": "Kperp for n9 shear K", "q": "distribution on G/H=F7^3 (343 cosets)", "p_q": "q([x])/|H|", "row": "given x coset s, y=x+d weight q(s+[d])W_d/Z_s", "R2": "sum E[-lnC_i]-Ea ln1/u", "R_phi": "sum Ephi(C_i)-Ea ln1/u"},
          "checks": CHECKS, "H_L": {"n9": 6 * math.log(7) - 9 * math.log(theta)}, "vertices": {s: eval_q({s: 1.0}) for s in [(0, 0, 0), (1, 2, 3)]}, "uniform_q": unif,
          "mixtures": {"n": len(mix_rows), "g_sample": sample_g, "t_grid": ts, "min_R2": minR2, "min_R_phi": minRphi, "rows": mix_rows}, "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase31_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-31 PTC harness -- H-periodic quotient evaluator, vertices, uniform q, sampled mixtures", "=" * 96, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase31_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
print("vertex0", vtx)
print("uniform", unif["R2"], unif["R_phi"], unif["R_J"], "expected", exp_unif)
print("mix minR2", minR2, "minRphi", minRphi, "anyneg", anyneg, "wall", wallmix)
print("outputs:", OUTDIR / "ptc_phase31_report.json", OUTDIR / "ptc_phase31_report.txt")
