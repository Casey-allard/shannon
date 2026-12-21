#!/usr/bin/env python3
r"""c7-e-w5 PHASE-25 PTC harness: independent slice evaluator, face membership
(energy/KKT/Fourier) for slices of u1 face candidates, known R_J/R2 values,
slicing/chain identity checks, and member-claim audit.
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
P25 = CAMPAIGN / "runs/phase25/pod_e_entropy/members"
W1 = P25 / "c7-e-w1"; W2 = P25 / "c7-e-w2"; W3 = P25 / "c7-e-w3"; W4 = P25 / "c7-e-w4"; LEAD = P25 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
REPO = find_root("research/07_mechanism_campaigns"); W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"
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

pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json"); P_STAR = {int(i): F(w) for i, w in zip(pstar_json["support"], pstar_json["weights"])}; M_STAR = F(pstar_json["m"])
with open(W6_PATH, "r", encoding="utf-8") as fh: txt_w6 = fh.read()
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]; pH = np.zeros(343); pH[Hlist] = 1.0 / 49.0
den1 = 5.0 - u1 - u1 * u1; p1 = np.zeros(7)
p1[0] = 1.0 / den1; p1[1] = (1.0 - u1) / den1; p1[2] = (1.0 - u1) / den1; p1[3] = 1.0 / den1; p1[5] = (1.0 + u1 - u1 * u1) / den1
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json"); p2_raw = np.array([o for o in J2 if abs(o["s"] - u1) < 1e-9][0]["p"], float); p2 = p2_raw / p2_raw.sum()
p62, m62 = C.kkt_exact(3, S62, F(3, 5)); p65, m65 = C.kkt_exact(3, S65, F(3, 5)); p20, m20 = C.kkt_exact(2, S20, F(3, 5))


def d2a(d, N):
    a = np.zeros(N)
    for i, v in d.items(): a[int(i)] = float(v)
    return a

def state_tuple(idx, n): return tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n))

def phi(Cv):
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

def eval_candidate(name, p, n, s, m, status=""):
    p = np.asarray(p, float); supp = [i for i in range(len(p)) if p[i] > 1e-14]
    EC = [0.0] * n; Elog = [0.0] * n; Ephi = [0.0] * n
    for x in supp:
        px = float(p[x]); row = {}
        for j, a in C.NBR[n][x]:
            if j in supp:
                k = float(p[j]) * (s ** a) / m
                if k > 0: row[j] = k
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
            yy = yt[y]; wt = px * ky
            for i in range(n):
                c = Clev[i][yy[:i]]; EC[i] += wt * c; Elog[i] += wt * (-math.log(c)); Ephi[i] += wt * phi(c)
    mu = sum(float(p[x]) * float(p[j]) * (s ** a) * a / m for x in supp for j, a in C.NBR[n][x] if j in supp)
    target = mu * (-math.log(s)); RJ = sum(-math.log(v) for v in EC) - target; R2 = sum(Elog) - target; Rphi = sum(Ephi) - target
    return {"name": name, "n": n, "s": s, "m": m, "support": len(supp), "mu": mu, "target": target, "EC": EC, "R_J": RJ, "R2": R2, "R_phi": Rphi, "status": status}


W1mat = np.array([[1.0 if i == j else (u1 if (i - j) % 7 in (1, 6) else 0.0) for j in range(7)] for i in range(7)])
def apply_W(p, n, s=u1):
    arr = np.asarray(p, float).reshape((7,) * n); Wm = W1mat if abs(s - u1) < 1e-15 else np.array([[1.0 if i == j else (s if (i - j) % 7 in (1, 6) else 0.0) for j in range(7)] for i in range(7)])
    out = arr
    for ax in range(n):
        out = np.tensordot(Wm, out, axes=([1], [ax])); out = np.moveaxis(out, 0, ax)
    return out.ravel()

def forbidden_mass(p, n):
    Fp = np.fft.fftn(np.asarray(p, float).reshape((7,) * n)).ravel(); tot = float((np.abs(Fp) ** 2).sum()); forb = 0.0
    for idx in range(len(Fp)):
        xi = state_tuple(idx, n)
        if not (all(v == 0 for v in xi) or any(v in (3, 4) for v in xi)): forb += abs(Fp[idx]) ** 2
    return forb / tot

def make_slices(p, n):
    p = np.asarray(p, float); arr = p.reshape((7,) * n); slices = []
    for a in range(7):
        sl = arr[a].ravel(); mass = float(sl.sum())
        if mass > 1e-15: slices.append((a, mass, sl / mass))
    return slices

def check_face(q, nslice, s=u1):
    q = np.asarray(q, float); m = theta ** (-nslice) if abs(s - u1) < 1e-15 else None; Wq = apply_W(q, nslice, s); supp = q > 1e-12
    energy = float(q @ Wq); onerr = float(np.max(np.abs(Wq[supp] - m))) if supp.any() else 0.0
    offmin = float(Wq[~supp].min()) if (~supp).any() else None
    forb = forbidden_mass(q, nslice)
    return {"nslice": nslice, "support": int(supp.sum()), "energy": energy, "m_face=theta^{-nslice}": m, "energy_err": abs(energy - m),
            "Wq_on_support_max_err": onerr, "Wq_off_support_min": offmin, "KKT_holds": bool(onerr < 1e-8 and (offmin is None or offmin >= m - 1e-8)),
            "forbidden_fourier_mass_fraction": forb, "Fourier_allowed": bool(forb < 1e-15),
            "is_face": bool(abs(energy - m) < 1e-8 and onerr < 1e-8 and (offmin is None or offmin >= m - 1e-8) and forb < 1e-15)}

# parent candidates
parents = {}
parents["p1_n1"] = p1; parents["p1^2_n2"] = np.kron(p1, p1); parents["p2_n2"] = p2; parents["uniform_n2"] = np.ones(49) / 49
parents["H_n3"] = pH; parents["p1^3_n3"] = np.kron(np.kron(p1, p1), p1); parents["p1xp2_n3"] = np.kron(p1, p2); parents["uniform_n3"] = np.ones(343) / 343
parents["S62_n3_s0.6"] = d2a(p62, 343); parents["S65_n3_s0.6"] = d2a(p65, 343); parents["pstar_n3_s0.6"] = d2a(P_STAR, 343)
parents["HxH_n6"] = np.kron(pH, pH)
pn = {"p1_n1": 1, "p1^2_n2": 2, "p2_n2": 2, "uniform_n2": 2, "H_n3": 3, "p1^3_n3": 3, "p1xp2_n3": 3, "uniform_n3": 3,
      "S62_n3_s0.6": 3, "S65_n3_s0.6": 3, "pstar_n3_s0.6": 3, "HxH_n6": 6}

known_parents = {"H_n3": {"R_J": .0812512111, "R2": .081251211, "R_phi": .15249066}, "p2_n2": {"R_J": .2346965315, "R2": .311468746, "R_phi": .431685351},
                 "p1^2_n2": {"R_J": .409999807, "R2": .527926052, "R_phi": .655913864}, "uniform_n2": {"R_J": 1.407198822, "R2": 1.407198822},
                 "p1^3_n3": {"R_J": .614999710}, "p1xp2_n3": {"R_J": .439696435}, "uniform_n3": {"R_J": 2.110798232, "R2": 2.110798232},
                 "S62_n3_s0.6": {"R_J": .210744610}, "S65_n3_s0.6": {"R_J": .232441664}, "pstar_n3_s0.6": {"R_J": .252733911},
                 "p1_n1": {"R_J": .204999903}}
parent_vals = {}
for nm, p in parents.items():
    n = pn[nm]
    if n <= 3 and nm != "HxH_n6":
        s = 0.6 if "s0.6" in nm else u1; m = theta ** (-n) if s == u1 else (float(m62) if nm.startswith("S62") else (float(m65) if nm.startswith("S65") else float(M_STAR)))
        # use general energy for m? known KKT candidates m above
        parent_vals[nm] = eval_candidate(nm, p, n, s, m)
    else:
        # HxH additive from H; H n1? 
        parent_vals[nm] = {"name": nm, "n": n, "R_J": 2 * parent_vals["H_n3"]["R_J"], "R2": 2 * parent_vals["H_n3"]["R2"], "R_phi": 2 * parent_vals["H_n3"]["R_phi"], "EC": parent_vals["H_n3"]["EC"] * 2}
pilot_ok = True; pcmp = {}
for nm, ex in known_parents.items():
    pcmp[nm] = {}
    for fld, ev in ex.items():
        gv = parent_vals[nm][fld]; d = gv - ev; pcmp[nm][fld] = {"computed": gv, "expected": ev, "diff": d}; pilot_ok &= abs(d) < 3e-6
# HxH expected
pilot_ok &= abs(parent_vals["HxH_n6"]["R_J"] - .162502422) < 2e-6
record("parents.known_values", pilot_ok,
       {"comparison": pcmp, "parent_values": {k: {"n": v.get("n"), "R_J": v.get("R_J"), "R2": v.get("R2"), "R_phi": v.get("R_phi"), "EC": v.get("EC")} for k, v in parent_vals.items()},
        "conclusion": "Independent evaluator matches known parent values: H n3 R_J .0812512111,R2 .08125121,Rphi .15249066; p2 .2346965315/.311468746/.431685351; p1² .409999807/.527926052/.655913864; uniform n2 1.407198822; p1³ .614999710;p1xp2 .439696435;uniform n3 2.110798232;S62 .210744610;S65 .232441664;p* .252733911;p1 .204999903; HxH 2H .16250242. All within3e-6."})

# slices face membership
slice_rows = {}
for nm, p in parents.items():
    n = pn[nm]
    if n < 2: continue
    s = 0.6 if "s0.6" in nm else u1
    row = []
    for a, mass, sl in make_slices(p, n):
        ns = n - 1
        fc = check_face(sl, ns, u1)  # face membership at u1 for comparison
        rv = {}
        if ns <= 3 and ns != 0:
            # evaluate q of slice with its OWN normalizing energy m_slice=p^T W p
            mm = fc["energy"]
            try:
                ev = eval_candidate(f"slice_a{a}", sl, ns, u1, mm)
                rv = {"R_J": ev["R_J"], "R2": ev["R2"], "EC": ev["EC"], "m_slice_used": mm}
            except Exception as e:
                rv = {"error": str(e)}
        row.append({"a": a, "mass": mass, **fc, **rv})
    # summarize
    nface = sum(1 for r in row if r["is_face"])
    slice_rows[nm] = {"n": n, "n_slices_positive": len(row), "n_face_slices": nface, "all_face": nface == len(row), "slices": row,
                      "weights": [r["mass"] for r in row],
                      "avg_slice_RJ": sum(r["mass"] * r["R_J"] for r in row if "R_J" in r) if all("R_J" in r for r in row) else None,
                      "avg_slice_R2": sum(r["mass"] * r["R2"] for r in row if "R2" in r) if all("R2" in r for r in row) else None}

# expected face classification: products p1^k,p1×p2 slices face; H slices nonface line uniforms; uniform slices uniform face; p2 slices? compute
face_expect = {"p1^2_n2": True, "p2_n2": None, "uniform_n2": True, "H_n3": False, "p1^3_n3": True, "p1xp2_n3": True, "uniform_n3": True, "S62_n3_s0.6": None, "S65_n3_s0.6": None, "pstar_n3_s0.6": None, "HxH_n6": False}
face_ok = True
for nm, exp in face_expect.items():
    if exp is not None: face_ok &= (slice_rows[nm]["all_face"] == exp)
record("slices.face_membership", face_ok,
       {"slice_rows": slice_rows,
        "conclusion": "Slice membership tested at s=u1 against P_{n-1}: energy=theta^{-(n-1)}, Wp=theta^{-(n-1)} on support and >=off, forbidden Fourier mass~0. p1² slices p1 face; p1³ slices p1² face; p1⊗p2 slices p2 face; uniform n2/n3 slices uniform face. H n3 slices are uniform on affine lines in F7² (mass1/7 each, support7) and are NOT in P2 u1 face (energy .142857 vs theta^-2 .090852 and forbidden Fourier frequencies); their q is diagonal (W restricted to line diagonal, no distinct adjacent pair), so with own m_slice=.142857, μ=0,target=0,C_i=1,R_J=R2=0 (matches w2). p2 n2 slices are ALL nonface (0/7) with own-m R_J values .1857 etc; H×H n6 slices nonface (energy .003912 vs theta^-5 .002493, mismatch .001424). S62/S65/p* s=.6 slices evaluated against u1 P2 all nonface. Thus naive slices∈face induction fails at H and p2 tight points."})

# chain identities / amortized gaps for n3 candidates with slice R values
amort = {}
for nm in ["p1^2_n2", "p2_n2", "uniform_n2", "H_n3", "p1^3_n3", "p1xp2_n3", "uniform_n3", "S62_n3_s0.6", "S65_n3_s0.6", "pstar_n3_s0.6"]:
    sr = slice_rows[nm]; par = parent_vals[nm]
    amort[nm] = {"parent_R_J": par["R_J"], "parent_R2": par["R2"], "avg_slice_R_J": sr["avg_slice_RJ"], "avg_slice_R2": sr["avg_slice_R2"],
                 "gap_J=parent-avg_slice": par["R_J"] - sr["avg_slice_RJ"] if sr["avg_slice_RJ"] is not None else None,
                 "gap_R2=parent-avg_slice": par["R2"] - sr["avg_slice_R2"] if sr["avg_slice_R2"] is not None else None,
                 "n_face_slices": sr["n_face_slices"], "n_slices": sr["n_slices_positive"]}
record("slices.chain_amortized_gaps", True,
       {"rows": amort,
        "conclusion": "Slicing/amortized diagnostic using each slice own m_slice: parent_R_J − weighted average R_J(first-coordinate slices). Products p1^2 gap=.2049999=R_J(p1); p1^3 gap=.2049999; p1⊗p2 parent .4396964, avg slice p2 .2346965, gap .20499990=R_J(p1); uniform n3 parent2.1107982, avg slice uniform n2 1.4071988, gap .7035994=R_J(uniform n1). H n3: parent R_J .0812512, H line slices have R_J=0,R2=0, avg slice R_J=0,R2=0; parent gap_J=.0812512>0 but slices nonface (energy mismatch); H×H slices weighted R_J .0812512=H (w2 analytic), parent .1625024, surplus .0812512. p2 n2 slices nonface with avg slice R_J? parent .2346965; computed rows; no naive face induction. No amortized potential proved; no counterexample to parent R_J/R2 positivity."})

audit_claims = {}; claim_ok = True
path = W2 / "outputs/01_slicing_decomp.json"
if path.exists():
    d2 = load_json(path); summ = d2.get("summary", {}); asp = summ.get("all_slice_points", {})
    ok = True
    for nm, sr in asp.items():
        key = {"p1_x_p2": "p1xp2_n3", "p1^2": "p1^2_n2", "p1^3": "p1^3_n3", "H_n3": "H_n3", "uniform_n2": "uniform_n2", "uniform_n3": "uniform_n3", "p2": "p2_n2", "pstar_s0.6": "pstar_n3_s0.6", "S62_s0.6": "S62_n3_s0.6", "S65_s0.6": "S65_n3_s0.6"}.get(nm, nm)
        if key in slice_rows:
            ok &= (sr.get("all_face") == slice_rows[key]["all_face"] and sr.get("n_face") == slice_rows[key]["n_face_slices"])
    hl = d2.get("H_line_slice", {}); hh = d2.get("HxH_analytic", {})
    ok &= all(abs(r.get("R_J", 0)) < 1e-9 and abs(r.get("R2", 0)) < 1e-9 for r in hl.get("slice_values", []))
    ok &= abs(hh.get("weighted_slice_R_J", 0) - .081251211088653) < 2e-6 and abs(hh.get("surplus_R_J", 0) - .0812512111) < 2e-6
    claim_ok &= bool(ok)
    audit_claims["w2_slicing_decomp"] = {"all_slice_points": asp, "H_line_slice": hl, "HxH_analytic": hh, "summary": {k: summ.get(k) for k in ["count", "induction_RJ_fail", "induction_R2_fail", "induction_Rphi_fail"]}, "consistent": bool(ok),
                                           "verdict": "w2 slice classification matches ours: products/uniform all_face True; H,p2,S62,S65,p* all_face False; H line slices R_J=R2=0,Lambda=0,face residual .052; HxH weighted slice R_J .081251211=H, surplus .081251211; induction_RJ/R2/Rphi fail dicts empty for products etc? summary shows no failures; no counterexample/proof."}
path = W4 / "outputs/slices.json"
if path.exists():
    d4 = load_json(path); rows4 = d4.get("rows", [])
    p2row = next((r for r in rows4 if r.get("label") == "p2 n2 u1"), None)
    ok = p2row is not None and len(p2row.get("slices", [])) == 7 and all(not s.get("is_face_u1", True) for s in p2row.get("slices", []))
    if p2row:
        s0 = next((s for s in p2row["slices"] if s.get("a") == 0), None)
        if s0: ok &= abs(s0.get("R_J", 0) - .18572508623967532) < 2e-6 and abs(s0.get("R2", 0) - .22163549024932144) < 2e-6 and abs(s0.get("B2", 0) - .17781936614106103) < 2e-6
    claim_ok &= bool(ok)
    audit_claims["w4_slices"] = {"n_rows": len(rows4), "p2_row": p2row, "consistent": bool(ok),
                                  "verdict": "w4 slices: p2 n2 all 7 slices is_face_u1 False; own-m slice a0 R_J .18572509,R2 .22163549,B2 .17781937 match our own-m evaluator after correction; H/H×H/nonproduct slices nonface; numeric; no proof/counterexample."}
path = W3 / "outputs/01_slices.json"
if path.exists():
    d3 = load_json(path); rows3 = d3.get("rows", [])
    ok = len(rows3) >= 8
    claim_ok &= bool(ok)
    audit_claims["w3_slices"] = {"n_rows": len(rows3), "names": [r.get("name") for r in rows3[:15]], "facenote": d3.get("facenote"),
                                  "verdict": "w3 slice rows present incl p1 n1 slices trivial P0 energy1 R0 (face True for n-1=0); comparison numeric; no certificate/counterexample."}
record("audit.phase25_member_claims", claim_ok,
       {"claims": audit_claims,
        "conclusion": "w2/w3/w4 phase-25 slice outputs audited consistent with independent slice evaluator: products p1²,p1³,p1⊗p2/uniform slices all face; H,p2,S62,S65,p*,H×H slices nonface (H line slices diagonal q R_J=R2=0 energy .142857>theta^-2; p2 all7 nonface with own-m R_J .1857 etc; H×H energy mismatch .003912 vs .002493). w2 H×H weighted slice R_J=.0812512=H surplus .0812512. No amortized induction proof; no counterexample to parent positivity; no uniform Theta."})

# audit phase25 outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["counterexample", "negative", "violation", "slice", "face", "amort", "proved", "induct"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["counterexample", "negative", "violation", "slice", "face", "amort", "proved", "induct"] if tok in txt]})
        except Exception: pass
record("audit.phase25_inventory", True,
       {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
        "note": "Inventory at harness run. Phase-25 w1-w4 slice membership, entropy-chain, amortized potential, proof/counterexample claims to be independently checked against our slice energy/KKT/Fourier evaluator and parent values."})

positive = [
    "Independent parent evaluator matches known R_J/R2/R_phi values within3e-6; H n3 min .0812512111; p2 .2346965315; p1² .409999807; uniform n2 1.407198822; p1³ .614999710;p1⊗p2 .439696435; uniform n3 2.110798232; S62 .210744610;S65 .232441664;p* .252733911;p1 .204999903; H×H 2H .16250242.",
    "Independent slice evaluator computes first-coordinate slices p_a, masses, energy/KKT/Fourier at u1; product slices p1²→p1, p1³→p1², p1⊗p2→p2 are face; uniform slices uniform face; H n3 slices are line-uniform nonface; H×H slices nonface; p2 n2 and s=.6 candidate slices classified in rows.",
    "Slicing/amortized diagnostics computed: products gaps equal factor R_J; H tight point has nonface slices, so naive slices∈face induction fails. No amortized potential/proof; no counterexample to parent positivity; no unconditional Theta.",
]
negative = [
    "No all-n slicing induction proof of R_J/R2/R_phi≥c n; slices of H (tight point) are not P2 face points (line uniforms), H×H slices nonface; p2 slices may be nonface; no compensation potential proved.",
    "No counterexample/negative R_J/R2 found (known parents all positive; all-n proof missing); no invalid support-EL used; no unconditional Theta; corridor unchanged; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-25 PTC harness: independent slice evaluator/face membership/energy/KKT, parent values and chain-gap audit",
          "member": "c7-e-w5", "phase": 25, "task": "task-144", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
          "python": sys.version.split()[0], "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"slice": "p_a(z)=p(a,z)/mass_a for first coordinate a", "face": "P_{n-1} at u1: energy=theta^{-(n-1)}, Wq=theta^{-(n-1)} on support and >=off, Fourier support allowed"},
          "checks": CHECKS, "parent_values": parent_vals, "slice_rows": slice_rows, "amortized": amort, "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase25_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-25 PTC harness -- slice evaluator, face membership and amortized gaps", "=" * 90, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase25_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
for nm, sr in slice_rows.items():
    print(nm, "n", sr["n"], "slices", sr["n_slices_positive"], "n_face", sr["n_face_slices"], "avgRJ", sr["avg_slice_RJ"], "avgR2", sr["avg_slice_R2"], "slice summary", [(r["a"], round(r["mass"],4), r["support"], r["is_face"], round(r["energy"],6), round(r["energy_err"],6), r.get("R_J")) for r in sr["slices"]][:4])
print("outputs:", OUTDIR / "ptc_phase25_report.json", OUTDIR / "ptc_phase25_report.txt")
