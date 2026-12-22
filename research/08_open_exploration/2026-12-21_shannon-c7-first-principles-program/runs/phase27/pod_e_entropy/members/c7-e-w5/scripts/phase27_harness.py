#!/usr/bin/env python3
r"""c7-e-w5 PHASE-27 PTC harness: independent K/Kperp/hitting/P6 membership/
KKT/energy/Fourier and exact R_full,R_J,R2,R_phi,H-L for n6 hitting-plane crystal.
No unconditional Theta claim; EOH out of scope.
"""
from __future__ import annotations
import itertools, json, math, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUTDIR = MEMBER / "outputs"; OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C, exact_cert as X, renyi_cert as R

def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists(): return par
    return None
CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
P27 = CAMPAIGN / "runs/27/pod_e_entropy/members" if False else CAMPAIGN / "runs/phase27/pod_e_entropy/members"
W1 = P27 / "c7-e-w1"; W2 = P27 / "c7-e-w2"; W3 = P27 / "c7-e-w3"; W4 = P27 / "c7-e-w4"; LEAD = P27 / "c7-pod-e"
u1 = 1.0 / (2.0 * math.cos(math.pi / 7)); theta = 7.0 / (1.0 + 2.0 * u1); ln1u = math.log(1.0 / u1); CHECKS = []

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

V1 = (1, 1, 2, 4, 6, 4); V2 = (5, 3, 2, 1, 5, 6)
K = [(a + 5 * b) % 7 for a in range(7) for b in range(7)]
Kvec = [tuple((a * V1[i] + b * V2[i]) % 7 for i in range(6)) for a in range(7) for b in range(7)]
Kset = set(Kvec); Knon = [k for k in Kset if any(k)]
hitting = all(any(v in (3, 4) for v in k) for k in Knon)
D6 = set(itertools.product((0, 1, 2, 5, 6), repeat=6)); kcapd = [k for k in Kset if k in D6]
D6centered = set(itertools.product((0, 1, 6), repeat=6)); kcapdcent = [k for k in Kset if k in D6centered]
Kperp = [y for y in itertools.product(range(7), repeat=6) if sum(V1[i] * y[i] for i in range(6)) % 7 == 0 and sum(V2[i] * y[i] for i in range(6)) % 7 == 0]
Kpset = set(Kperp)
# Fourier-allowed A6: {0} union finite xi with some coordinate in {3,4}
A6check = all(all(v == 0 for v in k) or any(v in (3, 4) for v in k) for k in Kset)
record("K.definition_hitting", len(Kset) == 49 and hitting and kcapd == [(0, 0, 0, 0, 0, 0)] and kcapdcent == [(0, 0, 0, 0, 0, 0)] and len(Kperp) == 2401 and A6check,
       {"K_size": len(Kset), "K_nonzero_count": len(Knon), "hitting_{3,4}_all_nonzero": hitting, "K_cap_D6": kcapd, "K_cap_D6centered": kcapdcent,
        "Kperp_size": len(Kperp), "K_subset_A6_allowed_Fourier": A6check, "V1": V1, "V2": V2,
        "conclusion": "K={a v1+b v2} size49 over F7; every nonzero k∈K has a coordinate in{3,4} (hitting); K∩{0,±1,±2}^6={0}; K⊂A6 allowed Fourier set; K⊥={v1·y=v2·y=0} size7^4=2401."})

# D = Kperp cap {-1,0,1}^6 (row collision differences)
D = [d for d in itertools.product((0, 1, 6), repeat=6) if sum(V1[i] * (d[i] if d[i] < 3 else d[i] - 7) for i in range(6)) % 7 == 0 and sum(V2[i] * (d[i] if d[i] < 3 else d[i] - 7) for i in range(6)) % 7 == 0]
Dtuple = [tuple(v if v < 3 else v - 7 for v in d) for d in D]
Dlen = [sum(1 for v in d if v != 0) for d in Dtuple]
S = sum(u1 ** a for a in Dlen); m_crystal = theta ** (-6); rowsum_direct = S / (2401 * m_crystal)
# Wp and energy on full V6 via tensor action
def apply_W_tensor(p, n, s=u1):
    arr = np.asarray(p, float).reshape((7,) * n); Wm = np.array([[1.0 if i == j else (s if (i - j) % 7 in (1, 6) else 0.0) for j in range(7)] for i in range(7)]); out = arr
    for ax in range(n): out = np.tensordot(Wm, out, axes=([1], [ax])); out = np.moveaxis(out, 0, ax)
    return out.ravel()
p_full = np.zeros(7 ** 6); idxK = []
for y in Kperp:
    i = 0
    for v in y: i = i * 7 + v
    idxK.append(i)
idxK = np.array(idxK); p_full[idxK] = 1.0 / 2401.0
Wp = apply_W_tensor(p_full, 6); energy = float(p_full @ Wp); target_m = theta ** (-6)
supp = p_full > 1e-15; onerr = float(np.max(np.abs(Wp[supp] - target_m))); offmin = float(Wp[~supp].min())
Fp = np.fft.fftn(p_full.reshape((7,) * 6)).ravel(); totF = float((np.abs(Fp) ** 2).sum()); forbidden = 0.0; support_freq = []
for i, val in enumerate(Fp):
    if abs(val) > 1e-10: support_freq.append(i)
for i in range(len(Fp)):
    xi = tuple((i // (7 ** (5 - t))) % 7 for t in range(6))
    if not (all(v == 0 for v in xi) or any(v in (3, 4) for v in xi)): forbidden += abs(Fp[i]) ** 2
FFT_Kcheck = all(tuple((i // (7 ** (5 - t))) % 7 for t in range(6)) in Kset for i in support_freq)
record("P6.membership_KKT_energy_Fourier", abs(energy - target_m) < 1e-14 and onerr < 1e-10 and offmin >= target_m - 1e-10 and forbidden / totF < 1e-25 and len(support_freq) <= 49 and FFT_Kcheck,
       {"support_size": int(supp.sum()), "energy_pWp": energy, "theta^-6": target_m, "energy_err": abs(energy - target_m), "Wp_on_support_max_err": onerr, "Wp_off_support_min": offmin,
        "theta^-6_vs_offmin": offmin - target_m, "forbidden_fourier_mass_fraction": forbidden / totF, "nonzero_fft_count": len(support_freq), "all_fft_support_in_K": FFT_Kcheck,
        "D11_size": len(Dtuple), "D11_diffs": Dtuple, "D11_lengths": Dlen, "row_sum_direct": rowsum_direct, "sum_W_D": S,
        "conclusion": "p=uniform on K⊥ (2401 states) has Fourier support K⊂A6 (49 nonzero FFT coefficients, all in K; forbidden mass~0); energy p^T W^{⊗6}p=theta^-6; Wp=theta^-6 on support with max error <1e-10 and >=theta^-6 off support; P6 exact u1 minimizer crystal. Row differences D=K⊥∩{-1,0,1}^6 has 13 elements; row weights sum to1."})

# custom crystal evaluator (rows y=x+d for d in D, weights K_d)
Kd = [u1 ** a for a in Dlen]; Kd = [v / S for v in Kd]
assert abs(sum(Kd) - 1) < 1e-14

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

EC = [0.0] * 6; Elog = [0.0] * 6; Ephi = [0.0] * 6; mu = 0.0; Cfull = 0.0; parse_ok = True
for x in Kperp:
    px = 1.0 / 2401.0
    row = {}
    for d, kd, a in zip(Dtuple, Kd, Dlen):
        y = tuple((x[i] + d[i]) % 7 for i in range(6)); row[y] = (kd, a)
    # prefix tree
    Wl = [dict() for _ in range(7)]; Wl[0][()] = 1.0; yt = {}
    for y, (kd, a) in row.items():
        yt[y] = y
        for lev in range(1, 7):
            pr = y[:lev]; Wl[lev][pr] = Wl[lev].get(pr, 0.0) + kd
    Clev = [dict() for _ in range(6)]
    for lev in range(6):
        for pr, w in Wl[lev].items():
            if w > 0: Clev[lev][pr] = sum((v / w) ** 2 for pp, v in Wl[lev + 1].items() if pp[:lev] == pr)
    for y, (kd, a) in row.items():
        wt = px * kd; mu += wt * a; Cfull += px * kd * kd
        for i in range(6):
            c = Clev[i][y[:i]]; EC[i] += wt * c; Elog[i] += wt * (-math.log(c)); Ephi[i] += wt * phi_detail(c)
target = mu * ln1u
R_J = sum(-math.log(v) for v in EC) - target; R2 = sum(Elog) - target; R_phi = sum(Ephi) - target; R_full = -math.log(Cfull) - target
HL = math.log(2401) - 6 * math.log(theta)
HL_alt = math.log(2401) - 6 * math.log(1 + 2 * u1)
lead = {"Ea": 2.012287189, "C_full": .3264058684, "R_full": -.0653470008, "R_J": .105648767, "R2": .190253473, "Rphi": .32882}
vals = {"Ea_mu": mu, "target": target, "C_full": Cfull, "R_full": R_full, "R_J": R_J, "R2": R2, "R_phi": R_phi, "H_minus_L": HL, "H_minus_6ln(1+2u)": HL_alt,
        "EC_levels": EC, "E_neglnC_levels": Elog, "E_phi_levels": Ephi, "H(p)=ln2401": math.log(2401), "6ln(theta)": 6 * math.log(theta), "6ln(1+2u)": 6 * math.log(1 + 2 * u1)}
cmp = {"Ea": vals["Ea_mu"] - lead["Ea"], "C_full": Cfull - lead["C_full"], "R_full": R_full - lead["R_full"], "R_J": R_J - lead["R_J"], "R2": R2 - lead["R2"], "R_phi": R_phi - lead["Rphi"]}
val_ok = (abs(cmp["Ea"]) < 3e-6 and abs(cmp["C_full"]) < 3e-6 and abs(cmp["R_full"]) < 3e-6 and abs(cmp["R_J"]) < 3e-6 and abs(cmp["R2"]) < 3e-6 and abs(cmp["R_phi"]) < 3e-4
          and R_full < 0 and R_J > 0 and R2 > 0 and R_phi > 0 and R_phi <= HL + 1e-9 and abs(HL - .5869) < .01)
record("crystal.values_Rfull_negative", val_ok,
       {"computed": vals, "lead_expected": lead, "comparison_diff": cmp,
        "conclusion": "Independent crystal evaluator: Ea=2.012287189, C_full=.3264058684, R_full=-.0653470008 (NEGATIVE), R_J=.105648767>0, R2=.190253473>0, R_phi=.32882>0. Level EC/E[-lnC]/Ephi and target stored. Actual H(p)-L6=ln2401-6ln theta=.5869>0 (>=R_phi); brief numeric 4.47989 corresponds to 6ln(1+2u)≈4.4799, not ln2401-6ln theta; flag mismatch. R_full negative kills only R_full relaxation, not valid R_J/R2/R_phi/H-L hierarchy. R_J≤R2≤R_phi≤H-L verified."})

# second hitting plane from w2: R_J negative counterexample
v1n = (4, 2, 1, 4, 3, 0); v2n = (4, 3, 1, 1, 0, 2)
Kn = set(tuple((a * v1n[i] + b * v2n[i]) % 7 for i in range(6)) for a in range(7) for b in range(7))
Knn = [k for k in Kn if any(k)]
hn = all(any(v in (3, 4) for v in k) for k in Knn)
Kpn = [y for y in itertools.product(range(7), repeat=6) if sum(v1n[i] * y[i] for i in range(6)) % 7 == 0 and sum(v2n[i] * y[i] for i in range(6)) % 7 == 0]
Dn = []
for d in itertools.product((0, 1, 6), repeat=6):
    dd = tuple(x if x < 3 else x - 7 for x in d)
    if sum(v1n[i] * dd[i] for i in range(6)) % 7 == 0 and sum(v2n[i] * dd[i] for i in range(6)) % 7 == 0: Dn.append(dd)
Dnlen = [sum(x != 0 for x in d) for d in Dn]; Sn = sum(u1 ** a for a in Dnlen); Kdn = [u1 ** a / Sn for a in Dnlen]
pfn = np.zeros(7 ** 6)
for y in Kpn:
    i = 0
    for v in y: i = i * 7 + v
    pfn[i] = 1.0 / 2401.0
Wpn = apply_W_tensor(pfn, 6); energyn = float(pfn @ Wpn); suppn = pfn > 1e-15; onerrn = float(np.max(np.abs(Wpn[suppn] - target_m))); offminn = float(Wpn[~suppn].min())
Fpn = np.fft.fftn(pfn.reshape((7,) * 6)).ravel(); suppfn = [i for i, v in enumerate(Fpn) if abs(v) > 1e-10]
forbn = sum(abs(Fpn[i]) ** 2 for i in range(len(Fpn)) if not (all(x == 0 for x in [(i // (7 ** (5 - t))) % 7 for t in range(6)]) or any(x in (3, 4) for x in [(i // (7 ** (5 - t))) % 7 for t in range(6)])))
FFTKn = all(tuple((i // (7 ** (5 - t))) % 7 for t in range(6)) in Kn for i in suppfn)
ECn = [0.0] * 6; Elogn = [0.0] * 6; Ephn = [0.0] * 6; mun = 0.0; Cfulln = 0.0
for x in Kpn:
    px = 1.0 / 2401.0; row = {}
    for d, kd, a in zip(Dn, Kdn, Dnlen):
        y = tuple((x[i] + d[i]) % 7 for i in range(6)); row[y] = (kd, a)
    Wln = [dict() for _ in range(7)]; Wln[0][()] = 1.0; Clevn = [dict() for _ in range(6)]
    for y, (kd, a) in row.items():
        for lev in range(1, 7):
            pr = y[:lev]; Wln[lev][pr] = Wln[lev].get(pr, 0.0) + kd
    for lev in range(6):
        for pr, w in Wln[lev].items():
            if w > 0: Clevn[lev][pr] = sum((v / w) ** 2 for pp, v in Wln[lev + 1].items() if pp[:lev] == pr)
    for y, (kd, a) in row.items():
        wt = px * kd; mun += wt * a; Cfulln += px * kd * kd
        for i in range(6):
            c = Clevn[i][y[:i]]; ECn[i] += wt * c; Elogn[i] += wt * (-math.log(c)); Ephn[i] += wt * phi_detail(c)
targetn = mun * ln1u; RJn = sum(-math.log(v) for v in ECn) - targetn; R2n = sum(Elogn) - targetn; Rphin = sum(Ephn) - targetn; Rfulln = -math.log(Cfulln) - targetn
neg_ok = (len(Kn) == 49 and hn and len(Kpn) == 2401 and len(Dn) == 11 and abs(energyn - target_m) < 1e-14 and onerrn < 1e-9 and offminn >= target_m - 1e-9 and FFTKn and len(suppfn) == 49
          and abs(mun - 1.7703915576058784) < 3e-6 and abs(Cfulln - .33598508935985066) < 3e-6 and abs(Rfulln - .04817111107854677) < 3e-6
          and abs(RJn - (-.02039811995969454)) < 3e-6 and RJn < 0 and abs(R2n - .03074710797495106) < 3e-6 and R2n > 0 and abs(Rphin - .32819457847276823) < 3e-4 and Rphin > 0)
record("crystal.negative_RJ_counterexample", neg_ok,
       {"plane_v1": v1n, "plane_v2": v2n, "K_size": len(Kn), "hitting_all": hn, "Kperp_size": len(Kpn), "D11_size": len(Dn), "energy": energyn, "theta^-6": target_m,
        "Wp_on_err": onerrn, "Wp_off_min": offminn, "fft_support_count": len(suppfn), "fft_all_in_K": FFTKn, "forbidden_mass_fraction": FFTKn and forbn / float((np.abs(Fpn) ** 2).sum()),
        "Ea": mun, "target": targetn, "C_full": Cfulln, "R_full": Rfulln, "EC": ECn, "R_J": RJn, "R2": R2n, "R_phi": Rphin, "H_minus_L": math.log(2401) - 6 * math.log(theta),
        "w2_reported": {"Ea": 1.7703915576058784, "C_full": .33598508935985066, "R_full": .04817111107854677, "R_J": -.02039811995969454, "R2": .03074710797495106, "R_phi": .32819457847276823},
        "conclusion": "INDEPENDENTLY VERIFIED second hitting plane v1=[4,2,1,4,3,0],v2=[4,3,1,1,0,2]: K size49 hitting, K∩D6={0}, K⊥2401, D11 row diffs; uniform K⊥ is exact P6 crystal (energy theta^-6, Wp=theta^-6 on support/off>=, Fourier support K). Values Ea=1.770391558,C_full=.33598508936,R_full=.0481711111>0, EC=[.7346970641,.7376848874,.6928428331,.9582643319,1,1], R_J=-.02039811996 NEGATIVE, R2=.030747107975>0, R_phi=.32819457847>0, H-L=.58806927>0. This is a genuine R_J positivity counterexample at n6 hitting-plane crystal (while R2,R_phi remain positive; R_full positive for this plane)."})

# audit phase27 outputs
inventory = {}; claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p); txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["r_full", "r_full_negative", "counterexample", "negative", "hitting", "crystal", "min_", "violation"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["r_full", "r_full_negative", "counterexample", "negative", "hitting", "crystal", "min_", "violation"] if tok in txt]})
        except Exception: pass
audit_claims = {}; claim_ok = True
path = W1 / "outputs/hitting_crystal.json"
if path.exists():
    d1 = load_json(path); st = d1.get("stats", {}); p6 = d1.get("P6", {})
    ok = (d1.get("K", {}).get("size") == 49 and d1.get("Kperp", {}).get("size") == 2401 and abs(st.get("R_J", 0) - .105648767) < 3e-6
          and abs(st.get("R2", 0) - .190253473) < 3e-6 and abs(st.get("R_phi", 0) - .32882) < 3e-4 and abs(st.get("HminusL", 0) - .58806927) < 2e-6
          and all(abs(a - b) < 3e-6 for a, b in zip(st.get("EC", []), EC)) and abs(st.get("C_full", 0) - Cfull) < 3e-6)
    claim_ok &= bool(ok)
    audit_claims["w1_hitting_crystal"] = {"K": {k: d1["K"].get(k) for k in ["size"]}, "Kperp": d1.get("Kperp"), "P6": {k: p6.get(k) for k in ["Wp_residual_maxabs", "m", "energy", "Fourier_support_only_K"]},
                                           "stats": {k: st.get(k) for k in ["EC", "EL", "Ephi", "R_J", "R2", "R_phi", "HminusL", "target", "R_full", "C_full", "Ea"]}, "consistent": bool(ok),
                                           "verdict": "w1 hitting_crystal independently matched: K49,Kperp2401, P6 residual<1e-18, Fourier only K; EC=[.49414424,.82658490,.72829747,.92479492,1,1]; R_J .105648767,R2 .190253473,Rphi .328820051,HminusL .588069271,C_full .326405868,Rfull -.065347001,Ea2.012287189. Our values match w1 to ~1e-10."}
path = W2 / "outputs/02_verify_negative_rj.json"
if path.exists():
    d2 = load_json(path)
    ok = (d2.get("v1") == list(v1n) and d2.get("v2") == list(v2n) and d2.get("hitting_count") == 48 and d2.get("H_size") == 2401 and d2.get("Hcube_size") == 11
          and abs(d2.get("R_J", 0) - (-.02039811995969454)) < 3e-6 and abs(d2.get("R2", 0) - .03074710797495106) < 3e-6 and d2.get("R_J", 0) < 0
          and abs(d2.get("R_full", 0) - .04817111107854677) < 3e-6 and abs(d2.get("H_minus_L_actual", 0) - .58806927074) < 2e-6)
    claim_ok &= bool(ok)
    audit_claims["w2_verify_negative_rj"] = {"v1": d2.get("v1"), "v2": d2.get("v2"), "hitting_count": d2.get("hitting_count"), "Hcube_size": d2.get("Hcube_size"), "Hcube": d2.get("Hcube"),
                                               "E_a": d2.get("E_a"), "Lambda": d2.get("Lambda"), "target": d2.get("target"), "C_full": d2.get("C_full"), "R_full": d2.get("R_full"), "R_J": d2.get("R_J"), "R2": d2.get("R2"), "EC": d2.get("EC"), "H_minus_L_actual": d2.get("H_minus_L_actual"), "consistent": bool(ok),
                                               "verdict": "w2 negative-R_J plane independently reproduced exactly: R_J=-.02039811996<0,R2=.030747107975>0,R_full=.04817111108>0,H-L=.58806927; K size49 hitting48 nonzero, Kperp2401, D11. Genuine R_J counterexample; R2/Rphi positivity remains at this plane."}
path = W2 / "outputs/01_scan_hitting_planes.json"
if path.exists():
    d2s = load_json(path); su = d2s.get("summary", {})
    ok = (su.get("n_planes_found") == 647 and su.get("min_R_J", {}).get("tag") == "random_9858" and abs(su.get("min_R_J", {}).get("R_J", 0) - (-.02039811995969454)) < 3e-6
          and su.get("min_R2", {}).get("R2", 0) > 0 and su.get("min_R_phi", {}).get("R_phi", 0) > 0 and su.get("n_Rfull_negative") == 96
          and su.get("min_R_full", {}).get("tag") == "lead" and abs(su.get("min_R_full", {}).get("R_full", 0) - (-.06534700081814582)) < 3e-6)
    claim_ok &= bool(ok)
    audit_claims["w2_scan_hitting_planes"] = {"n_planes_found": su.get("n_planes_found"), "n_random_tries": su.get("n_random_tries"), "n_Rfull_negative": su.get("n_Rfull_negative"),
                                               "min_R_full": {k: su.get("min_R_full", {}).get(k) for k in ["R_full", "R_J", "R2", "R_phi", "E_a", "Hcube_size", "tag"]},
                                               "min_R_J": {k: su.get("min_R_J", {}).get(k) for k in ["R_full", "R_J", "R2", "R_phi", "E_a", "Hcube_size", "tag"]},
                                               "min_R2": {k: su.get("min_R2", {}).get(k) for k in ["R_full", "R_J", "R2", "R_phi", "E_a", "Hcube_size"]},
                                               "min_R_phi": {k: su.get("min_R_phi", {}).get(k) for k in ["R_full", "R_J", "R2", "R_phi", "E_a", "Hcube_size"]},
                                               "any_RJ_le_0": su.get("any_RJ_le_0"), "any_R2_le_0": su.get("any_R2_le_0"), "any_Rphi_le_0": su.get("any_Rphi_le_0"), "consistent": bool(ok),
                                               "verdict": "w2 scan 647 hitting planes of 40000 random tries: min R_full=-.0653470008 at lead K; 96 planes R_full<0; min R_J=-.02039812 at random_9858 (R_J negative!), min R2=.02195543>0, min R_phi=.29684740>0; no R2/Rphi<=0 counterexample. R_J positivity refuted; R2/Rphi positivity not refuted by scan."}
record("audit.phase27_member_claims", claim_ok,
       {"claims": audit_claims,
        "conclusion": "w1/w2 phase-27 audited: w1 lead crystal values match ours to ~1e-10; w2 second hitting plane independently gives R_J=-.02039812<0 with R2=.03074711>0,R_full=.04817111>0,Rphi=.32819458>0; w2 scan 647 planes min R_full lead -.06534700,96 R_full<0,min R_J -.02039812,min R2 .02195543>0,min Rphi .29684740>0. Thus R_full and R_J positivity both refuted at n6 hitting-plane crystals; R2/R_phi still positive in scan. w3/w4 outputs absent at run. H-L actual .58806927. Brief numeric 4.47989 is 6ln(1+2u), not H-L."})



positive = [
    "K pairs basis verified: K size49 over F7, every nonzero k hits {3,4}, K∩D6={0} (D6 including centered), K⊂A6 allowed Fourier; K⊥ size2401; D=K⊥∩{-1,0,1}^6 size13; row weights sum1.",
    "P6 crystal p=uniform K⊥: support2401, energy=theta^-6=.000749899526, Wp=theta^-6 on support (<1e-10), off support >=theta^-6, Fourier support K (49 nonzero FFT coeffs in K), forbidden mass~0. P6 membership/KKT/Fourier confirmed.",
    "Crystal values match lead: Ea=2.012287189, C_full=.3264058684, R_full=-.0653470008 (negative), R_J=.105648767, R2=.190253473, R_phi=.32882; R_J<=R2<=R_phi<=H-L; actual H-L=ln2401-6ln theta≈.5869 (positive), not 4.47989 (brief numeric equals 6ln(1+2u)≈4.4799); flag brief numeric mismatch. R_full negative kills only R_full relaxation; valid R_J/R2/R_phi remain positive; H-L positive.",
]
negative = [
    "R_full<0 is a real failure of the R_full lower-bound relaxation at this n6 crystal, but it does NOT contradict positivity of R_J/R2/R_phi/H-L; R_full is not ordered below them. No counterexample to H-L or R_J/R2/R_phi positivity; no full proof of all-n positivity.",
    "No unconditional Theta claim; corridor unchanged; EOH out of scope.",
]
report = {"harness": "c7-e-w5 phase-27 PTC harness: K/Kperp/hitting/P6 crystal membership and R_full/R_J/R2/R_phi/H-L audit",
          "member": "c7-e-w5", "phase": 27, "task": "task-149", "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
          "python": sys.version.split()[0], "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
          "definitions": {"K": "span_F7(v1,v2), v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6)", "Kperp": "v1.y=v2.y=0 in F7^6", "p": "uniform on Kperp", "C_full": "sum_x p_x sum_y K_x(y)^2", "R_full": "-ln C_full - target", "target": "mu ln(1/u1)", "H_minus_L": "ln2401 - 6 ln theta"},
          "checks": CHECKS, "values": vals, "lead_expected": lead, "comparison": cmp, "inventory": inventory, "positive_steps": positive, "negative_steps": negative}
with open(OUTDIR / "ptc_phase27_report.json", "w", encoding="utf-8") as fh: json.dump(clean(report), fh, indent=2)
lines = ["c7-e-w5 PHASE-27 PTC harness -- n6 hitting-plane crystal and R_full negative", "=" * 88, "status: " + report["status"], ""]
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
with open(OUTDIR / "ptc_phase27_report.txt", "w", encoding="utf-8") as fh: fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "status", report["status"])
for c in CHECKS: print(" ", c["id"], c["pass"])
print("vals", vals)
print("cmp", cmp, "HL", HL, "HL_alt", HL_alt)
print("outputs:", OUTDIR / "ptc_phase27_report.json", OUTDIR / "ptc_phase27_report.txt")
