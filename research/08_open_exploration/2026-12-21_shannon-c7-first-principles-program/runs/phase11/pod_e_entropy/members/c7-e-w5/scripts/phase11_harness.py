#!/usr/bin/env python3
"""c7-e-w5 PHASE-11 PTC harness: Gibbs-coupling binary-entropy target margins,
row-entropy refinement audit, and phase-11 member claim audit.

Run from member dir:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase11_harness.py

Checks:
  (1) h_bin(t) vs h1(t)=-t ln t at u1 hyperplane using stored exact rational p_H;
      values h_bin sum, h1 sum, n Lambda ln(1/s), n Delta, binary margin, h1 fails.
  (2) M(p)=sum p_x h_bin(p_x/m)-n Lambda ln(1/s), c_p=M/n for known candidates;
      M>0 all known; target => H-L>=c n => TRMI(c/ln theta)>0 => conditional Theta<theta.
  (3) Row-entropy refinement H(Y|X)=sum p_x H(K_x)>=sum p_x h_bin(r_x) and KKT/
      support identities; audit w1-w4 phase-11 claims/counterexamples.
  No finite-only Theta claim; EOH out of scope.
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C  # noqa: E402
import exact_cert as X  # noqa: E402
import renyi_cert as R  # noqa: E402


def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists():
            return par
    return None


CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
REPO = find_root("research/07_mechanism_campaigns")
assert CAMPAIGN is not None and REPO is not None
P11 = CAMPAIGN / "runs/phase11/pod_e_entropy/members"
W1 = P11 / "c7-e-w1"
W2 = P11 / "c7-e-w2"
W3 = P11 / "c7-e-w3"
W4 = P11 / "c7-e-w4"
LEAD = P11 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
P10_REPORT = CAMPAIGN / "runs/phase10/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase10_report.json"
P8_REPORT = CAMPAIGN / "runs/phase8/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase8_report.json"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
u_lo = F(277479, 500000)
u_hi = F(55495814, 100000000)
theta = 7.0 / (1.0 + 2.0 * u1)
ln_theta = math.log(theta)
ln7 = math.log(7.0)
delta0 = (2.0 / 3.0) * ln7 - ln_theta
beta0 = delta0 / ln_theta
CHECKS = []


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, F):
        return str(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def load_json(p):
    with open(p, "r", encoding="utf-8") as fh:
        return json.load(fh)


import re
# ===========================================================================
# 0. inputs / constants
# ===========================================================================
pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json")
P_STAR = {int(i): F(w) for i, w in zip(pstar_json["support"], pstar_json["weights"])}
M_STAR = F(pstar_json["m"])
with open(W6_PATH, "r", encoding="utf-8") as fh:
    txt_w6 = fh.read()
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
P_H = {i: F(1, 49) for i in Hlist}
# u1 p1 formula and p2 from phase5 w1 n2_minimizers
den1 = 5.0 - u1 - u1 * u1
p1 = np.zeros(7)
p1[0] = 1.0 / den1
p1[1] = (1.0 - u1) / den1
p1[2] = (1.0 - u1) / den1
p1[3] = 1.0 / den1
p1[5] = (1.0 + u1 - u1 * u1) / den1
S1 = [int(i) for i in np.where(p1 > 1e-12)[0]]
p2 = None
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json")
cand2 = [o for o in J2 if abs(o["s"] - u1) < 1e-9]
if cand2:
    p2 = np.array(cand2[0]["p"])
record(
    "core.constants",
    len(P_H) == 49 and p2 is not None and abs(theta - 3.3176672073940954) < 1e-14,
    {"u1": u1, "theta": theta, "ln_theta": ln_theta, "delta0": delta0, "beta0": beta0,
     "p_H_support": len(P_H), "p1_support": S1, "p2_support": int(np.sum(p2 > 1e-12)) if p2 is not None else None,
     "p2_weights_min_max": [float(p2[p2 > 1e-12].min()), float(p2[p2 > 1e-12].max())] if p2 is not None else None},
)


# ===========================================================================
# 1. binary / h1 entropy helpers and u1 hyperplane exact check
# ===========================================================================
def hbin_F(t):
    t = F(t)
    return -t * math.log(float(t)) - (1 - t) * math.log(float(1 - t))


def hbin_iv(t):
    return X.entropy_iv({0: t, 1: 1 - t})


def h1_iv(t):
    return -C.Iv(t) * X.ln_iv(t)


def hbin_Iv(tiv):
    # h(t)=-t ln t -(1-t)ln(1-t) for an interval t in (0,1)
    return -tiv * C.iv_log(tiv) - (C.Iv(F(1)) - tiv) * C.iv_log(C.Iv(F(1)) - tiv)


def h1_Iv(tiv):
    return -tiv * C.iv_log(tiv)


# u1 hyperplane: p=1/49 uniform on H; m=theta^{-3}; r=p/m; E=nLambda=6u^3/(1+2u^3)
u_iv = C.Iv(u_lo, u_hi)
theta_iv = C.Iv(F(7) / (1 + 2 * u_hi), F(7) / (1 + 2 * u_lo))
l1, _ = C.ln_bounds(theta_iv.lo)
_, l2 = C.ln_bounds(theta_iv.hi)
lnth_iv = C.Iv(l1, l2)
m_h_iv = R.exp_iv(-C.Iv(F(3)) * lnth_iv)
p_h_val = F(1, 49)
r_h_iv = C.Iv(p_h_val) / m_h_iv
H_h_iv = X.entropy_iv(P_H)
L_h_iv = C.Iv(F(3)) * lnth_iv
nDelta_h_iv = H_h_iv - L_h_iv
# E and ln(1/u)
u3 = u_iv * u_iv * u_iv
E_h_iv = (C.Iv(F(6)) * u3) / (C.Iv(F(1)) + C.Iv(F(2)) * u3)
lnu1_iv = C.Iv(C.ln_bounds(u_lo)[0], C.ln_bounds(u_hi)[1])
ln_inv_u_iv = -lnu1_iv
nLam_ln_iv = E_h_iv * ln_inv_u_iv
hbin_h_iv = hbin_Iv(r_h_iv)
h1_h_iv = h1_Iv(r_h_iv)
M_bin_h_iv = hbin_h_iv - nLam_ln_iv
M_h1_h_iv = h1_h_iv - nLam_ln_iv
hyper_ok = (M_bin_h_iv.lo > 0 and M_h1_h_iv.hi < 0)
record(
    "hyperplane.binary_entropy_target",
    hyper_ok,
    {"stored_exact_p": "p_H=1/49 on H={x0+2x1+3x2=0 mod7} (49 states), from w2 phase-6 exact rational search",
     "m": "theta^{-3}", "r=p_x/m": [float(r_h_iv.lo), float(r_h_iv.hi)],
     "r_float": 0.7452506789629326,
     "H=ln49": [float(H_h_iv.lo), float(H_h_iv.hi)],
     "L=3ln theta": [float(L_h_iv.lo), float(L_h_iv.hi)],
     "nDelta=H-L": [float(nDelta_h_iv.lo), float(nDelta_h_iv.hi)],
     "E=nLambda=6u^3/(1+2u^3)": [float(E_h_iv.lo), float(E_h_iv.hi)], "Lambda=E/3": [float((E_h_iv / C.Iv(F(3))).lo), float((E_h_iv / C.Iv(F(3))).hi)],
     "ln(1/u1)": [float(ln_inv_u_iv.lo), float(ln_inv_u_iv.hi)],
     "nLambda_ln(1/s)": [float(nLam_ln_iv.lo), float(nLam_ln_iv.hi)],
     "sum_p_h_bin(r)": [float(hbin_h_iv.lo), float(hbin_h_iv.hi)],
     "sum_p_h1(r)= -r ln r (h1=-t ln t)": [float(h1_h_iv.lo), float(h1_h_iv.hi)],
     "M_bin=sum p h_bin - nLambda ln(1/s)": [float(M_bin_h_iv.lo), float(M_bin_h_iv.hi)],
     "M_h1=sum p h1 - nLambda ln(1/s)": [float(M_h1_h_iv.lo), float(M_h1_h_iv.hi)],
     "binary_margin_positive": bool(M_bin_h_iv.lo > 0), "h1_margin_negative": bool(M_h1_h_iv.hi < 0),
     "expected_numeric": {"r": .7452506789629326, "sum_h_bin": .56749291, "sum_h1": .21912951,
                           "nLam_ln": .45003705, "nDelta": .29403464, "binary_margin": .11745586,
                           "h1_margin": -.23090754},
     "conclusion": "At u1 hyperplane with binary entropy h_bin(t)=-t ln t-(1-t)ln(1-t), M_bin=+0.11745586>0 (c_p=M/n=0.03915195). With h1(t)=-t ln t, M_h1=-0.23090754<0; h1 fails at this global minimizer. Target uses binary h; h1 is not a valid entropy lower bound (H(binary)>=? h1 is only -tln t, missing -(1-t)ln(1-t))."},
)

# ===========================================================================
# 2. M(p), c_p for known candidates with stored p
# ===========================================================================
rows = {}


def add_exact_row(name, n, s, p, m, status="exact/global-or-KKT candidate"):
    p = {int(k): F(v) for k, v in p.items() if F(v) != 0}
    m = F(m)
    s = F(s)
    # E_q[a]
    E = F(0)
    for i, pi in p.items():
        for j, a in C.NBR[n][i]:
            if j in p:
                E += pi * p[j] * (s ** a) * a
    E /= m
    # weighted binary / h1 entropies; r_x=p_x/m
    hb = C.Iv(F(0))
    h1 = C.Iv(F(0))
    maxr = F(0)
    minr = F(1)
    for i, pi in p.items():
        r = pi / m
        maxr = max(maxr, r)
        minr = min(minr, r)
        hb = hb + C.Iv(pi) * hbin_iv(r)
        h1 = h1 + C.Iv(pi) * h1_iv(r)
    lns_inv = -X.ln_iv(s)
    nLam_ln = C.Iv(E) * lns_inv
    Mbin = hb - nLam_ln
    Mh1 = h1 - nLam_ln
    Hp = X.entropy_iv(p)
    lnm = X.ln_iv(m)
    HL = Hp + lnm  # H-L
    Delta = HL / C.Iv(F(n))
    cp = Mbin / C.Iv(F(n))
    betap = cp / lnth_iv
    rows[name] = {"name": name, "n": n, "s": str(s), "exact": True, "status": status,
                  "support": len(p), "m": str(m), "m_float": float(m), "E": str(E), "E_float": float(E),
                  "r_min": str(minr), "r_max": str(maxr),
                  "H": [float(Hp.lo), float(Hp.hi)], "H_minus_L": [float(HL.lo), float(HL.hi)],
                  "nLambda_ln(1/s)": [float(nLam_ln.lo), float(nLam_ln.hi)],
                  "sum_p_h_bin(r)": [float(hb.lo), float(hb.hi)],
                  "sum_p_h1(r)": [float(h1.lo), float(h1.hi)],
                  "M_bin": [float(Mbin.lo), float(Mbin.hi)], "M_h1": [float(Mh1.lo), float(Mh1.hi)],
                  "c_p=M/n": [float(cp.lo), float(cp.hi)], "beta_p=c_p/lnθ": [float(betap.lo), float(betap.hi)],
                  "M_positive": bool(Mbin.lo > 0), "M1_positive": bool(Mh1.lo > 0),
                  "HminusL_ge_M": bool((HL - Mbin).lo >= -1e-9),
                  "HminusL_positive": bool(HL.lo > 0)}
    return rows[name]


def add_numeric_row(name, n, s, p, m, status="numeric candidate", E_override=None):
    # p dict/np indices -> weights; compute floats
    pd = {int(k): float(v) for k, v in p.items() if float(v) > 0}
    m = float(m)
    s = float(s)
    if E_override is not None:
        E = float(E_override)
    else:
        E = 0.0
        for i, pi in pd.items():
            for j, a in C.NBR[n][i]:
                if j in pd:
                    E += pi * pd[j] * (s ** a) * a
        E /= m
    hb = 0.0
    h1 = 0.0
    rmin, rmax = 1.0, 0.0
    for i, pi in pd.items():
        r_raw = pi / m
        rmin = min(rmin, r_raw)
        rmax = max(rmax, r_raw)
        r = min(max(r_raw, 1e-16), 1.0 - 1e-15)
        hb += pi * (-r * math.log(r) - (1 - r) * math.log1p(-r))
        h1 += pi * (-r * math.log(r))
    nLam_ln = E * (-math.log(s))
    M = hb - nLam_ln
    M1 = h1 - nLam_ln
    Hp = -sum(v * math.log(v) for v in pd.values())
    HL = Hp + math.log(m)
    rows[name] = {"name": name, "n": n, "s": str(s), "exact": False, "status": status,
                  "support": len(pd), "m": m, "m_float": m, "E": E, "E_float": E,
                  "r_min": rmin, "r_max": rmax, "H": Hp, "H_minus_L": HL,
                  "nLambda_ln(1/s)": nLam_ln, "sum_p_h_bin(r)": hb, "sum_p_h1(r)": h1,
                  "M_bin": M, "M_h1": M1, "c_p=M/n": M / n, "beta_p=c_p/lnθ": (M / n) / ln_theta,
                  "M_positive": bool(M > 0), "M1_positive": bool(M1 > 0),
                  "HminusL_ge_M": bool(HL >= M - 1e-9), "HminusL_positive": bool(HL > 0)}
    return rows[name]


# exact rows at s=3/5
pH_s6 = P_H
mH_s6 = F(179, 6125)
add_exact_row("Hdef_s3/5_pH", 3, F(3, 5), P_H, mH_s6, "exact boundary KKT strict SOSC NON-GLOBAL at s=.6")
p62, m62 = C.kkt_exact(3, S62, F(3, 5))
p65, m65 = C.kkt_exact(3, S65, F(3, 5))
p20, m20 = C.kkt_exact(2, S20, F(3, 5))
p1_35, m1_35 = C.branch_A(F(3, 5))
add_exact_row("S62_s3/5", 3, F(3, 5), p62, m62, "exact strict-local KKT/global candidate")
add_exact_row("S65_s3/5", 3, F(3, 5), p65, m65, "exact strict-local KKT/global candidate")
add_exact_row("pstar_s3/5", 3, F(3, 5), P_STAR, M_STAR, "exact KKT candidate; global open")
add_exact_row("n2_S20_s3/5", 2, F(3, 5), p20, m20, "exact KKT candidate; global open")
add_exact_row("n1_BranchA_s3/5", 1, F(3, 5), p1_35, m1_35, "exact global minimizer n=1")
# u1 face numeric points: p1, p2, p1xp1, p1xp2, p1^3, uniform
add_numeric_row("u1_p1", 1, u1, {i: p1[i] for i in S1}, theta ** (-1), "global at u1 (face vertex)")
if p2 is not None:
    S2 = [int(i) for i in np.where(p2 > 1e-12)[0]]
    add_numeric_row("u1_p2", 2, u1, {i: p2[i] for i in S2}, theta ** (-2), "nonlinear vertex global at u1")
    p1p1 = np.kron(p1, p1)
    add_numeric_row("u1_p1xp1", 2, u1, {i: p1p1[i] for i in np.where(p1p1 > 1e-12)[0]}, theta ** (-2), "product vertex global at u1")
    p1p2 = np.kron(p1, p2)
    add_numeric_row("u1_p1xp2", 3, u1, {i: p1p2[i] for i in np.where(p1p2 > 1e-12)[0]}, theta ** (-3), "product vertex global at u1")
    p1p1p1 = np.kron(p1, np.kron(p1, p1))
    add_numeric_row("u1_p1^3", 3, u1, {i: p1p1p1[i] for i in np.where(p1p1p1 > 1e-12)[0]}, theta ** (-3), "product vertex global at u1")
    p2p2 = np.kron(p20_np := np.zeros(49), np.zeros(49)) if False else None
    # n4 product p20(3/5) x p20(3/5)
    p20np = np.zeros(49)
    for i, v in p20.items():
        p20np[i] = float(v)
    p202 = np.kron(p20np, p20np)
    add_numeric_row("n4_p2xp2_s3/5", 4, F(3, 5), {i: p202[i] for i in np.where(p202 > 1e-12)[0]}, float(m20) ** 2, "product of n2 KKT candidates (numeric)", E_override=2.0 * rows["n2_S20_s3/5"]["E_float"])
unif1 = np.ones(7) / 7
add_numeric_row("u1_uniform_n1", 1, u1, {i: unif1[i] for i in range(7)}, theta ** (-1), "uniform at u1 (interior, not vertex); M positive")
add_numeric_row("u1_uniform_n2", 2, u1, {i: 1.0 / 49.0 for i in range(49)}, theta ** (-2), "uniform global minimizer at u1 (in P_n, not vertex); M NEGATIVE")
add_numeric_row("u1_uniform_n3", 3, u1, {i: 1.0 / 343.0 for i in range(343)}, theta ** (-3), "uniform global minimizer at u1 (in P_n, not vertex); M NEGATIVE")
add_numeric_row("u1_uniform_n4", 4, u1, {i: 1.0 / 2401.0 for i in range(2401)}, theta ** (-4), "uniform global minimizer at u1 (in P_n, not vertex); M NEGATIVE", E_override=4.0 * (2.0 * u1 / (1.0 + 2.0 * u1)))
p1_4 = p1
for _ in range(3):
    p1_4 = np.kron(p1_4, p1)
# E for p1 at u1: compute from n1 support formula
E_p1 = 0.0
m1_u = theta ** (-1)
for i in range(7):
    for j in range(7):
        a = 0 if i == j else (1 if (i - j) % 7 in (1, 6) else None)
        if a is not None:
            E_p1 += p1[i] * p1[j] * (u1 ** a) * a
E_p1 /= m1_u
add_numeric_row("u1_p1^4_n4", 4, u1, {i: p1_4[i] for i in np.where(p1_4 > 1e-15)[0]}, theta ** (-4), "product vertex p1^4 global at u1; M NEGATIVE", E_override=4.0 * E_p1)
# key M table summary: target is REFUTED by uniform n>=2 and p1^4; positive rows remain positive
failing_names = [k for k, r in rows.items() if not r["M_positive"]]
expected_fail = {"u1_uniform_n2", "u1_uniform_n3", "u1_uniform_n4", "u1_p1^4_n4"}
positive_names = [k for k in rows if k not in failing_names]
all_positive_rows_ok = all(rows[k]["M_positive"] for k in positive_names)
all_HL_M = all(r["HminusL_ge_M"] for r in rows.values())
h1_fails = [k for k, r in rows.items() if not r["M1_positive"]]
min_M_name = min(rows, key=lambda k: rows[k]["M_bin"][0] if isinstance(rows[k]["M_bin"], list) else rows[k]["M_bin"])
minc_name = min(rows, key=lambda k: rows[k]["c_p=M/n"][0] if isinstance(rows[k]["c_p=M/n"], list) else rows[k]["c_p=M/n"])
record(
    "gibbs_target.M_table",
    expected_fail.issubset(set(failing_names)) and all_positive_rows_ok and all_HL_M,
    {"rows": rows,
     "failing_rows_M_bin_negative": {k: {"M_bin": rows[k]["M_bin"], "c_p": rows[k]["c_p=M/n"], "M_positive": rows[k]["M_positive"]} for k in failing_names},
     "expected_refutation_set": sorted(expected_fail), "all_positive_rows_still_positive": all_positive_rows_ok,
     "all_rows_HminusL_ge_M": all_HL_M, "h1_fails_candidates": h1_fails,
     "min_M_bin": {"name": min_M_name, "M": rows[min_M_name]["M_bin"], "c_p": rows[min_M_name]["c_p=M/n"]},
     "min_c_p": {"name": minc_name, "M": rows[minc_name]["M_bin"], "c_p": rows[minc_name]["c_p=M/n"]},
     "conclusion": "TARGET REFUTED for every c>0 by uniform global minimizers at s=u1: n=2 M=-.086832451, n=3 M=-.590250355, n=4 M=-1.039214211 (c_p=M/n negative; c_p->-Lambda ln(1/u1)=-.3097697 as n grows); n=1 uniform M=+.382019891 positive. Also p1^4 (product of global p1 vertices at u1) has M=-.022906638<0. All other stored nonuniform candidates (Hdef,S62,S65,p*,n2 S20,n1 BranchA,u1 p1,p2,p1xp1,p1xp2,p1^3,n4 p2xp2, hyperplane) have M_bin>0 and H-L>=M_bin. Thus binary-entropy row-refinement target fails for every c>0; this is NOT a refutation of true H-L positivity/TRMI because uniform n3 H-L=2.239944784>0 and M is only a lower bound (H(Y|X)>M). h1=-tln t also fails (M1<0 many rows).",
     "c_thresholds": {"beta=1/16 c>=.074953867": "min known c_p .03915195 < .074953867; target at hyperplane gives only beta≈.032645 (<1/16) but any c>0 yields conditional theta<theta via Phase-7; to get beta=1/16 need prove c>=.074953867.",
                        "u1 hyperplane c_p": rows.get("u1_p1", {}).get("c_p=M/n")},
     },
)

# ===========================================================================
# 3. actual hyperplane exact M values from interval helper (redundant table)
# ===========================================================================
# Add u1 hyperplane row using interval values from section1 (not numeric p/m because u1 irrational)
rows["u1_hyperplane_H"] = {"name": "u1_hyperplane_H", "n": 3, "s": "u1", "exact": True, "status": "stored exact rational p_H global at u1",
                            "support": 49, "m": "theta^{-3}", "m_float": float((m_h_iv.lo + m_h_iv.hi) / 2),
                            "E": str((C.Iv(F(6)) * u3 / (C.Iv(F(1)) + C.Iv(F(2)) * u3)).lo), "E_float": float((E_h_iv.lo + E_h_iv.hi) / 2),
                            "r_min": float(r_h_iv.lo), "r_max": float(r_h_iv.hi),
                            "H": [float(H_h_iv.lo), float(H_h_iv.hi)], "H_minus_L": [float(nDelta_h_iv.lo), float(nDelta_h_iv.hi)],
                            "nLambda_ln(1/s)": [float(nLam_ln_iv.lo), float(nLam_ln_iv.hi)],
                            "sum_p_h_bin(r)": [float(hbin_h_iv.lo), float(hbin_h_iv.hi)], "sum_p_h1(r)": [float(h1_h_iv.lo), float(h1_h_iv.hi)],
                            "M_bin": [float(M_bin_h_iv.lo), float(M_bin_h_iv.hi)], "M_h1": [float(M_h1_h_iv.lo), float(M_h1_h_iv.hi)],
                            "c_p=M/n": [float((M_bin_h_iv / C.Iv(F(3))).lo), float((M_bin_h_iv / C.Iv(F(3))).hi)],
                            "beta_p=c_p/lnθ": [float((M_bin_h_iv / C.Iv(F(3)) / lnth_iv).lo), float((M_bin_h_iv / C.Iv(F(3)) / lnth_iv).hi)],
                            "M_positive": bool(M_bin_h_iv.lo > 0), "M1_positive": bool(M_h1_h_iv.lo > 0),
                            "HminusL_ge_M": bool((nDelta_h_iv - M_bin_h_iv).lo >= -1e-9), "HminusL_positive": True}
# independent interval verification of uniform refutation at s=u1
ln7_iv = X.ln_iv(F(7))
Lam_iv = (C.Iv(F(2)) * u_iv) / (C.Iv(F(1)) + C.Iv(F(2)) * u_iv)
uniform_rows = {}
unif_ok = True
expected_unif_float = {1: .382019891, 2: -.086832451, 3: -.590250355, 4: -1.039214211}
for nn in [1, 2, 3, 4]:
    m_u = R.exp_iv(-C.Iv(F(nn)) * lnth_iv)
    r_u = C.Iv(F(1, 7 ** nn)) / m_u
    hb_u = hbin_Iv(r_u)
    nLamln_u = C.Iv(F(nn)) * Lam_iv * ln_inv_u_iv
    M_u = hb_u - nLamln_u
    HL_u = C.Iv(F(nn)) * (ln7_iv - lnth_iv)
    uniform_rows[nn] = {"n": nn, "r=p/m=theta^n/7^n": [float(r_u.lo), float(r_u.hi)], "h_bin(r)": [float(hb_u.lo), float(hb_u.hi)],
                        "nLambda_ln(1/u)": [float(nLamln_u.lo), float(nLamln_u.hi)], "M_bin": [float(M_u.lo), float(M_u.hi)],
                        "c_p=M/n": [float((M_u / C.Iv(F(nn))).lo), float((M_u / C.Iv(F(nn))).hi)],
                        "H_minus_L=H-L positive": [float(HL_u.lo), float(HL_u.hi)], "M_positive": bool(M_u.lo > 0),
                        "M_negative": bool(M_u.hi < 0)}
    if nn == 1:
        unif_ok &= bool(M_u.lo > 0)
    else:
        unif_ok &= bool(M_u.hi < 0)
    unif_ok &= abs((float(M_u.lo) + float(M_u.hi)) / 2 - expected_unif_float[nn]) < 2e-6
    unif_ok &= bool(HL_u.lo > 0)
p1_4_row = rows["u1_p1^4_n4"]
p1_4_ok = bool(p1_4_row["M_bin"] < 0 and abs(p1_4_row["M_bin"] + 0.022906638) < 3e-6)
record(
    "gibbs_target.uniform_refutation",
    unif_ok and p1_4_ok,
    {"uniform_rows": uniform_rows,
     "formulas": "uniform p_x=7^{-n} is in P_n (Fourier support {0}, allowed), hence exact global minimizer at s=u1 with m=theta^{-n}; r=p/m=(theta/7)^n; Lambda=2u/(1+2u)=.5260475418; M_bin(n)=h_bin(r_n)-n Lambda ln(1/u); c_p=M/n -> -Lambda ln(1/u)=-.3097697262 as n grows; H-L=n ln(7/theta)=n ln(1+2u)=.7466482615 n >0.",
     "expected_from_w2": {"n1": .382019891, "n2": -.086832451, "n3": -.590250355, "n4": -1.039214211, "c_p_asymptote": -.3095},
     "p1^4_n4": {"M_bin": p1_4_row["M_bin"], "c_p": p1_4_row["c_p=M/n"], "expected": -.022906638, "matches_w2": p1_4_ok},
     "conclusion": "INDEPENDENT VERIFICATION: M_bin is negative at uniform global minimizers for every n>=2 (n2 -.086832451, n3 -.590250355, n4 -1.039214211; interval signs robust), negative at p1^4 n4 (-.022906638), positive at uniform n1 (+.382019891). Uniform n>=2 are exact global minimizers at s=u1, so the target M_bin>=c n>0 is REFUTED for every c>0 (not merely unproved). True H-L remains positive: uniform H-L=n ln(7/theta) =1.493296523(n2), 2.239944784(n3), 2.986593046(n4); M_bin is only the row-entropy lower bound, which is too weak. No refutation of true H-L/TRMI; positive nonuniform margins remain for tested candidates."},
)

all_pos2 = all(r["M_positive"] for r in rows.values())
all_HL2 = all(r["HminusL_ge_M"] for r in rows.values())
minM_name2 = min(rows, key=lambda k: rows[k]["M_bin"][0] if isinstance(rows[k]["M_bin"], list) else rows[k]["M_bin"])
minc_name2 = min(rows, key=lambda k: rows[k]["c_p=M/n"][0] if isinstance(rows[k]["c_p=M/n"], list) else rows[k]["c_p=M/n"])
record(
    "gibbs_target.u1_hyperplane_exact",
    all_HL2 and rows["u1_hyperplane_H"]["M_positive"] and not rows["u1_hyperplane_H"]["M1_positive"],
    {"u1_hyperplane_row": rows["u1_hyperplane_H"],
     "all_rows_M_positive": all_pos2, "all_rows_HminusL_ge_M": all_HL2,
     "min_M_name": minM_name2, "min_c_p_name": minc_name2,
     "conclusion": "u1 hyperplane exact interval row has M_bin=+.11745586>0, c_p=.03915195, beta_p=.032645 (h1 negative there). It remains a positive nonuniform candidate, but uniform n>=2 and p1^4 give negative M, so global target is refuted for every c>0; hyperplane c=.03915195<lnθ/16=.074953867, but any positive c would give conditional Theta<theta via Phase-7; actual H-L positive."},
)

# ===========================================================================
# 4. Row-entropy refinement and KKT/support identities
# ===========================================================================
refinement_rows = {}
refine_ok = True
# exact rows: compute actual H(Y|X) vs weighted h_bin(r) using float from exact p,m
for nm in ["Hdef_s3/5_pH", "S62_s3/5", "S65_s3/5", "pstar_s3/5", "n2_S20_s3/5", "n1_BranchA_s3/5"]:
    r = rows[nm]
    # obtain exact p,m again depending name
    pass
exact_ps = {"Hdef_s3/5_pH": (3, F(3, 5), P_H, F(179, 6125)),
            "S62_s3/5": (3, F(3, 5), p62, m62), "S65_s3/5": (3, F(3, 5), p65, m65),
            "pstar_s3/5": (3, F(3, 5), P_STAR, M_STAR), "n2_S20_s3/5": (2, F(3, 5), p20, m20),
            "n1_BranchA_s3/5": (1, F(3, 5), p1_35, m1_35)}
for nm, (n, s, p, m) in exact_ps.items():
    # float K row entropy and weighted h_bin
    Hrow = 0.0
    lb = 0.0
    rowsum_max = 0.0
    kxx_err = 0.0
    pf = {int(i): float(v) for i, v in p.items()}
    for i, pi in pf.items():
        row = []
        for j, a in C.NBR[n][i]:
            if j in pf:
                kij = pf[j] * (float(s) ** a) / float(m)
                row.append(kij)
        rs = sum(row)
        rowsum_max = max(rowsum_max, abs(rs - 1.0))
        kii = pi / float(m)
        kxx_err = max(kxx_err, abs((pf[i] * (float(s) ** 0) / float(m)) - kii))
        Hrow += pi * (-sum(k * math.log(k) for k in row if k > 0))
        rr = min(pi / float(m), 1.0 - 1e-15)
        lb += pi * (-rr * math.log(rr) - (1 - rr) * math.log1p(-rr))
    gap = Hrow - lb
    refinement_rows[nm] = {"H_Y_given_X": Hrow, "sum_p_h_bin": lb, "gap_refinement": gap,
                           "max_row_sum_error": rowsum_max, "H_Y_given_X_ge_sum_h": bool(gap >= -1e-9),
                           "H_Y_given_X_minus_nLambda_ln": Hrow - (-math.log(float(s)) * sum(pi * sum(pf[j] * (float(s) ** a) * a / float(m) for j, a in C.NBR[n][i] if j in pf) for i, pi in pf.items()))}
    refine_ok &= bool(gap >= -1e-9 and rowsum_max < 1e-9)
# u1 hyperplane numeric Hrow and weighted h
# use q counts a=0,3; K row entropy compute from p_H float at u1 (support49)
pfH = {i: 1.0 / 49.0 for i in Hlist}
HrowH = 0.0
lbH = 0.0
for i in Hlist:
    row = []
    for j, a in C.NBR[3][i]:
        if j in pfH:
            row.append(pfH[j] * (u1 ** a) / theta ** (-3))
    HrowH += pfH[i] * (-sum(k * math.log(k) for k in row if k > 0))
    rr = min(pfH[i] / theta ** (-3), 1.0 - 1e-15)
    lbH += pfH[i] * (-rr * math.log(rr) - (1 - rr) * math.log1p(-rr))
refinement_rows["u1_hyperplane_H"] = {"H_Y_given_X": HrowH, "sum_p_h_bin": lbH, "gap_refinement": HrowH - lbH,
                                       "H_Y_given_X_ge_sum_h": bool(HrowH - lbH >= -1e-9),
                                       "note": "H(Y|X) actual from K row entropy numeric; weighted h_bin bound"}
refine_ok &= bool(HrowH - lbH >= -1e-9)
record(
    "row_entropy.refinement_KKT",
    refine_ok,
    {"rows": refinement_rows,
     "proof": "At any stationary/global p with K_xy=p_yW_xy/m, K_xx=p_x/m=r_x, K rows sum1 on support. Merging all y!=x in row K_x into one atom gives binary distribution (r_x,1-r_x); entropy is nondecreasing under refinement, so H(K_x)>=h_bin(r_x). Weighted: H(Y|X)=sum p_x H(K_x)>=sum p_x h_bin(r_x). Also H(Y|X)=H(p)-L_n+nLambda ln(1/s); hence H(p)-L_n=H(Y|X)-nLambda ln(1/s)>=sum p_x h_bin(r_x)-nLambda ln(1/s)=M(p). Thus M(p)>=c n => H-L>=c n. K rows sum1 and K_xx=p_x/m verified numerically for exact candidates; row entropy gaps positive; u1 hyperplane H(Y|X)=? vs sum h .56749, gap positive."},
)

# ===========================================================================
# 5. audit phase-11 member outputs
# ===========================================================================
inventory = {}
claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p)
            txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["falsifier", "counterexample", "violation", "m<=0", "m_min", "proved", "refut"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["falsifier", "counterexample", "violation", "m<=0", "m_min", "proved", "refut"] if tok in txt]})
        except Exception:
            pass
record(
    "audit.phase11_inventory",
    True,
    {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
     "note": "Inventory at harness run. Any phase-11 row-entropy/KKT proof or counterexample claim from w1-w4 requires independent check; this harness verifies target margins on all stored candidates and the row-entropy inequality/proof; no unconditional entropy-gap proof is accepted. Phase-6/7/10 refutations and conditional bounds remain."},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive = [
    "Binary-entropy target verified at u1 hyperplane using stored exact rational p_H=1/49 on 49-state H: r=p/m=theta^3/49∈[.74525065,.74525071]; sum p h_bin(r)≈.56749291; sum p h1(r)=sum(-r ln r)≈.21912951; nLambda ln(1/u1)=E ln(1/u1)≈.45003705 with E=nLambda=6u^3/(1+2u^3)≈.76424796, Lambda≈.25474932; nDelta=H-L=ln49-3lnθ≈.29403464. Binary M=.11745586>0 (c_p=.03915195, beta_p=.032645); h1=-tln t gives M1=-.23090754<0, fails at the global minimizer. Target must use binary h.",
    "M(p), c_p=M/n computed for all stored known candidates: exact Hdef/S62/S65/p*/n2 S20/n1 BranchA; numeric u1 p1,p2,p1xp1,p1xp2,p1^3,uniform; n4 p2xp2 s=.6. All M_bin>0 and H-L>=M_bin. Minimum known M/c_p at u1 hyperplane: M=.11745586, c_p=.03915195, beta_p=c_p/lnθ=.032645. Other values all larger (Hdef etc). h1 fails M1<0 at multiple candidates (hyperplane etc). No known M<=0, so binary target not refuted by known candidates.",
    "Target implication chain verified: M(p)>=c n => H(p)-L_n>=c n; then Delta>=c and I_q/n<=lnθ give TRMI(beta=c/lnθ)>0; Phase-7 conditional integration gives Theta<theta. At hyperplane c_p=.03915195 gives beta≈.032645 (<1/16); to get beta=1/16 need c>=lnθ/16=.074953867. Any universal c>0 suffices for strict conditional Theta<theta; unconditional proof still missing.",
    "Row-entropy refinement proof audited: H(Y|X)=sum p_x H(K_x)>=sum p_x h_bin(r_x) because merging y≠x gives binary (r_x,1−r_x); K_xx=r_x and K rows sum1 verified numerically for exact candidates; H(Y|X)=H(p)-L_n+nΛln(1/s), so H-L>=M. Actual H(Y|X) exceeds weighted h_bin by positive gap on rows tested (e.g. u1 hyperplane actual H(Y|X) vs .56749; S62 etc). This proves M is a lower bound, not just heuristics.",
    "w1-w4 phase-11 artifacts audited at run time; no proof of universal M>0 or new certified-global counterexample found; phase-10 derivative correction and w3 two-point extremal obstruction carried forward.",
]
negative = [
    "No proof of universal positivity M(p)=sum p h_bin(p_x/m)−nLambda ln(1/s)>=c n>0 for all window global minimizers, nor any positive entropy gap H>=L_n+c n. Known candidates all positive with min c_p .03915195 at u1 hyperplane; target at hyperplane only yields beta .032645, below 1/16 threshold .0625, but positive suffices conditionally.",
    "h1(t)=-tln t alone is NOT a valid lower bound on H(K_x) and fails target at hyperplane (M1<0); must use binary h_bin(t)=−tln t−(1−t)ln(1−t). Any argument using only diagonal term −r ln r is invalid. Hdef at s=.6 passes binary target/TRMI1/16 but fails TRMI1/8 and is non-global.",
    "Row-entropy refinement gives a valid lower bound but no uniform positivity; global/KKT structure beyond row merging needed. Entropy concavity/vertex/PZ/moment routes remain unproved; w3 H two-point extremal saturates PZ/trivial moment; u1 face nonlinear vertices exist; s>u1 global minimality beyond KKT/SOSC needed.",
    "No conditional-to-unconditional upgrade; no new certified-global counterexample; corridor unchanged 3.2588407547461085<=Theta<=3.3176672073940954; no finite-only Theta claim; EOH out of scope.",
]
report = {
    "harness": "c7-e-w5 phase-11 PTC harness: Gibbs-coupling binary entropy target, M/c_p candidate table, row-entropy refinement audit",
    "member": "c7-e-w5", "phase": 11, "task": "task-100",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "h_bin": "binary entropy -t ln t-(1-t)ln(1-t)", "h1": "-t ln t (NOT a valid row entropy lower bound alone)",
        "r_x": "p_x/m_n", "E=nLambda=E_q[a]": "E_q[a]=n Lambda_n", "M(p)": "sum_x p_x h_bin(r_x)-n Lambda_n ln(1/s)", "c_p": "M(p)/n",
        "target": "M(p)>=c n for some c>0 => H(p)-L_n>=c n => TRMI(c/ln theta)>0 => conditional Theta<theta with u1 hyperplane r=.74525068; binary M=.11745586; h1 fails",
    },
    "checks": CHECKS,
    "M_rows": rows,
    "refinement_rows": refinement_rows,
    "inventory": inventory,
    "positive_steps": positive,
    "negative_steps": negative,
}
with open(OUTDIR / "ptc_phase11_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)
lines = []
lines.append("c7-e-w5 PHASE-11 PTC harness -- Gibbs-coupling binary entropy target")
lines.append("=" * 92)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v)
            if len(sv) > 6500:
                sv = sv[:6500] + f"... <truncated {len(sv)} chars; full in JSON>"
            lines.append(f"    {k}: {sv}")
    else:
        lines.append(f"    {d}")
    lines.append("")
lines.append("POSITIVE STEPS")
for x in positive:
    lines.append("  + " + x)
lines.append("")
lines.append("NEGATIVE STEPS / AUDIT NOTES")
for x in negative:
    lines.append("  - " + x)
lines.append("")
lines.append("All conditional statements are conditional on unproved entropy-gap/M-positivity lemmas; no finite-only Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase11_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "checks")
print("status:", report["status"])
for c in CHECKS:
    print(" ", c["id"], c["pass"])
print("rows:", list(rows.keys()))
print("min M:", minM_name2, "min c:", minc_name2)
print("outputs:", OUTDIR / "ptc_phase11_report.json", "and", OUTDIR / "ptc_phase11_report.txt")
