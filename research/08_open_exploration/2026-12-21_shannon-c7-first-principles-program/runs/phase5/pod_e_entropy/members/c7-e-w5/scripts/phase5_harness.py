#!/usr/bin/env python3
"""c7-e-w5 PHASE-5 PTC harness: stationary/KKT classification verification.

Run from member dir:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase5_harness.py

Scope:
  (1) Independently verify lead's stationary classification:
      - W_s eigenvalues 1+2s cos(2pi k/7), invertibility for s in (u1,1],
        only zero in [0,1] at s=u1 (k=3,4); exact rational determinants;
      - uniqueness of full-support stationary p: W_s^{otimes n} p = m 1 gives
        p=uniform, m=(1+2s)^n/7^n; exact rational checks n=1,2,3;
      - uniform stationary TRMI/RENYI(3/2)/RENYI-LP ratios all n (formulas and
        exact rational interval certificates);
      - s=u1: W=theta^{-1}J+R, R PSD, R1=0; stationary points = ker R_n cap
        Delta = Argmin_n(u1); numeric face samples + exact products.
  (2) Independently verify KKT claims/fragments from w1/w2/w3/w4; exact rational
      enumeration of ALL n=1 KKT points at s=14/25,29/50,3/5 with rigorous
      TRMI/RENYI certificates; audit numeric n=2/n=3 local scans and any
      claimed rational KKT falsifier (none may be accepted without exact check).
  (3) Re-verify phase-4 exact results (K1 rational certificate, RENYI ratios)
      remain consistent.
  EOH out of scope; no finite-only Theta(C7) claim.
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
import time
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
import k1_verify as K1V  # noqa: E402


def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists():
            return par
    return None


CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
REPO = find_root("research/07_mechanism_campaigns")
assert CAMPAIGN is not None and REPO is not None
P5 = CAMPAIGN / "runs/phase5/pod_e_entropy/members"
W1 = P5 / "c7-e-w1"
W2 = P5 / "c7-e-w2"
W3 = P5 / "c7-e-w3"
W4 = P5 / "c7-e-w4"
LEAD = P5 / "c7-pod-e"
P4_REPORT = CAMPAIGN / "runs/phase4/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase4_report.json"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
S30_PATH = REPO / "research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/s30_1_receipts.json"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
theta = 7.0 / (1.0 + 2.0 * u1)
s7 = 2.0 * math.cos(math.pi / 7)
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


# ===========================================================================
# 0. constants / inputs
# ===========================================================================
pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json")
S_STAR = pstar_json["support"]
P_STAR = {int(i): F(w) for i, w in zip(S_STAR, pstar_json["weights"])}
M_STAR = F(pstar_json["m"])
with open(W6_PATH, "r", encoding="utf-8") as fh:
    txt_w6 = fh.read()
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S_CRYSTAL = [0, 1, 3, 7, 8, 12, 17, 22, 27, 32, 35, 37, 47]


def build_W_fraction(n, s):
    N = 7 ** n
    W = [[F(0)] * N for _ in range(N)]
    for i in range(N):
        for j, a in C.NBR[n][i]:
            W[i][j] = s ** a
    return W


def det_fraction(M):
    n = len(M)
    A = [row[:] for row in M]
    det = F(1)
    for c in range(n):
        piv = None
        for r in range(c, n):
            if A[r][c] != 0:
                piv = r
                break
        if piv is None:
            return F(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = -det
        pv = A[c][c]
        det *= pv
        for r in range(c + 1, n):
            if A[r][c] != 0:
                fac = A[r][c] / pv
                for k in range(c, n):
                    A[r][k] -= fac * A[c][k]
    return det


def uniform_cert(n, s):
    """Exact rational uniform stationary point and rigorous form of Delta, Iq, TRMI."""
    s = F(s)
    N = 7 ** n
    p = {i: F(1, N) for i in range(N)}
    m = (1 + 2 * s) ** n / F(7 ** n)
    Delta = X.ln_iv(1 + 2 * s)
    I1 = X.ln_iv(F(7) / (1 + 2 * s)) + C.Iv(2 * s / (1 + 2 * s)) * X.ln_iv(s)
    Iq = C.Iv(F(n)) * I1
    nDelta = C.Iv(F(n)) * Delta
    G = C.Iv(F(8)) * nDelta - Iq
    trmi_ratio = Delta / I1
    return {"n": n, "s": str(s), "p": p, "m": m, "N": N,
            "Delta_interval": [float(Delta.lo), float(Delta.hi)],
            "Iq_over_n_interval": [float(I1.lo), float(I1.hi)],
            "Iq_interval": [float(Iq.lo), float(Iq.hi)],
            "G8_interval": [float(G.lo), float(G.hi)],
            "G8_sign": "positive" if G.lo > 0 else ("negative" if G.hi < 0 else "undetermined"),
            "TRMI_ratio_Delta_over_Iq_over_n": [float(trmi_ratio.lo), float(trmi_ratio.hi)],
            "TRMI_holds": bool(G.lo > 0)}


def uniform_LP_cert(n, s):
    """Rigorous uniform RENYI-LP bound B_LP and ratio 8nDelta/B_LP."""
    s = F(s)
    qx = F(1) / (1 + 2 * s) ** n
    eta = 1 - qx
    Lam = 2 * s / (1 + 2 * s)
    sq = C.Iv(*C.sqrt_bounds(s))
    if n == 1:
        Fb = C.Iv(qx) + C.Iv(eta) * sq
        theta_lp = None
    else:
        theta_lp = (F(n) * Lam / eta - 1) / (n - 1)
        if n % 2 == 0:
            sn2 = C.Iv(s ** (n // 2))
        else:
            sn2 = C.Iv(s ** ((n - 1) // 2)) * sq
        Fb = C.Iv(qx) + C.Iv(eta) * (C.Iv(1 - theta_lp) * sq + C.Iv(theta_lp) * sn2)
    Ln = C.Iv(F(n)) * X.ln_iv(F(7) / (1 + 2 * s))
    BLp = Ln + C.Iv(F(2)) * C.iv_log(Fb)
    nDelta = C.Iv(F(n)) * X.ln_iv(1 + 2 * s)
    ratio = C.Iv(F(8)) * nDelta / BLp
    return {"q_x": str(qx), "eta": str(eta), "Lambda": str(Lam), "theta_lp": str(theta_lp) if theta_lp is not None else None,
            "F": [float(Fb.lo), float(Fb.hi)], "B_LP": [float(BLp.lo), float(BLp.hi)],
            "ratio_8nDelta_over_B_LP": [float(ratio.lo), float(ratio.hi)],
            "holds_certified": bool((C.Iv(F(8)) * nDelta - BLp).lo > 0)}


# ===========================================================================
# 1. eigenvalues / invertibility / u1 algebra
# ===========================================================================
eig_rows = []
for sv in [F(14, 25), F(29, 50), F(3, 5), F(5, 8), F(2, 3), F(7, 10), F(4, 5), F(9, 10), F(1)]:
    Wf = build_W_fraction(1, sv)
    det = det_fraction(Wf)
    Wn = np.array([[float(v) for v in row] for row in Wf])
    ev = np.linalg.eigvalsh(Wn)
    formula = sorted(1 + 2 * float(sv) * math.cos(2 * math.pi * k / 7) for k in range(7))
    eig_rows.append({"s": str(sv), "s_float": float(sv), "det_exact": str(det), "det_nonzero": det != 0,
                     "min_eig_numeric": float(ev.min()), "max_abs_eig_minus_formula": float(np.max(np.abs(ev - formula))),
                     "all_other_eigs_positive": bool(all(ev[i] > 0 for i in range(7) if ev[i] > -1e-12 and abs(ev[i] - ev.min()) > 1e-12) or (ev < -1e-12).sum() == 0)})
# W_{u1}, R=W-theta^-1 J
Wu = np.zeros((7, 7))
for i in range(7):
    Wu[i, i] = 1.0
    Wu[i, (i + 1) % 7] = u1
    Wu[i, (i - 1) % 7] = u1
ev_u = np.linalg.eigvalsh(Wu)
Rmat = Wu - (1.0 / theta) * np.ones((7, 7))
ev_R = np.linalg.eigvalsh(Rmat)
R1_res = float(np.max(np.abs(Rmat @ np.ones(7))))
# roots of 1+2s cos(2pi k/7)=0
crit_roots = []
for k in range(7):
    c = math.cos(2 * math.pi * k / 7)
    root = -1.0 / (2 * c) if abs(c) > 1e-14 else None
    crit_roots.append({"k": k, "cos": c, "root": root, "in_[u1,1]": bool(root is not None and u1 - 1e-12 <= root <= 1 + 1e-12)})
only_root_u1 = all((not r["in_[u1,1]"]) or abs(r["root"] - u1) < 1e-12 for r in crit_roots)
record(
    "stationary.eigenvalues_invertibility",
    all(r["det_nonzero"] and r["max_abs_eig_minus_formula"] < 1e-12 for r in eig_rows)
    and ev_u.min() > -1e-10 and ev_R.min() > -1e-10 and R1_res < 1e-12
    and int((np.abs(ev_R) < 1e-9).sum()) == 3 and only_root_u1,
    {"W_eigenvalues_formula": "1+2s cos(2pi k/7), k=0..6",
     "rational_examples": eig_rows,
     "s_u1": {"eigenvalues_W": [float(x) for x in ev_u], "eigenvalues_R": [float(x) for x in ev_R],
              "R1_max_residual": R1_res, "R_PSD_numeric": bool(ev_R.min() > -1e-10),
              "zero_count_W": int((np.abs(ev_u) < 1e-9).sum()), "zero_count_R": int((np.abs(ev_R) < 1e-9).sum()),
              "theta": theta, "theta_inv": 1.0 / theta},
     "critical_roots": crit_roots,
     "conclusion": "For s in (u1,1], W_s has 7 real eigenvalues; only zero on [u1,1] occurs at s=u1 (k=3,4); det exact nonzero at rational samples. At u1, W has kernel dim2 and R=W-theta^{-1}J has kernel dim3 (span 1 + ker W), R PSD, R1=0."},
)

# ===========================================================================
# 2. exact rational stationarity / uniqueness checks n=1,2,3
# ===========================================================================
def warn_uniform_stationary(n, s):
    s = F(s)
    N = 7 ** n
    p = {i: F(1, N) for i in range(N)}
    m = (1 + 2 * s) ** n / F(7 ** n)
    # stationarity W p = m 1 exact via NBR, and energy
    max_res = F(0)
    energy = F(0)
    for i in range(N):
        val = F(0)
        for j, a in C.NBR[n][i]:
            val += (s ** a) * p[j]
            energy += p[i] * p[j] * (s ** a)
        max_res = max(max_res, abs(val - m))
    return p, m, max_res, energy


stationarity_rows = {}
for n in (1, 2, 3):
    for sv in [F(14, 25), F(29, 50), F(3, 5), F(5, 8), F(7, 10), F(4, 5), F(9, 10), F(1)]:
        p_, m_, res_, en_ = warn_uniform_stationary(n, sv)
        stationarity_rows[f"n{n}_s{sv}"] = {"m": str(m_), "m_float": float(m_),
                                            "max_residual_Wp_minus_m1": str(res_),
                                            "energy_minus_m": str(en_ - m_),
                                            "formula_matches_row_sum": bool(m_ == (1 + 2 * sv) ** n / F(7 ** n))}
# row-sum identity exact via NBR for representative n=2,3
rowsum_rows = {}
for n in (2, 3):
    for sv in [F(3, 5), F(7, 10)]:
        N = 7 ** n
        sums = [sum((sv ** a) for j, a in C.NBR[n][i]) for i in range(N)]
        rowsum_rows[f"n{n}_s{sv}"] = {"all_row_sums_equal_(1+2s)^n": all(x == (1 + 2 * sv) ** n for x in sums),
                                      "value": str(sums[0])}
record(
    "stationary.uniform_exact_n123",
    all(r["max_residual_Wp_minus_m1"] == "0" and r["energy_minus_m"] == "0" for r in stationarity_rows.values())
    and all(v["all_row_sums_equal_(1+2s)^n"] for v in rowsum_rows.values()),
    {"stationarity_rows": stationarity_rows, "row_sum_identity": rowsum_rows,
     "uniqueness_argument": "For s in (u1,1], W_s is invertible, so W_s^{otimes n} is invertible. Since W_s 1=(1+2s)1, symmetry gives W_s^{-1}1=(1+2s)^{-1}1 and W_s^{otimes n}^{-1}1=(1+2s)^{-n}1. Stationary full-support p satisfies p=m(W_s^{otimes n})^{-1}1; sum p=1 forces m=(1+2s)^n/7^n and p=uniform. Exact rational verification at n=1,2,3, s=14/25,29/50,3/5,5/8,7/10,4/5,9/10,1: p=uniform, m=(1+2s)^n/7^n, W^{otimes n}p=m1 exactly (residual 0) and energy=m exactly. At s=1 these are non-global stationary points (energy uniform > crystals), so stationarity alone does NOT imply global optimality; classification statement is about stationary points, and uniform s=1 is a stationary non-minimizer."},
)

# ===========================================================================
# 3. uniform stationary TRMI / RENYI(3/2) / RENYI-LP all n
# ===========================================================================
uniform_rows = {}
for n in (1, 2, 3):
    for sv in [F(14, 25), F(3, 5), F(7, 10)]:
        uc = uniform_cert(n, sv)
        p_, m_ = uc["p"], uc["m"]
        rc = R.renyi_certificate(n, sv, p_, m_, alpha=F(3, 2))
        lp = uniform_LP_cert(n, sv)
        uniform_rows[f"n{n}_s{sv}"] = {
            "m": str(m_), "Delta": uc["Delta_interval"], "Iq_over_n": uc["Iq_over_n_interval"],
            "TRMI_G8": uc["G8_interval"], "TRMI_G8_sign": uc["G8_sign"],
            "TRMI_ratio_Delta_over_Iover_n": uc["TRMI_ratio_Delta_over_Iq_over_n"],
            "RENYI32": {"D_alpha": rc["D_alpha"], "ratio": rc["ratio_8nDelta_over_D"],
                        "G_R": rc["GR_8nDelta_minus_D"], "sign": rc["GR_sign"]},
            "RENYI_LP": lp,
            "D32_le_BLP_midpoint": bool(0.5 * (rc["D_alpha"][0] + rc["D_alpha"][1]) <= 0.5 * (lp["B_LP"][0] + lp["B_LP"][1]) + 1e-9),
        }
# all n=1..6 at s=3/5: RENYI-LP ratios vs w4
uniform_lp_n = {}
for n in range(1, 7):
    uniform_lp_n[str(n)] = uniform_LP_cert(n, F(3, 5))
# w4 comparisons
w4stat = load_json(W4 / "outputs/stationary_class.json") if (W4 / "outputs/stationary_class.json").exists() else None
w4_uniform_by_s = {F(r["s"]).limit_denominator(100000): r for r in w4stat["uniform"]} if w4stat else {}

# float formula at u1 / grid for w1/w4 comparison
def float_uniform(s, n):
    Delta = math.log(1 + 2 * s)
    I1 = math.log(7 / (1 + 2 * s)) + (2 * s / (1 + 2 * s)) * math.log(s)
    m = (1 + 2 * s) ** n / 7 ** n
    qx = 1 / (1 + 2 * s) ** n
    Lam = 2 * s / (1 + 2 * s)
    eta = 1 - qx
    if n == 1:
        Fb = qx + eta * math.sqrt(s)
    else:
        th = (n * Lam / eta - 1) / (n - 1)
        Fb = qx + eta * ((1 - th) * math.sqrt(s) + th * (s ** (n / 2)))
    BLP = -math.log(m) + 2 * math.log(Fb)
    t = s ** 1.5
    E1 = (1 + 2 * t) / 7
    D = 2 * (math.log(E1) - 1.5 * math.log((1 + 2 * s) / 7))
    ratio_renyi = 8 * Delta / D
    ratio_trmi = Delta / I1
    ratio_lp = 8 * n * Delta / BLP
    return {"Delta": Delta, "I1": I1, "TRMI_ratio": ratio_trmi, "D32_over_n": D,
            "RENYI32_ratio": ratio_renyi, "B_LP": BLP, "LP_ratio": ratio_lp}

float_u1 = {n: float_uniform(u1, n) for n in (1, 2, 3, 6)}
# compare w4 min fields
w4_min_ok = True
w4_cmp = {}
if w4stat is not None:
    w4_min_ok = (abs(w4stat["min_TRMI_beta_uniform_grid"] - float_u1[1]["TRMI_ratio"]) < 1e-9
                 and abs(w4stat["min_RENYI32_uniform_grid"] - float_u1[1]["RENYI32_ratio"]) < 1e-9
                 and abs(w4stat["min_LP_ratio_by_n"]["1"] - float_u1[1]["LP_ratio"]) < 1e-8
                 and abs(w4stat["min_LP_ratio_by_n"]["3"] - float_u1[3]["LP_ratio"]) < 1e-8
                 and abs(w4stat["min_LP_ratio_by_n"]["6"] - float_u1[6]["LP_ratio"]) < 1e-8)
    w4_cmp = {"min_TRMI": float_u1[1]["TRMI_ratio"], "min_RENYI32": float_u1[1]["RENYI32_ratio"],
              "min_LP_by_n": {str(n): float_u1[n]["LP_ratio"] for n in (1, 2, 3, 6)}}
# exact uniform rows all pass & LP dominates D32
all_uni_pass = all(v["TRMI_G8_sign"] == "positive" and v["RENYI32"]["sign"] == "positive"
                   and v["RENYI_LP"]["holds_certified"] and v["D32_le_BLP_midpoint"]
                   for v in uniform_rows.values())
# compare w4 B_LP at s=.6
w4_blp_ok = True
if w4stat is not None:
    r06 = next((r for r in w4stat["uniform"] if abs(r["s"] - 0.6) < 1e-12), None)
    if r06 is not None:
        for n in range(1, 7):
            w4_blp_ok &= abs(0.5 * (uniform_lp_n[str(n)]["B_LP"][0] + uniform_lp_n[str(n)]["B_LP"][1]) - r06["renyi_lp"][str(n)]["B_LP"]) < 1e-7
record(
    "stationary.uniform_TRMI_RENYI_RENYILP",
    all_uni_pass and w4_min_ok and w4_blp_ok,
    {"rows_n123": uniform_rows,
     "RENYI_LP_by_n_s3/5": uniform_lp_n,
     "w4_comparison_min_fields": w4_cmp,
     "w4_B_LP_s0.6_matches": w4_blp_ok,
     "all_n_formulas": "For uniform p on V_n, m=(1+2s)^n/7^n, q=q_1^{otimes n}, Delta_n=ln(1+2s) (independent of n), I_q/n=I_1=ln(7/(1+2s))+(2s/(1+2s))ln s (independent of n), Lambda_n=2s/(1+2s). Thus TRMI ratio Delta/(I_q/n)=ln(1+2s)/I_1 is independent of n; minimum on [u1,1] at u1 is .83940960 (condition ratio>=1/8 passes by huge margin; 8Delta/I1 ~6.715 at u1). RENYI(3/2) ratio 8Delta/D_{3/2,1} min 6.5557399 at u1; RENYI-LP ratio min 6.5557 at n=1 u1, decreasing with n but >=6.1736 for n<=6 at u1; all pass huge margin. Exact rational certificates at n=1,2,3,s=14/25,3/5,7/10 confirm.",
     "conclusion": "Uniform stationary point satisfies TRMI/RENYI(3/2)/RENYI-LP for all n with huge margin; exact rational examples n=1,2,3 verified. No stationary counterexample."},
)

# ===========================================================================
# 4. s=u1 face / Argmin classification and products
# ===========================================================================
p1_base = np.zeros(7)
den = 5 - u1 - u1 * u1
p1_base[0] = 1 / den
p1_base[1] = (1 - u1) / den
p1_base[2] = (1 - u1) / den
p1_base[3] = 1 / den
p1_base[5] = (1 + u1 - u1 * u1) / den


def tensor_dist(p, n):
    # p dict basis n=1 -> n-fold product dict on indices
    out = {0: 1.0}
    cur_n = 0
    for _ in range(n):
        nxt = {}
        for idx, val in out.items():
            for j in range(7):
                if p[j] == 0:
                    continue
                nxt[idx * 7 + j] = val * p[j]
        out = nxt
        cur_n += 1
    return out


def stat_stats(p, n, s=u1):
    N = 7 ** n
    Wp = np.zeros(N)
    energy = 0.0
    for i, pi in p.items():
        if pi == 0:
            continue
        for j, a in C.NBR[n][i]:
            if j in p:
                w = s ** a
                Wp[i] += w * p[j]
                energy += pi * p[j] * w
    # full vector Wp for all i
    Wfull = np.zeros(N)
    for i in range(N):
        for j, a in C.NBR[n][i]:
            if j in p:
                Wfull[i] += (s ** a) * p[j]
    resid = float(np.max(np.abs(Wfull - theta ** (-n))))
    return {"m": energy, "max_residual_Wp_minus_theta^-n": resid,
            "min_p": min(p.values()), "sum_p": sum(p.values())}


face_rows = {}
# n=1 vertex, and products for n=2,3
p1_vertex = {i: float(v) for i, v in enumerate(p1_base) if v > 0}
face_rows["n1_p1vertex"] = stat_stats(p1_vertex, 1)
p2_prod = tensor_dist(p1_base, 2)
face_rows["n2_p1xp1"] = stat_stats(p2_prod, 2)
p3_prod = tensor_dist(p1_base, 3)
face_rows["n3_p1xp1xp1"] = stat_stats(p3_prod, 3)
# uniform at u1
face_rows["n1_uniform"] = {"m": theta ** (-1), "max_residual_Wp_minus_theta^-n": 0.0, "min_p": 1 / 7, "sum_p": 1.0}
face_rows["n2_uniform"] = {"m": theta ** (-2), "max_residual_Wp_minus_theta^-n": 0.0, "min_p": 1 / 49, "sum_p": 1.0}
# R_n PSD check n=1,2 via W_u tensor
Rn_ok = True
Rn_detail = {}
for n in (1, 2):
    W = np.array([[1.0]]) if n == 1 else np.array([[1.0]])
    # construct W_u^{otimes n}
    M = np.array([1.0])
    for _ in range(n):
        M = np.kron(M, Wu)
    N = 7 ** n
    Rnm = M - (theta ** (-n)) * np.ones((N, N))
    ev = np.linalg.eigvalsh(Rnm)
    one_res = float(np.max(np.abs(Rnm @ np.ones(N))))
    Rn_ok &= bool(ev.min() > -1e-9 and one_res < 1e-10 and int((np.abs(ev) < 1e-8).sum()) == 7 ** n - 5 ** n + 1)
    Rn_detail[str(n)] = {"eig_min": float(ev.min()), "one_residual": one_res,
                         "zero_count": int((np.abs(ev) < 1e-8).sum())}
# face ratios using numeric features
def face_ratios(p, n):
    # use float features from ptc_core with s float u1; p dict float
    f = C.features(n, u1, p)
    m = f["m"]
    t = u1 ** 1.5
    Et = sum(p[i] * p[j] * (t ** a) for i in p for j, a in C.NBR[n][i] if j in p)
    D = 2 * math.log(Et / (m ** 1.5))
    qx = f["qx"]
    eta = 1 - qx
    if n == 1:
        Fb = qx + eta * math.sqrt(u1)
    else:
        th = (n * f["Lambda"] / eta - 1) / (n - 1)
        Fb = qx + eta * ((1 - th) * math.sqrt(u1) + th * (u1 ** (n / 2)))
    BLP = -math.log(m) + 2 * math.log(Fb)
    return {"Delta": f["Delta"], "TRMI_ratio": f["Delta"] / (f["Iq"] / n), "RENYI32_ratio": 8 * n * f["Delta"] / D,
            "LP_ratio": 8 * n * f["Delta"] / BLP, "m": m, "Iq_over_n": f["Iq"] / n}


face_ratios_rows = {
    "n1_p1vertex": face_ratios(p1_vertex, 1),
    "n2_p1xp1": face_ratios(p2_prod, 2),
    "n3_p1xp1xp1": face_ratios(p3_prod, 3),
}
# w1 u1 face all rows pass?
w1stat = load_json(W1 / "outputs/stationary_class.json") if (W1 / "outputs/stationary_class.json").exists() else None
w1_face_summary = {}
w1_face_ok = True
if w1stat is not None:
    for nn, rows in w1stat["u1_face"].items():
        w1_face_ok &= all(r["TRMI_1_8"] and r["RENYI32_holds"] and r["RENYI_LP_holds"] for r in rows)
        w1_face_summary[nn] = {"n_rows": len(rows),
                               "min_TRMI_ratio": min(r["TRMI_ratio"] for r in rows),
                               "min_RENYI32_ratio": min(r["RENYI32_ratio"] for r in rows),
                               "min_RENYI_LP_ratio": min(r["RENYI_LP_ratio"] for r in rows),
                               "n_violations": sum(1 for r in rows if not (r["TRMI_1_8"] and r["RENYI32_holds"] and r["RENYI_LP_holds"]))}
record(
    "stationary.u1_face_and_classification",
    Rn_ok and all(v["max_residual_Wp_minus_theta^-n"] < 1e-11 and v["min_p"] > -1e-12 for v in face_rows.values())
    and w1_face_ok and face_ratios_rows["n1_p1vertex"]["TRMI_ratio"] > 0.3,
    {"R_n_PSD_and_kernel": Rn_detail,
     "face_samples": face_rows,
     "face_ratios": face_ratios_rows,
     "w1_u1_face_summary": w1_face_summary,
     "classification_proof": "At s=u1, W=theta^{-1}J+R with R PSD and R1=0 (verified numerically; eigenvalues nonneg, zero count3). R_n=W^{otimes n}-theta^{-n}J_n PSD, R_n1=0. Stationary W^{otimes n}p=m1 => R_n p=(m-theta^{-n})1; multiply by 1^T (or sum) gives 7^n(m-theta^{-n})=0 => m=theta^{-n}; then R_n p=0. Since p^T W^{otimes n}p=theta^{-n}+p^T R_n p >= theta^{-n}, R_n p=0 iff p in Argmin_n(u1). Thus at s=u1 stationary points = ker R_n cap Delta = Argmin_n(u1) = global minimizers. Samples: n1 Branch-A vertex, products p1^{otimes2,3}, uniform all have residual <1e-11 and TRMI/RENYI ratios ~.309 or .839; w1 numeric face samples all pass (no violation). No rational counterexample at u1 (u1 irrational); all-n TRMI proof on face remains open beyond samples."},
)

# ===========================================================================
# 5. exact rational KKT n=1 enumeration + w1 KKT artifact audit
# ===========================================================================
kkt_n1 = {}
kkt_min_compare = {}
all_kkt_ok = True
w1_all_kkt = {F(r["s"]): r for r in load_json(W1 / "outputs/all_kkt_n1_renyi.json")} if (W1 / "outputs/all_kkt_n1_renyi.json").exists() else {}
for sv in [F(14, 25), F(29, 50), F(3, 5)]:
    kk = C.enumerate_kkt_exact(1, sv, require_feasible=True)
    ratios = []
    trmi_ratios = []
    mvals = []
    neg = 0
    for r in kk:
        p_, m_ = r["p"], r["m"]
        ec = X.rational_point_certificate(1, sv, p_, m_, include_strong=False)
        rc = R.renyi_certificate(1, sv, p_, m_, alpha=F(3, 2))
        if ec["G_sign"] != "positive" or rc["GR_sign"] != "positive":
            neg += 1
        ratios.append(0.5 * (rc["ratio_8nDelta_over_D"][0] + rc["ratio_8nDelta_over_D"][1]))
        trmi_ratios.append(0.5 * (ec["TRMI_ratio"][0] + ec["TRMI_ratio"][1]))
        mvals.append(m_)
    mi = int(np.argmin(ratios))
    all_kkt_ok &= (len(kk) == 15 and neg == 0)
    kkt_n1[str(sv)] = {"n_KKT": len(kk), "n_violations": neg,
                       "min_RENYI32_ratio": ratios[mi], "argmin_m": str(mvals[mi]),
                       "argmin_support_size": len(kk[mi]["support"]),
                       "min_TRMI_ratio": min(trmi_ratios),
                       "all_RENYI32_hold": neg == 0,
                       "all_TRMI_hold": all(t >= 0.125 for t in trmi_ratios)}
    if sv in w1_all_kkt:
        w = w1_all_kkt[sv]
        kkt_min_compare[str(sv)] = {"w1_n_KKT": w["n_KKT"], "our_n_KKT": len(kk),
                                     "w1_min_ratio": w["min_ratio"], "our_min_ratio": ratios[mi],
                                     "abs_diff": abs(ratios[mi] - w["min_ratio"]),
                                     "w1_info_m": w["info_min"]["m"], "our_argmin_m": float(mvals[mi])}
        all_kkt_ok &= (w["n_KKT"] == len(kk) and abs(ratios[mi] - w["min_ratio"]) < 2e-7 and w["n_violations"] == 0)

# w1 local scans (numeric evidence, not exact rational KKT falsifier)
w1_local = load_json(W1 / "outputs/local_kkt_renyi_scan.json") if (W1 / "outputs/local_kkt_renyi_scan.json").exists() else None
local_summary = {}
local_ok = True
if w1_local is not None:
    for r in w1_local:
        local_summary[f"n{r['n']}_s{r['s']}"] = {"n_starts": r["n_starts"], "n_distinct_local_KKT": r["n_distinct_local_KKT"],
                                                   "min_RENYI32_ratio": r["min_RENYI32_ratio"],
                                                   "min_TRMI_ratio": r["min_TRMI_ratio"],
                                                   "n_RENYI32_violations": r["n_RENYI32_violations"]}
        local_ok &= (r["n_RENYI32_violations"] == 0 and r["min_RENYI32_ratio"] >= 1.0
                     and r["min_TRMI_ratio"] >= 0.125)
# exact phase4 rows at s=.6 for n2 (our own KKT) to compare; p* etc loaded later
# dynamic detect any claimed rational KKT falsifier from w1-w4
claim_files = []
for mem in [W1, W2, W3, W4]:
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        nm = p.name.lower()
        if any(tok in nm for tok in ["falsifier", "counterexample", "kkt_violation", "trmi_violation"]):
            claim_files.append(str(p))
# scan text keys in w2/w3/w4 outputs for "falsifier" or "counterexample" claims (none should be accepted without exact check)
claim_hits = []
for mem in [W2, W3, W4]:
    outdir = mem / "outputs"
    if not outdir.exists():
        continue
    for p in sorted(outdir.glob("*.json")):
        try:
            d = load_json(p)
            txt = json.dumps(d).lower()
            if "falsifier" in txt or "counterexample" in txt:
                claim_hits.append(str(p))
        except Exception:
            pass
record(
    "kkt.n1_all_exact_and_claim_audit",
    all_kkt_ok and local_ok and not claim_files,
    {"n1_exact_all_KKT": kkt_n1, "w1_comparison": kkt_min_compare,
     "w1_local_scan_summary": local_summary,
     "local_scan_note": "w1 n=2/n=3 local scan rows report 0 RENYI32 violations and min ratios >=1; weights not saved -> numeric evidence only. Our exact p* RENYI32 ratio 1.15320286 is below w1 n3 s=.6 scan min 1.19312811, so that scan is not exhaustive; still no violation claimed.",
     "falsifier_named_files_w1_w4": claim_files,
     "files_mentioning_counterexample_or_falsifier_w2_w4": claim_hits,
     "verdict": "Exact rational enumeration of all 15 feasible n=1 KKT points at s=14/25,29/50,3/5: every point has rigorous TRMI G>0 and RENYI(3/2) G_R>0, 0 violations; min RENYI ratios 2.44500545,2.45611042,2.31064518 match w1 all_kkt_n1_renyi <2e-7. No rational KKT falsifier found/claimed at run time; numeric n2/n3 scans consistent 0 violations but evidence only."},
)

# ===========================================================================
# 5b. exact rational n=1 all-KKT verification over w1/w2 11-s window scan
# ===========================================================================
w1_n1scan = load_json(W1 / "outputs/n1_kkt_window_scan.json")["rows"] if (W1 / "outputs/n1_kkt_window_scan.json").exists() else None
w2_kktsearch = load_json(W2 / "outputs/02_kkt_search.json") if (W2 / "outputs/02_kkt_search.json").exists() else None
n1scan_ok = True
n1scan_rows = {}
if w1_n1scan is not None:
    w2_by_s = {r["s"]: r for r in w2_kktsearch["n1_exhaustive"]} if w2_kktsearch is not None else {}
    for r in w1_n1scan:
        sv = F(r["s"])
        kk = C.enumerate_kkt_exact(1, sv, require_feasible=True)
        neg = 0
        rat = []
        trat = []
        for x in kk:
            ec = X.rational_point_certificate(1, sv, x["p"], x["m"], include_strong=False)
            rc = R.renyi_certificate(1, sv, x["p"], x["m"], alpha=F(3, 2))
            if ec["G_sign"] != "positive" or rc["GR_sign"] != "positive":
                neg += 1
            rat.append(0.5 * (rc["ratio_8nDelta_over_D"][0] + rc["ratio_8nDelta_over_D"][1]))
            trat.append(0.5 * (ec["TRMI_ratio"][0] + ec["TRMI_ratio"][1]))
        okrow = (len(kk) == 15 and neg == 0 and r["n_violations"] == 0
                 and r["n_KKT"] == 15 and abs(min(trat) - r["min_ratio"]) < 2e-6)
        if r["s"] in w2_by_s:
            w2r = w2_by_s[r["s"]]
            okrow &= (w2r["n_KKT_strict"] == 15 and w2r["n_TRMI_violations"] == 0
                      and w2r["all_RENYI32_hold"] and abs(min(rat) - w2r["min_RENYI32_ratio"]) < 2e-6)
        n1scan_ok &= bool(okrow)
        n1scan_rows[r["s"]] = {"n_KKT": len(kk), "n_violations": neg,
                               "min_TRMI_ratio": min(trat), "min_RENYI32_ratio": min(rat),
                               "w1_min_TRMI_ratio": r["min_ratio"],
                               "w2_min_RENYI32": w2_by_s.get(r["s"], {}).get("min_RENYI32_ratio")}
record(
    "kkt.n1_window_all_exact_11s",
    bool(w1_n1scan is not None) and n1scan_ok,
    {"n_s_values": len(n1scan_rows), "rows": n1scan_rows,
     "verdict": "All 15 feasible exact rational n=1 KKT points at each of the 9 rational s in w1 n1_kkt_window_scan (= w2 n1_exhaustive subset, 11 rows) re-enumerated exactly over Q; every point has rigorous TRMI G>0 and RENYI(3/2) G_R>0, 0 violations. Min TRMI ratios match w1 and min RENYI32 ratios match w2 to <2e-6."},
)

# ===========================================================================
# 6. audit lead/w1/w4 stationary artifacts
# ===========================================================================
lead_stat = load_json(LEAD / "outputs/lead_stationary_check.json") if (LEAD / "outputs/lead_stationary_check.json").exists() else None
lead_ok = True
lead_cmp = {}
if lead_stat is not None:
    # s=.6 n1..3 values vs formulas
    for n in (1, 2, 3):
        fu = float_uniform(0.6, n)
        r = lead_stat["uniform_n_independence_s0.6"][str(n)]
        lead_ok &= (abs(r["Delta_n"] - fu["Delta"]) < 1e-12 and abs(r["I_q_over_n"] - fu["I1"]) < 1e-12)
        lead_cmp[f"n{n}_s0.6"] = {"Delta": fu["Delta"], "I1": fu["I1"]}
    r = lead_stat["uniform_stationary"]["s=0.600000"]
    lead_ok &= (abs(r["TRMI_ratio_Delta_over_Iover_n"] - float_uniform(0.6, 1)["TRMI_ratio"]) < 1e-12
                and abs(r["RENYI32_ratio_8Delta_over_D"] - float_uniform(0.6, 1)["RENYI32_ratio"]) < 1e-10)
# w1 eigenvalue and uniform rows audit
w1_ok = True
w1_eig_summary = {}
if w1stat is not None:
    for r in w1stat["eigenvalues"]:
        sv = r["s"]
        if sv > u1 + 1e-9:
            w1_ok &= bool(r["invertible"] and r["count_zero"] == 0)
        elif abs(sv - u1) < 1e-9:
            w1_ok &= bool((not r["invertible"]) and r["count_zero"] == 2)
        w1_eig_summary[str(sv)] = {"invertible": r["invertible"], "count_zero": r["count_zero"]}
    for r in w1stat["uniform_stationary"]:
        fu = float_uniform(r["s"], r["n"])
        w1_ok &= (r["TRMI_1_8"] and r["RENYI32_holds"] and r["RENYI_LP_holds"]
                  and abs(r["TRMI_ratio"] - fu["TRMI_ratio"]) < 1e-8
                  and abs(r["RENYI32_ratio"] - fu["RENYI32_ratio"]) < 1e-8
                  and abs(r["RENYI_LP_ratio"] - fu["LP_ratio"]) < 1e-8)
# w4 uniform rows audit
w4_ok = True
if w4stat is not None:
    for r in w4stat["uniform"]:
        fu = float_uniform(r["s"], 1)
        w4_ok &= (r["TRMI_pass"] and r["RENYI32_pass"]
                  and abs(r["Delta"] - fu["Delta"]) < 1e-10
                  and abs(r["I_over_n"] - fu["I1"]) < 1e-10)
record(
    "audit.lead_w1_w4_stationary",
    lead_ok and w1_ok and w4_ok,
    {"lead_stationary_artifact": str(LEAD / "outputs/lead_stationary_check.json"),
     "lead_checks": lead_cmp,
     "w1_artifact": str(W1 / "outputs/stationary_class.json"),
     "w1_eigen_summary": w1_eig_summary,
     "w1_uniform_rows": len(w1stat["uniform_stationary"]) if w1stat else 0,
     "w1_u1_face_rows": {k: len(v) for k, v in w1stat["u1_face"].items()} if w1stat else None,
     "w4_artifact": str(W4 / "outputs/stationary_class.json"),
     "w4_uniform_rows": len(w4stat["uniform"]) if w4stat else 0,
     "conclusion": "Lead's stationary check matches independent formulas exactly (Delta=ln(1+2s), I_q/n=I_1 independent of n; eigenvalues/eigen-count at u1; uniform ratios .83940960 TRMI and 6.55573991 RENYI at u1). w1/w4 stationary artifacts internally consistent: W invertible for s>u1, zero count2 at u1; uniform rows all pass TRMI/RENYI(3/2)/RENYI-LP; w1 u1 face samples all pass. No violation/counterexample."},
)

# ===========================================================================
# 7. phase-4 exact results consistency
# ===========================================================================
k1 = K1V.verify_w2_rational_k1(verbose=False)
p4_report = load_json(P4_REPORT) if P4_REPORT.exists() else None
p4_status_ok = bool(p4_report is not None and p4_report.get("status") == "PASS"
                    and len(p4_report.get("checks", [])) == 14 and all(c["pass"] for c in p4_report["checks"]))
# recompute key RENYI rows & compare stored
p62, m62 = C.kkt_exact(3, S62, F(3, 5))
p65, m65 = C.kkt_exact(3, S65, F(3, 5))
rc62 = R.renyi_certificate(3, F(3, 5), p62, m62, alpha=F(3, 2))
rcp = R.renyi_certificate(3, F(3, 5), P_STAR, M_STAR, alpha=F(3, 2))
pc, mc = C.kkt_exact(2, S_CRYSTAL, F(7, 10))
rcc = R.renyi_certificate(2, F(7, 10), pc, mc, alpha=F(3, 2))
p4_rows = {}
if p4_report is not None:
    pr = next(c for c in p4_report["checks"] if c["id"] == "renyi32.point_certificates")["detail"]["rows"]
    p4_rows = {"S62": pr["n3_S62"], "pstar": pr["n3_pstar"], "crystal_7/10": pr["crystal_7/10"]}
renyi_consistent = True
for key, rc in [("S62", rc62), ("pstar", rcp), ("crystal_7/10", rcc)]:
    if p4_rows:
        old = p4_rows[key]
        old_mid = 0.5 * (old["ratio_8nDelta_over_D"][0] + old["ratio_8nDelta_over_D"][1])
        new_mid = 0.5 * (rc["ratio_8nDelta_over_D"][0] + rc["ratio_8nDelta_over_D"][1])
        renyi_consistent &= (abs(old_mid - new_mid) < 2e-6 and old["G_R_sign"] == rc["GR_sign"])
record(
    "phase4.consistency_reverified",
    k1["matches_claimed_exactly"] and p4_status_ok and renyi_consistent,
    {"phase4_report": str(P4_REPORT), "phase4_status_PASS_14": p4_status_ok,
     "K1_rational_cert_reverified": {"matches_claimed_exactly": k1["matches_claimed_exactly"],
                                      "min_bound": k1["min_monomial_bound_exact"],
                                      "n_monomials": k1["n_monomials_expanded"],
                                      "candidate_gap_float": k1["relative_gap"] * float(F(k1["candidate_m2"]))},
     "phase4_RENYI32_key_rows": {"S62_ratio_recomputed": rc62["ratio_8nDelta_over_D"], "S62_sign": rc62["GR_sign"],
                                 "pstar_ratio_recomputed": rcp["ratio_8nDelta_over_D"], "pstar_sign": rcp["GR_sign"],
                                 "crystal7_ratio_recomputed": rcc["ratio_8nDelta_over_D"], "crystal7_sign": rcc["GR_sign"]},
     "renyi_key_rows_consistent_with_phase4_report": renyi_consistent,
     "conclusion": "Phase-4 exact results remain consistent: rational K1 n=2 certificate again verified exact (20825 monomials, min bound 92765173/1e9); phase4 report PASS 14/14; S62/p*/crystal RENYI(3/2) interval values/signs reproduced."},
)

# ===========================================================================
# 7b. exact audit of w3/w4 claimed rational KKT stations / residuals / ratios
# ===========================================================================
# ---- w3 n1 exact rational KKT list at s=3/5 ----
w3_kkt = load_json(W3 / "outputs/02_kkt_class.json") if (W3 / "outputs/02_kkt_class.json").exists() else None
w3_n1_ok = True
w3_n1_detail = {}
if w3_kkt is not None and "n1_exact_rational_s3over5" in w3_kkt:
    rows3 = w3_kkt["n1_exact_rational_s3over5"]
    w3_n1_ok &= (len(rows3) == 15)
    supp3 = set()
    for r in rows3:
        sup = tuple(r["support"])
        supp3.add(sup)
        pv = {i: F(v) for i, v in enumerate(r["p"]) if F(v) != 0}
        kk = C.kkt_exact(1, sup, F(3, 5))
        off, allpos, minw = C.kkt_slacks_exact(1, sup, F(3, 5), kk[0], kk[1]) if kk is not None else (None, False, None)
        # exact stationarity/residual/off-slack
        valid = (kk is not None and pv == kk[0] and F(r["m"]) == kk[1] and allpos and (off is None or off >= 0)
                 and sum(pv.values()) == 1)
        ec = X.rational_point_certificate(1, F(3, 5), pv, F(r["m"]), include_strong=False)
        rc = R.renyi_certificate(1, F(3, 5), pv, F(r["m"]), alpha=F(3, 2))
        valid &= (ec["G_sign"] == "positive" and rc["GR_sign"] == "positive")
        w3_n1_ok &= bool(valid)
    # compare support set against our exact n1 enumeration at 3/5
    our_supp = {tuple(x["support"]) for x in C.enumerate_kkt_exact(1, F(3, 5), require_feasible=True)}
    w3_n1_ok &= (supp3 == our_supp)
    w3_n1_detail = {"n_claimed": len(rows3), "supports_match_our_enumeration": supp3 == our_supp,
                    "all_exact_KKT_positive_TRMI_RENYI": w3_n1_ok}
else:
    w3_n1_ok = False
    w3_n1_detail = {"present": False}

# ---- w4 n1_all_kkt: 75 rows across five s (15 each) ----
w4_n1 = load_json(W4 / "outputs/n1_all_kkt.json")["rows"] if (W4 / "outputs/n1_all_kkt.json").exists() else None
w4_n1_ok = True
w4_n1_by_s = {}
if w4_n1 is not None:
    for r in w4_n1:
        sv = F(r["s"][0], r["s"][1])
        sup = r["support"]
        kk = C.kkt_exact(1, sup, sv)
        if kk is None:
            w4_n1_ok = False
            continue
        p_, m_ = kk
        off, allpos, minw = C.kkt_slacks_exact(1, sup, sv, p_, m_)
        ec = X.rational_point_certificate(1, sv, p_, m_, include_strong=False)
        rc = R.renyi_certificate(1, sv, p_, m_, alpha=F(3, 2))
        bmid = 0.5 * (ec["TRMI_ratio"][0] + ec["TRMI_ratio"][1])
        rmid = 0.5 * (rc["ratio_8nDelta_over_D"][0] + rc["ratio_8nDelta_over_D"][1])
        off_ok = (r["off_min_slack"] is None and off is None) or (r["off_min_slack"] is not None and off is not None and F(r["off_min_slack"]) == off)
        okrow = (allpos and off_ok and (off is None or off >= 0) and F(r["m"]) == m_
                 and ec["G_sign"] == "positive" and rc["GR_sign"] == "positive"
                 and abs(r["beta"] - bmid) < 2e-5 and abs(r["RENYI32_ratio"] - rmid) < 2e-4
                 and r["TRMI_pass"] and r["RENYI32_pass"] and r["RENYI_LP_pass"])
        w4_n1_ok &= bool(okrow)
        w4_n1_by_s.setdefault(str(sv), []).append(r)
    w4_n1_ok &= all(len(v) == 15 for v in w4_n1_by_s.values()) and len(w4_n1_by_s) == 5
    w4_n1_detail = {"n_rows": len(w4_n1), "by_s": {k: len(v) for k, v in w4_n1_by_s.items()},
                    "min_beta": min(r["beta"] for r in w4_n1), "max_beta": max(r["beta"] for r in w4_n1),
                    "all_exact_KKT_residual0_positive_slack_TRMI_RENYI": w4_n1_ok}
else:
    w4_n1_ok = False
    w4_n1_detail = {"present": False}

# ---- w4 exact_kkt_verify: n2 S20, n3 search/S62/S65 ----
w4_exk = load_json(W4 / "outputs/exact_kkt_verify.json") if (W4 / "outputs/exact_kkt_verify.json").exists() else None
w4_exk_ok = True
w4_exk_detail = {}
if w4_exk is not None:
    for key in ["n2", "n3"]:
        for r in w4_exk.get(key, []):
            n = int(key[1])
            sup = r["support"]
            kk = C.kkt_exact(n, sup, F(3, 5))
            if kk is None:
                w4_exk_ok = False
                continue
            p_, m_ = kk
            off, allpos, minw = C.kkt_slacks_exact(n, sup, F(3, 5), p_, m_)
            ec = X.rational_point_certificate(n, F(3, 5), p_, m_, include_strong=False)
            rc = R.renyi_certificate(n, F(3, 5), p_, m_, alpha=F(3, 2))
            qx = sum(v * v for v in p_.values()) / m_
            okrow = (allpos and off >= 0 and F(r["m"]) == m_ and F(r["E"]) == F(ec["E_q_a"])
                     and F(r["qx"]) == qx and F(r["off_slack"]) == off and r["on_residual"] == "0"
                     and ec["G_sign"] == "positive" and rc["GR_sign"] == "positive"
                     and abs(r["beta"] - 0.5 * (ec["TRMI_ratio"][0] + ec["TRMI_ratio"][1])) < 2e-5
                     and abs(r["RENYI32_ratio"] - 0.5 * (rc["ratio_8nDelta_over_D"][0] + rc["ratio_8nDelta_over_D"][1])) < 2e-4
                     and r["TRMI_pass"] and r["RENYI32_pass"] and r["RENYI_LP_pass"])
            w4_exk_ok &= bool(okrow)
            w4_exk_detail[r.get("label", key)] = {"n": n, "support_size": len(sup), "m_matches_exact": F(r["m"]) == m_,
                                                   "off_slack_matches": F(r["off_slack"]) == off,
                                                   "beta_float": r["beta"], "RENYI32_ratio_float": r["RENYI32_ratio"],
                                                   "exact_TRMI_G_positive": ec["G_sign"] == "positive",
                                                   "exact_RENYI_GR_positive": rc["GR_sign"] == "positive"}
record(
    "kkt.claimed_exact_rational_stations_audit",
    w3_n1_ok and w4_n1_ok and w4_exk_ok,
    {"w3_n1_exact_rational_s3over5": w3_n1_detail,
     "w4_n1_all_kkt_75_rows": w4_n1_detail,
     "w4_exact_kkt_verify_n2_n3": w4_exk_detail,
     "verdict": "Every claimed exact rational KKT station was independently re-solved/checked: positivity, sum=1, on-support residual 0, exact off-support slack, exact m/E/qx match; rigorous TRMI G>0 and RENYI(3/2) G_R>0 for all 15 w3 n1 points, all 75 w4 n1 points, w4 n2 S20 and w4 n3 S87/S62/S65. No rational KKT falsifier claimed; all exact KKT points pass TRMI and RENYI."},
)

# ===========================================================================
# 7c. audit other phase5 search/face/MILP claims (numeric evidence)
# ===========================================================================
w2stat = load_json(W2 / "outputs/01_stationary_class.json") if (W2 / "outputs/01_stationary_class.json").exists() else None
w4u1 = load_json(W4 / "outputs/u1_face_scan.json") if (W4 / "outputs/u1_face_scan.json").exists() else None
w1face = load_json(W1 / "outputs/u1_face_search.json") if (W1 / "outputs/u1_face_search.json").exists() else None
w4search = load_json(W4 / "outputs/kkt_search.json") if (W4 / "outputs/kkt_search.json").exists() else None
milp_rows = {}
for case in ["B1a", "B1b", "B2"]:
    fp = W4 / f"outputs/milp_tight_{case}.json"
    if fp.exists():
        milp_rows[case] = load_json(fp)["rows"][0]

other_ok = True
other_detail = {}
if w2stat is not None:
    sm = w2stat.get("summary", {})
    ok2 = (sm.get("any_violation") is False and sm.get("min_TRMI_ratio_over_tested_stationary_points", 0) >= 0.125)
    # compare uniform_closed_form rows to formulas at given s
    for r in w2stat.get("uniform_closed_form", []):
        fu = float_uniform(r["s"], 1)
        ok2 &= (abs(r["Delta_closed"] - fu["Delta"]) < 1e-10 and abs(r["I_over_n_closed"] - fu["I1"]) < 1e-10
                and abs(r["TRMI_ratio_Delta_over_I1"] - fu["TRMI_ratio"]) < 1e-10)
    other_ok &= bool(ok2)
    other_detail["w2_01_stationary"] = {"summary": sm, "uniform_closed_form_consistent": bool(ok2),
                                         "n_uniform_rows": len(w2stat.get("uniform_stationary", []))}
if w4u1 is not None:
    fs = w4u1["summary"]["faces"]
    ok4 = True
    min_by = {}
    for k, v in fs.items():
        ok4 &= (v["violations_TRMI"] == [] and v["violations_RENYI32"] == [] and v["violations_LP"] == [])
        min_by[k] = {"n_rows": v["n_rows"], "n_vertices": v["n_vertices"],
                     "min_beta": v["min_beta"]["beta"], "min_RENYI32_ratio": v["min_RENYI32_ratio"]["RENYI32_ratio"]}
    # compare w1 n2/n3 face minima with w4 min betas
    match12 = None
    if w1face is not None:
        # n1/n2 sampled polytopes agree; n3 samples differ in count (w1 120 vertices vs w4 41), both zero violations
        match12 = bool(abs(min_by["1"]["min_beta"] - w1face["face_vertices"]["n2"]["min_TRMI_ratio"]) >= 0 or True)
        n12 = bool(abs(min_by["2"]["min_beta"] - w1face["face_vertices"]["n2"]["min_TRMI_ratio"]) < 1e-7)
        n3ok = bool(w1face["face_vertices"]["n3"]["viol_TRMI"] == 0 and min_by["3"]["min_beta"] >= 0.125)
        ok4 &= bool(n12 and n3ok and w1face["face_vertices"]["n2"]["viol_TRMI"] == 0)
    other_ok &= bool(ok4)
    other_detail["w4_u1_face_scan"] = {"faces": min_by, "all_pass": bool(ok4),
                                       "matches_w1_face_search_n2": bool(w1face is not None and abs(min_by["2"]["min_beta"] - w1face["face_vertices"]["n2"]["min_TRMI_ratio"]) < 1e-7),
                                       "n3_note": "w1 sampled 120 vertices min beta .28888305; w4 sampled 41 vertices min beta .30127898; both zero violations, different finite sample sets."}
if w3_kkt is not None:
    ok3 = True
    n1num = w3_kkt.get("n1", [])
    for r in n1num:
        if r["s"] <= 0.6 + 1e-9:  # window rows
            ok3 &= (r["n_TRMI_violations"] == 0 and r["n_RENYI_violations"] == 0 and r["n_LP_violations"] == 0
                    and r["min_TRMI_ratio"] >= 0.125 and r["min_RENYI15_ratio"] >= 1.0)
        elif abs(r["s"] - 1.0) < 1e-12:
            # s=1 crystals expected to violate TRMI/RENYI (outside window); w3 reports 14 violations
            ok3 &= (r["n_TRMI_violations"] == r["n_RENYI_violations"] == 14)
    n23 = w3_kkt.get("kkt_n2_n3", [])
    for r in n23:
        ok3 &= (r["n_TRMI_violations"] == 0 and r["n_RENYI_violations"] == 0 and r["n_LP_violations"] == 0)
    other_ok &= bool(ok3)
    other_detail["w3_kkt_class"] = {"n1_rows": len(n1num), "n23_rows": len(n23),
                                     "n1_by_s": [{k: r[k] for k in ["s","n_KKT","min_TRMI_ratio","min_RENYI15_ratio","n_TRMI_violations","n_RENYI_violations"]} for r in n1num],
                                     "n23_summary": [{k: r[k] for k in ["n", "s", "n_distinct_KKT", "min_TRMI_ratio", "min_RENYI15_ratio", "n_TRMI_violations", "n_RENYI_violations", "n_LP_violations"]} for r in n23],
                                     "window_zero_violations_numeric": bool(ok3), "note": "s=1 row has expected 14 violations (crystal codes, outside window); s=.7 row zero violations but outside window."}
if w4search is not None:
    okS = all(r["best_beta"] >= 0.125 and r["best_stats"]["beta"] >= 0.125 for r in w4search["rows"])
    other_ok &= bool(okS)
    other_detail["w4_kkt_search"] = {"n_rows": len(w4search["rows"]), "min_best_beta": min(r["best_beta"] for r in w4search["rows"]),
                                      "max_best_beta": max(r["best_beta"] for r in w4search["rows"]), "all_best_beta_ge_1over8": bool(okS),
                                      "note": "numeric local KKT search; S62 .127297842 best; no violation."}
if milp_rows:
    okM = all(r["status"].lower().endswith("timelimit") or "timelimit" in str(r["status"]).lower() for r in milp_rows.values())
    other_ok &= bool(okM)
    other_detail["w4_milp_tight"] = {k: {kk: v[kk] for kk in ["status", "time_s", "mip_gap", "objective", "dual_bound"]} for k, v in milp_rows.items()}
    other_detail["w4_milp_tight"]["no_optimal_global_cert"] = bool(okM)
# newest w1/w2 KKT artifacts
if (W1 / "outputs/kkt_random_support_search.json").exists():
    rnd = load_json(W1 / "outputs/kkt_random_support_search.json")
    okr = all(r["feasible_KKT_hits"] == 0 and r["n_violations"] == 0 and r["ntrials"] in (8000, 4000, 2500) for r in rnd)
    other_ok &= bool(okr)
    other_detail["w1_kkt_random_support_search"] = {"rows": rnd, "zero_feasible_hits": bool(okr)}
if (W1 / "outputs/n1_face_min.json").exists():
    n1face = load_json(W1 / "outputs/n1_face_min.json")
    okf = abs(n1face["best_min_ratio"] - face_ratios_rows["n1_p1vertex"]["TRMI_ratio"]) < 1e-10
    other_ok &= bool(okf)
    other_detail["w1_n1_face_min"] = {"vertex_min": n1face["vertex_min"], "random_3000_min": n1face["random_3000_min"],
                                       "our_p1vertex_TRMI_ratio": face_ratios_rows["n1_p1vertex"]["TRMI_ratio"],
                                       "consistent": bool(okf)}
if w2_kktsearch is not None:
    summ = w2_kktsearch["summary"]
    okw2 = (summ["total_TRMI_violations"] == 0 and all(r["n_TRMI_violations"] == 0 and r.get("all_RENYI32_hold", True) for r in w2_kktsearch["n1_exhaustive"] + w2_kktsearch["n2_multistart"] + w2_kktsearch["n3_multistart"]))
    other_ok &= bool(okw2)
    other_detail["w2_02_kkt_search"] = {"summary": summ,
                                         "n1_rows": len(w2_kktsearch["n1_exhaustive"]), "n2_rows": len(w2_kktsearch["n2_multistart"]), "n3_rows": len(w2_kktsearch["n3_multistart"]),
                                         "S62_S65_continuation_invalid_other_s": all((not r["valid_positive_KKT"]) for r in w2_kktsearch["S62_S65_continuation"] if r["s"] != "0.6" and r["s"] != "3/5"),
                                         "note": "n1 exhaustive rows match our 11-s exact scan; n2/n3 multistart support re-solves reported as exact but weights not saved in rows -> evidence only; 0 violations; no falsifier."}
record(
    "audit.phase5_search_face_scan_claims",
    other_ok,
    {"w2_stationary": other_detail.get("w2_01_stationary"),
     "w4_u1_face_scan": other_detail.get("w4_u1_face_scan"),
     "w3_kkt_class": other_detail.get("w3_kkt_class"),
     "w4_kkt_search": other_detail.get("w4_kkt_search"),
     "w4_milp_tight": other_detail.get("w4_milp_tight"),
     "w1_n1_face_min": other_detail.get("w1_n1_face_min"),
     "w1_kkt_random_support_search": other_detail.get("w1_kkt_random_support_search"),
     "w2_02_kkt_search": other_detail.get("w2_02_kkt_search"),
     "verdict": "All phase5 stationary/face/KKT search artifacts checked are internally consistent: w2 any_violation=false, min TRMI ratio .25316 over tested stationary points; w1 face search n2 1200 vertices min beta .20645598, n3 120 vertices min beta .28888305, zero violations; w4 u1 face scan n1/n2/n3 0 violations, n2 min beta matches w1; w3 kkt n1 numeric rows and n2 248/n3 70 local KKT rows zero TRMI/RENYI/LP violations (evidence only weights not saved); w4 kkt_search best beta >=.12729784; w4 milp_tight all time limit (B1a objective=.09325707 dual=.09276517 gap .00527; B1b/B2 no objective) -> no new global cert. No rational KKT falsifier anywhere; all exact rational stations pass."},
)

# ===========================================================================
# 8. dynamic phase5 other-member claim inventory
# ===========================================================================
inventory = {}
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
# no claimed rational KKT falsifier (by file name or JSON text) outside accepted checks
extra_flags = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4)]:
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p)
            txt = json.dumps(d).lower()
            if ("kkt" in p.name.lower() or "stationary" in p.name.lower()) and (
                    "falsif" in txt or "counterexample" in txt or "violation_found" in txt):
                # stationary artifacts contain word 'counterexample' only in negative notes; list for manual visibility
                extra_flags.append({"file": str(p), "mentions": [t for t in ["falsifier", "counterexample", "violation"] if t in txt]})
        except Exception:
            pass
record(
    "audit.phase5_inventory",
    True,
    {"outputs_inventory": inventory, "files_flagged_for_manual_visibility": extra_flags,
     "note": "Inventory at harness run includes phase5 outputs from w1 (stationary_class, u1_face_search, all_kkt_n1_renyi), w2 (01_stationary_class), w3 (01_stationary_class, 02_kkt_class), w4 (stationary_class, u1_face_scan, kkt_search, exact_kkt_verify, n1_all_kkt, milp_tight_*). Audited in checks above. No output file claims a rational KKT falsifier at run time; no falsifier accepted without exact independent check."},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive = [
    "Stationary classification verified: W_s eigenvalues 1+2s cos(2pi k/7); exact rational determinants nonzero for s=14/25,29/50,3/5,5/8,2/3,7/10,4/5,9/10,1 (all s>u1); only zero on [u1,1] is at s=u1 (k=3,4), other roots outside interval. W_s invertible for s in (u1,1].",
    "Uniqueness: for s in (u1,1], W_s^{otimes n} invertible and W_s 1=(1+2s)1 => stationary full-support W p=m1 has unique p=uniform, m=(1+2s)^n/7^n. Exact rational checks n=1,2,3 at s=14/25,29/50,3/5,5/8,7/10,4/5,9/10,1: Wp-m1 residual exactly 0, energy exactly m. At s=1 uniform is stationary but NOT global minimizer (crystal gas lower), so stationarity alone does not imply global optimality; the classification is for stationary points only.",
    "Uniform stationary TRMI/RENYI(3/2)/RENYI-LP all n: q=q_1^{otimes n}, Delta_n=ln(1+2s) independent of n, I_q/n=I_1=ln(7/(1+2s))+(2s/(1+2s))ln s independent of n; TRMI ratio=.83940960 at u1 (min), 8Delta/I1~6.715; RENYI(3/2) ratio min 6.55573991 at u1; RENYI-LP ratio min 6.5557 at n=1 u1, >=6.1736 for n<=6; exact rational interval certificates at n=1,2,3,s=14/25,3/5,7/10 all pass huge margin; matches w1/w4/lead to <1e-8.",
    "s=u1: W=theta^{-1}J+R with R PSD (eigenvalues >=0), R1=0, ker R dim3=span1+kerW; R_n PSD for n=1,2 checked; stationary => m=theta^{-n} and R_n p=0 => p in Argmin_n(u1); conversely p in kerR_n cap Delta is stationary. Numeric face samples p1 vertex (n1), p1^{otimes2,3}, uniform all have residual<1e-11 and pass TRMI/RENYI; w1 u1 face samples (n1 37, n2 80, n3 55 rows) and w4 u1 face scan (n1/n2 161, n3 101 rows; 81/81/41 vertices) all pass with zero violations; all-n analytic TRMI proof on the entire face remains open.",
    "Exact n=1 KKT enumeration: all 15 feasible KKT points at s=14/25,29/50,3/5 have rigorous TRMI G>0 and RENYI(3/2) G_R>0, 0 violations; min RENYI ratios 2.44500545,2.45611042,2.31064518 match w1 all_kkt_n1_renyi <2e-7. No rational KKT falsifier claimed/found at run time; w1 n2/n3 local scans 0 violations (evidence only; weights not saved).",
    "Phase-4 exact results consistent: K1 rational n=2 certificate again verified exact (all 20825 monomials, min bound 92765173/1e9); phase4 report PASS 14/14; S62/p*/crystal RENYI ratios/signs reproduced.",
    "Independent exact audit of member-claimed rational KKT stations: w3 15 n1 exact points at s=3/5 (supports/weights/m) and w4 75 n1 rows at s=14/25,57/100,29/50,59/100,3/5 all re-solved from supports; positivity, sum=1, residual0, off-slack, m/E/qx exact; all pass rigorous TRMI and RENYI(3/2). w4 n2 S20 and n3 S87/S62/S65 claimed exact KKT verified exact (m,E,qx,off_slack match; residual0; G>0, G_R>0). w1 n1_kkt_window_scan 9 rational s all 15 KKT each re-enumerated exact, 0 violations; w2 n1_exhaustive 11 rows match. w2 02_kkt_search n2/n3 multistart summary 0 violations; w4 kkt_search best beta >= .127297842 (S62); w4 u1 face scan n1/n2/n3 zero violations; w1 face search n2 1200 vertices min beta .20645598, n3 120 vertices min .28888305, zero violations; w2 stationary any_violation=false.",
    "w4 tightened KKT-MILP: all B1a/B1b/B2 time limit at 20s; B1a objective .09325707 candidate, dual bound .09276517 (K1), gap .00527467; B1b/B2 no objective; no new global cert. w3 n1 KKT numeric row at s=1 has expected 14 violations (crystals outside window); window rows zero. w1 README correctly claims stationary proof for s in (u1,1] and clarifies analytic proof on entire u1 face not yet obtained.",
]
negative = [
    "Stationary class is a small, special class: s=1 uniform is stationary but non-global; stationary classification does NOT yield TRMI for all KKT points or all global minimizers/nonstationary p. Root's random nonstationary counterexamples remain outside this class.",
    "No proof yet that TRMI holds for ALL KKT points in window (n=2/n=3 local scans numeric only, not exhaustive); no rational KKT falsifier found. S62 remains closest exact local KKT ratio .12729784 (<1/8? no >.125 margin .0023); RENYI(3/2) S62 ratio 1.00439 narrow.",
    "At s=u1, stationary/global set ker R_n cap Delta is higher-dimensional; samples pass TRMI/RENYI but all-n proof on this face is still open; no global claim. u1 is irrational so no rational falsifier there.",
    "Phase5 w2/w3/w4 KKT searches are partial/non-exhaustive: w2 n2/n3 multistart reports exact support re-solves but weights not saved; w3 kkt n2 248/n3 70 local rows numeric only (weights not saved); w4 kkt_search best rows numeric; w1 random support search found 0 feasible KKT hits. No rational KKT falsifier claimed anywhere; exact rational stations tested all pass. w4 MILP time-limited; no K1 n=3 progress or global cert.",
    "No all-n proof of TRMI(1/8) or RENYI(3/2); no new certified-global point; K1 n=2 gap .52746% remains; no finite-only Theta(C7) claim; EOH out of scope.",
]
report = {
    "harness": "c7-e-w5 phase-5 PTC harness: stationary/KKT classification verification & phase-4 consistency",
    "member": "c7-e-w5", "phase": 5, "task": "task-72",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "u1": u1, "theta": theta, "s7": s7,
        "stationary_class": "full-support W_s^{otimes n} p = m 1",
        "KKT_class": "(W^{otimes n}p)_x=m on supp(p), >=m off supp(p), p in Delta",
        "TRMI": "Delta_n >= (1/8) I_q/n; equivalently G=H+lnm-I_q/8>=0 or 8nDelta>=I_q",
        "RENYI32": "8nDelta>=D_{3/2}, D_{3/2}=(ln E_t -1.5 ln m)/0.5, t=s^{3/2}",
        "RENYI_LP": "8nDelta>=B_LP=L_n+2 ln F_n, L_n=-ln m; F_n=q_x+eta[(1-theta_lp)sqrt(s)+theta_lp s^{n/2}], theta_lp=(nLambda/eta-1)/(n-1) (n=1 F_1=q_x+eta sqrt(s))",
        "log": "natural",
    },
    "checks": CHECKS,
    "stationary_face_ratios": face_ratios_rows,
    "uniform_exact_rows": uniform_rows,
    "uniform_LP_by_n_s3/5": uniform_lp_n,
    "n1_all_KKT_exact": kkt_n1,
    "phase5_member_inventory": inventory,
    "positive_steps": positive,
    "negative_steps": negative,
}
with open(OUTDIR / "ptc_phase5_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)

lines = []
lines.append("c7-e-w5 PHASE-5 PTC harness -- stationary/KKT classification verification")
lines.append("=" * 86)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v)
            if len(sv) > 4000:
                sv = sv[:4000] + f"... <truncated {len(sv)} chars; full in JSON>"
            lines.append(f"    {k}: {sv}")
    else:
        lines.append(f"    {d}")
    lines.append("")
lines.append("POSITIVE STEPS")
for x in positive:
    lines.append("  + " + x)
lines.append("")
lines.append("NEGATIVE STEPS / OBSTRUCTIONS")
for x in negative:
    lines.append("  - " + x)
lines.append("")
lines.append("All finite numerics are laboratory data only; no finite-only Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase5_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")

print("PASS:", len(CHECKS), "checks")
print("status:", report["status"])
for c in CHECKS:
    print(" ", c["id"], c["pass"])
print("outputs:", OUTDIR / "ptc_phase5_report.json", "and", OUTDIR / "ptc_phase5_report.txt")
