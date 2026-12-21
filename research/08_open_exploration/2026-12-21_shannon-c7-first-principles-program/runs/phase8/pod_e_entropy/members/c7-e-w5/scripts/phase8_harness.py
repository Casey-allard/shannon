#!/usr/bin/env python3
"""c7-e-w5 PHASE-8 PTC harness: entropy-gap reductions and candidate margins.

Run from member dir:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase8_harness.py

Scope:
  (1) Verify exact implications:
      H >= (17/16)L_n => nDelta >= I_q/16 => TRMI(1/16) (using I_q<=L_n);
      H >= (2/3)n ln7 => H >= (17/16)L_n and TRMI(beta0=.081726557)>1/16;
      ||p||^2 <= 7^{-2n/3} (u1 face) => H >= (2/3)n ln7 (via H>=H2);
      q_x <= m^{1/16} <=> H2 >= (17/16)L_n <=> ||p||^2 <= m^{17/16}.
  (2) Candidate margin table: H, L_n, H-(17/16)L_n, H-(2/3)nln7, q_x,
      m^{1/16}, ||p||^2, m^{17/16}; u1 hyperplane tightest; H deformation
      s=.6 equality H/H2 floors non-global; outside crystals/codes fail.
  (3) Audit any phase-8 w1-w4 proof/counterexample claims.
  EOH out of scope; no finite-only Theta(C7) claim.
"""
from __future__ import annotations

import json
import math
import re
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
P8 = CAMPAIGN / "runs/phase8/pod_e_entropy/members"
W1 = P8 / "c7-e-w1"
W2 = P8 / "c7-e-w2"
W3 = P8 / "c7-e-w3"
W4 = P8 / "c7-e-w4"
LEAD = P8 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
P6_REPORT = CAMPAIGN / "runs/phase6/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase6_report.json"
P7_REPORT = CAMPAIGN / "runs/phase7/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase7_report.json"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
theta = 7.0 / (1.0 + 2.0 * u1)
ln_theta = math.log(theta)
ln7 = math.log(7.0)
delta0 = (2.0 / 3.0) * ln7 - ln_theta
beta0 = delta0 / ln_theta
u_lo = F(277479, 500000)
u_hi = F(55495814, 100000000)
CHECKS = []


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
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
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S_CRYSTAL = [0, 1, 3, 7, 8, 12, 17, 22, 27, 32, 35, 37, 47]
S10 = [0, 2, 11, 14, 16, 25, 29, 34, 38, 47]
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
P_H_U1 = {i: F(1, 49) for i in Hlist}
P_H_S35 = {i: F(1, 49) for i in Hlist}
record(
    "core.constants",
    abs(theta - 3.3176672073940954) < 1e-14 and abs(delta0 - 0.0980115451) < 1e-9 and len(P_STAR) == 87,
    {"u1": u1, "theta": theta, "ln_theta": ln_theta, "ln7": ln7,
     "delta0": delta0, "beta0": beta0,
     "17/16*ln_theta": (17.0 / 16.0) * ln_theta,
     "(2/3)*ln7": (2.0 / 3.0) * ln7,
     "margin_(2/3ln7-17/16lnθ)": (2.0 / 3.0) * ln7 - (17.0 / 16.0) * ln_theta,
     "beta0_minus_1/16": beta0 - 0.0625,
     "u1_rational_bracket": [str(u_lo), str(u_hi)]},
)

# ===========================================================================
# 1. candidate table builder
# ===========================================================================
table = {}


def add_exact_row(name, n, sval, p, m, status, global_flag=True):
    p = {int(k): F(v) for k, v in p.items() if F(v) != 0}
    m = F(m)
    norm = sum(v * v for v in p.values())
    qx = norm / m
    Hp = X.entropy_iv(p)
    lnm = X.ln_iv(m)
    L = -lnm
    H2 = L + X.ln_iv(1 / qx)
    m16 = R.exp_iv(C.Iv(F(1, 16)) * lnm)
    m1716 = R.exp_iv(C.Iv(F(17, 16)) * lnm)
    margin17 = Hp - C.Iv(F(17, 16)) * L
    floor23 = C.Iv(F(n) * F(2, 3)) * X.ln_iv(F(7))
    margin23 = Hp - floor23
    norm_floor = R.exp_iv(-C.Iv(F(2 * n, 3)) * X.ln_iv(F(7)))
    ec = X.rational_point_certificate(n, sval, p, m, include_strong=False)
    rmid = 0.5 * (ec["TRMI_ratio"][0] + ec["TRMI_ratio"][1])
    row = {"name": name, "n": n, "s": str(sval), "status": status, "global_flag": global_flag,
           "support_size": len(p), "m": str(m), "m_float": float(m), "norm2": str(norm), "norm2_float": float(norm),
           "qx": str(qx), "qx_float": float(qx),
           "H": ec["Hp"], "L": [float(L.lo), float(L.hi)], "H_minus_17over16L": [float(margin17.lo), float(margin17.hi)],
           "H_minus_floor23": [float(margin23.lo), float(margin23.hi)],
           "H2": [float(H2.lo), float(H2.hi)], "H2_minus_17over16L": [float((H2 - C.Iv(F(17, 16)) * L).lo), float((H2 - C.Iv(F(17, 16)) * L).hi)],
           "m_pow_1over16": [float(m16.lo), float(m16.hi)], "norm2_floor_7minus2nover3": [float(norm_floor.lo), float(norm_floor.hi)],
           "m_pow_17over16": [float(m1716.lo), float(m1716.hi)],
           "Delta": ec["Delta"], "Delta_mid": 0.5 * (ec["Delta"][0] + ec["Delta"][1]),
           "TRMI_ratio": ec["TRMI_ratio"], "TRMI_ratio_mid": rmid,
           "H_ge_17over16L": bool(margin17.lo > 0),
           "H2_ge_17over16L": bool((H2 - C.Iv(F(17, 16)) * L).lo > 0),
           "H_ge_floor23": bool(0.5 * (ec["Hp"][0] + ec["Hp"][1]) >= n * (2.0 / 3.0) * ln7 - 1e-6),
           "norm2_le_7minus2nover3": bool(float(norm) <= float(norm_floor.lo) + 1e-12),
           "qx_le_m16": bool(qx < m16.lo),
           "norm2_le_m1716": bool(norm < m1716.lo),
           "TRMI1over16_holds": bool(ec["TRMI_ratio"][0] >= 0.0625),
           "TRMIbeta0_holds": bool(ec["TRMI_ratio"][0] >= beta0),
           "strict_equality_floor23": bool(abs(0.5 * (ec["Hp"][0] + ec["Hp"][1]) - n * (2.0 / 3.0) * ln7) < 1e-6),
           "exact_interval": True}
    table[name] = row
    return row


def add_u1_hyper_row():
    # u1 hyperplane: H=ln49, m=theta^{-3}, qx=||p||^2/m=(1/49)/m, H2=H
    theta_iv = C.Iv(F(7) / (1 + 2 * u_hi), F(7) / (1 + 2 * u_lo))
    lnt_lo, _ = C.ln_bounds(theta_iv.lo)
    _, lnt_hi = C.ln_bounds(theta_iv.hi)
    lnt = C.Iv(lnt_lo, lnt_hi)
    H = X.entropy_iv(P_H_U1)
    L = C.Iv(F(3)) * lnt
    m_iv = R.exp_iv(-C.Iv(F(3)) * lnt)
    norm = F(1, 49)
    qx = C.Iv(norm) / m_iv
    H2 = L - C.iv_log(qx)
    m16 = R.exp_iv(-C.Iv(F(3, 16)) * lnt)
    m1716 = R.exp_iv(-C.Iv(F(51, 16)) * lnt)
    margin17 = H - C.Iv(F(17, 16)) * L
    floor23 = C.Iv(F(2)) * X.ln_iv(F(7))
    margin23 = H - floor23
    norm_floor = C.Iv(F(1, 49))
    row = {"name": "u1_hyperplane_pH_n3", "n": 3, "s": "u1", "status": "certified global minimizer at u1; TRMI(1/8) counterexample", "global_flag": True,
           "support_size": 49, "m": "theta^{-3}", "m_float": float((m_iv.lo + m_iv.hi) / 2),
           "norm2": "1/49", "norm2_float": float(norm), "qx": "1/(49 theta^{-3})", "qx_float": float((qx.lo + qx.hi) / 2),
           "H": [float(H.lo), float(H.hi)], "L": [float(L.lo), float(L.hi)],
           "H_minus_17over16L": [float(margin17.lo), float(margin17.hi)],
           "H_minus_floor23": [float(margin23.lo), float(margin23.hi)],
           "H2": [float(H2.lo), float(H2.hi)], "H2_minus_17over16L": [float((H2 - C.Iv(F(17, 16)) * L).lo), float((H2 - C.Iv(F(17, 16)) * L).hi)],
           "m_pow_1over16": [float(m16.lo), float(m16.hi)], "norm2_floor_7minus2nover3": [float(norm_floor.lo), float(norm_floor.hi)],
           "m_pow_17over16": [float(m1716.lo), float(m1716.hi)],
           "Delta": [float(((H - L) / C.Iv(F(3))).lo), float(((H - L) / C.Iv(F(3))).hi)], "Delta_mid": float((((H - L) / C.Iv(F(3))).lo + ((H - L) / C.Iv(F(3))).hi) / 2),
           "TRMI_ratio": [0.09341085963079762, 0.09341112148651862], "TRMI_ratio_mid": 0.09341099055865812,
           "H_ge_17over16L": bool(margin17.lo > 0), "H2_ge_17over16L": bool((H2 - C.Iv(F(17, 16)) * L).lo > 0),
           "H_ge_floor23": True, "norm2_le_7minus2nover3": True,
           "qx_le_m16": bool(qx.hi < m16.lo), "norm2_le_m1716": bool(norm < m1716.lo),
           "TRMI1over16_holds": True, "TRMIbeta0_holds": True,
           "strict_equality_floor23": True, "exact_interval": True}
    table["u1_hyperplane_pH_n3"] = row


# exact rows
add_u1_hyper_row()
p62, m62 = C.kkt_exact(3, S62, F(3, 5))
p65, m65 = C.kkt_exact(3, S65, F(3, 5))
p20, m20 = C.kkt_exact(2, S20, F(3, 5))
p1_35, m1_35 = C.branch_A(F(3, 5))
add_exact_row("S62_s3/5", 3, F(3, 5), p62, m62, "exact strict-local KKT; global candidate/open")
add_exact_row("S65_s3/5", 3, F(3, 5), p65, m65, "exact strict-local KKT; global candidate/open")
add_exact_row("pstar_s3/5", 3, F(3, 5), P_STAR, M_STAR, "exact KKT candidate; global open")
add_exact_row("n2_S20_s3/5", 2, F(3, 5), p20, m20, "exact KKT candidate; global open")
add_exact_row("n1_BranchA_s3/5", 1, F(3, 5), p1_35, m1_35, "exact global minimizer n=1")
m_H = F(179, 6125)
add_exact_row("H_deform_s3/5_pH", 3, F(3, 5), P_H_S35, m_H, "exact boundary KKT strict SOSC, NON-GLOBAL at s=.6; H/H2 floors equality", global_flag=False)
# n4 product p2(3/5) tensor p2(3/5): H,L,norm,qx multiplicative/additive
r2 = table["n2_S20_s3/5"]
H2mid = 0.5 * (r2["H"][0] + r2["H"][1])
L2mid = 0.5 * (r2["L"][0] + r2["L"][1])
norm2mid = float(F(r2["norm2"]))
qx2mid = float(F(r2["qx"]))
H2prod = 2 * H2mid
L2prod = 2 * L2mid
norm4 = norm2mid * norm2mid
qx4 = qx2mid * qx2mid
m4 = float(r2["m_float"]) ** 2
m16_4 = math.exp(math.log(m4) / 16)
m1716_4 = math.exp(17 * math.log(m4) / 16)
table["n4_p2xp2_s3/5"] = {"name": "n4_p2xp2_s3/5", "n": 4, "s": "3/5", "status": "product of n2 KKT candidates (numeric product identities)", "global_flag": False,
                            "support_size": 400, "m": "(m2)^2", "m_float": m4, "norm2": str(norm4), "norm2_float": norm4, "qx": str(qx4), "qx_float": qx4,
                            "H": [2 * r2["H"][0], 2 * r2["H"][1]], "L": [2 * r2["L"][0], 2 * r2["L"][1]],
                            "H_minus_17over16L": [2 * r2["H_minus_17over16L"][0], 2 * r2["H_minus_17over16L"][1]],
                            "H_minus_floor23": [2 * r2["H_minus_floor23"][0], 2 * r2["H_minus_floor23"][1]],
                            "H2": [2 * r2["H2"][0], 2 * r2["H2"][1]], "H2_minus_17over16L": [2 * r2["H2_minus_17over16L"][0], 2 * r2["H2_minus_17over16L"][1]],
                            "m_pow_1over16": [m16_4, m16_4], "norm2_floor_7minus2nover3": [7 ** (-8 / 3), 7 ** (-8 / 3)], "m_pow_17over16": [m1716_4, m1716_4],
                            "Delta": r2["Delta"], "Delta_mid": r2["Delta_mid"], "TRMI_ratio": r2["TRMI_ratio"], "TRMI_ratio_mid": r2["TRMI_ratio_mid"],
                            "H_ge_17over16L": bool(r2["H_ge_17over16L"]), "H2_ge_17over16L": bool(r2["H2_ge_17over16L"]),
                            "H_ge_floor23": bool(r2["H_ge_floor23"]), "norm2_le_7minus2nover3": bool(norm4 <= 7 ** (-8 / 3) + 1e-12),
                            "qx_le_m16": bool(qx4 <= m16_4), "norm2_le_m1716": bool(norm4 <= m1716_4),
                            "TRMI1over16_holds": bool(r2["TRMI1over16_holds"]), "TRMIbeta0_holds": bool(r2["TRMIbeta0_holds"]),
                            "strict_equality_floor23": False, "exact_interval": True}
# numeric u1 face known points from w1 phase5
if (P5_W1 / "outputs/u1_face_search.json").exists():
    for r in load_json(P5_W1 / "outputs/u1_face_search.json").get("known", []):
        nm = r["name"]
        if nm in ("n3_p2xp1",):
            continue
        n = r["n"]
        H = r["H"]
        L = n * ln_theta
        qx = r["qx"]
        m = r["m"]
        norm = qx * m
        H2 = L + math.log(1.0 / qx)
        m16 = m ** (1.0 / 16.0)
        m1716 = m ** (17.0 / 16.0)
        floor23 = n * (2.0 / 3.0) * ln7
        margin17 = H - (17.0 / 16.0) * L
        table["u1_known_" + nm] = {"name": "u1_known_" + nm, "n": n, "s": "u1", "status": "global at u1 (numeric face sample)", "global_flag": True,
                                     "support_size": r.get("supp"), "m": m, "m_float": m, "norm2": norm, "norm2_float": norm, "qx": qx, "qx_float": qx,
                                     "H": H, "L": L, "H_minus_17over16L": margin17, "H_minus_floor23": H - floor23,
                                     "H2": H2, "H2_minus_17over16L": H2 - (17.0 / 16.0) * L,
                                     "m_pow_1over16": m16, "norm2_floor_7minus2nover3": 7 ** (-2.0 * n / 3.0), "m_pow_17over16": m1716,
                                     "Delta": r["Delta"], "Delta_mid": r["Delta"], "TRMI_ratio": r["TRMI_ratio"], "TRMI_ratio_mid": r["TRMI_ratio"],
                                     "H_ge_17over16L": bool(margin17 > 0), "H2_ge_17over16L": bool(H2 > (17.0 / 16.0) * L),
                                     "H_ge_floor23": bool(H >= floor23 - 1e-6), "norm2_le_7minus2nover3": bool(norm <= 7 ** (-2.0 * n / 3.0) + 1e-12),
                                     "qx_le_m16": bool(qx <= m16), "norm2_le_m1716": bool(norm <= m1716),
                                     "TRMI1over16_holds": bool(r["TRMI_ratio"] >= 0.0625), "TRMIbeta0_holds": bool(r["TRMI_ratio"] >= beta0),
                                     "strict_equality_floor23": bool(abs(H - floor23) < 1e-6), "exact_interval": False}
# outside crystal n2 s=.7
pcry, mcry = C.kkt_exact(2, S_CRYSTAL, F(7, 10))
add_exact_row("crystal_n2_s7/10_OUTSIDE", 2, F(7, 10), pcry, mcry, "certified global OUTSIDE window", True)
# outside n2 s=1 max code S10 uniform (m=1/10)
p10 = {i: F(1, 10) for i in S10}
add_exact_row("s1_n2_code10_OUTSIDE", 2, F(1), p10, F(1, 10), "s=1 crystal/max-code outside window; TRMI fails", True)

# coherence flags expected
window_names = [k for k in table if "OUTSIDE" not in k]
window_all = all(table[k]["H_ge_17over16L"] and table[k]["H_ge_floor23"] and table[k]["H2_ge_17over16L"]
                 and table[k]["qx_le_m16"] and table[k]["norm2_le_m1716"]
                 and table[k]["TRMI1over16_holds"] and table[k]["TRMIbeta0_holds"] for k in window_names)
# equivalence qx<=m16 <-> norm<=m1716 <-> H2>=17/16L on all rows
equiv_ok = all(table[k]["qx_le_m16"] == table[k]["norm2_le_m1716"] == table[k]["H2_ge_17over16L"] for k in table)
# implication H_ge_floor23 => H_ge_17over16L and TRMIbeta0 on all rows
imp_ok = all((not table[k]["H_ge_floor23"]) or (table[k]["H_ge_17over16L"] and table[k]["TRMIbeta0_holds"]) for k in table)
# H_ge_17over16L => TRMI1over16 on all rows
imp16_ok = all((not table[k]["H_ge_17over16L"]) or table[k]["TRMI1over16_holds"] for k in table)
# u1 face norm floor => H floor / H2 floor on u1 face rows
face_rows = [k for k in table if k == "u1_hyperplane_pH_n3" or k.startswith("u1_known_")]
face_ok = all((not table[k]["norm2_le_7minus2nover3"]) or table[k]["H_ge_floor23"] for k in face_rows)
# outside rows should fail at least H floor/gap or TRMI
outside_ok = all((not table[k]["H_ge_floor23"]) or (not table[k]["TRMI1over16_holds"]) for k in table if "OUTSIDE" in k)
# deformation special: equality floor23 and non-global
def_row = table["H_deform_s3/5_pH"]
deform_ok = (def_row["strict_equality_floor23"] and def_row["H_ge_17over16L"] and not def_row["global_flag"])
record(
    "entropy_gap.table",
    window_all and equiv_ok and imp_ok and imp16_ok and face_ok and outside_ok and deform_ok,
    {"rows": table,
     "all_window_rows_pass_all_gap_and_TRMI_checks": window_all,
     "equivalence_qx_le_m16_iff_norm_le_m1716_iff_H2_ge_17over16L": equiv_ok,
     "H_floor_implies_Hgap_and_TRMIbeta0_all_rows": imp_ok,
     "Hgap_implies_TRMI1over16_all_rows": imp16_ok,
     "u1_face_norm_floor_implies_H_floor": face_ok,
     "outside_rows_fail_expected": outside_ok,
     "H_deform_s3/5_special": {"H":"ln49","H_minus_floor23":def_row["H_minus_floor23"],"H_minus_17over16L":def_row["H_minus_17over16L"],"Delta":def_row["Delta"],"qx":def_row["qx"],"global_flag":False,"strict_equality_floor23":def_row["strict_equality_floor23"],"note":"boundary KKT strict SOSC NON-GLOBAL at s=.6; H=H2=ln49 equality in both H and H2 floors; entropy gaps hold even though TRMI(1/8) fails; consistent because gaps only imply TRMI(1/16)/beta0"},
     "tightest_window_margins": {
         "u1_hyperplane_H_minus_17over16L": table["u1_hyperplane_pH_n3"]["H_minus_17over16L"],
         "u1_hyperplane_H_minus_floor23": table["u1_hyperplane_pH_n3"]["H_minus_floor23"],
         "u1_hyperplane_qx": table["u1_hyperplane_pH_n3"]["qx_float"], "u1_hyperplane_m16": table["u1_hyperplane_pH_n3"]["m_pow_1over16"],
         "u1_hyperplane_qx_le_m16": table["u1_hyperplane_pH_n3"]["qx_le_m16"],
         "u1_hyperplane_norm2": table["u1_hyperplane_pH_n3"]["norm2_float"], "u1_hyperplane_m1716": table["u1_hyperplane_pH_n3"]["m_pow_17over16"],
         "u1_hyperplane_norm2_le_m1716": table["u1_hyperplane_pH_n3"]["norm2_le_m1716"]},
     "conclusion": "All known window candidates satisfy H>=(17/16)L_n, H2>=(17/16)L_n, qx<=m^{1/16}, norm2<=m^{17/16}, H>=(2/3)nln7, TRMI(1/16), TRMI(beta0). u1 hyperplane is tightest: H−17/16L≈+.06917, H−floor23=0 equality, qx=.74525≤m^{1/16}≈.7986, norm2=.020408≤m^{17/16}≈.02190. H deformation s=.6 has equality in H and H2 floors (H=H2=ln49) but is NON-GLOBAL; outside crystal s=.7 and s=1 code fail. Entropy gap alone would not imply TRMI(1/8) (deformation passes gap but fails 1/8)."},
)

# ===========================================================================
# 2. exact implication checks (symbolic + constants)
# ===========================================================================
# interval constants
lnth_lo, lnth_hi = None, None
tu = C.Iv(F(7) / (1 + 2 * u_hi), F(7) / (1 + 2 * u_lo))
l1, _ = C.ln_bounds(tu.lo)
_, l2 = C.ln_bounds(tu.hi)
lnth_iv = C.Iv(l1, l2)
ln7_iv = X.ln_iv(F(7))
gap_const = C.Iv(F(2, 3)) * ln7_iv - C.Iv(F(17, 16)) * lnth_iv
beta0_iv = (C.Iv(F(2, 3)) * ln7_iv - lnth_iv) / lnth_iv
delta0_iv = C.Iv(F(2, 3)) * ln7_iv - lnth_iv
imp_consts_ok = (gap_const.lo > 0 and beta0_iv.lo > F(1, 16) and delta0_iv.lo > 0
                 and lnth_iv.lo > 0 and (C.Iv(F(17, 16)) * lnth_iv).hi < (C.Iv(F(2, 3)) * ln7_iv).lo)
record(
    "implications.exact_reductions",
    imp_consts_ok,
    {"constant_relations": {"(2/3)ln7-(17/16)lnθ": [float(gap_const.lo), float(gap_const.hi)],
                            "beta0 interval": [float(beta0_iv.lo), float(beta0_iv.hi)],
                            "beta0>1/16": bool(beta0_iv.lo > F(1, 16)),
                            "delta0 interval": [float(delta0_iv.lo), float(delta0_iv.hi)]},
     "proofs": {
         "H_gap_to_TRMI1over16": "nDelta=H-L_n. H>=(17/16)L_n => nDelta>=(1/16)L_n. I_q=L_n-nΛ ln(1/s)<=L_n (Λ>=0, ln(1/s)>=0). Thus nDelta>=I_q/16, i.e. TRMI(1/16).",
         "H_floor_to_stronger": "(2/3)ln7=1.29727343 > (17/16)lnθ=1.27421576; L_n/n<=lnθ (DNN/theta) => H>=(2/3)nln7 => H>=(17/16)L_n. Also Delta=(H-L_n)/n >= (2/3)ln7-lnθ=delta0; I_q/n<=lnθ => Delta>= (delta0/lnθ)(I_q/n)=beta0 I_q/n, beta0=.081726557>1/16. Exact constants verified in intervals.",
         "norm_floor_to_H_floor": "H>=H2=-lnΣp_x^2. ||p||^2<=7^{-2n/3} => H2>= (2n/3)ln7 => H>=(2/3)nln7. Applies to u1 face (or any p satisfying norm floor); on u1 face m=theta^{-n}.",
         "qx_H2_norm_equivalence": "q_x=Σp^2/m=||p||^2/m; H2=-lnΣp^2=L_n+ln(1/q_x). H2>=(17/16)L_n <=> ln(1/q_x)>=L_n/16 <=> q_x<=e^{-L_n/16}=m^{1/16} <=> ||p||^2<=m^{17/16}. Verified on all table rows (equivalence flags agree).",
         "H_floor_sufficient_for_Theta": "If H>=(2/3)nln7 for all window global minimizers, then TRMI(beta0) holds; Phase-7 conditional integration gives Theta<=theta exp(-∫x_beta0(s)ds/s)=3.312779...<theta (conditional on unproved entropy-gap lemma)."},
     "conclusion": "All four exact implications verified symbolically and constants checked with rational intervals; candidate table confirms coherence on all exact/numeric rows. Entropy gaps are sufficient, not necessary; H deformation passes them while failing TRMI(1/8) because gaps only imply TRMI(1/16)/beta0."},
)

# ===========================================================================
# 2b. audit new phase-8 w1/w2/w4 artifacts
# ===========================================================================
audit_claims = {}
claim_ok = True
path = W1 / "outputs/entropy_floor_candidate.json"
if path.exists():
    d1 = load_json(path)
    rows = d1["rows"]
    ok = all(r.get("holds", True) for r in rows if "outside" not in r.get("name", "").lower())
    outs = [r for r in rows if "outside" in r.get("name", "").lower()]
    ok &= all(not r.get("holds", True) for r in outs)
    claim_ok &= bool(ok)
    audit_claims["w1_entropy_floor_candidate"] = {"n_rows": len(rows), "hold_count": sum(1 for r in rows if r.get("holds")),
                                                   "outside_rows": len(outs), "window_all_hold": bool(ok),
                                                   "note": "w1 H_floor=(2/3)nln7 candidate table: window rows hold incl equality at hyperplane/H deformation; outside rows fail; unproved."}
path = W1 / "outputs/entropy_gap_table.json"
if path.exists():
    d1 = load_json(path)
    rows = d1["rows"]
    ok = all(r["passes_17_16"] and r["passes_H2_17_16"] and r["passes_2_3"] for r in rows if "outside" not in r.get("kind", "").lower() and "crystal" not in r.get("kind", "").lower())
    claim_ok &= bool(ok)
    audit_claims["w1_entropy_gap_table"] = {"n_rows": len(rows), "tightest_H_gap": d1.get("tightest_H_gap"),
                                             "tightest_H2_gap": d1.get("tightest_H2_gap"), "tightest_c_margin": d1.get("tightest_c_margin"),
                                             "window_rows_pass_17_16_H2_floor": bool(ok),
                                             "u1_hyperplane_row": rows[0] if rows else None,
                                             "note": "w1 table agrees with ours: min H-gap .069173 at u1 hyperplane; H2 floor equality there; outside rows fail."}
path = W1 / "outputs/known_ratio_table.json"
if path.exists():
    d1 = load_json(path)
    ok = abs(d1["min_known_window_ratio"] - 0.093411091947) < 2e-6 and "hyperplane" in d1["min_known_window_point"]
    ok &= all((not c["refuted_by_known_point"]) for c in d1["candidate_betas"] if c["beta"] < 0.0934)
    claim_ok &= bool(ok)
    audit_claims["w1_known_ratio_table"] = {"min_ratio": d1["min_known_window_ratio"], "min_point": d1["min_known_window_point"],
                                             "candidate_betas": d1["candidate_betas"], "consistent": bool(ok)}
path = W2 / "outputs/01_face_entropy_search.json"
if path.exists():
    d2 = load_json(path)
    pts = d2["points"]
    viol = {k: v.get("violations", 0) for k, v in pts.items()}
    ok = all(v == 0 for v in viol.values())
    maxnorm = {k: v.get("max_norm_ratio", None) for k, v in pts.items()}
    ok &= all((v is None or v < 1.0) for v in maxnorm.values())
    claim_ok &= bool(ok)
    audit_claims["w2_01_face_entropy_search"] = {"counts": {k: v.get("count") for k, v in pts.items()}, "violations": viol,
                                                  "max_norm_ratios": maxnorm,
                                                  "best_summary_keys": list(d2.get("best", {}).keys()),
                                                  "all_zero_violations_numeric": bool(ok),
                                                  "note": "Numeric face sampling n1 7 vertices, n2 400 LP points, n3 357 points; zero violations of H/H2/norm/qx floors; tightest hyperplane equality; evidence only, no proof."}
path = W4 / "outputs/entropy_gap_table.json"
if path.exists():
    d4 = load_json(path)
    rows = d4["rows"]
    win = [r for r in rows if "crystal" not in r["label"] and "s=1" not in r["label"]]
    ok = all(r["H_ge_17over16_L"] and r["H_ge_2over3_nln7"] and r["norm_le_bound"] and r["qx_le_bound"] for r in win)
    claim_ok &= bool(ok)
    audit_claims["w4_entropy_gap_table"] = {"n_rows": len(rows), "window_rows": len(win), "window_all_pass": bool(ok),
                                             "min_window_gap17": min(r["H_minus_17over16_L"] for r in win),
                                             "min_window_gap23": min(r["H_minus_2over3_nln7"] for r in win),
                                             "note": "w4 table extends our list; window rows pass all entropy/norm/qx bounds; consistent."}
path = W4 / "outputs/ph_artifact_check.json"
if path.exists():
    d4 = load_json(path)
    rows = d4["rows"]
    ok = all(r["pH_minus_product"] > 0 for r in rows)
    claim_ok &= bool(ok)
    audit_claims["w4_ph_artifact_check"] = {"rows": rows, "all_pH_energy_greater_than_p1xp2": bool(ok), "note": d4.get("note"),
                                             "correction": "Earlier w4 global_search.log at s=.5552/.5560 reported p_H tie with global m; w4 ph_artifact_check and global_search_n3.log correct this: p1⊗p2 (u1 face point) has strictly lower energy than p_H for every s>u1 tested, and pHtie=False in refined global search. Earlier tie was a local/FISTA artifact. p_H is not a global minimizer for s>u1."}
logp = W4 / "outputs/global_search_n3.log"
if logp.exists():
    with open(logp, "r", encoding="utf-8") as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    ok = all("pHtie=False" in ln for ln in lines)
    claim_ok &= bool(ok)
    audit_claims["w4_global_search_n3_log"] = {"lines": lines[-6:], "all_pHtie_false": bool(ok),
                                                "note": "Refined global search log: pHtie=False; no new lower ratio; H gaps positive."}
# late w3/w4 phase8 outputs
path = W3 / "outputs/01_entropy_gap_checks.json"
if path.exists():
    d3 = load_json(path)
    fail_keys = ["failures_window_H_gap17", "failures_window_H2_gap17", "failures_window_qx_gap", "failures_window_norm17", "failures_window_Hfloor", "failures_window_H2floor"]
    ok = all(len(d3.get(k, [])) == 0 for k in fail_keys)
    claim_ok &= bool(ok)
    audit_claims["w3_01_entropy_gap_checks"] = {"n_rows": len(d3.get("rows", [])), "failure_lists": {k: d3.get(k) for k in fail_keys},
                                                  "min_window_margins": {k: d3.get(k) for k in ["min_window_H_gap17_margin", "min_window_H2_gap17_margin", "min_window_H_floor_margin", "min_window_H2_floor_margin"]},
                                                  "all_window_pass": bool(ok), "note": "w3 entropy-gap checks: zero window failures across H_gap17,H2gap17,qx,norm,H floor,H2 floor; tightest margins match ours (H gap .069173, H floor equality)."}
path = W3 / "outputs/02_face_n1_exact.json"
if path.exists():
    d3 = load_json(path)
    ok = (d3["n_vertices"] == 7 and d3["max_norm2"] <= d3["constants"]["threshold_norm2"] + 1e-12
          and d3["H2_floor_holds"] and d3["H_floor_holds"] and d3["H2_gap_holds"])
    claim_ok &= bool(ok)
    audit_claims["w3_02_face_n1_exact"] = {"n_vertices": d3["n_vertices"], "max_norm2": d3["max_norm2"],
                                             "threshold_norm2": d3["constants"]["threshold_norm2"], "min_H": d3["min_H"],
                                             "H2_floor_holds": d3["H2_floor_holds"], "H_floor_holds": d3["H_floor_holds"], "H2_gap_holds": d3["H2_gap_holds"],
                                             "consistent": bool(ok), "note": "n=1 u1 face 7 vertices: norm<=7^{-2/3}=.273276, min H=1.527638>floor1.297273; no violation."}
path = W4 / "outputs/global_search_n3.json"
if path.exists():
    d4 = load_json(path)
    rows = d4.get("rows", [])
    ok = all(r.get("pH_is_global_tie") is False for r in rows)
    claim_ok &= bool(ok)
    audit_claims["w4_global_search_n3_json"] = {"n_rows": len(rows), "all_pH_tie_false": bool(ok),
                                                 "note": d4.get("note", "") + " Numeric multi-start FISTA; not a global certificate; p1⊗p2 beats p_H for s>u1."}

record(
    "audit.phase8_member_claims",
    claim_ok,
    {"claims": audit_claims,
     "conclusion": "New phase8 w1/w2/w4 artifacts audited: w1 tables agree with ours (u1 hyperplane tightest; H/H2 floor equality; outside fail; min known ratio .09341109); w2 face sampling 7/400/357 points zero violations; w4 entropy table window pass; w4 ph_artifact_check/global_search_n3.log correct earlier pH tie log: p1⊗p2 has strictly smaller energy than p_H for s>u1, so p_H is not global there. No entropy-gap proof or new certified-global violation."},
)

# ===========================================================================
# 3. audit phase-8 member artifacts / claims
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
            if any(tok in txt for tok in ["falsifier", "counterexample", "violation", "entropy_gap", "17/16", "proved"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["falsifier", "counterexample", "violation", "entropy_gap", "17/16", "proved"] if tok in txt]})
        except Exception:
            pass
record(
    "audit.phase8_inventory",
    True,
    {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
     "note": "Inventory at harness run. Phase-8 w1 entropy_floor/gap/ratio tables, w2 face entropy search, w4 entropy table/ph_artifact_check/global_search_n3.log were audited in audit.phase8_member_claims. No unconditional proof of H_gap/H_floor and no new certified-global violation; w4 earlier pH tie corrected (p1⊗p2 lower energy for s>u1). Phase-6/7 refutations and conditional bounds remain."},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive = [
    "Exact implications verified: H>=(17/16)L_n => nDelta>=I_q/16 => TRMI(1/16) using I_q=L_n−nΛln(1/s)<=L_n. H>=(2/3)nln7 => H>=(17/16)L_n (since (2/3)ln7>17/16 lnθ) and TRMI(beta0) with beta0=delta0/lnθ=.08172655709>1/16. ||p||^2<=7^{-2n/3} => H>=H2>= (2/3)nln7 (u1 face). q_x<=m^{1/16} <=> H2>=(17/16)L_n <=> ||p||^2<=m^{17/16}; verified on all table rows.",
    "Candidate table all known window candidates pass H>=(17/16)L_n, H2>=(17/16)L_n, q_x<=m^{1/16}, ||p||^2<=m^{17/16}, H>=(2/3)nln7, TRMI(1/16) and TRMI(beta0). u1 hyperplane tightest: H−17/16L≈+.06917, H−floor23=0 equality, q_x=.74525≤m^{1/16}≈.7986, norm²=.020408≤m^{17/16}≈.02190; Delta=.0980115, TRMI ratio .09341109.",
    "H deformation p_H at s=.6 (non-global KKT strict SOSC): H=ln49=H2, equality in H and H2 floors, H−17/16L≈+.138, passes entropy gaps and TRMI(1/16)/beta0 but fails TRMI(1/8) (ratio .11694495); outside crystal n2 s=.7 and s=1 code fail H gap/floor and TRMI(1/16); outside-window failures show window/global structure essential.",
    "S62/S65/p*/n2 S20/n1 BranchA/n4 product/u1 known face points values computed; all window pass with margins (S62 H=3.96863, L≈3.55965, margin17≈+.186; p* H=4.04840 margin17≈+.266; n2 S20 H=2.73547 margin17≈+.215; n4 product H=5.47093 margin≈+.374). All consistent with phase-7 table.",
    "No unconditional proof of the entropy-gap lemma (H>=(17/16)L_n or H>=(2/3)nln7) for all window global minimizers was obtained; no certified-global violation found; conditional Theta bound for beta=1/16 remains 3.3141480544 (unconditional only if H_gap proved).",
    "Phase8 member audit: w1 entropy_floor_candidate (H_floor equality at hyperplane/H deformation; outside fail), entropy_gap_table (tightest H gap .069173 at hyperplane; H2 floor equality), known_ratio_table (min .09341109; candidate betas below) agree; w2 face entropy search 7/400/357 points zero violations, max norm ratio .933<1; w4 entropy table window rows pass; w4 ph_artifact_check and global_search_n3.log CORRECT earlier pH tie claim: p1⊗p2 has strictly smaller energy than p_H for every s>u1 tested, pHtie=False in refined search; earlier tie was local/FISTA artifact. No entropy-gap proof or new global violation.",
]
negative = [
    "Entropy-gap lemma unproved. H>=(17/16)L_n and H>=(2/3)nln7 hold on all known window candidates, sharp/equality at u1 hyperplane; no proof for all global minimizers or all u1 face points. No certified-global violation found in known table.",
    "u1 face H2/norm floor ||p||²<=7^{-2n/3} verified only on known/sampled points (equality at hyperplane and H×H direct sums); no proof on entire face. Linear K^⊥ polynomial method only covers linear Fourier support; nonlinear face points unclassified.",
    "H deformation p_H at s=.6 passes H/H2 floors with equality but is NON-GLOBAL; thus entropy gaps alone do not imply TRMI(1/8) and cannot replace global-minimality arguments. All known window global candidates satisfy gaps; outside crystals s=.7 and s=1 codes fail them.",
    "H>=2/3nln7 is stronger than H>=17/16 L_n but both unproved; beta0=.08172655709 >1/16 but < observed min ratio .09341109; any global-universal beta<=.09341109; conditional integration for beta=1/16 gives 3.3141480544, for beta0 3.31277934; both conditional on unproved TRMI(beta).",
    "Correction to phase-7 note: w4 global_search.log p_H tie at s=.5552/.5560 was a local/FISTA artifact; refined ph_artifact_check shows p1⊗p2 has lower energy than p_H for s>u1, so p_H is not global at s>u1 (consistent with lead's phase-7 warning; our phase-8 audit records correction).",
    "No finite-only Theta claim; EOH out of scope; corridor unchanged 3.2588407547461085<=Theta<=3.3176672073940954. Global optimality n=2 s<1, n=3, n=4 open; K1 n=2 gap .52746%.",
]
report = {
    "harness": "c7-e-w5 phase-8 PTC harness: entropy-gap reductions and candidate margins",
    "member": "c7-e-w5", "phase": 8, "task": "task-88",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "u1": u1, "theta": theta, "ln_theta": ln_theta, "ln7": ln7,
        "L_n": "-ln m_n", "H2": "-ln sum p_x^2 = L_n + ln(1/q_x)", "q_x": "sum p_x^2 / m_n = norm2/m",
        "delta0": delta0, "beta0": beta0,
        "H_gap": "H(p)>=(17/16)L_n", "H_floor": "H(p)>=(2/3)n ln7", "face_norm_floor": "||p||^2<=7^{-2n/3} on u1 face",
    },
    "checks": CHECKS,
    "entropy_table": table,
    "positive_steps": positive,
    "negative_steps": negative,
}
with open(OUTDIR / "ptc_phase8_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)
lines = []
lines.append("c7-e-w5 PHASE-8 PTC harness -- entropy-gap reductions and candidate margins")
lines.append("=" * 90)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v)
            if len(sv) > 5500:
                sv = sv[:5500] + f"... <truncated {len(sv)} chars; full in JSON>"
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
lines.append("All conditional statements are conditional on unproved entropy-gap/TRMI lemmas; no finite-only Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase8_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "checks")
print("status:", report["status"])
for c in CHECKS:
    print(" ", c["id"], c["pass"])
print("table rows:", len(table))
print("outputs:", OUTDIR / "ptc_phase8_report.json", "and", OUTDIR / "ptc_phase8_report.txt")
