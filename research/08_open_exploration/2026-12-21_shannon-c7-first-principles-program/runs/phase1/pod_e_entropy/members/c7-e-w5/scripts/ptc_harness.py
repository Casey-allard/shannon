#!/usr/bin/env python3
"""c7-e-w5 PHASE-1 deterministic PTC harness for TRMI(1/8) and EOH(9/20,1/2).

Run from the member directory with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/ptc_harness.py

Writes:
  outputs/ptc_report.json
  outputs/ptc_report.txt

Scope (phase 1):
  (1) Independently reproduce exact n=1 phase diagram + rigorous n=1 Branch-A
      interval certificates (TRMI and EOH ratios), n=2 exact rational KKT
      points, n=3 saved p* stats, and the S62/S65 local-KKT failure distinction
      (EOH fails at both; TRMI(1/8) holds at both).
  (2) Empirical sharp constants and permissible intervals from recorded
      global-minimizer candidates:
        min Delta/(I_q/n) for TRMI ; min Delta/sqrt(Lambda) for EOH ;
      finer s-grids for n=1 exact and n=2 candidates; ratio crossings and
      window enlargement/lowering tests with exact rational brackets.
  (3) Deterministic positive/negative steps; ready to re-check incoming
      candidate counterexamples/proof fragments.

Honesty labels:
  EXACT     = rational/algebraic arithmetic or exact rational KKT linear solve;
  RIGOROUS  = exact rational interval arithmetic + rational log/sqrt bounds;
  LAB/NUM   = floating logs/eigenvalues or float scans (never a proof);
  OPEN      = global optimality not proved (n=2, n=3 p*).
No finite-level statement is a Theta(C7) bound. Natural logs throughout.
"""
from __future__ import annotations

import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C  # noqa: E402

# locate campaign/repo roots robustly
CAMPAIGN = None
for par in [MEMBER] + list(MEMBER.parents):
    if (par / "PHASE0_SYNTHESIS.md").exists():
        CAMPAIGN = par
        break
assert CAMPAIGN is not None, "campaign root not found"
REPO = None
for par in [CAMPAIGN] + list(CAMPAIGN.parents):
    if (par / "research/07_mechanism_campaigns").exists():
        REPO = par
        break
assert REPO is not None, "repo root not found"
W4 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W1 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1"

CHECKS: list[dict] = []


def record(cid: str, ok: bool, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, F):
        return str(o)
    if isinstance(o, float):
        if math.isnan(o) or math.isinf(o):
            return str(o)
        return o
    return o


# ===========================================================================
# 0. core sanity and constants
# ===========================================================================
u1 = 1.0 / (2 * math.cos(math.pi / 7))
vtheta = 7.0 / (1.0 + 2.0 * u1)
s_A = (math.sqrt(5.0) - 1.0) / 2.0
nbr_counts = {n: len(C.NBR[n][0]) for n in (1, 2, 3)}
record(
    "core.neighbors_and_constants",
    nbr_counts == {1: 3, 2: 9, 3: 27}
    and abs(u1 - 0.5549581320873712) < 1e-15
    and abs(vtheta - 3.3176672073940954) < 1e-14
    and abs(s_A - 0.6180339887498949) < 1e-15,
    {
        "neighbors_per_state": nbr_counts,
        "u1": u1,
        "vartheta": vtheta,
        "s_A=(sqrt5-1)/2": s_A,
        "state_spaces": {"n1": 7, "n2": 49, "n3": 343},
        "definitions": "W_s(x,y)=s^a if every coordinate equal or C7-adjacent else 0; a=#adjacent coords",
    },
)


# ===========================================================================
# 1. exact n=1 phase diagram and KKT classification
# ===========================================================================
def exact_enumeration_summary(s: F):
    kkts = C.enumerate_kkt_exact(1, s, require_feasible=True)
    mmin = min(k["m"] for k in kkts)
    globals_ = [k for k in kkts if k["m"] == mmin]
    return kkts, mmin, globals_


# key rational phase points
key_s = {"14/25": F(14, 25), "29/50": F(29, 50), "3/5": F(3, 5), "5/8": F(5, 8),
         "13/20": F(13, 20), "7/10": F(7, 10), "4/5": F(4, 5), "9/10": F(9, 10), "1": F(1)}
phase_rows = {}
phase_ok = True
for label, s in key_s.items():
    kkts, mmin, globals_ = exact_enumeration_summary(s)
    pA, mA = C.branch_A(s)
    pB, mB = C.branch_B(s)
    if s == 1:
        formula_ok = (mA == F(1, 3) and mB == F(1, 3) and mmin == F(1, 3))
    elif s < F(6, 10) + F(2, 100):  # below s_A (s_A irrational ~0.618034)
        formula_ok = (mmin == mA and mA < mB)
    elif s == F(5, 8):
        formula_ok = (mmin == mB and mB < mA)
    else:
        formula_ok = (mmin == mB and mB < mA) if s > F(6, 10) else (mmin == mA and mA < mB)
    # At rational s just below/above s_A, Branch A/B order follows (1-s)(s^2+s-1)
    expected_branch = "A" if (s * s + s - 1) < 0 else "B"
    # exact feasible support counts; 7 global symmetry copies for s<1; 7 code triples at s=1
    row = {
        "s": label, "m_min": str(mmin), "m_float": float(mmin),
        "n_feasible_KKT_positive_slack": len(kkts),
        "n_global_symmetry_copies": len(globals_),
        "m_A": str(mA), "m_B": str(mB),
        "expected_branch_by_(s^2+s-1)": expected_branch,
        "global_supports": [k["support"] for k in globals_[:2]],
        "formula_matches": bool(formula_ok),
        "H_Delta_Iq_Lambda": None,
    }
    g0 = globals_[0]
    feat = C.features(1, s, g0["p"], g0["m"])
    row["H_Delta_Iq_Lambda"] = {
        "H": feat["H"], "Delta": feat["Delta"], "Iq": feat["Iq"], "Lambda": feat["Lambda"],
        "TRMI_ratio": C.ratio_trmi(feat, 1),
        "EOH_ratio": C.ratio_eoh(feat) if feat["Lambda"] > 0 else None,
    }
    if s == F(3, 5):
        p_exact, m_exact = C.kkt_exact(1, [0, 1, 2, 3, 5], s)
        expected_weights = [F(25, 101), F(10, 101), F(10, 101), F(25, 101), F(31, 101)]
        w_ok = all(p_exact[i] == w for i, w in zip([0, 1, 2, 3, 5], expected_weights))
        row["s_3_5_exact_weights"] = [str(p_exact[i]) for i in [0, 1, 2, 3, 5]]
        row["s_3_5_exact_m"] = str(m_exact)
        phase_ok &= bool(w_ok and m_exact == F(31, 101))
    phase_rows[label] = row
    phase_ok &= bool(formula_ok and mmin == min(mA, mB))

# s=1 exact: uniform codes on 7 max independent triples
kk1, m1, g1 = exact_enumeration_summary(F(1))
code_supports = [k["support"] for k in g1]
delta_at_1 = [C.features(1, F(1), k["p"], k["m"])["Delta"] for k in g1]
record(
    "n1.exact_phase_diagram",
    phase_ok and len(kk1) == 8 and len(code_supports) == 7
    and all(sz == 3 for sz in (len(s) for s in code_supports)),
    {
        "branch_A": "p=(a,b,b,a,0,c,0), a=1/(5-s-s^2), b=(1-s)/(5-s-s^2), c=(1+s-s^2)/(5-s-s^2), m=c; valid on [u1,s_A]",
        "branch_B": "p=(a,a,0,b,0,b,0), a=1/(2(2+s)), b=(1+s)/(2(2+s)), m=b; valid on [s_A,1]",
        "transition": "s_A=(sqrt5-1)/2; m_A-m_B numerator=(1-s)(s^2+s-1) over positive denominator; sign flips at s_A",
        "exact_grid_points": list(key_s),
        "exact_support_enumeration_rows": phase_rows,
        "kkt_count_reconciliation": "exhaustive interior KKT enumeration yields 15 feasible supports for each rational s<1 (the 15th is the uniform full 7-support, e.g. p=(1/7,...,1/7), m=11/35 at s=3/5, no off-support constraints), matching phase0's '15 KKT supports'; at s=1 there are 8 feasible supports (7 uniform max-independent-triple codes + uniform full 7-support, the latter m=3/7>1/3).",
        "s_equals_1": {
            "m_min": str(m1), "n_global_codes": len(g1),
            "code_supports": code_supports,
            "Delta_values": delta_at_1,
            "note": "uniform maximum-independent-triple codes are global minimizers at s=1: Delta=0, Lambda=0, Iq=ln 3",
        },
        "caveat": "exact enumeration at the listed rational s; continuum branch classification is algebraic for A-vs-B and verified at rational grid in n1.fine_grid; no symbolic Sturm over all supports here",
    },
)

# n=1 exact fine rational grid on [u1,3/5] (0.555 ... 0.600 step 1/1000)
fine_n1 = []
fine_n1_min_trmi = None
fine_n1_min_eoh = None
for k in range(555, 601):
    s = F(k, 1000)
    kkts, mmin, globals_ = exact_enumeration_summary(s)
    g0 = globals_[0]
    feat = C.features(1, s, g0["p"], g0["m"])
    rt = C.ratio_trmi(feat, 1)
    re_ = C.ratio_eoh(feat)
    fine_n1.append({"s": str(s), "m": str(mmin), "branch_A": mmin == C.branch_A(s)[1],
                    "TRMI_ratio": rt, "EOH_ratio": re_})
    fine_n1_min_trmi = rt if fine_n1_min_trmi is None else min(fine_n1_min_trmi, rt)
    fine_n1_min_eoh = re_ if fine_n1_min_eoh is None else min(fine_n1_min_eoh, re_)
record(
    "n1.fine_grid_exact",
    fine_n1_min_trmi > 0.125 and fine_n1_min_eoh > 0.45,
    {
        "grid": "s=k/1000, k=555..600 (46 exact rational global-minimizer points, exhaustive 127-support KKT enumeration each)",
        "min_TRMI_ratio": fine_n1_min_trmi,
        "min_EOH_ratio": fine_n1_min_eoh,
        "all_branch_A": all(r["branch_A"] for r in fine_n1),
        "rows_sample": fine_n1[:3] + fine_n1[-3:],
    },
)


# ===========================================================================
# 2. rigorous n=1 Branch-A interval certificates
# ===========================================================================
r0 = F(277479, 500000)  # 0.554958 < u1 = 0.554958132...
assert r0 < u1
NCELLS = 150
cert_8 = C.branchA_interval_certificate(r0, F(3, 5), NCELLS, F(1, 8), F(9, 20))
cert_7 = C.branchA_interval_certificate(r0, F(3, 5), NCELLS, F(1, 7), F(9, 20))
record(
    "n1.branchA_interval_certificate",
    cert_8["all_G_lower_positive"] and cert_7["all_G_lower_positive"]
    and cert_8["Rtrmi_lo"] > 0.125 and cert_8["Reoh_lo"] > 0.45,
    {
        "interval": [str(r0), "3/5"], "r0_less_than_u1": float(r0) < u1,
        "ncells": NCELLS,
        "arithmetic": "exact Fraction interval arithmetic with outward rounding (18 digits) + rational atanh log bounds (8 terms) + rational sqrt bounds",
        "TRMI_beta_1_8": {
            "G=Delta-(1/8)Iq_lower_bound": cert_8["G_lo_float"],
            "G_upper_bound": cert_8["G_hi_float"],
            "certified_TRMI_ratio_lower_bound": cert_8["Rtrmi_lo"],
            "certified_TRMI_ratio_upper_bound": cert_8["Rtrmi_hi"],
        },
        "TRMI_beta_1_7": {
            "G_lower_bound": cert_7["G_lo_float"],
            "G_upper_bound": cert_7["G_hi_float"],
        },
        "EOH_c_9_20": {
            "certified_ratio_lower_bound": cert_8["Reoh_lo"],
            "certified_ratio_upper_bound": cert_8["Reoh_hi"],
            "certified_Delta_lower_bound": cert_8["Delta_min_lo"],
            "certified_Iq_lower_bound": cert_8["Iq_min_lo"],
        },
        "scope": "EXACT on Branch A on [r0,3/5]; includes a small region below u1. Global branch classification on the continuum is not symbolic Sturm (same caveat as phase 0): it uses the algebraic A-vs-B comparison plus exhaustive rational KKT at the grid points.",
    },
)


# ===========================================================================
# 3. n=2 exact rational KKT points and features
# ===========================================================================
S21 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45, 48]
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S16 = [1, 3, 10, 12, 13, 14, 15, 23, 24, 26, 28, 33, 37, 39, 46, 48]
S13 = [0, 10, 12, 15, 24, 25, 27, 29, 31, 32, 41, 44, 46]
S10 = [0, 2, 11, 14, 16, 25, 29, 34, 38, 47]

n2_points = [
    ("14/25", F(14, 25), S21, "13190812676266797/144694809804295625"),
    ("57/100", F(57, 100), S20, "15880849165539901/173128706060368004"),
    ("23/40", F(23, 40), S20, "10283018594121/111771763352324"),
    ("29/50", F(29, 50), S20, "60526034141811/655999347571844"),
    ("3/5", F(3, 5), S20, "143104/1534511"),
    ("5/8", F(5, 8), S16, "3431/36376"),
    ("13/20", F(13, 20), S16, "123899/1300872"),
    ("7/10", F(7, 10), S13, "289/3001"),
    ("4/5", F(4, 5), S13, "81/829"),
    ("9/10", F(9, 10), S13, "361/3649"),
    ("1", F(1), S10, "1/10"),
]


def tangent_min_eig(n, S, s_float):
    k = len(S)
    pos = {v: t for t, v in enumerate(S)}
    W = np.zeros((k, k))
    for t, i in enumerate(S):
        for j, a in C.NBR[n][i]:
            if j in pos:
                W[t, pos[j]] += s_float ** a
    # orthonormal basis of sum-zero subspace
    B = np.zeros((k, k - 1))
    for j in range(k - 1):
        B[:, j] = np.eye(k)[:, j] - np.ones(k) / k
    Q, _ = np.linalg.qr(B)
    eigs = np.linalg.eigvalsh(Q.T @ W @ Q)
    return float(eigs.min()), [float(x) for x in eigs]


n2_rows = {}
n2_ok = True
for label, s, S, expected_m in n2_points:
    r = C.kkt_exact(2, S, s)
    assert r is not None
    p, m = r
    slack, allpos, minw = C.kkt_slacks_exact(2, S, s, p, m)
    # recompute objective independently
    m_direct = sum(p[i] * p[j] * (s ** a) for i in S for j, a in C.NBR[2][i] if j in p)
    expected = F(expected_m)
    slack_ok = (slack > 0) if s != F(1) else (slack >= 0)
    exp_ok = (m == expected and m_direct == m and sum(p.values()) == 1 and allpos and slack_ok)
    feat = C.features(2, s, p, m)
    row = {
        "s": label, "support_size": len(S), "support": S,
        "m": str(m), "m_float": float(m), "matches_recorded_m": m == expected,
        "all_weights_positive": allpos, "min_weight": str(minw),
        "off_support_min_slack": str(slack), "off_support_min_slack_float": float(slack),
        "H": feat["H"], "Delta": feat["Delta"], "Lambda": feat["Lambda"],
        "E": feat["E"], "Iq": feat["Iq"], "qx": feat["qx"],
        "Theta": feat["Theta"], "C1": feat["C1"],
        "TRMI_ratio": C.ratio_trmi(feat, 2),
        "EOH_ratio": C.ratio_eoh(feat) if feat["Lambda"] > 0 else None,
        "global_status": "s=1 exact global (alpha(C7^2)=10); other s: exact KKT + strict local, prior K1 bracket only (global equality OPEN)",
    }
    if s != F(1):
        lam, eigs = tangent_min_eig(2, S, float(s))
        row["tangent_min_eig_W_SS"] = lam
        row["strict_local_second_order"] = lam > 0
        n2_ok &= lam > 0
    n2_ok &= bool(exp_ok)
    n2_rows[label] = row
# compare 3/5 features with recorded w4
n2_3_5 = n2_rows["3/5"]
recorded_n2_features = {
    "H": 2.7354657600710626, "Delta": 0.18153517811535402, "Lambda": 0.14990437708551269,
    "E": 0.29980875417102537, "Iq": 2.2192454099804357, "qx": 0.7533031297080182,
    "Theta": 0.17100466531444652, "C1": 0.26062714136627957,
}
diff_n2 = {k: abs(n2_3_5[k] - v) for k, v in recorded_n2_features.items()}
record(
    "n2.exact_rational_KKT_points",
    n2_ok and all(v < 1e-9 for v in diff_n2.values()),
    {
        "points": n2_rows,
        "n2_s3_5_feature_max_abs_diff_vs_phase0": max(diff_n2.values()),
        "n2_s3_5_feature_diffs": diff_n2,
        "strict_local_evidence": "tangent eigenvalues of W_SS on sum-zero subspace positive at all s<1 points; exact KKT residual 0, positive weights, positive off-support slack",
    },
)

# exact rational brackets for crossings (n=2)
bracket_checks = {}
for label, s, S, key, threshold in [
    ("EOH_left_612", F(612, 1000), S20, "EOH", 0.45),
    ("EOH_right_613", F(613, 1000), S20, "EOH", 0.45),
    ("TRMI_left_659", F(659, 1000), S16, "TRMI", 0.125),
    ("TRMI_right_660", F(660, 1000), S16, "TRMI", 0.125),
]:
    p, m = C.kkt_exact(2, S, s)
    slack, allpos, _ = C.kkt_slacks_exact(2, S, s, p, m)
    feat = C.features(2, s, p, m)
    val = C.ratio_eoh(feat) if key == "EOH" else C.ratio_trmi(feat, 2)
    bracket_checks[label] = {
        "s": str(s), "m": str(m), "all_positive": allpos, "min_slack_float": float(slack),
        "ratio": val, "threshold": threshold, "side": ("pass" if val > threshold else "fail"),
    }
record(
    "n2.exact_crossing_brackets",
    bracket_checks["EOH_left_612"]["ratio"] > 0.45 > bracket_checks["EOH_right_613"]["ratio"]
    and bracket_checks["TRMI_left_659"]["ratio"] > 0.125 > bracket_checks["TRMI_right_660"]["ratio"]
    and all(v["all_positive"] and v["min_slack_float"] > 0 for v in bracket_checks.values()),
    {
        "claim": "EOH(9/20) n=2 S20 crossing bracket [612/1000,613/1000]; TRMI(1/8) n=2 S16 crossing bracket [659/1000,660/1000]",
        "data": bracket_checks,
    },
)

# ---------------------------------------------------------------------------
# 3b. CERTIFIED-GLOBAL n=2 crystal phase s=.70,...,.95 (Stage-30 receipts):
#     interval-enlargement counterexample to BOTH TRMI(1/8) and EOH(9/20,1/2)
# ---------------------------------------------------------------------------
S_CRYSTAL = [0, 1, 3, 7, 8, 12, 17, 22, 27, 32, 35, 37, 47]  # 9 K1 + K4 {0,1,7,8}
K4_BLOCK = [0, 1, 7, 8]
S30_PATH = REPO / "research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/s30_1_receipts.json"
with open(S30_PATH, "r", encoding="utf-8") as fh:
    s30 = json.load(fh)
s30_by_s = {F(int(round(r["s"] * 100)), 100): r for r in s30["d2_global_milp_certifications"]}
crystal_rows = {}
crystal_ok = True
for sv in [F(7, 10), F(3, 4), F(4, 5), F(17, 20), F(9, 10), F(19, 20)]:
    r = C.kkt_exact(2, S_CRYSTAL, sv)
    p, m = r
    slack, allpos, minw = C.kkt_slacks_exact(2, S_CRYSTAL, sv, p, m)
    m_direct = sum(p[i] * p[j] * (sv ** a) for i in S_CRYSTAL for j, a in C.NBR[2][i] if j in p)
    m_formula = F(1) / (9 + 4 / (1 + sv) ** 2)
    weights_formula_ok = all(
        p[i] == (m / (1 + sv) ** 2 if i in K4_BLOCK else m) for i in S_CRYSTAL
    )
    feat = C.features(2, sv, p, m)
    trmi_ratio = C.ratio_trmi(feat, 2)
    eoh_ratio = C.ratio_eoh(feat)
    s30_row = s30_by_s.get(sv)
    s30_match = (
        s30_row is not None
        and s30_row.get("phase") == "9K1+K4"
        and abs(1.0 / float(m) - s30_row["exact_inv_m2"]) < 1e-10
        and abs(feat["Lambda"] - s30_row["Lambda2"]) < 1e-10
    )
    lam_tan, _ = tangent_min_eig(2, S_CRYSTAL, float(sv))
    row = {
        "s": str(sv), "s_float": float(sv), "support": S_CRYSTAL,
        "m": str(m), "m_float": float(m), "m_formula_1/(9+4/(1+s)^2)": str(m_formula),
        "m_matches_formula": m == m_formula,
        "m_direct_equals": m_direct == m,
        "all_weights_positive": allpos,
        "min_off_support_slack": str(slack), "min_off_support_slack_float": float(slack),
        "crystal_weights_formula_exact": weights_formula_ok,
        "H": feat["H"], "Delta": feat["Delta"], "Lambda": feat["Lambda"],
        "E": feat["E"], "Iq": feat["Iq"],
        "TRMI_ratio": trmi_ratio, "EOH_ratio": eoh_ratio,
        "TRMI_1/8_holds": trmi_ratio >= 0.125, "EOH_9/20_holds": eoh_ratio >= 0.45,
        "q_ratio_both_fail": trmi_ratio < 0.125 and eoh_ratio < 0.45,
        "tangent_min_eig_W_SS": lam_tan,
        "stage30_receipt_s": s30_row.get("s") if s30_row else None,
        "stage30_status": s30_row.get("status") if s30_row else None,
        "stage30_phase": s30_row.get("phase") if s30_row else None,
        "stage30_exact_inv_m2": s30_row.get("exact_inv_m2") if s30_row else None,
        "stage30_Lambda2": s30_row.get("Lambda2") if s30_row else None,
        "matches_stage30_receipt": bool(s30_match),
        "global_status": "Stage-30 certified GLOBAL (cited Parrilo-K1 + exhaustive KKT-MILP receipts, not re-run here); exact rational KKT independently verified here",
    }
    crystal_rows[str(sv)] = row
    crystal_ok = crystal_ok and bool(
        m == m_formula and m_direct == m and allpos and slack > 0 and weights_formula_ok
        and lam_tan > 0 and trmi_ratio < 0.125 and eoh_ratio < 0.45 and s30_match
    )
record(
    "n2.crystal_global_enlargement_counterexample",
    crystal_ok,
    {
        "statement": "At the n=2 9K1+K4 crystal phase s=0.70,0.75,0.80,0.85,0.90,0.95 (Stage-30 certified GLOBAL via Parrilo K1 + exhaustive KKT-MILP receipts) BOTH TRMI(1/8) and EOH(9/20,1/2) FAIL: TRMI ratios ~0.0607-0.0616 << 0.125; EOH ratios ~0.3019-0.3095 << 0.45. Hence any interval enlargement containing s>=0.70 is refuted for both candidate inequalities at certified-global points.",
        "support": S_CRYSTAL, "K4_block": K4_BLOCK,
        "m_formula": "m_2(s)=1/(9+4/(1+s)^2); weights p_x=m on the 9 isolated vertices and p_x=m/(1+s)^2 on the K4 block",
        "stage30_receipts_path": str(S30_PATH),
        "stage30_certification_caveat": "The global optimality certification is Stage-30's receipt (Parrilo-K1 SDP + exhaustive KKT-MILP); this harness independently verifies the exact rational KKT solution, identities, strict local tangent positivity, and matches exact_inv_m2/Lambda2 to the receipts. No SDP is re-run here.",
        "rows": crystal_rows,
        "max_TRMI_ratio": max(r["TRMI_ratio"] for r in crystal_rows.values()),
        "min_TRMI_ratio": min(r["TRMI_ratio"] for r in crystal_rows.values()),
        "max_EOH_ratio": max(r["EOH_ratio"] for r in crystal_rows.values()),
        "min_EOH_ratio": min(r["EOH_ratio"] for r in crystal_rows.values()),
    },
)


# ===========================================================================
# 4. n=3 saved p* exact verification and stats
# ===========================================================================
with open(W4 / "outputs/n3_pstar_exact.json", "r", encoding="utf-8") as fh:
    pstar_json = json.load(fh)
S_star = pstar_json["support"]
weights_star = [F(x) for x in pstar_json["weights"]]
assert len(S_star) == len(weights_star) == 87
p_star = {i: w for i, w in zip(S_star, weights_star)}
s3 = F(3, 5)
# exact m from the distribution and exact KKT residual
m_star = sum(p_star[i] * p_star[j] * (s3 ** a) for i in S_star for j, a in C.NBR[3][i] if j in p_star)
res_star = []
for i in S_star:
    val = sum(p_star[j] * (s3 ** a) for j, a in C.NBR[3][i] if j in p_star)
    res_star.append(val - m_star)
# exact off-support min slack
Sset = set(S_star)
min_slack_star = None
for j in range(343):
    if j in Sset:
        continue
    val = sum(p_star[i] * (s3 ** a) for i, a in C.NBR[3][j] if i in p_star)
    sl = val - m_star
    if min_slack_star is None or sl < min_slack_star:
        min_slack_star = sl
feat_star = C.features(3, s3, p_star, m_star)
lam_star, _ = tangent_min_eig(3, S_star, 0.6)
recorded_pstar = {
    "m": "2218112/77998197", "H": 4.048399936137399, "Delta": 0.16279020289839177,
    "Lambda": 0.12962036897717205, "E": 0.38886110693151615, "Iq": 3.361389109935598,
    "qx": 0.7056065225907117, "Theta": 0.27638848516935355, "C1": 0.3959177195645597,
}
diff_star = {k: abs(feat_star[k] - v) for k, v in recorded_pstar.items() if k not in ("m",)}
record(
    "n3.pstar_exact_stats",
    m_star == F(2218112, 77998197)
    and all(v == 0 for v in res_star)
    and min_slack_star == F(1833619, 1949954925)
    and sum(p_star.values()) == 1
    and all(w > 0 for w in weights_star)
    and all(v < 1e-8 for v in diff_star.values())
    and lam_star > 0,
    {
        "s": "3/5", "n": 3, "support_size": 87,
        "m": str(m_star), "m_float": float(m_star),
        "sum_weights": str(sum(p_star.values())),
        "on_support_max_residual_exact": str(max(abs(x) for x in res_star)),
        "off_support_min_slack": str(min_slack_star),
        "off_support_min_slack_float": float(min_slack_star),
        "H": feat_star["H"], "Delta": feat_star["Delta"], "Lambda": feat_star["Lambda"],
        "E": feat_star["E"], "Iq": feat_star["Iq"], "qx": feat_star["qx"],
        "Theta": feat_star["Theta"], "C1": feat_star["C1"],
        "TRMI_ratio": C.ratio_trmi(feat_star, 3),
        "EOH_ratio": C.ratio_eoh(feat_star),
        "tangent_min_eig_W_SS": lam_star,
        "strict_local_second_order": lam_star > 0,
        "max_abs_feature_diff_vs_phase0": max(diff_star.values()),
        "global_status": "OPEN: strict local KKT only; no global certificate here",
    },
)


# ===========================================================================
# 5. S62 / S65 exact local-KKT points and failure distinction
# ===========================================================================
txt_w6 = (REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text(encoding="utf-8")
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
s62_65 = {}
for name, S in [("S62", S62), ("S65", S65)]:
    p, m = C.kkt_exact(3, S, s3)
    slack, allpos, minw = C.kkt_slacks_exact(3, S, s3, p, m)
    feat = C.features(3, s3, p, m)
    lam, _ = tangent_min_eig(3, S, 0.6)
    s62_65[name] = {
        "support_size": len(S), "m": str(m), "m_float": float(m),
        "all_positive": allpos, "min_weight_float": float(minw),
        "min_off_support_slack": str(slack), "min_off_support_slack_float": float(slack),
        "H": feat["H"], "Delta": feat["Delta"], "Lambda": feat["Lambda"],
        "E": feat["E"], "Iq": feat["Iq"], "qx": feat["qx"],
        "Theta": feat["Theta"], "C1": feat["C1"],
        "TRMI_ratio": C.ratio_trmi(feat, 3),
        "EOH_ratio": C.ratio_eoh(feat),
        "tangent_min_eig_W_SS": lam,
        "strict_local_second_order": lam > 0,
        "not_global_because_pstar_feasible_with_lower_m": m > m_star,
    }
record(
    "s62_s65.local_KKT_distinction",
    s62_65["S62"]["strict_local_second_order"] and s62_65["S65"]["strict_local_second_order"]
    and s62_65["S62"]["EOH_ratio"] < 0.45 and s62_65["S65"]["EOH_ratio"] < 0.45
    and s62_65["S62"]["TRMI_ratio"] > 0.125 and s62_65["S65"]["TRMI_ratio"] > 0.125
    and s62_65["S62"]["TRMI_ratio"] < 1 / 7 and s62_65["S65"]["TRMI_ratio"] < 1 / 7
    and s62_65["S62"]["C1"] < 0 and s62_65["S65"]["C1"] > 0
    and s62_65["S65"]["Theta"] < 0
    and s62_65["S62"]["m_float"] > float(m_star) and s62_65["S65"]["m_float"] > float(m_star),
    {
        "statement": "At exact strict-local KKT S62/S65 (n=3,s=3/5): EOH(9/20,1/2) FAILS at both, while TRMI(1/8) HOLDS at both (ratios >0.125). TRMI(1/7) fails at both; so TRMI(1/8) is narrowly KKT-surviving whereas EOH is not KKT-implied. Neither is global since p* is feasible with strictly lower m.",
        "data": s62_65,
        "target_ratios": {"beta": 0.125, "beta_alt": 1 / 7, "c": 0.45},
    },
)


# ===========================================================================
# 6. empirical sharp constants and permissible intervals
# ===========================================================================
def n1_ratios(s):
    if s == 1.0:
        p, m = {0: 1 / 3, 2: 1 / 3, 4: 1 / 3}, 1 / 3
    elif s < s_A:
        p, m = C.branch_A(s)
    else:
        p, m = C.branch_B(s)
    f = C.features(1, s, p, m)
    return C.ratio_trmi(f, 1), (C.ratio_eoh(f) if f["Lambda"] > 0 else None), f


def min_on_interval(fn, a, b, npts=4001, refine=True):
    xs = np.linspace(a, b, npts)
    vals = [fn(float(x)) for x in xs]
    idx = int(np.argmin(vals))
    if refine:
        lo = float(xs[max(0, idx - 2)])
        hi = float(xs[min(len(xs) - 1, idx + 2)])
        res = minimize_scalar(fn, bounds=(lo, hi), method="bounded", options={"xatol": 1e-13})
        return float(res.fun), float(res.x)
    return float(vals[idx]), float(xs[idx])


n1_trmi_fn = lambda s: n1_ratios(s)[0]
n1_eoh_fn = lambda s: n1_ratios(s)[1]
n1_stats = {}
for label, a, b, which in [
    ("TRMI_window_[u1,3/5]", u1, 0.6, "trmi"),
    ("EOH_window_[u1,3/5]", u1, 0.6, "eoh"),
    ("TRMI_[14/25,3/5]", 0.56, 0.6, "trmi"),
    ("EOH_[14/25,3/5]", 0.56, 0.6, "eoh"),
    ("TRMI_extended_[u1,1)", u1, 1.0 - 1e-9, "trmi"),
    ("EOH_extended_[u1,1)", u1, 1.0 - 1e-9, "eoh"),
]:
    fn = n1_trmi_fn if which == "trmi" else n1_eoh_fn
    val, pos = min_on_interval(fn, a, b, npts=5001)
    n1_stats[label] = {"min_ratio": val, "at_s": pos, "interval": [a, b]}
# also values at key points
n1_at = {}
for s in [u1, 0.56, 0.58, 0.6, s_A, 0.625, 0.7, 0.8, 0.9, 0.99]:
    rt, re_, f = n1_ratios(s)
    n1_at[f"{s:.9f}"] = {"TRMI_ratio": rt, "EOH_ratio": re_, "Delta": f["Delta"], "Lambda": f["Lambda"], "Iq": f["Iq"]}
record(
    "sharp.n1_exact_extrema",
    abs(n1_stats["TRMI_window_[u1,3/5]"]["min_ratio"] - 0.3093795620665625) < 1e-7
    and abs(n1_stats["EOH_[14/25,3/5]"]["min_ratio"] - 0.6800358584028353) < 1e-7
    and abs(n1_stats["EOH_extended_[u1,1)"]["min_ratio"] - 0.481211825) < 1e-6,
    {"minima": n1_stats, "values_at_s": n1_at,
     "note": "n=1 Branch A/B exact global formula; extrema computed by float optimization over exact branch formulas (LAB/NUM). At s=1 uniform max-code gives Delta=0,Lambda=0,Iq=ln3."},
)

# n=2 product at u1 exact-global candidate (m_2(u1)=vartheta^{-2}, product of n=1 Branch A(u1))
p1_u1, m1_u1 = C.branch_A(u1)
p_prod_u1 = {i * 7 + j: pi * pj for i, pi in p1_u1.items() for j, pj in p1_u1.items()}
feat_prod_u1 = C.features(2, u1, p_prod_u1, m1_u1 * m1_u1)
prod_u1 = {
    "m": m1_u1 * m1_u1, "m_vs_vartheta_inv2": abs(m1_u1 * m1_u1 - 1 / vtheta ** 2),
    "TRMI_ratio": C.ratio_trmi(feat_prod_u1, 2),
    "EOH_ratio": C.ratio_eoh(feat_prod_u1),
    "Delta": feat_prod_u1["Delta"], "Lambda": feat_prod_u1["Lambda"], "Iq": feat_prod_u1["Iq"],
}
record(
    "sharp.n2_product_at_u1",
    abs(prod_u1["m"] - 1 / vtheta ** 2) < 1e-15
    and prod_u1["TRMI_ratio"] > 0.125 and prod_u1["EOH_ratio"] > 0.45,
    {"description": "p1(u1) tensor p1(u1) on C7^2; m_2(u1)=vartheta^{-2} proved, so this is an exact-global n=2 point at u1; ratios equal n=1 ratios (tensor additive)",
     "data": prod_u1},
)

# n=2 candidate minima on stated windows
n2_window_rows = {k: v for k, v in n2_rows.items() if k in ("14/25", "57/100", "23/40", "29/50", "3/5")}
n2_trmi_window_min = min((v["TRMI_ratio"], k) for k, v in n2_window_rows.items())
n2_eoh_window_min = min((v["EOH_ratio"], k) for k, v in n2_window_rows.items())
record(
    "sharp.n2_window_minima",
    abs(n2_trmi_window_min[0] - 0.16360081431188342) < 1e-9
    and abs(n2_eoh_window_min[0] - 0.46887128768345226) < 1e-9
    and n2_trmi_window_min[1] == "3/5" and n2_eoh_window_min[1] == "3/5",
    {"TRMI_min": {"ratio": n2_trmi_window_min[0], "at": n2_trmi_window_min[1]},
     "EOH_min": {"ratio": n2_eoh_window_min[0], "at": n2_eoh_window_min[1]},
     "rows": {k: {"TRMI_ratio": v["TRMI_ratio"], "EOH_ratio": v["EOH_ratio"]} for k, v in n2_window_rows.items()}},
)

sharp_table = {
    "n1_exact_global": {
        "TRMI_min_[u1,3/5]": n1_stats["TRMI_window_[u1,3/5]"],
        "EOH_min_[u1,3/5]": n1_stats["EOH_window_[u1,3/5]"],
        "TRMI_min_[14/25,3/5]": n1_stats["TRMI_[14/25,3/5]"],
        "EOH_min_[14/25,3/5]": n1_stats["EOH_[14/25,3/5]"],
        "TRMI_min_extended_[u1,1)": n1_stats["TRMI_extended_[u1,1)"],
        "EOH_min_extended_[u1,1)": n1_stats["EOH_extended_[u1,1)"],
    },
    "n2_exact_global_at_u1_product": prod_u1,
    "n2_KKT_candidates_window_[14/25,3/5]": {
        "TRMI_min": n2_trmi_window_min[0], "at": n2_trmi_window_min[1],
        "EOH_min": n2_eoh_window_min[0], "at": n2_eoh_window_min[1],
        "status": "strict local KKT + prior K1 bracket; global equality OPEN",
    },
    "n3_pstar_s3_5": {
        "TRMI_ratio": C.ratio_trmi(feat_star, 3),
        "EOH_ratio": C.ratio_eoh(feat_star),
        "status": "exact strict local KKT; global optimality OPEN",
    },
    "empirical_sharp_constants": {
        "beta_emp_TRMI_min_over_recorded_candidates": C.ratio_trmi(feat_star, 3),
        "c_emp_EOH_min_over_recorded_candidates": C.ratio_eoh(feat_star),
        "attained_at": "n=3 p*, s=3/5",
        "beta_stated": 0.125, "c_stated": 0.45,
        "TRMI_margin_ratio_minus_1_8": C.ratio_trmi(feat_star, 3) - 0.125,
        "EOH_margin_ratio_minus_0_45": C.ratio_eoh(feat_star) - 0.45,
        "largest_claimed_improvements_if_pstar_global": {
            "beta_up_to": C.ratio_trmi(feat_star, 3),
            "c_up_to": C.ratio_eoh(feat_star),
            "note": "if p* is proved global, TRMI(beta) fails for any beta>beta_emp and EOH(c,1/2) fails for any c>c_emp at p*; these are NOT proved failures of the statements over actual global minimizers because p* global optimality is open.",
        },
        "certified_global_only_n1": {
            "TRMI_min_[u1,1)": n1_stats["TRMI_extended_[u1,1)"]["min_ratio"],
            "EOH_min_[u1,1)": n1_stats["EOH_extended_[u1,1)"]["min_ratio"],
            "conclusion": "No exact-global n=1 point violates beta=1/8 or c=9/20; n=1 alone allows beta up to ~0.16647 (extended) / .30938 (window) and c up to .48121 / .67867. OUTSIDE the stated windows, the Stage-30 certified-GLOBAL n=2 crystal points s=.70,...,.95 violate BOTH: TRMI ratios ~0.0607-0.0616<1/8, EOH ratios ~0.3019-0.3095<9/20 (see n2.crystal_global_enlargement_counterexample).",
        },
    },
}
record(
    "sharp.constants_table",
    abs(sharp_table["empirical_sharp_constants"]["beta_emp_TRMI_min_over_recorded_candidates"] - 0.14528832953365883) < 1e-9
    and abs(sharp_table["empirical_sharp_constants"]["c_emp_EOH_min_over_recorded_candidates"] - 0.4521594769391602) < 1e-9,
    sharp_table,
)


# ===========================================================================
# 7. finer scans, ratio crossings, window enlargement/lowering
# ===========================================================================
# n=2 float fine scan over [u1,1] using the five known support branches
SUP_MAP = {"S21": S21, "S20": S20, "S16": S16, "S13": S13, "S10": S10}


def n2_eval_support(name, s):
    S = SUP_MAP[name]
    r = C.solve_kkt_float(2, S, s)
    if r is None:
        return None
    p, m = r
    if min(p.values()) <= 1e-12:
        return None
    slack, _ = C.kkt_slacks_float(2, S, s, p, m)
    if slack < -1e-10:
        return None
    feat = C.features(2, s, p, m)
    return {
        "m": m, "slack": slack, "minw": min(p.values()),
        "TRMI_ratio": C.ratio_trmi(feat, 2),
        "EOH_ratio": C.ratio_eoh(feat) if feat["Lambda"] > 0 else None,
        "Delta": feat["Delta"], "Lambda": feat["Lambda"], "Iq": feat["Iq"],
    }


# validity intervals and crossing roots
valid_intervals = {}
for name in SUP_MAP:
    xs = np.linspace(u1, 1.0, 4001)
    valid = [float(x) for x in xs if n2_eval_support(name, float(x)) is not None]
    intervals = []
    if valid:
        start = prev = valid[0]
        for s in valid[1:]:
            if s - prev > 3 * (1 - u1) / 4000:
                intervals.append([start, prev])
                start = s
            prev = s
        intervals.append([start, prev])
    valid_intervals[name] = intervals
print("n2 validity intervals:", valid_intervals)

# best candidate (lowest m among valid KKT branches) fine scan
scan_pts = np.linspace(u1, 0.999, 2000)
best_rows = []
for s in scan_pts:
    hits = []
    for name in SUP_MAP:
        r = n2_eval_support(name, float(s))
        if r is not None:
            hits.append((name, r))
    if hits:
        name, r = min(hits, key=lambda nr: nr[1]["m"])
        best_rows.append({"s": float(s), "branch": name, **r})
window2 = [r for r in best_rows if 14 / 25 - 1e-12 <= r["s"] <= 0.6 + 1e-12]
beyond = [r for r in best_rows if r["s"] > 0.6]
record(
    "scan.n2_fine_grid",
    bool(window2) and all(r["TRMI_ratio"] > 0.125 and (r["EOH_ratio"] is None or r["EOH_ratio"] > 0.45) for r in window2),
    {
        "grid": "2000 float points on [u1,0.999]; each known support solved by float linear algebra, validity checked (weights>0, off-support slack>=0), best = lowest m",
        "support_validity_intervals_float": valid_intervals,
        "window_[14/25,3/5]": {
            "TRMI_min_exact_endpoint_table": n2_trmi_window_min[0],
            "EOH_min_exact_endpoint_table": n2_eoh_window_min[0],
            "TRMI_min_over_scanned_grid": min(r["TRMI_ratio"] for r in window2),
            "EOH_min_over_scanned_grid": min(r["EOH_ratio"] for r in window2),
            "count": len(window2),
            "note": "exact endpoint s=3/5 from n2.exact_rational_KKT_points gives the true minimum; the linspace grid may not include s=3/5 exactly",
        },
        "beyond_3/5_violations": {
            "first_s_best_candidate_TRMI_below_1/8": min((r["s"] for r in beyond if r["TRMI_ratio"] < 0.125), default=None),
            "first_s_best_candidate_EOH_below_9/20": min((r["s"] for r in beyond if r["EOH_ratio"] is not None and r["EOH_ratio"] < 0.45), default=None),
            "min_TRMI_ratio_beyond": min(r["TRMI_ratio"] for r in beyond),
            "min_EOH_ratio_beyond_positive": min(r["EOH_ratio"] for r in beyond if r["EOH_ratio"] is not None),
            "at_s_0_62_best_branch": [r for r in best_rows if abs(r["s"] - 0.62) < 0.001][:2],
            "at_s_0_70_best_branch": [r for r in best_rows if abs(r["s"] - 0.70) < 0.001][:2],
        },
        "note": "float scan LAB/NUM; n=2 global equality is OPEN; support validity intervals are numerical",
    },
)

# exact rational crossing thresholds via brentq on the two branches + exact bracket report already above
def root_on_branch(name, key, target, lo, hi):
    def f(s):
        r = n2_eval_support(name, float(s))
        if r is None:
            raise RuntimeError("invalid support")
        return r[key] - target

    return float(brentq(f, lo, hi, xtol=1e-13))


root_eoh = root_on_branch("S20", "EOH_ratio", 0.45, 0.6, 0.617)
root_trmi = root_on_branch("S16", "TRMI_ratio", 0.125, 0.6181, 0.7)
# m crossing S16/S13
def m_diff(s):
    r16 = n2_eval_support("S16", float(s))
    r13 = n2_eval_support("S13", float(s))
    return r16["m"] - r13["m"]

root_m_switch = float(brentq(m_diff, 0.64, 0.69))
record(
    "scan.crossing_thresholds",
    abs(root_eoh - 0.61205705) < 1e-5
    and abs(root_trmi - 0.65949857) < 1e-5
    and 0.6 < root_eoh < 0.6179 and 0.618 < root_trmi < 0.707,
    {
        "n2_EOH_ratio_equals_9/20": {"s_root_float": root_eoh, "branch": "S20",
                                     "exact_rational_bracket": ["612/1000", "613/1000"],
                                     "bracket_ratios": [bracket_checks["EOH_left_612"]["ratio"], bracket_checks["EOH_right_613"]["ratio"]]},
        "n2_TRMI_ratio_equals_1/8": {"s_root_float": root_trmi, "branch": "S16",
                                     "exact_rational_bracket": ["659/1000", "660/1000"],
                                     "bracket_ratios": [bracket_checks["TRMI_left_659"]["ratio"], bracket_checks["TRMI_right_660"]["ratio"]]},
        "n2_best_branch_m_switch_S16_to_S13": root_m_switch,
        "n1_crossings": "none on [u1,1): TRMI n=1 ratio min .16647 >1/8; EOH positive-Lambda ratio min .48121 >9/20; at s=1 TRMI fails exactly (Delta=0,Iq=ln3) and EOH is 0>=0 with Lambda=0 (non-crystallinity fails)",
        "window_conclusions": {
            "TRMI": "stated upper 3/5 can be enlarged on n<=2 data only to s<~0.659499 (n=2 S16 exact bracket); n=1 alone passes on [u1,1); lower endpoint u1 cannot be lowered for the R30-1 integral; empirically lowering the upper would lose interval for no necessity",
            "EOH": "stated interval [14/25,3/5] can be lowered empirically to u1 on n=1 and on the exact-global n=2 product at u1 (ratio .67867), and raised only to s<~0.612057 on n=2 S20 candidate (exact bracket); n=1 positive-Lambda passes on [u1,1) (min .48121) but at s=1 Lambda=0 degeneracy remains",
            "sharp_constants": "beta>1/8 could empirically be raised up to ~0.145288 (p* candidate, global OPEN); c>9/20 only up to ~0.452159 (p* candidate, global OPEN). No exact-global counterexample to beta>1/8 or c>9/20 was found.",
        },
    },
)


# ===========================================================================
# 8. assemble report
# ===========================================================================
positive_steps = [
    "Exact n=1 phase diagram reproduced from scratch by exhaustive 127-support exact rational KKT enumeration at 9 key rational s: Branch A (support {0,1,2,3,5}) wins for s<s_A=(sqrt5-1)/2, Branch B (support {0,1,3,5}) wins for s>s_A, algebraic numerator (1-s)(s^2+s-1) fixes sign; s=3/5 gives m=31/101 and weights (25,10,10,25,0,31,0)/101.",
    "Exact n=1 fine rational grid k/1000, k=555..600 (46 points): every point global-minimizes on Branch A; min TRMI ratio and min EOH ratio over that grid are strictly above 1/8 and 9/20 (see n1.fine_grid_exact).",
    "Rigorous Fraction interval certificate on Branch A over [277479/500000,3/5] (150 cells): TRMI(1/8) G lower bound >0, TRMI(1/7) G lower bound >0, certified TRMI ratio and EOH ratio lower bounds > stated constants.",
    "All n=2 recorded exact rational KKT values reproduced by independent exact linear solve from supports: m matches all 11 recorded rationals; at s=3/5 features reproduce phase-0 H/Delta/Lambda/E/Iq/qx/Theta/C1 to <1e-9; strict local tangent eigenvalues positive.",
    "n=3 p* support 87: exact m=2218112/77998197, exact on-support residual 0, exact min off-support slack 1833619/1949954925>0; features reproduce phase-0 stats; TRMI ratio 0.1452883295, EOH ratio 0.4521594769.",
    "S62/S65 distinction verified: both strict local KKT with m=.0287362/.0287655 > m*=.02843799 (so unconditionally non-global since p* feasible), S62 C1=-.00204904<0, S65 C1=+.01993388>0 and Theta=-.07680852<0; EOH(9/20) FAILS at both (.3405417/.3583618) while TRMI(1/8) HOLDS at both (.1272978/.1371899); TRMI(1/7) fails at both.",
    "Empirical sharp constants with labels: n=1 exact global gives TRMI min .3093796 (at u1) and EOH min .6800359 on [14/25,3/5] (at .56), extended minima .1664687/.4812118 at s_A; n=2 KKT candidates min .1636008/.4688713 at s=3/5; n=3 p* candidate min .1452883/.4521595. Overall recorded-candidate min = p* (.1452883/.4521595), global status OPEN; if p* global then beta>0.145288 and c>0.452159 fail there.",
    "Exact rational crossing brackets for n=2: EOH(9/20) crosses on S20 between 612/1000 (ratio .450119) and 613/1000 (.447964); TRMI(1/8) crosses on S16 between 659/1000 (.125316) and 660/1000 (.124678); crossing roots ~.61205705 and ~.65949857.",
    "Certified-GLOBAL interval counterexample independently verified: at the Stage-30 certified-global n=2 9K1+K4 crystal phase s=.70,.75,.80,.85,.90,.95, exact rational KKT on support 13 gives m=1/(9+4/(1+s)^2), positive weights (p=m on 9 isolates, p=m/(1+s)^2 on K4), positive slack, positive tangent eigenvalues, matching Stage-30 exact_inv_m2/Lambda2 receipts; TRMI ratios .0607-.0616<<1/8 and EOH ratios .3019-.3095<<.45. Hence both statements fail at certified-global points for any interval enlargement containing s>=.70.",
]
negative_steps = [
    "No all-n proof of TRMI(1/8) or EOH(9/20,1/2) obtained; global optimality of n=2 points and n=3 p* remains OPEN. The empirical sharp constants are candidate minima only, not theorems.",
    "EOH(9/20,1/2) is REFUTED as a KKT/local-stationarity inequality: exact strict local KKT S62/S65 give ratios .3405417/.3583618 <.45 (also any beta<ratio fail; c>0.3405417 fails at S62); a proof must use global minimality. TRMI(1/8) survives both but only narrowly; TRMI(1/7) is refuted at S62/S65 (ratios <.142857), so beta=1/7 is not a local-KKT universal improvement.",
    "n=2 KKT candidates outside the stated windows violate both: on S20 the EOH ratio drops below .45 at s~.612057; on S16 TRMI ratio drops below 1/8 at s~.659499; the best-m branch switches to S13 around s~.667 where ratios are ~.061/.30, far below constants; at s=1 code gives Delta=Lambda=0, TRMI fails (I_q=ln10), EOH degenerate 0>=0 with non-crystallinity failing.",
    "n=1 at s=1: uniform maximum-independent-triple global minimizers have Delta=0, I_q=ln3, so TRMI(beta) fails for every beta>0; EOH holds only as 0>=0 with Lambda=0 (non-crystallinity fails). Thus no window can include s=1.",
    "No global counterexample to TRMI(1/8) or EOH(9/20,1/2) on the stated windows was found: n=1 exact global passes; n=2 KKT candidates pass on [14/25,3/5]; p* passes; but finite absence is not a proof.",
    "OUTSIDE the stated windows BOTH candidate inequalities are REFUTED at CERTIFIED-GLOBAL n=2 points: the Stage-30-certified global 9K1+K4 crystal phase at s=.70,.75,.80,.85,.90,.95 has TRMI ratios .0607-.0616<1/8 and EOH ratios .3019-.3095<9/20 (exact rational KKT independently verified and matched to Stage-30 receipts). Thus the stated windows are essential; no enlargement containing s>=.70 is possible.",
    "The conditional Theta improvements (TRMI<=3.314007, EOH<=3.316580) remain conditional on the unproved all-n lemmas; no Theta(C7) bound is claimed.",
]

report = {
    "harness": "c7-e-w5 phase-1 deterministic PTC harness (TRMI/EOH calibration & threshold scan)",
    "member": "c7-e-w5",
    "phase": 1,
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "m_n(s)": "min_{p in Delta(V_n)} p^T W_s^{otimes n} p",
        "W_s": "I+sA(C7); W_s^{otimes n}(x,y)=s^{a(x,y)} if all coords equal or C7-adjacent else 0",
        "a(x,y)": "# coordinates adjacent (equal gives 0)",
        "q(x,y)": "p_x p_y W_s^{otimes n}(x,y)/m_n(s)",
        "Delta_n": "(H(p)+ln m_n(s))/n",
        "Lambda_n": "E_q[a]/n",
        "I_q": "2H(p)-H(q)=H(p)-H(Y|X)",
        "TRMI(beta)": "Delta_n(s;p) >= beta * I_q(X;Y)/n, all n>=1, s in [u1,3/5], all global minimizers",
        "EOH(c,1/2)": "Delta_n(s;p) >= c * Lambda_n(s;p)^{1/2}, all n>=1, s in [14/25,3/5], all global minimizers with Lambda>0 (c=9/20)",
        "u1": u1, "vartheta": vtheta, "s_A": s_A,
        "log": "natural",
    },
    "checks": CHECKS,
    "sharp_constants": sharp_table,
    "crossing_thresholds": {
        "n2_eoh_root_float": root_eoh,
        "n2_trmi_root_float": root_trmi,
        "n2_m_switch_S16_S13_root_float": root_m_switch,
        "n2_validity_intervals_float": valid_intervals,
        "n1_minima": n1_stats,
    },
    "positive_steps": positive_steps,
    "negative_steps": negative_steps,
    "remaining_gaps": [
        "M-TRMI*: all-n global-minimizer inequality Delta_n >= (1/8) I_q/n on s in [u1,3/5] (or prove a smaller-gap version).",
        "M-EOH*: all-n global-minimizer inequality Lambda_n>0 and Delta_n >= (9/20) sqrt(Lambda_n) on s in [14/25,3/5] (non-crystallinity included).",
        "Global optimality of n=2 rational KKT candidates (S30 bracket only) and of n=3 saved p* (strict local only; DNN/level-2 gaps). No exact-global counterexample at n>=2 found.",
        "Thresholds .61205705 (EOH n=2) and .65949857 (TRMI n=2) are numerical roots on explicit branches with exact rational brackets; no all-n interval theorem.",
    ],
}
with open(OUTDIR / "ptc_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)

lines = []
lines.append("c7-e-w5 phase-1 PTC harness -- TRMI(1/8) and EOH(9/20,1/2)")
lines.append("=" * 78)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            lines.append(f"    {k}: {v}")
    else:
        lines.append(f"    {d}")
    lines.append("")
lines.append("POSITIVE STEPS")
for s in positive_steps:
    lines.append("  + " + s)
lines.append("")
lines.append("NEGATIVE STEPS / OBSTRUCTIONS")
for s in negative_steps:
    lines.append("  - " + s)
lines.append("")
lines.append("REMAINING GAPS")
for s in report["remaining_gaps"]:
    lines.append("  ? " + s)
lines.append("")
lines.append("All finite numerics are laboratory data only; no finite-only Theta(C7) claim.")
with open(OUTDIR / "ptc_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")

print("PASS:", len(CHECKS), "checks")
print("u1=", u1, "vartheta=", vtheta, "s_A=", s_A)
print("n2 crossing roots: EOH", root_eoh, " TRMI", root_trmi, " m-switch", root_m_switch)
print("sharp: n1 window TRMI/EOH", n1_stats["TRMI_window_[u1,3/5]"]["min_ratio"], n1_stats["EOH_[14/25,3/5]"]["min_ratio"])
print("sharp: n2 window TRMI/EOH", n2_trmi_window_min[0], n2_eoh_window_min[0])
print("sharp: n3 p* TRMI/EOH", C.ratio_trmi(feat_star, 3), C.ratio_eoh(feat_star))
print("outputs:", OUTDIR / "ptc_report.json", "and", OUTDIR / "ptc_report.txt")
