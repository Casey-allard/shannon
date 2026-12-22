#!/usr/bin/env python3
r"""c7-e-w5 Phase-65 baseline PTC audit.

Independently audits K15_0 = D153 (+) line:
  rank 5, hitting bad0/16806, D=459, Rphi, R2, RJ, Rfull, H-L.
Also audits the two factor codes and checks D = D12 x Dline.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []


def check(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + " :: " + str(detail)[:400], flush=True)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


# ----- baseline matrices exactly as given in PHASE65_BRIEF.md -----
K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
LINE = [[1, 2, 3]]
K15 = [row + [0, 0, 0] for row in K12] + [[0] * 12 + [1, 2, 3]]

# brief / phase63 expected values
EXP = {
    "rank": 5,
    "D": 459,
    "nonzero": 16806,
    "total": 16807,
    "Rphi_lo": 0.7115789432432664,
    "Rphi_hi": 0.7115789432695,
    "R2": 0.4153175780676195,
    "RJ": 0.3330457785412735,
    "Rfull": -0.0631534692015512,
    "HL": 1.4701731768522617,
}

# ---------------- factor K12 ----------------
r12 = A.audit_candidate(K12, do_direct=True, label="n12_D153_factor")
s12 = r12["stats"]
check("factor_K12.rank4", r12["rank"] == 4, r12["rank"])
check("factor_K12.hitting_bad0", r12["bad_nonzero"] == 0 and r12["nonzero_words"] == 2400,
      {"nonzero": r12["nonzero_words"], "bad": r12["bad_nonzero"]})
check("factor_K12.D153", r12["D_mitm_size"] == 153 and r12["D_methods_agree"] and r12["D_direct_size"] == 153,
      {"mitm": r12["D_mitm_size"], "direct": r12.get("D_direct_size"), "agree": r12.get("D_methods_agree")})
check("factor_K12.Rphi", close(s12["R_phi"], 0.559088280290, 1e-8), s12["R_phi"])
check("factor_K12.R2", close(s12["R2"], 0.334066366978, 1e-8), s12["R2"])

# ---------------- factor LINE ----------------
rl = A.audit_candidate(LINE, do_direct=True, label="n3_line_factor")
sl = rl["stats"]
check("factor_line.rank1", rl["rank"] == 1, rl["rank"])
check("factor_line.hitting_bad0", rl["bad_nonzero"] == 0 and rl["nonzero_words"] == 6,
      {"nonzero": rl["nonzero_words"], "bad": rl["bad_nonzero"]})
check("factor_line.D3", rl["D_mitm_size"] == 3 and rl["D_methods_agree"],
      {"mitm": rl["D_mitm_size"], "direct": rl.get("D_direct_size"), "agree": rl.get("D_methods_agree")})
check("factor_line.Rphi", close(sl["R_phi"], 0.152490662954, 1e-8), sl["R_phi"])
check("factor_line.R2", close(sl["R2"], 0.081251211089, 1e-8), sl["R2"])

# ---------------- baseline K15_0 ----------------
r15 = A.audit_candidate(K15, do_direct=True, label="n15_D153_plus_line_baseline")
s15 = r15["stats"]
print("baseline D mitm/direct", r15["D_mitm_size"], r15.get("D_direct_size"),
      "agree", r15.get("D_methods_agree"), flush=True)
check("baseline.rank5", r15["rank"] == 5, {"rank": r15["rank"], "pivots": r15["pivots"]})
check("baseline.hitting_bad0_16806",
      r15["bad_nonzero"] == 0 and r15["nonzero_words"] == EXP["nonzero"] and r15["total_words"] == EXP["total"],
      {"total": r15["total_words"], "nonzero": r15["nonzero_words"],
       "bad_nonzero": r15["bad_nonzero"], "bad_including_zero": r15["bad_including_zero"]})
check("baseline.D459", r15["D_mitm_size"] == EXP["D"] and r15.get("D_methods_agree") and r15["D_direct_size"] == 459,
      {"mitm": r15["D_mitm_size"], "direct": r15.get("D_direct_size"), "agree": r15.get("D_methods_agree")})
check("baseline.Rphi", EXP["Rphi_lo"] - 5e-10 <= s15["R_phi"] <= EXP["Rphi_hi"] + 5e-10,
      {"computed": s15["R_phi"], "brief_range": [EXP["Rphi_lo"], EXP["Rphi_hi"]],
       "delta_to_lo": s15["R_phi"] - EXP["Rphi_lo"], "delta_to_hi": s15["R_phi"] - EXP["Rphi_hi"]})
check("baseline.R2", close(s15["R2"], EXP["R2"], 1e-9), {"computed": s15["R2"], "expected": EXP["R2"]})
check("baseline.RJ", close(s15["R_J"], EXP["RJ"], 1e-9), {"computed": s15["R_J"], "expected": EXP["RJ"]})
check("baseline.Rfull", close(s15["R_full"], EXP["Rfull"], 1e-9), {"computed": s15["R_full"], "expected": EXP["Rfull"]})
check("baseline.HminusL", close(s15["HminusL"], EXP["HL"], 1e-9), {"computed": s15["HminusL"], "expected": EXP["HL"]})
check("baseline.HminusL_equals_lnZ", close(s15["HminusL"], math.log(s15["Z"]), 1e-12),
      {"HminusL": s15["HminusL"], "lnZ": math.log(s15["Z"]), "Z": s15["Z"], "Ea": s15["Ea"], "target": s15["target"]})

# structural decomposition checks: D(K15_0) = D12 x Dline and D sizes multiply
D12 = A.build_D_mitm(np.array(K12))
Dline = A.build_D_mitm(np.array(LINE))
D15 = A.build_D_mitm(np.array(K15))
expected = np.empty((len(D12) * len(Dline), 15), dtype=np.int8)
q = 0
for a in D12:
    for b in Dline:
        expected[q, :12] = a
        expected[q, 12:] = b
        q += 1
same = (len(expected) == len(D15)) and np.array_equal(
    np.sort(expected, axis=0), np.sort(D15, axis=0))
check("baseline.D_equals_D12_x_Dline", same,
      {"D12": len(D12), "Dline": len(Dline), "product": len(D12) * len(Dline), "D15": len(D15)})
check("baseline.product_rank_additive", r12["rank"] + rl["rank"] == r15["rank"],
      {"r12": r12["rank"], "rline": rl["rank"], "r15": r15["rank"]})
check("baseline.R_phi_positive_not_zero", s15["R_phi"] > 0.5, s15["R_phi"])
check("baseline.below_old_n15_record_0.721743971163", s15["R_phi"] < 0.721743971163,
      {"Rphi": s15["R_phi"], "old": 0.721743971163})
check("baseline.additivity_Rphi", close(s15["R_phi"], s12["R_phi"] + sl["R_phi"], 1e-12),
      {"Rphi15": s15["R_phi"], "sum": s12["R_phi"] + sl["R_phi"]})
check("baseline.additivity_R2", close(s15["R2"], s12["R2"] + sl["R2"], 1e-12),
      {"R2_15": s15["R2"], "sum": s12["R2"] + sl["R2"]})

report = {
    "harness": "c7-e-w5 Phase-65 independent PTC audit: baseline K15_0 = D153 (+) line",
    "member": "c7-e-w5",
    "phase": 65,
    "python": sys.version,
    "numpy": np.__version__,
    "definitions": {
        "u1": A.U1,
        "ln1u": A.LN1U,
        "theta": A.THETA,
        "D": "K^perp intersect {-1,0,1}^15 (includes zero word)",
        "hitting": "every nonzero word of rowspace(K) has a coordinate in {3,4} mod 7",
        "Rphi": "sum_levels E[phi(C_i)] - E[wt]*ln(1/u1)",
        "R2": "sum_levels E[-ln C_i] - E[wt]*ln(1/u1)",
        "RJ": "-sum_levels ln(E[C_i]) - E[wt]*ln(1/u1)",
        "Rfull": "-ln(sum_d p_d^2) - E[wt]*ln(1/u1)",
        "HL": "H(p) - E[wt]*ln(1/u1) = ln Z (verified)",
    },
    "brief_expected": EXP,
    "baseline": r15,
    "factors": {"n12_D153": r12, "n3_line": rl},
    "checks": CHECKS,
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "wall_seconds": round(time.time() - T0, 2),
}
with open(OUT / "ptc_phase65_baseline_audit.json", "w", encoding="utf-8") as f:
    json.dump(report, f, indent=2)
print("STATUS", report["status"], "checks", len(CHECKS), "wall", report["wall_seconds"], flush=True)
