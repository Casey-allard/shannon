#!/usr/bin/env python3
r"""c7-e-w5 Phase-66 audit #1:
  - re-verify the n15new baseline K15new (rank5, pivots[0,1,2,4,5],
    hitting bad0/16806, D539 via MITM and direct 3^15 enumeration,
    Rphi/R2/RJ/Rfull/H-L), against PHASE65_SYNTHESIS / PHASE66_BRIEF.
  - construct n18new = n15new (+) line(1,2,3) as the 6x18 block matrix,
    verify rank6, hitting bad0/117648 (exhaustive), D=539*3=1617 via
    MITM and exact cartesian product D15 x Dline, and all PTC values
    (direct full-D trie), plus additivity against the two factors.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []


def check(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + " :: " + str(detail)[:500], flush=True)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


def fix(v, nd=15):
    return float(f"{float(v):.{nd}g}")


# ---------------- inputs ----------------
K15 = [row[:] for row in A.K15NEW]
LINE = [row[:] for row in A.LINE3]
K18 = A.blockdiag([K15, LINE])

# brief / synthesis claims
EXP15 = {
    "rank": 5, "pivots": [0, 1, 2, 4, 5], "bad_nonzero": 0, "nonzero_words": 16806,
    "total_words": 16807, "D": 539,
    "R_phi": 0.7019461729036891, "R2": 0.429171462758733,
    "R_J": 0.31821269425234, "R_full": -0.18767988723644,
    "HminusL": 1.47017317685226, "Ea": 5.026707944855289,
    "target": 2.960040338810423, "C_full": 0.062514268545096,
}
EXP18 = {
    "rank": 6, "pivots": [0, 1, 2, 4, 5, 15], "bad_nonzero": 0, "nonzero_words": 117648,
    "total_words": 117649, "D": 1617,
    "R_phi_brief_sum": 0.8544368358573396, "R_phi_claim": 0.854436835857,
    "R2_brief_sum": 0.510422673847386,
    "R_J_brief_sum": 0.399463905340992,
    "R_full_brief_sum": -0.106428676147787,
    "HminusL_brief_sum": 1.764207812222712,
    "old_n18_best": 0.8559356846309742,
}
TOL = 1e-11

# ---------------- n15new ----------------
print("=== K15new audit ===", flush=True)
r15 = A.audit_matrix(K15, label="n15new", do_direct=True, do_hitting=True)
s15 = r15["stats"]
D15 = r15.pop("_D")
check("n15.rank5_pivots", r15["rank"] == 5 and r15["pivots"] == EXP15["pivots"],
      {"rank": r15["rank"], "pivots": r15["pivots"]})
check("n15.hitting_bad0_16806",
      r15["bad_nonzero"] == 0 and r15["nonzero_words"] == 16806 and r15["total_words"] == 16807,
      {"bad_nonzero": r15["bad_nonzero"], "nonzero": r15["nonzero_words"], "total": r15["total_words"]})
check("n15.D539_mitm_direct_agree",
      r15["D_mitm_size"] == 539 and r15.get("D_direct_size") == 539 and r15["D_methods_agree"],
      {"mitm": r15["D_mitm_size"], "direct": r15.get("D_direct_size"), "agree": r15["D_methods_agree"]})
check("n15.Rphi_matches_.701946172904",
      close(s15["R_phi"], EXP15["R_phi"], TOL),
      {"computed": s15["R_phi"], "brief": EXP15["R_phi"], "delta": s15["R_phi"] - EXP15["R_phi"]})
check("n15.R2_matches", close(s15["R2"], EXP15["R2"], TOL), {"computed": s15["R2"], "brief": EXP15["R2"], "delta": s15["R2"] - EXP15["R2"]})
check("n15.RJ_matches", close(s15["R_J"], EXP15["R_J"], TOL), {"computed": s15["R_J"], "brief": EXP15["R_J"], "delta": s15["R_J"] - EXP15["R_J"]})
check("n15.Rfull_matches", close(s15["R_full"], EXP15["R_full"], TOL), {"computed": s15["R_full"], "brief": EXP15["R_full"], "delta": s15["R_full"] - EXP15["R_full"]})
check("n15.HL_matches", close(s15["HminusL"], EXP15["HminusL"], TOL), {"computed": s15["HminusL"], "brief": EXP15["HminusL"], "delta": s15["HminusL"] - EXP15["HminusL"]})
check("n15.Ea_target_Cfull", close(s15["Ea"], EXP15["Ea"], TOL) and close(s15["target"], EXP15["target"], TOL) and close(s15["C_full"], EXP15["C_full"], TOL),
      {"Ea": s15["Ea"], "target": s15["target"], "C_full": s15["C_full"]})
check("n15.HL_is_lnZ", close(s15["HminusL"], math.log(s15["Z"]), 1e-12),
      {"HminusL": s15["HminusL"], "lnZ": math.log(s15["Z"])})
check("n15.Rphi_positive_above_n9", s15["R_phi"] > 0.429682791149131,
      {"Rphi": s15["R_phi"], "n9_best": 0.429682791149131})

# ---------------- line factor ----------------
print("=== line factor audit ===", flush=True)
rl = A.audit_matrix(LINE, label="line(1,2,3)", do_direct=True, do_hitting=True)
sl = rl["stats"]
Dline = rl.pop("_D")
check("line.rank1_hitting6_D3",
      rl["rank"] == 1 and rl["bad_nonzero"] == 0 and rl["nonzero_words"] == 6 and rl["D_mitm_size"] == 3 and rl["D_methods_agree"],
      {"rank": rl["rank"], "bad": rl["bad_nonzero"], "nonzero": rl["nonzero_words"], "D": rl["D_mitm_size"], "agree": rl["D_methods_agree"]})

# ---------------- n18new ----------------
print("=== K18new = K15new (+) line audit ===", flush=True)
r18 = A.audit_matrix(K18, label="n18new = n15new + line(1,2,3)", do_direct=False, do_hitting=True)
s18 = r18["stats"]
D18 = r18.pop("_D")
check("n18.construction_rows",
      K18[:5] == [row + [0, 0, 0] for row in K15] and K18[5] == [0] * 15 + [1, 2, 3],
      {"row6": K18[5], "row1_tail": K18[0][-3:]})
check("n18.rank6_pivots", r18["rank"] == 6 and r18["pivots"] == EXP18["pivots"],
      {"rank": r18["rank"], "pivots": r18["pivots"], "sum_factor_ranks": r15["rank"] + rl["rank"]})
check("n18.hitting_bad0_117648",
      r18["bad_nonzero"] == 0 and r18["nonzero_words"] == 117648 and r18["total_words"] == 117649,
      {"bad_nonzero": r18["bad_nonzero"], "nonzero": r18["nonzero_words"], "total": r18["total_words"]})
check("n18.D1617_mitm", r18["D_mitm_size"] == 1617 and 539 * 3 == 1617,
      {"mitm": r18["D_mitm_size"], "product_539x3": 539 * 3})

# D = D15 x Dline exact set equality
Dprod = A.cartesian_D(D15, Dline)
check("n18.D_equals_D15_x_Dline", A.D_sets_equal(Dprod, D18) and len(Dprod) == 1617,
      {"D15": len(D15), "Dline": len(Dline), "cartesian": len(Dprod), "D18_mitm": len(D18),
       "digest_cartesian": A.D_digest(Dprod), "digest_mitm": A.D_digest(D18),
       "sets_equal": A.D_sets_equal(Dprod, D18)})

# additivity: stats(n18) == stats(n15) + stats(line)
pred = {
    "R_phi": s15["R_phi"] + sl["R_phi"],
    "R2": s15["R2"] + sl["R2"],
    "R_J": s15["R_J"] + sl["R_J"],
    "R_full": s15["R_full"] + sl["R_full"],
    "HminusL": s15["HminusL"] + sl["HminusL"],
    "Ea": s15["Ea"] + sl["Ea"],
    "target": s15["target"] + sl["target"],
    "C_full": s15["C_full"] * sl["C_full"],
    "Z": s15["Z"] * sl["Z"],
}
for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]:
    check("n18.additive_" + key, close(s18[key], pred[key], 2e-12),
          {"computed": s18[key], "factor_sum": pred[key], "delta": s18[key] - pred[key]})
ECcat = np.array(s15["EC_levels"] + sl["EC_levels"])
EC18 = np.array(s18["EC_levels"])
check("n18.EC_levels_concat", len(EC18) == 18 and float(np.max(np.abs(ECcat - EC18))) < 1e-13,
      {"max_abs_diff": float(np.max(np.abs(ECcat - EC18))), "n_levels": len(EC18)})
# weight histogram convolution
conv = {}
for k1, v1 in s15["wt_hist"].items():
    for k2, v2 in sl["wt_hist"].items():
        conv[int(k1) + int(k2)] = conv.get(int(k1) + int(k2), 0) + v1 * v2
check("n18.wt_hist_convolution", conv == {int(k): int(v) for k, v in s18["wt_hist"].items()},
      {"factor_conv": conv, "computed": s18["wt_hist"]})

# compare to brief values
check("n18.Rphi_matches_additive_prediction_.854436835857",
      close(s18["R_phi"], EXP18["R_phi_brief_sum"], TOL) and close(s18["R_phi"], EXP18["R_phi_claim"], 1e-11),
      {"computed": s18["R_phi"], "brief_sum": EXP18["R_phi_brief_sum"],
       "brief_rounded_claim": EXP18["R_phi_claim"], "delta_to_sum": s18["R_phi"] - EXP18["R_phi_brief_sum"]})
check("n18.R2_matches", close(s18["R2"], EXP18["R2_brief_sum"], TOL),
      {"computed": s18["R2"], "brief_sum": EXP18["R2_brief_sum"], "delta": s18["R2"] - EXP18["R2_brief_sum"]})
check("n18.RJ_matches", close(s18["R_J"], EXP18["R_J_brief_sum"], TOL),
      {"computed": s18["R_J"], "brief_sum": EXP18["R_J_brief_sum"], "delta": s18["R_J"] - EXP18["R_J_brief_sum"]})
check("n18.Rfull_matches", close(s18["R_full"], EXP18["R_full_brief_sum"], TOL),
      {"computed": s18["R_full"], "brief_sum": EXP18["R_full_brief_sum"], "delta": s18["R_full"] - EXP18["R_full_brief_sum"]})
check("n18.HL_matches", close(s18["HminusL"], EXP18["HminusL_brief_sum"], TOL),
      {"computed": s18["HminusL"], "brief_sum": EXP18["HminusL_brief_sum"], "delta": s18["HminusL"] - EXP18["HminusL_brief_sum"]})
check("n18.HL_is_lnZ", close(s18["HminusL"], math.log(s18["Z"]), 1e-12),
      {"HminusL": s18["HminusL"], "lnZ": math.log(s18["Z"])})
check("n18.beats_old_n18_.8559356846309742",
      s18["R_phi"] < EXP18["old_n18_best"] - 1e-6,
      {"new_Rphi": s18["R_phi"], "old_best": EXP18["old_n18_best"],
       "delta": s18["R_phi"] - EXP18["old_n18_best"],
       "improvement": EXP18["old_n18_best"] - s18["R_phi"]})
check("n18.R2_positive", s18["R2"] > 0.4, {"R2": s18["R2"]})
check("n18.new_n18_record_positive_no_Theta", s18["R_phi"] > 0.8,
      {"Rphi": s18["R_phi"], "note": "positive; new finite n18 additive minimum only"})

report = {
    "harness": "c7-e-w5 Phase-66 independent PTC audit #1: n15new baseline + n18new=n15new(+)line",
    "member": "c7-e-w5", "phase": 66,
    "python": sys.version.split()[0], "numpy": np.__version__,
    "definitions": {
        "u1": A.U1, "ln1u": A.LN1U, "theta": A.THETA,
        "D": "K^perp intersect {-1,0,1}^n (includes zero word)",
        "hitting": "every nonzero word of rowspace(K) has a coordinate in {3,4} mod 7",
        "Rphi": "sum_levels E[phi(C_i)] - E[wt]*ln(1/u1)",
        "R2": "sum_levels E[-ln C_i] - target",
        "RJ": "-sum_levels ln(E[C_i]) - target",
        "Rfull": "-ln(sum_d p_d^2) - target",
        "HL": "H(p) - target = ln Z",
        "target": "E[wt]*ln(1/u1)",
    },
    "K15new_rows": K15,
    "K18new_rows": K18,
    "brief_expected": {"n15": EXP15, "n18": EXP18},
    "n15new": A.strip_private(r15),
    "line_factor": A.strip_private(rl),
    "n18new": A.strip_private(r18),
    "n18new_D_cartesian_check": {"D15": len(D15), "Dline": len(Dline), "D18": len(D18),
                                 "digest_D18": A.D_digest(D18), "digest_product": A.D_digest(Dprod),
                                 "sets_equal": A.D_sets_equal(Dprod, D18)},
    "n18new_additive_prediction": pred,
    "checks": CHECKS,
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "wall_seconds": round(time.time() - T0, 2),
}
with open(OUT / "ptc_phase66_n15_n18_audit.json", "w", encoding="utf-8") as f:
    json.dump(report, f, indent=2)
print("STATUS", report["status"], "checks", len(CHECKS), "wall", report["wall_seconds"], flush=True)
print("n15new Rphi", repr(s15["R_phi"]), "R2", repr(s15["R2"]), "RJ", repr(s15["R_J"]), "Rfull", repr(s15["R_full"]), "HL", repr(s15["HminusL"]))
print("n18new Rphi", repr(s18["R_phi"]), "R2", repr(s18["R2"]), "RJ", repr(s18["R_J"]), "Rfull", repr(s18["R_full"]), "HL", repr(s18["HminusL"]),
      "Ea", repr(s18["Ea"]), "target", repr(s18["target"]), "Cfull", repr(s18["C_full"]), "Z", repr(s18["Z"]))
