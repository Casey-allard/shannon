#!/usr/bin/env python3
r"""c7-e-w5 Phase-67 audit #1: independent re-verification of the two
baseline records (n15 rank5 K15 and n18 rank6 K18 = K15 (+) line(1,2,3)).

Checks: rank, pivots, exhaustive hitting over all 7^r-1 nonzero words,
D by exact MITM (+ brute 3^15 for n15, set equality D18 = D15 x Dline),
float64 and 70-digit Decimal Rphi/R2/RJ/Rfull/H-L/Ea/target/Cfull,
agreement with PHASE67_BRIEF claims, additive factor predictions, and
cross-checks against three prior independent implementations:
  * Phase65 c7-e-w1 n15eval.py (K15, float trie over group DP)
  * Phase66 c7-e-w5 ptc_lib.trie_stats (n15 and n18 direct dict trie)
  * scipy.optimize spot checks of phi(C) + Decimal-vs-float phi
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from decimal import Decimal, getcontext, localcontext, ROUND_HALF_EVEN
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

RUNS = HERE.parents[4]  # scripts -> w5 -> members -> pod_e_entropy -> phase67 -> runs
PHASE65_W1 = RUNS / "phase65/pod_e_entropy/members/c7-e-w1/scripts"
PHASE66_W5 = RUNS / "phase66/pod_e_entropy/members/c7-e-w5/scripts"

T0 = time.time()
CHECKS = []


def check(cid, ok, detail=""):
    ok = bool(ok)
    CHECKS.append({"id": cid, "pass": ok, "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + (" :: " + str(detail)[:400] if detail else ""), flush=True)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


def dclose(a, b, tol):
    return abs(Decimal(str(a)) - Decimal(str(b))) <= Decimal(str(tol))


print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)
print("=== K15 baseline audit ===", flush=True)
R15, piv15 = A.rref_mod7(A.K15)
# Brief states K15 rows are the RREF rows with pivots [0,1,2,4,5].
check("n15.rows_are_RREF", R15 == [[int(x) for x in r] for r in A.K15] and piv15 == [0, 1, 2, 4, 5],
      {"rank": len(R15), "pivots": piv15})
h15 = A.hitting_brute(A.K15)
check("n15.hitting_bad0_16806",
      h15["bad_nonzero"] == 0 and h15["nonzero_words"] == 16806 and h15["total_words"] == 16807,
      {"bad_nonzero": h15["bad_nonzero"], "nonzero": h15["nonzero_words"], "total": h15["total_words"]})

t = time.time()
D15m = A.build_D_mitm(A.K15)
print("  n15 MITM D size", len(D15m), "in", round(time.time() - t, 2), "s", flush=True)
t = time.time()
D15d = A.build_D_direct(A.K15)
print("  n15 direct 3^15 D size", len(D15d), "in", round(time.time() - t, 2), "s", flush=True)
check("n15.D539_mitm", len(D15m) == 539, {"D_mitm": len(D15m)})
check("n15.D_direct_3p15_agrees", len(D15d) == 539 and A.D_sets_equal(D15d, D15m),
      {"D_direct": len(D15d), "agree": A.D_sets_equal(D15d, D15m),
       "digest_mitm": A.D_digest(D15m), "digest_direct": A.D_digest(D15d)})

s15f = A.trie_float(D15m)
s15d = A.trie_decimal(D15m, prec=70)
CLAIM15 = A.CLAIMS["n15"]
check("n15.rank5", len(R15) == 5, {"rank": len(R15)})
for key, tol in [("R_phi", 2e-12), ("R2", 2e-12), ("R_J", 2e-12), ("R_full", 2e-12),
                 ("HminusL", 2e-12), ("Ea", 2e-12), ("target", 2e-12)]:
    check("n15.claim_" + key, close(s15f[key], CLAIM15[key], tol),
          {"computed": s15f[key], "brief": CLAIM15[key], "delta": s15f[key] - CLAIM15[key]})
# Decimal exactness vs brief "exact Decimal" digits
for key, ck in [("R_phi", "R_phi_dec_claim")]:
    claim = Decimal(CLAIM15[ck])
    q = Decimal("0.0000000000000000001")  # 1e-19
    with localcontext() as _ctx:
        _ctx.prec = 70
        rounded = s15d[key].quantize(q, rounding=ROUND_HALF_EVEN)
    check("n15.decimal_" + key + "_matches_brief_exact_19dp",
          rounded == claim and abs(s15d[key] - claim) < Decimal("5e-19"),
          {"computed_70dp": A.dec_to_str(s15d[key]),
           "computed_19dp": str(rounded), "brief_exact": str(claim),
           "abs_delta": A.dec_to_str(abs(s15d[key] - claim))})
check("n15.float_vs_decimal_agree", abs(s15f["R_phi"] - float(s15d["R_phi"])) < 5e-13,
      {"float_Rphi": s15f["R_phi"], "decimal_Rphi": A.dec_to_str(s15d["R_phi"]),
       "delta": s15f["R_phi"] - float(s15d["R_phi"])})
with localcontext() as _ctx:
    _ctx.prec = 70
    _hldev15 = abs(s15d["HminusL"] - s15d["lnZ"])
check("n15.HL_is_lnZ_identity",
      close(s15f["HminusL"], math.log(s15f["Z"]), 2e-12) and _hldev15 < Decimal("1e-60"),
      {"float_HL": s15f["HminusL"], "float_lnZ": math.log(s15f["Z"]),
       "dec_HL_minus_lnZ": A.dec_to_str(s15d["HminusL"] - s15d["lnZ"])})
check("n15.Rphi_positive_above_n9", s15f["R_phi"] > 0.429682791149131,
      {"Rphi": s15f["R_phi"], "n9_best": 0.429682791149131})

# cross-check: Phase65 w1 n15eval.py
sys.path.insert(0, str(PHASE65_W1))
try:
    import n15eval as P65  # noqa: E402
    ev65 = P65.Evaluator(n=15, split=(7, 8))
    r65 = ev65.eval_K(A.K15)
    check("n15.crosscheck_phase65_w1_n15eval",
          r65["D_size"] == 539 and all(
              close(r65[k], s15f[k], 5e-12)
              for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]),
          {k: {"w1_p65": r65[k], "ours": s15f[k], "delta": r65[k] - s15f[k]}
           for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]} | {"D": r65["D_size"]})
    p65_avail = True
    p65_rec = {k: float(r65[k]) for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]}
except Exception as ex:  # pragma: no cover
    p65_avail = False
    p65_rec = {"error": repr(ex)}
    check("n15.crosscheck_phase65_w1_n15eval", False, {"error": repr(ex)})

# cross-check: Phase66 w5 ptc_lib.trie_stats (dict trie)
sys.path.insert(0, str(PHASE66_W5))
try:
    import ptc_lib as W5  # noqa: E402
    w5_15 = W5.trie_stats(D15m)
    check("n15.crosscheck_phase66_w5_ptc_lib",
          w5_15["D_size"] == 539 and all(
              close(w5_15[k], s15f[k], 5e-12)
              for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]),
          {k: {"w5": w5_15[k], "ours": s15f[k], "delta": w5_15[k] - s15f[k]}
           for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]})
    w5_avail = True
except Exception as ex:  # pragma: no cover
    w5_avail = False
    w5_15 = {"error": repr(ex)}
    check("n15.crosscheck_phase66_w5_ptc_lib", False, {"error": repr(ex)})

print("=== line(1,2,3) factor audit ===", flush=True)
Rl, pivl = A.rref_mod7(A.LINE3)
hl = A.hitting_brute(A.LINE3)
Dl = A.build_D_mitm(A.LINE3)
Dld = A.build_D_direct(A.LINE3)
slf = A.trie_float(Dl)
sld = A.trie_decimal(Dl, prec=70)
check("line.rank1_pivots0", len(Rl) == 1 and pivl == [0], {"pivots": pivl})
check("line.hitting_bad0_of_6", hl["bad_nonzero"] == 0 and hl["nonzero_words"] == 6,
      {"bad": hl["bad_nonzero"], "nonzero": hl["nonzero_words"]})
check("line.D3_mitm_direct_agree", len(Dl) == 3 and len(Dld) == 3 and A.D_sets_equal(Dl, Dld),
      {"D": len(Dl), "agree": A.D_sets_equal(Dl, Dld)})
print("  line Rphi float", repr(slf["R_phi"]), "R2", repr(slf["R2"]),
      "RJ", repr(slf["R_J"]), "Rfull", repr(slf["R_full"]), "HL", repr(slf["HminusL"]), flush=True)

print("=== K18 = K15 (+) line audit ===", flush=True)
K18_expected = [[int(x) for x in (r + [0, 0, 0])] for r in A.K15] + [[0] * 15 + [1, 2, 3]]
check("n18.construction_rows_match_brief", A.K18 == K18_expected,
      {"row6_tail": A.K18[5][-3:], "top_tail": [r[-3:] for r in A.K18[:5]]})
R18, piv18 = A.rref_mod7(A.K18)
check("n18.rank6_pivots", len(R18) == 6 and piv18 == [0, 1, 2, 4, 5, 15],
      {"rank": len(R18), "pivots": piv18})
h18 = A.hitting_brute(A.K18)
check("n18.hitting_bad0_117648",
      h18["bad_nonzero"] == 0 and h18["nonzero_words"] == 117648 and h18["total_words"] == 117649,
      {"bad_nonzero": h18["bad_nonzero"], "nonzero": h18["nonzero_words"], "total": h18["total_words"]})
# hitting factor logic: rowspace(K18) = rowspace(K15) x rowspace(line) as a direct sum;
# verify bijection of codewords with pairs and hitting follows from factor checking.
allw18 = None
# brute already exhaustive; also verify structural identity: every word of K18 is
# (w15, a*line) with w15 in rowspace(K15), a in F7, uniquely.
nw15 = 7 ** 5
nwl = 7
check("n18.hitting_factor_theorem", h18["hitting_ok"] and h15["hitting_ok"] and hl["hitting_ok"] and
      h18["nonzero_words"] == nw15 * nwl - 1,
      {"words": h18["nonzero_words"], "7^5*7-1": nw15 * nwl - 1})

D18 = A.build_D_mitm(A.K18)
Dprod = A.cartesian_D(D15m, Dl)
check("n18.D1617_mitm", len(D18) == 1617 and 539 * 3 == 1617, {"D": len(D18)})
check("n18.D_equals_D15_x_Dline_exact_set",
      A.D_sets_equal(Dprod, D18) and len(Dprod) == 1617,
      {"D15": len(D15m), "Dline": len(Dl), "cartesian": len(Dprod), "D18": len(D18),
       "sets_equal": A.D_sets_equal(Dprod, D18)})

s18f = A.trie_float(D18)
s18d = A.trie_decimal(D18, prec=70)
CLAIM18 = A.CLAIMS["n18"]
for key, tol in [("R_phi", 2e-12), ("R2", 2e-12), ("R_J", 2e-12), ("R_full", 2e-12),
                 ("HminusL", 2e-12), ("Ea", 2e-12), ("target", 2e-12)]:
    check("n18.claim_" + key, close(s18f[key], CLAIM18[key], tol),
          {"computed": s18f[key], "brief": CLAIM18[key], "delta": s18f[key] - CLAIM18[key]})
claim = Decimal(CLAIM18["R_phi_dec_claim"])
q = Decimal("0.0000000000000000001")
with localcontext() as _ctx:
    _ctx.prec = 70
    rounded = s18d["R_phi"].quantize(q, rounding=ROUND_HALF_EVEN)
check("n18.decimal_R_phi_matches_brief_exact_19dp",
      rounded == claim and abs(s18d["R_phi"] - claim) < Decimal("5e-19"),
      {"computed_70dp": A.dec_to_str(s18d["R_phi"]), "computed_19dp": str(rounded),
       "brief_exact": str(claim), "abs_delta": A.dec_to_str(abs(s18d["R_phi"] - claim))})
check("n18.float_vs_decimal_agree", abs(s18f["R_phi"] - float(s18d["R_phi"])) < 5e-13,
      {"float_Rphi": s18f["R_phi"], "decimal_Rphi": A.dec_to_str(s18d["R_phi"]),
       "delta": s18f["R_phi"] - float(s18d["R_phi"])})
with localcontext() as _ctx:
    _ctx.prec = 70
    _hldev18 = abs(s18d["HminusL"] - s18d["lnZ"])
check("n18.HL_is_lnZ_identity",
      close(s18f["HminusL"], math.log(s18f["Z"]), 2e-12) and _hldev18 < Decimal("1e-60"),
      {"float_HL": s18f["HminusL"], "float_lnZ": math.log(s18f["Z"]),
       "dec_HL_minus_lnZ": A.dec_to_str(s18d["HminusL"] - s18d["lnZ"])})

# additive predictions from factors (float and Decimal)
add = {}
for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
    add[key] = s15f[key] + slf[key]
add["C_full"] = s15f["C_full"] * slf["C_full"]
add["Z"] = s15f["Z"] * slf["Z"]
for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
    check("n18.additivity_" + key, close(s18f[key], add[key], 5e-12),
          {"direct_n18": s18f[key], "factor_sum": add[key], "delta": s18f[key] - add[key]})
for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
    with localcontext() as _ctx:
        _ctx.prec = 70
        dd = s18d[key] - (s15d[key] + sld[key])
    check("n18.additivity_decimal_" + key, abs(dd) < Decimal("1e-60"),
          {"delta": A.dec_to_str(dd)})
check("n18.additivity_C_full_Z",
      close(s18f["C_full"], add["C_full"], 1e-14) and close(s18f["Z"], add["Z"], 1e-11),
      {"C_full_direct": s18f["C_full"], "factor_product": add["C_full"],
       "Z_direct": s18f["Z"], "Z_product": add["Z"]})
check("n18.and_n15_Rphi_positive_no_Theta_claim",
      s18f["R_phi"] > 0 and s15f["R_phi"] > 0,
      {"n15_Rphi": s15f["R_phi"], "n18_Rphi": s18f["R_phi"]})

# cross-check n18 against Phase66 w5 ptc_lib.trie_stats (direct O(n N)) and
# against additive float arrays
if w5_avail:
    w5_18 = W5.trie_stats(D18)
    check("n18.crosscheck_phase66_w5_ptc_lib",
          w5_18["D_size"] == 1617 and all(
              close(w5_18[k], s18f[k], 5e-12)
              for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]),
          {k: {"w5": w5_18[k], "ours": s18f[k], "delta": w5_18[k] - s18f[k]}
           for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]})
    w5_18_rec = {k: w5_18[k] for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]}
else:
    w5_18_rec = None

print("=== phi(C) independent spot-check vs scipy constrained minimisation ===", flush=True)
try:
    from scipy.optimize import minimize

    rng = np.random.default_rng(20261221)
    Cs = [0.20, 0.30, 0.45, 0.55, 0.70, 0.85, 0.95]
    maxdev = 0.0
    rows_phi = []
    for C in Cs:
        # minimise H(p) over simplex with sum p^2 = C, m atoms, multi-start
        best = math.log(7.0)
        for m in range(2, 8):
            if C < 1.0 / m - 1e-12:
                continue
            for trial in range(14):
                if trial == 0:
                    x0 = np.ones(m) / m
                else:
                    x0 = rng.dirichlet(np.ones(m))
                cons = [
                    {"type": "eq", "fun": lambda p, C=C: float(np.sum(p * p) - C)},
                    {"type": "eq", "fun": lambda p: float(np.sum(p) - 1.0)},
                ]
                res = minimize(lambda p: float(np.sum(np.where(p > 1e-300, p * np.log(np.maximum(p, 1e-300)), 0.0))),
                               x0, method="SLSQP", bounds=[(0.0, 1.0)] * m, constraints=cons,
                               options={"ftol": 1e-13, "maxiter": 500})
                if res.success:
                    val = -float(res.fun)  # res.fun = sum p ln p = -H
                    if val < best:
                        best = val
        ours = A.phi_float(C)
        dev = abs(best - ours)
        maxdev = max(maxdev, dev)
        rows_phi.append({"C": C, "phi_formula": ours, "scipy_min_multistart": best, "abs_dev": dev})
    # random-simplex certificate: no sampled distribution beats phi(C)
    dir_samples = rng.dirichlet(np.ones(7), size=120000)
    Cs_ = np.sum(dir_samples * dir_samples, axis=1)
    Hs_ = -np.sum(np.where(dir_samples > 1e-300, dir_samples * np.log(np.maximum(dir_samples, 1e-300)), 0.0), axis=1)
    phis_ = np.array([A.phi_float(c) for c in Cs_])
    viol = float(np.max(phis_ - Hs_))  # should be <= ~0 (formula is a lower bound)
    min_gap = min(r["scipy_min_multistart"] - r["phi_formula"] for r in rows_phi)
    check("phi.scipy_multistart_never_beats_formula", min_gap > -1e-8,
          {"min_scipy_minus_formula": min_gap, "spot_checks": rows_phi})
    # explicit attainment: the minimising two-valued distribution has the exact
    # collision probability C and exact entropy phi(C)
    max_att = 0.0
    for C in Cs:
        bestm = None
        for m in range(2, 8):
            V = C - 1.0 / m
            if V < -1e-15:
                continue
            V = max(V, 0.0)
            for k in range(1, m):
                l = m - k
                b = 1.0 / m + math.sqrt(V * l / (k * m))
                a = 1.0 / m - math.sqrt(V * k / (l * m))
                if a < -1e-13 or b <= 0:
                    continue
                a = max(a, 0.0)
                H = -(k * (b * math.log(b) if b > 0 else 0.0) + l * (a * math.log(a) if a > 0 else 0.0))
                if bestm is None or H < bestm[0]:
                    bestm = (H, m, k, a, b)
        H, m, k, a, b = bestm
        pv = np.array([b] * k + [a] * (m - k))
        Cchk = float(np.sum(pv * pv))
        Hchk = float(-np.sum(pv * np.log(pv)))
        max_att = max(max_att, abs(Cchk - C), abs(Hchk - A.phi_float(C)))
    check("phi.formula_attained_by_explicit_two_valued_dist", max_att < 1e-12,
          {"max_abs_dev": max_att})
    check("phi.random_simplex_no_violation", viol <= 1e-9,
          {"max_phi_minus_H_over_120k_samples": viol})
except Exception as ex:  # pragma: no cover
    rows_phi = [{"error": repr(ex)}]
    check("phi.formula_matches_scipy_numeric", False, {"error": repr(ex)})

# Decimal/float phi agreement
devmax = 0.0
for C in [0.15, 0.1428571429, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.99]:
    getcontext().prec = 70
    dv = abs(float(A.phi_dec(Decimal(str(C)))) - A.phi_float(C))
    devmax = max(devmax, dv)
check("phi.float_decimal_agree", devmax < 1e-13, {"max_abs_dev": devmax})

# Values table
summary15 = {
    "rank": 5, "pivots": piv15, "hitting": h15, "D_size": len(D15m),
    "D_digest": A.D_digest(D15m),
    "float": s15f,
    "decimal_70": {k: A.dec_to_str(v) if isinstance(v, Decimal) else v
                   for k, v in s15d.items() if not isinstance(v, dict)},
}
summary18 = {
    "rank": 6, "pivots": piv18, "hitting": h18, "D_size": len(D18),
    "D_digest": A.D_digest(D18),
    "float": s18f,
    "decimal_70": {k: A.dec_to_str(v) if isinstance(v, Decimal) else v
                   for k, v in s18d.items() if not isinstance(v, dict)},
}
summary_line = {
    "rank": 1, "pivots": pivl, "hitting": hl, "D_size": len(Dl),
    "D_digest": A.D_digest(Dl), "float": slf,
    "decimal_70": {k: A.dec_to_str(v) if isinstance(v, Decimal) else v
                   for k, v in sld.items() if not isinstance(v, dict)},
}

report = {
    "harness": "c7-e-w5 Phase-67 independent PTC audit #1: n15/n18 baseline exact re-verification",
    "member": "c7-e-w5", "pod": "pod_e_entropy", "phase": 67,
    "timeline": "tree-6be26c8968d658d3",
    "task": "independent PTC audit n15/n18 baselines exact + any candidate/new best from w1/w2/w4",
    "python": sys.version.split()[0], "numpy": np.__version__,
    "constants": {"u_float": A.U, "theta_float": A.THETA, "ln1u_float": A.LN1U,
                  "pi_70dp": A.dec_to_str(s15d["pi"]), "u_70dp": A.dec_to_str(s15d["u"]),
                  "theta_70dp": A.dec_to_str(s15d["theta"])},
    "K15_rows": [[int(x) for x in r] for r in A.K15],
    "K18_rows": [[int(x) for x in r] for r in A.K18],
    "n15_baseline": summary15,
    "line_factor": summary_line,
    "n18_baseline": summary18,
    "brief_claims_n15": A.CLAIMS["n15"],
    "brief_claims_n18": A.CLAIMS["n18"],
    "additive_prediction_float": add,
    "crosscheck_phase65_w1_n15eval": p65_rec if p65_avail else None,
    "crosscheck_phase66_w5_ptc_lib_n15": (w5_15 if w5_avail else None),
    "crosscheck_phase66_w5_ptc_lib_n18": w5_18_rec,
    "phi_spot_checks": rows_phi,
    "checks": CHECKS,
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "wall_seconds": round(time.time() - T0, 2),
}
with open(OUT / "ptc_phase67_baseline_audit.json", "w", encoding="utf-8") as f:
    json.dump(A.strip_private(report), f, indent=2)

print("\nSTATUS", report["status"], "checks", len(CHECKS),
      "fails", sum(1 for c in CHECKS if not c["pass"]), "wall", report["wall_seconds"], flush=True)
print("n15 Rphi float", repr(s15f["R_phi"]), "dec", A.dec_to_str(s15d["R_phi"]))
print("n15 R2", repr(s15f["R2"]), "RJ", repr(s15f["R_J"]), "Rfull", repr(s15f["R_full"]),
      "HL", repr(s15f["HminusL"]), "Ea", repr(s15f["Ea"]), "target", repr(s15f["target"]),
      "Cfull", repr(s15f["C_full"]), "Z", repr(s15f["Z"]))
print("n18 Rphi float", repr(s18f["R_phi"]), "dec", A.dec_to_str(s18d["R_phi"]))
print("n18 R2", repr(s18f["R2"]), "RJ", repr(s18f["R_J"]), "Rfull", repr(s18f["R_full"]),
      "HL", repr(s18f["HminusL"]), "Ea", repr(s18f["Ea"]), "target", repr(s18f["target"]),
      "Cfull", repr(s18f["C_full"]), "Z", repr(s18f["Z"]))
