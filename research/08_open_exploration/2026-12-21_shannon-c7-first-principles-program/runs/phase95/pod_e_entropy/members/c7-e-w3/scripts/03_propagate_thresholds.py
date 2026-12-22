#!/usr/bin/env python3
"""Phase 95 c7-e-w3: exact additive propagation and full thresholds.

Baseline factor records (R_phi, current finite-level record; all lengths
multiples of 3):
  3,6,9,12,15,18,21,24  (independent current factor codes)
  30new = F2 mixed n30 record 1.365633219567450...  (Phase94 w1; validated
          for phase95 in outputs/01_verify_baselines.json by this member)
Direct sums are valid codes and R_phi is additive on direct products.
The DP over these factors gives the current additive record table.
No proof over all codes; every statement below is conditional on a new
candidate at length 27, 30 or 18 with the stated R_phi.

Threshold definition:
  Let S be the current factor set.  For a candidate type L (27, 30, 18),
  remove all occurrences of the current L-record / L-factor from the
  allowed "rest" compositions (for L=27 there is no factor 27 in S; the
  old 27 value is the base composition 18+9).  Let dp_rest be the DP over
  the remaining factors.  A candidate of value x at length L improves
  length n iff some k>=1 and m=n-kL (representable) gives
        k*x + dp_rest[m] < dp_current[n].
  Define the improvement threshold
        T_n = max_{k>=1, m=n-kL} (dp_current[n] - dp_rest[m]) / k.
  Then any x < T_n strictly lowers length n; x >= T_n does not (w.r.t.
  compositions containing this candidate type).  For auto lengths
  (current optimal composition already uses the current L factor/record)
  T_n equals the current factor value x_L.

For L=27: base S already contains 18 and 9; rest uses all S factors.
For L=30: rest uses S minus {30new}; dp_current includes old 30new.
For L=18: rest uses S minus {18}; dp_current includes old 18.
Because single-copy propagation was the only channel quoted in some
earlier summaries, this script maxes over ALL k copies (e.g. n60 can be
lowered by 2*n27+n6, n63 by 2*n30+n3, n54 by 3*n18, etc.).
"""
import itertools
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import baseline_data_95 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


NMAX = 300
LENGTHS_ALL = list(range(3, NMAX + 1, 3))


def run_dp(factors):
    """factors: dict length->Decimal.  Only multiples of 3 reachable."""
    dp = {0: Decimal(0)}
    comp = {0: []}
    for n in LENGTHS_ALL:
        best = None
        bestc = None
        for l in sorted(factors, reverse=True):
            if n - l in dp:
                c = dp[n - l] + factors[l]
                if best is None or c < best:
                    best = c
                    bestc = comp[n - l] + [l]
        if best is not None:
            dp[n] = best
            comp[n] = sorted(bestc)
    return dp, comp


def thresholds(L, curdp, curcomp, restdp, rest_factors, nmin=1):
    """Return T_n (Decimal or None) and winning k,m for each reachable n."""
    out = {}
    for n in LENGTHS_ALL:
        if n < nmin or n not in curdp:
            continue
        bestT = None
        bestkm = None
        for k in range(1, n // L + 1):
            m = n - k * L
            if m not in restdp:
                continue
            T = (curdp[n] - restdp[m]) / Decimal(k)
            if bestT is None or T > bestT:
                bestT = T
                bestkm = (k, m, restdp[m])
        if bestT is not None:
            auto = bool(k_auto := (any(curcomp[n].count(L) for _ in [0]) if L in curcomp[n] else False))
            # For L=27, no 27 factor exists in S; auto only if n=27 and
            # current comp is [9,18]; handle by explicit flag below.
            out[n] = {"T": bestT, "k_m_rest": bestkm,
                      "auto_factor_present": auto}
    return out


def main():
    t_all = time.time()
    getcontext().prec = 120
    F = {}
    for k, v in A.FACTOR_DEC.items():
        if k == "n30new":
            F[30] = Decimal(v)
        else:
            F[int(k[1:])] = Decimal(v)
    S = [3, 6, 9, 12, 15, 18, 21, 24, 30]
    factors = {l: F[l] for l in S}
    dp_cur, comp_cur = run_dp(factors)

    # cross-check fresh factors from 01 output when available
    fresh_path = os.path.join(OUT, "01_verify_baselines.json")
    fresh = {}
    if os.path.exists(fresh_path):
        with open(fresh_path) as fh:
            v01 = json.load(fh)
        fresh["n9"] = Decimal(v01["n27"]["exact_metrics"]["R_phi"]) - Decimal(v01["n27"]["exact_metrics"]["R_phi"])  # placeholder
        # exact factor R_phi values:
        # n27 exact = R9+R18, n30new exact from n30
        fresh["n30new"] = Decimal(v01["n30"]["R_phi"])
        # n9 and n18 individually not stored in 01 output; compare sum:
        fresh["n27"] = Decimal(v01["n27"]["R_phi"])
    chk("factor_pins_n27_equals_n9_plus_n18",
        abs((F[9] + F[18]) - dp_cur[27]) < Decimal("1e-100") and
        dp_cur[27] == F[9] + F[18],
        {"n27_pin": str(F[9] + F[18])[:80]})
    if "n27" in fresh:
        chk("fresh_01_n27_matches_factor_pin_lt_1e-100",
            abs(fresh["n27"] - dp_cur[27]) < Decimal("1e-100"),
            {"diff": str(abs(fresh["n27"] - dp_cur[27]))[:25]})
        chk("fresh_01_n30new_matches_factor_pin_lt_1e-100",
            abs(fresh["n30new"] - F[30]) < Decimal("1e-100"),
            {"diff": str(abs(fresh["n30new"] - F[30]))[:25]})

    # current key records
    key_ns = [18, 27, 30, 33, 36, 39, 42, 45, 48, 51, 54, 57, 60, 63, 66,
              69, 72, 75, 78, 81, 84, 87, 90, 93, 96, 99, 102, 105, 108,
              111, 114, 120]
    current = {}
    for n in key_ns:
        if n in dp_cur:
            current[n] = {"R_phi": str(dp_cur[n]),
                          "composition": comp_cur[n],
                          "contains_n30new": 30 in comp_cur[n],
                          "contains_n18": 18 in comp_cur[n],
                          "contains_n27_base_18_9":
                              (18 in comp_cur[n]) and (9 in comp_cur[n])}
    # brief-prefix checks
    pr = {
        "n27_brief": (dp_cur[27], A.BRIEF["n27_R_phi"]),
        "n30_brief": (dp_cur[30], A.BRIEF["n30_R_phi"]),
        "n51_brief": (dp_cur[51], A.BRIEF["n51_R_phi"]),
        "n57_brief": (dp_cur[57], A.BRIEF["n57_R_phi"]),
        "n60_brief": (dp_cur[60], A.BRIEF["n60_R_phi"]),
    }
    for name, (val, pref) in pr.items():
        if name == "n30_brief":
            ok = abs(val - Decimal(pref)) < Decimal("1e-55")
            chk(name + "_matches_DP_rounded_printed_digits_lt_1e-55", ok,
                {"dp": str(val)[:90], "brief": pref[:90],
                 "abs_diff": str(abs(val - Decimal(pref)))[:30]})
        else:
            chk(name + "_prefix_matches_DP", str(val).startswith(pref),
                {"dp": str(val)[:90], "brief": pref[:90]})
    # n48 stale brief comparison
    n48_dp = dp_cur[48]
    n48_stale = Decimal("2.186011801044858352746821745216580275096763376144946169389915870227455997213561652787947586233317348573947903")
    n48_new_expected = F[30] + F[18]
    chk("n48_current_DP_is_n30new_plus_n18_NOT_stale_brief_value",
        n48_dp == n48_new_expected and n48_dp < n48_stale and
        abs(n48_stale - (F[21] + F[18] + F[9])) < Decimal("1e-60"),
        {"n48_DP": str(n48_dp)[:90],
         "n30new_plus_n18": str(n48_new_expected)[:90],
         "brief_stale_n48": str(n48_stale)[:90],
         "n21_plus_n27_old": str(F[21] + F[18] + F[9])[:90],
         "gap_current_minus_stale": str(n48_dp - n48_stale)[:35]})

    # thresholds L=27
    rest27 = {l: v for l, v in factors.items()}  # no explicit 27 factor
    dp_r27, comp_r27 = run_dp(rest27)
    th27 = thresholds(27, dp_cur, comp_cur, dp_r27, rest27)
    for n, d in th27.items():
        d["T"] = str(d["T"])
        d["k_m_rest"] = [d["k_m_rest"][0], d["k_m_rest"][1], str(d["k_m_rest"][2])]
        d["margin_current_minus_T"] = str(dp_cur[27] - Decimal(d["T"]))
        d["current_Rphi"] = str(dp_cur[n])
        d["current_composition"] = comp_cur[n]
        d["auto"] = bool(n == 27)  # only n=27 equals old record composition value
    # L=30
    factors_no30 = {l: v for l, v in factors.items() if l != 30}
    dp_r30, comp_r30 = run_dp(factors_no30)
    th30 = thresholds(30, dp_cur, comp_cur, dp_r30, factors_no30, nmin=30)
    for n, d in th30.items():
        d["T"] = str(d["T"])
        d["k_m_rest"] = [d["k_m_rest"][0], d["k_m_rest"][1], str(d["k_m_rest"][2])]
        d["margin_current_factor_minus_T"] = str(F[30] - Decimal(d["T"]))
        d["current_Rphi"] = str(dp_cur[n])
        d["current_composition"] = comp_cur[n]
        d["auto"] = bool(30 in comp_cur[n])
    # L=18
    factors_no18 = {l: v for l, v in factors.items() if l != 18}
    dp_r18, comp_r18 = run_dp(factors_no18)
    th18 = thresholds(18, dp_cur, comp_cur, dp_r18, factors_no18, nmin=18)
    for n, d in th18.items():
        d["T"] = str(d["T"])
        d["k_m_rest"] = [d["k_m_rest"][0], d["k_m_rest"][1], str(d["k_m_rest"][2])]
        d["margin_current_R18_minus_T"] = str(F[18] - Decimal(d["T"]))
        d["current_Rphi"] = str(dp_cur[n])
        d["current_composition"] = comp_cur[n]
        d["auto"] = bool(18 in comp_cur[n])

    # summarize key lengths and auto lists
    key_thresh_ns = [27, 30, 33, 36, 39, 42, 45, 48, 51, 54, 57, 60, 63,
                     66, 69, 72, 75, 78, 81, 84, 87, 90, 93, 96, 99, 102,
                     105, 108, 111, 114, 120]
    summary = {}
    for name, th, facval in (("L27", th27, F[27] if 27 in F else F[18] + F[9]),
                             ("L30", th30, F[30]), ("L18", th18, F[18])):
        rows = {}
        for n in key_thresh_ns:
            if n in th:
                rows[str(n)] = {
                    "threshold_T": th[n]["T"],
                    "margin_needed": str(facval - Decimal(th[n]["T"])),
                    "auto": th[n]["auto"],
                    "winning_k_m": [th[n]["k_m_rest"][0], th[n]["k_m_rest"][1]],
                    "current_composition": th[n]["current_composition"],
                }
        auto_ns = [n for n, d in th.items() if d["auto"]]
        cand_ns = [(n, d["T"]) for n, d in th.items() if not d["auto"]]
        summary[name] = {
            "candidate_current_value": str(facval),
            "auto_lengths_le_NMAX": auto_ns,
            "key_lengths": rows,
            "nonauto_largest_threshold": max(cand_ns, key=lambda x: Decimal(x[1])) if cand_ns else None,
        }

    # periodic families of the current n30new record
    periodic = {}
    for k in range(0, 11):
        n = 30 + 21 * k
        val = F[30] + k * F[21]
        periodic["30+21*%d" % k] = {
            "n": n, "R_phi_formula": str(val),
            "DP_equals_formula": bool(n in dp_cur and abs(dp_cur[n] - val) < Decimal("1e-100")),
            "composition": comp_cur.get(n)}
    for j in range(0, 11):
        n = 48 + 21 * j
        val = F[30] + F[18] + j * F[21]
        periodic["48+21*%d" % j] = {
            "n": n, "R_phi_formula": str(val),
            "DP_equals_formula": bool(n in dp_cur and abs(dp_cur[n] - val) < Decimal("1e-100")),
            "composition": comp_cur.get(n)}
    chk("current_periodic_n30new_families_30plus21k_and_48plus21j_hold",
        all(v["DP_equals_formula"] for v in periodic.values()),
        {"first_fail": [k for k, v in periodic.items() if not v["DP_equals_formula"]]})

    # single-column F2 probability masses on D9 (coordinate j)
    K9 = A.K9_NP
    D9, wt9 = L.mitm_D(K9, split=(4, 5), return_weights=True)
    getcontext().prec = 80
    u = L.dec_u(80)
    up = [Decimal(1)]
    for _ in range(10):
        up.append(up[-1] * u)
    w9 = [up[int(t)] for t in wt9]
    Z9 = sum(w9, Decimal(0))
    p9 = [x / Z9 for x in w9]
    coord_mass = {}
    for j in range(9):
        zero = [i for i in range(len(D9)) if int(D9[i, j]) == 0]
        nz = [i for i in range(len(D9)) if int(D9[i, j]) != 0]
        coord_mass[str(j)] = {
            "count_zero": len(zero), "count_nonzero": len(nz),
            "mass_zero": str(sum((p9[i] for i in zero), Decimal(0))),
            "mass_nonzero": str(sum((p9[i] for i in nz), Decimal(0))),
        }
    # evaluate n30 single-column U[:,j]=-t* gain using R21(0)-R21(t*)
    r21_vals = None
    if os.path.exists(fresh_path):
        with open(fresh_path) as fh:
            v01 = json.load(fh)
        r21_vals = {k: Decimal(v) for k, v in v01["n30"]["R21_coset_R_phi"].items()}
    single_n30 = {}
    if r21_vals is not None:
        gain = r21_vals["plus"] - r21_vals["0"]  # negative
        for j in range(9):
            m = Decimal(coord_mass[str(j)]["mass_nonzero"])
            single_n30[str(j)] = {
                "mass_nonzero": str(m),
                "predicted_Rphi30": str(F[9] + (Decimal(1) - m) * r21_vals["0"] +
                                      m * r21_vals["plus"]),
                "predicted_delta_vs_additive": str(m * gain),
            }
        bestj = max(single_n30, key=lambda j: Decimal(single_n30[j]["mass_nonzero"]))
        chk("n30_record_coordinate5_is_best_single_column_mass_nonzero",
            Decimal(coord_mass["5"]["mass_nonzero"]) >=
            max(Decimal(coord_mass[str(j)]["mass_nonzero"]) for j in range(9)),
            {"best_mass_coord": bestj,
             "coord5": coord_mass["5"]["mass_nonzero"],
             "current_n30_equals_predicted_coord5":
                 abs(Decimal(single_n30["5"]["predicted_Rphi30"]) - F[30]) < Decimal("1e-60")})
    # n27 single-column requirement formula (uses only R9, R18(0)=F18, p mass)
    single_n27_formula = {
        "formula": ("for U[:,j]=-t: R_phi(27)=R9 + (1-m_j) R18(0) + m_j R18(t), "
                    "m_j = mass_nonzero of coordinate j under p9.  If the best "
                    "n18 coset t has R18(t)<R18(0), the drop vs current n27 is "
                    "m_j*(R18(0)-R18(t)); any m_j>0 yields improvement."),
        "R9": str(F[9]), "R18_0": str(F[18]),
        "R27_current": str(F[18] + F[9]),
        "coordinate_mass_nonzero": {str(j): coord_mass[str(j)]["mass_nonzero"]
                                    for j in range(9)},
        "best_single_column_mass_nonzero": str(max(
            Decimal(coord_mass[str(j)]["mass_nonzero"]) for j in range(9))),
    }

    # needed coset improvements implied by length thresholds for n27/n30
    need27 = {}
    for n, d in th27.items():
        if n in (48, 51, 54, 57, 60):
            need27[str(n)] = {
                "x27_threshold": d["T"],
                "delta_needed_vs_current_n27": str(F[18] + F[9] - Decimal(d["T"])),
                "current_composition": d["current_composition"],
            }
    need30 = {}
    for n, d in th30.items():
        if n in (57, 60, 63, 66):
            need30[str(n)] = {
                "x30_threshold": d["T"],
                "delta_needed_vs_current_n30new": str(F[30] - Decimal(d["T"])),
                "current_composition": d["current_composition"],
            }
    need18 = {}
    for n, d in th18.items():
        if n in (36, 42, 45, 48, 51, 54, 57, 60):
            need18[str(n)] = {
                "x18_threshold": d["T"],
                "delta_needed_vs_current_n18": str(F[18] - Decimal(d["T"])),
                "current_composition": d["current_composition"],
            }

    npass = sum(1 for c in CHECKS if c["ok"])
    res = {
        "phase": 95, "member": "c7-e-w3",
        "script": "03_propagate_thresholds.py",
        "seconds": round(time.time() - t_all, 2),
        "NMAX": NMAX,
        "factors_R_phi": {str(k): str(v) for k, v in factors.items()},
        "current_records_key": current,
        "n48_stale_brief_correction": {
            "brief_line19_says": str(n48_stale),
            "true_DP_current_n48": str(n48_dp),
            "equals": "n30new + n18",
            "difference": str(n48_dp - n48_stale),
            "note": ("PHASE95_BRIEF line 19 calls n48=n21+n27 current at the old "
                     "value; Phase94 synthesis already lowered n48 via n30new+n18. "
                     "The correct current n48 is the lower one; threshold to improve "
                     "n48 by improved n27 is x27 < R48_current - R21 = "
                     + str(n48_dp - F[21])[:60]),
        },
        "thresholds": {"L27": th27, "L30": th30, "L18": th18},
        "summary": summary,
        "key_needed_improvements": {"L27": need27, "L30": need30, "L18": need18},
        "periodic_current_n30new": periodic,
        "D9_coordinate_p_masses": coord_mass,
        "single_column_n30": single_n30,
        "single_column_n27_formula": single_n27_formula,
        "checks_total": len(CHECKS), "checks_passed": npass,
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "03_propagate_thresholds.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print("CHECKS %d/%d PASS all_ok=%s seconds=%.1f" %
          (npass, len(CHECKS), res["all_checks_ok"], time.time() - t_all))
    for n in [27, 30, 48, 51, 57, 60]:
        print("record n%d" % n, comp_cur[n], str(dp_cur[n])[:60])
    print("L27 key thresholds:")
    for n in [27, 48, 51, 54, 57, 60]:
        if n in th27:
            print(" n", n, "T", str(Decimal(th27[n]["T"]))[:55], "auto", th27[n]["auto"])
    print("L30 key thresholds:")
    for n in [30, 48, 51, 57, 60, 63, 66]:
        if n in th30:
            print(" n", n, "T", str(Decimal(th30[n]["T"]))[:55], "auto", th30[n]["auto"])
    print("L18 key thresholds:")
    for n in [18, 27, 36, 39, 42, 45, 48, 51, 54, 57, 60]:
        if n in th18:
            print(" n", n, "T", str(Decimal(th18[n]["T"]))[:55], "auto", th18[n]["auto"])
    print("L30 auto lengths:", summary["L30"]["auto_lengths_le_NMAX"])
    print("L18 auto lengths (<=120):", [n for n in summary["L18"]["auto_lengths_le_NMAX"] if n <= 120])
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
