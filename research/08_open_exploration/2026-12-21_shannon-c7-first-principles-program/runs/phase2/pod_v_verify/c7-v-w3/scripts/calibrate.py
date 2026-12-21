#!/usr/bin/env python3
"""Independent calibration constants for c7-v-w3 (exact first, SDP diagnostic).

Outputs JSON to stdout and writes <own>/outputs/calibration_w3.json when given
--out.  Pinned interpreter; no pycache.

Contains:
  * exact rational brackets: sqrt5, vartheta(C7) (with derivative-sign and
    closed-form derivation check);
  * exact alpha for C5, C5^2..C5^4 and C7, C7^2, C7^3 (HiGHS MILP) and G27;
  * exact Haemers rank over Q of I - A_G27 (=7) -> Theta(G27) <= 7;
  * independence witness re-verification for every alpha;
  * Lovasz theta SDP diagnostics theta(C5), theta(C7), theta(G27);
  * fitting-tensor predicate sanity on the standard closed-neighbourhood
    clique tensors T_C5^(3), T_C7^(3), T_G27^(3);
  * theoretical alpha-root lower bounds any valid spectral point on a fitting
    tensor must obey: 3, sqrt(10), 33^(1/3), (imported exact) 108^(1/4), 367^(1/5).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from auditlib_w3 import (  # noqa: E402
    alpha_milp, cycle_adj, g27_adj, theta_c7_bracket, sqrt5_bracket,
    frac_to_decimal_str, poly_eval, rank_mod_q, strong_power_adj,
    theta_sdp, verify_independent, check_fitting, diagonal_tensor,
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="")
    ap.add_argument("--skip-sdp", action="store_true")
    args = ap.parse_args()
    out = {"timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # ---- exact intervals ----
    s5lo, s5hi = sqrt5_bracket(170)
    thlo, thhi = theta_c7_bracket(170)
    out["intervals"] = {
        "sqrt5": {"lo": str(s5lo), "hi": str(s5hi),
                  "lo_dec": frac_to_decimal_str(s5lo, 40),
                  "hi_dec": frac_to_decimal_str(s5hi, 40),
                  "width_le_2^-170": (s5hi - s5lo) <= F(1, 2 ** 170),
                  "lo_squared_minus5": str(poly_eval([1, 0, -5], s5lo)),
                  "hi_squared_minus5": str(poly_eval([1, 0, -5], s5hi))},
        "vartheta_C7": {"lo": str(thlo), "hi": str(thhi),
                        "lo_dec": frac_to_decimal_str(thlo, 40),
                        "hi_dec": frac_to_decimal_str(thhi, 40),
                        "width_le_2^-170": (thhi - thlo) <= F(1, 2 ** 170),
                        "poly_at_lo": str(poly_eval([1, 7, -49, 49], thlo)),
                        "poly_at_hi": str(poly_eval([1, 7, -49, 49], thhi)),
                        "derivative_at_3": str(poly_eval([3, 14, -49], F(3))),
                        "derivative_at_4": str(poly_eval([3, 14, -49], F(4))),
                        "derivative_monotone_second": "q''=6x+14>0 on [3,4]",
                        "closed_form_float": repr(7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)))},
    }
    # derive q(x)=0 from c=cos(pi/7) root 8c^3-4c^2-4c+1=0 via c=x/(7-x)
    # (verified separately in transcript): q(x)=x^3+7x^2-49x+49.

    # ---- exact alphas ----
    alphas = {}
    for base, d in [(5, 1), (5, 2), (7, 1), (7, 2), (7, 3), (5, 3), (5, 4)]:
        t0 = time.time()
        A = strong_power_adj(cycle_adj(base), d)
        val, sel, status, msg = alpha_milp(A, time_limit=(30.0 if (base, d) in [(5, 4), (7, 3)] else 120.0))
        ok, conflict = verify_independent(A, sel) if sel is not None else (False, None)
        alphas[f"C{base}^{d}"] = {
            "vertices": base ** d, "alpha_incumbent": val, "milp_status": int(status),
            "proved_optimal": int(status) == 0,
            "witness_independent": bool(ok), "conflict": conflict,
            "root_float": (float(val) ** (1.0 / d)) if val else None,
            "secs": round(time.time() - t0, 2),
        }
        print(f"alpha(C{base}^{d}) = {val}   vertices={base**d} ok={ok} status={status} "
              f"{round(time.time()-t0,2)}s", flush=True)
    out["alphas"] = alphas

    # ---- G27 ----
    verts, A27 = g27_adj()
    # verify SRG(27,10,1,5) exactly
    deg = [bin(x).count("1") for x in A27]
    adj2 = [[0] * 27 for _ in range(27)]
    for i in range(27):
        for j in range(27):
            adj2[i][j] = sum(1 for k in range(27) if ((A27[i] >> k) & 1) and ((A27[k] >> j) & 1))
    srg = (all(x == 10 for x in deg)
           and all(adj2[i][i] == 10 for i in range(27))
           and all(adj2[i][j] == 1 for i in range(27) for j in range(27)
                   if i != j and ((A27[i] >> j) & 1))
           and all(adj2[i][j] == 5 for i in range(27) for j in range(27)
                   if i != j and not ((A27[i] >> j) & 1)))
    t0 = time.time()
    val27, sel27, status27, _ = alpha_milp(A27)
    ok27, conf27 = verify_independent(A27, sel27)
    M = [[(1 if i == j else 0) - (1 if (A27[i] >> j) & 1 else 0) for j in range(27)]
         for i in range(27)]
    rk = rank_mod_q(M)
    out["G27"] = {
        "srg_27_10_1_5_verified": bool(srg),
        "alpha": val27, "witness_independent": bool(ok27), "conflict": conf27,
        "rank_Q_I_minus_A": rk, "haemers_upper_bound": rk,
        "alpha_secs": round(time.time() - t0, 2),
    }
    print(f"G27 SRG={srg} alpha={val27} ok={ok27} rank_Q(I-A)={rk}", flush=True)

    # ---- Lovasz theta SDP diagnostics ----
    if not args.skip_sdp:
        sd = {}
        for name, A in [("C5", cycle_adj(5)), ("C7", cycle_adj(7)), ("G27", A27)]:
            t0 = time.time()
            val, status = theta_sdp(A)
            sd[name] = {"theta_sdp": val, "status": status, "secs": round(time.time() - t0, 2)}
            print(f"theta_SDP({name}) = {val} [{status}]", flush=True)
        sd["C5_exact_sqrt5"] = frac_to_decimal_str(s5lo, 20)
        sd["C7_exact_closed_form"] = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
        out["lovasz_theta_SDP_diagnostic"] = sd

    # ---- fitting predicates on the standard clique tensors ----
    fit = {}
    for name, base, adj in [("C5", 5, cycle_adj(5)), ("C7", 7, cycle_adj(7)), ("G27", 27, A27)]:
        n = len(adj)
        # standard closed-neighbourhood clique 3-tensor: 1 on every closed clique
        if n <= 8:
            from auditlib_w3 import allowed_support
            T = {t: F(1) for t in allowed_support(adj, 3)}
            fit[name] = check_fitting(T, adj, 3)
        else:
            # for G27 build only the diagonal + edges support to test predicate
            T = {(i, i, i): F(1) for i in range(n)}
            for i in range(n):
                for j in range(n):
                    if (adj[i] >> j) & 1:
                        for t in set([(i, i, j), (i, j, i), (j, i, i), (i, j, j), (j, i, j), (j, j, i)]):
                            T[t] = F(1)
            fit[name] = check_fitting(T, adj, 3)
        fit[name].pop("diagonal_values", None)
    out["standard_clique_tensors"] = fit

    # ---- exported alpha-root lower bounds for any valid interface ----
    out["alpha_root_lower_bounds"] = {
        "d1_3": 3.0,
        "d2_10": math.sqrt(10.0),
        "d3_33": 33.0 ** (1.0 / 3.0),
        "d4_108_imported": 108.0 ** 0.25,
        "d5_367_imported": 367.0 ** 0.2,
        "d6_1119_imported": 1119.0 ** (1.0 / 6.0),
        "d6_1120_imported": 1120.0 ** (1.0 / 6.0),
        "d10_134753_imported": 134753.0 ** 0.1,
        "certified_corridor_lower": 3.2588407547461085,
    }

    if args.out:
        with open(args.out, "w") as f:
            json.dump(out, f, indent=1)
    print("CALIBRATION_JSON=" + json.dumps(out))


if __name__ == "__main__":
    main()
