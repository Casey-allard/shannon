#!/usr/bin/env python3
"""w5 Phase-7 exact certification of the u1 hyperplane weak-TRMI counterexample.

Exact Q(cos(pi/7)) computations:
  * u1=1/(2c), theta=7/(1+2u1), c=cos(pi/7), u1 in (0,3/5);
  * W_{u1}=I+u1 A(C7), p uniform on H={x0+2x1+3x2=0 mod7}, |H|=49;
  * exact W^{tensor 3} p = theta^{-3} 1 (all 343 states), hence p in ker R_3;
  * codeword cover for K=span(1,2,3): all 6 nonzero codewords hit {3,4};
  * exact Lambda=E_q[a]/3 via counts N_a over H^2, m=theta^{-3};
  * high-precision nDelta=ln49-3ln theta, I_q=3 Lambda ln u1+3 ln theta,
    ratio=nDelta/I_q; compare Phase-6 reported values;
  * analytic k/n<=1/3 bound: direct-sum k=3,n=9 generator cover verification,
    ratio bound [(2/3)ln7-ln theta]/ln theta = 0.081726557... > 1/16
    (flag lead's quoted ~0.08196 as a rounding/typo discrepancy).
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from number_field import qc  # noqa: E402


def main():
    getcontext().prec = 70
    c = qc(0, 1, 0)
    one = qc(1, 0, 0)
    theta = 7 * c / (one + c)
    u1 = one / (2 * c)
    out = {
        "u1_coeffs_1_c_c2": [str(x) for x in u1.c],
        "u1_decimal_40": u1.decimal(40),
        "theta_coeffs_1_c_c2": [str(x) for x in theta.c],
        "theta_decimal_40": theta.decimal(40),
        "window": {"u1_float": float(u1.decimal(30)), "three_fifths": 0.6,
                   "u1_lt_3_over_5": bool((u1 - qc(3, 5, 0)).sign() < 0),
                   "u1_gt_0": bool(u1.sign() > 0),
                   "one_plus_2u1_equals_7_over_theta": bool((one + 2 * u1) * theta == 7)},
    }
    # Eigenvalues of W_u1 in Q(c): w_k=1+cos(2pi k/7)/c
    cos_table = []
    cos2 = 2 * c ** 2 - one
    cos4 = 2 * cos2 ** 2 - one
    cos6 = -c
    # cos(2pi k/7), k=0..6
    cosvals = [one, cos2, cos4, cos6, cos6, cos4, cos2]
    w = [one + cosvals[k] / c for k in range(7)]
    eig_info = []
    for k in range(7):
        eig_info.append({"k": k, "value_decimal": w[k].decimal(25), "sign": int(w[k].sign()),
                         "zero": bool(w[k].sign() == 0)})
    out["W_eigenvalues"] = eig_info
    out["zero_modes_3_4"] = bool(w[3].sign() == 0 and w[4].sign() == 0)
    out["w0_equals_7_over_theta"] = bool((w[0] * theta - qc(7, 0, 0)).sign() == 0)
    # H support and p
    H = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]
    out["H_size"] = len(H)
    # code K=span(1,2,3) nonzero codewords hit {3,4}
    K = [tuple((t * a) % 7 for a in (1, 2, 3)) for t in range(7)]
    hits = []
    for t in range(1, 7):
        cw = K[t]
        coords_hit = [i for i, v in enumerate(cw) if v in (3, 4)]
        hits.append({"t": t, "codeword": list(cw), "hit_positions": coords_hit,
                     "hits_3_or_4": len(coords_hit) > 0})
    out["K_span_1_2_3"] = {"codewords": [list(x) for x in K], "nonzero_hits": hits,
                           "all_nonzero_hit_3_or_4": all(x["hits_3_or_4"] for x in hits)}
    # exact W^tensor3 p, state index x0*49+x1*7+x2
    N = 343
    p = [qc(0, 0, 0)] * N
    for x in H:
        p[x[0] * 49 + x[1] * 7 + x[2]] = qc(1, 49, 0) / 1 if False else qc(0, 0, 0)
    # qc scalar construction: use one/49
    p = [one / 49 if (i // 49 + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0 else qc(0, 0, 0) for i in range(N)]
    out["sum_p"] = str(sum((p[i] for i in range(N)), qc(0, 0, 0)).c)
    # apply W along each coordinate
    vec = p[:]
    for coord in range(3):  # coord0 stride49; coord1 stride7; coord2 stride1
        stride = [49, 7, 1][coord]
        period = stride * 7
        new = [qc(0, 0, 0)] * N
        for base in range(0, N, period):
            for off in range(stride):
                for v in range(7):
                    idx = base + v * stride + off
                    s = vec[idx]
                    s = s + u1 * vec[base + ((v - 1) % 7) * stride + off]
                    s = s + u1 * vec[base + ((v + 1) % 7) * stride + off]
                    new[idx] = s
        vec = new
    target = one / (theta ** 3)
    eq_count = sum(1 for i in range(N) if vec[i] == target)
    out["W3p_exact"] = {
        "all_343_equal_theta_minus3": eq_count == N,
        "equal_count": eq_count,
        "theta_minus3_coeffs": [str(x) for x in target.c],
        "theta_minus3_decimal": target.decimal(40),
        "p_in_ker_R3": eq_count == N,
        "note": "W^{tensor3}p = theta^{-3} 1 exactly in Q(cos pi/7), so R3 p = W3 p - theta^{-3} J^{tensor3} p = 0.",
    }
    # Lambda exact via counts N_a
    Ncnt = [0, 0, 0, 0]
    for a in H:
        for b in H:
            diffs = [(a[i] - b[i]) % 7 for i in range(3)]
            if all(d in (0, 1, 6) for d in diffs):
                aa = sum(d != 0 for d in diffs)
                Ncnt[aa] += 1
    m = target
    denom = 49 * 49
    Ea = qc(0, 0, 0)
    for aa in range(4):
        Ea = Ea + qc(aa * Ncnt[aa], 0, 0) * (u1 ** aa)
    Ea = Ea / (denom * m)
    Lambda = Ea / 3
    out["q_counts"] = {"N_a_ordered_pairs": Ncnt, "sum_N": sum(Ncnt),
                       "Lambda_coeffs_1_c_c2": [str(x) for x in Lambda.c],
                       "Lambda_decimal_40": Lambda.decimal(40),
                       "E_a_decimal": Ea.decimal(40)}
    # high precision logs/ratios using exact field decimals
    theta_dec = Decimal(theta.decimal(60))
    u1_dec = Decimal(u1.decimal(60))
    Lam_dec = Decimal(Lambda.decimal(60))
    m_dec = target.decimal(60)
    ln7 = Decimal(7).ln(); lnth = theta_dec.ln(); lnu1 = u1_dec.ln(); ln49 = Decimal(49).ln()
    nDelta = ln49 - 3 * lnth
    Iq = 3 * Lam_dec * lnu1 + 3 * lnth
    ratio = nDelta / Iq
    out["stats"] = {
        "H_exact_ln49": str(ln49), "m": str(m_dec), "ln_theta": str(lnth),
        "ln_u1": str(lnu1), "Lambda": str(Lam_dec), "nDelta": str(nDelta),
        "I_q": str(Iq), "TRMI_ratio": str(ratio),
        "nDelta_float": float(nDelta), "I_q_float": float(Iq), "ratio_float": float(ratio),
        "ratio_lt_1_over_8": bool(ratio < Decimal(1) / 8),
        "one_minus_Lambda": str(Decimal(1) - Lam_dec),
        "Delta_per_n": str(nDelta / 3),
    }
    # compare Phase-6 reported
    out["phase6_reported"] = {
        "H": 3.8918202981106265, "m": 0.027384293421517533, "Lambda": 0.25474932103706677,
        "I_q": 3.147748615734456, "TRMI_ratio": 0.09341109194701236,
        "abs_diffs": {
            "I_q": abs(float(Iq) - 3.147748615734456),
            "ratio": abs(float(ratio) - 0.09341109194701236),
            "Lambda": abs(float(Lam_dec) - 0.25474932103706677),
        },
    }
    # analytic codeword-rate bound and direct-sum cover
    delta0 = (Decimal(2) / 3) * ln7 - lnth
    beta_bound = delta0 / lnth
    # direct sum k=3,n=9 generator rows (1,2,3) blocks
    G = [[0] * 9 for _ in range(3)]
    for i in range(3):
        G[i][3 * i:3 * i + 3] = [1, 2, 3]
    total = 0; covered = 0; bad = []
    for mvec in itertools.product(range(7), repeat=3):
        if mvec == (0, 0, 0):
            continue
        total += 1
        cw = [sum(mvec[r] * G[r][j] for r in range(3)) % 7 for j in range(9)]
        if any(v in (3, 4) for v in cw):
            covered += 1
        else:
            bad.append(mvec)
    out["analytic_bound"] = {
        "Alon_Furedi_statement": "For q prime/power, any nonzero polynomial over F_q in k variables that vanishes on all but one point of F_q^k has total degree >= k(q-1). Here q=7 => degree >=6k.",
        "P_definition": "P(m)=prod_{j=1}^n ((m.g_j)^2-9) over F7; P(0)=(-9)^n !=0, vanishes on F7^k\\{0} iff every nonzero codeword hits {3,4}; deg P <=2n; hence 2n>=6k, k/n<=1/3.",
        "P0_mod7_nonzero": bool(pow(-9 % 7, 9, 7) != 0),
        "direct_sum_k3_n9": {"k": 3, "n": 9, "nonzero_messages": total,
                             "covered": covered, "uncovered": len(bad), "rate": "1/3",
                             "all_cover": covered == total},
        "delta0": str(delta0), "delta0_float": float(delta0),
        "ratio_bound": str(beta_bound), "ratio_bound_float": float(beta_bound),
        "ratio_bound_gt_1_over_16": bool(beta_bound > Decimal(1) / 16),
        "lead_quoted_0_08196_diff": float(beta_bound) - 0.08196,
        "correct_ratio_note": "exact beta_bound=[(2/3)ln7-ln theta]/ln theta = 0.0817265570919..., NOT ~0.08196; still >1/16.",
    }
    out["pass"] = bool(out["W3p_exact"]["p_in_ker_R3"] and out["K_span_1_2_3"]["all_nonzero_hit_3_or_4"]
                       and out["window"]["u1_lt_3_over_5"] and ratio < Decimal(1) / 8)
    with open(os.path.join(OUT_ROOT, "u1_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-7 u1 hyperplane exact certification")
    print("=" * 78)
    print("u1", out["u1_decimal_40"], "theta", out["theta_decimal_40"], "u1<.6", out["window"]["u1_lt_3_over_5"])
    print("zero modes 3,4:", out["zero_modes_3_4"], "W3p exact all343:", out["W3p_exact"]["all_343_equal_theta_minus3"])
    print("K cover nonzero:", out["K_span_1_2_3"]["all_nonzero_hit_3_or_4"])
    print("Lambda", out["q_counts"]["Lambda_decimal_40"])
    print("nDelta", out["stats"]["nDelta_float"], "I_q", out["stats"]["I_q_float"], "ratio", out["stats"]["ratio_float"])
    print("analytic ratio bound", out["analytic_bound"]["ratio_bound_float"],
          "lead quoted diff", out["analytic_bound"]["lead_quoted_0_08196_diff"],
          "direct sum cover:", out["analytic_bound"]["direct_sum_k3_n9"]["all_cover"])
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
