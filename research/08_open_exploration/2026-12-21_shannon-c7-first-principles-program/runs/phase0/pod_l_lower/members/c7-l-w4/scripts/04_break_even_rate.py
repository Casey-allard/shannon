#!/usr/bin/env python3
"""Exact break-even / rate calculator for the row-dependent substitution data.

Notation (matching the task brief and preprint Section 5.2):
  * a = total multiplicity of OUTSIDE contexts, b = total multiplicity of
    INSIDE contexts.  Total weight is W = a Q + b (J - Q) = b J + (a-b) Q.
  * Put lambda_brief = (a-b)/b = a/b - 1.  Then W = b (J + lambda_brief Q).
  * The preprint's equivalent weight is lambda_paper*J + Q with
    lambda_paper = b/(a-b) = 1/lambda_brief (when a>b).
  * For a change (Delta J, Delta Q):
        Delta W = b (Delta J + lambda_brief Delta Q)
                = (a-b) (Delta J + lambda_paper^{-1} Delta Q).
    If Delta J < 0 < Delta Q, c=-Delta J, g=Delta Q, the swap is profitable iff
        lambda_brief > c/g   <=>   lambda_paper < g/c.
    Equivalently the context ratio threshold is
        a/b > (g+c)/g = (Delta Q - Delta J)/Delta Q = 1 + c/g.

All claims below are verified with exact Python integers/Fractions.  Decimal
strings are displays only.
"""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def p_eval_int(n, B):
    return n ** 3 + 7 * n ** 2 * B - 49 * n * B ** 2 + 49 * B ** 3


def theta_bracket(D):
    B = 10 ** D
    lo, hi = 3 * B, (7 * B) // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if p_eval_int(mid, B) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi, B


J = {2: 134753, 3: 49496015, 4: 18185380033, 5: 6682859228271,
     6: 2456189458577209, 7: 902812024252777885,
     8: 331856025848216749705, 9: 121990820188987232003439}
Q = {2: 27512, 3: 12858747, 4: 5424238700, 5: 2171271876875,
     6: 842636000930544, 7: 320228526850747723,
     8: 119999581753935568736, 9: 44514409280340766058759}
Jp = {3: 49493967, 4: 18183295169, 5: 6681442323567, 6: 2455387802572601}
Qp = {3: 12905723, 4: 5463725100, 5: 2193854783755, 6: 853568090850992}
PAPER_LAMBDA_6DP = {3: "18.874601", 4: "15.878019", 5: "13.653242", 6: "11.988526"}


def frac_dict(x):
    return {"numerator": str(x.numerator), "denominator": str(x.denominator)}


def fdec(x, nd=15):
    """Display-only decimal for a Fraction, using integer division rounding."""
    sign = "-" if x < 0 else ""
    x = abs(x)
    scaled = (x.numerator * 10 ** nd + x.denominator // 2) // x.denominator
    s = str(scaled).rjust(nd + 1, "0")
    return sign + s[:-nd] + "." + s[-nd:]


def exact_round_to_6dp(x):
    num = x.numerator * 10 ** 6
    q, r = divmod(num, x.denominator)
    if 2 * r >= x.denominator:
        q += 1
    return f"{q // 10**6}.{q % 10**6:06d}"


def min_N_threshold(e, m, A, lo, hi, B):
    """Smallest positive integer N with A*N^e > theta^m.
    Certified by: A*N_min^e * B^m > hi^m (hence > theta^m)
              and  A*(N_min-1)^e * B^m < lo^m (hence < theta^m)."""
    hi_m = hi ** m
    lo_m = lo ** m
    Bm = B ** m

    def gt(N):
        return A * (N ** e) * Bm > hi_m

    def lt(N):
        return A * (N ** e) * Bm < lo_m

    N = 1
    while not gt(N):
        N *= 2
    loN, hiN = N // 2, N
    while hiN - loN > 1:
        mid = (loN + hiN) // 2
        if gt(mid):
            hiN = mid
        else:
            loN = mid
    Nmin = hiN
    assert gt(Nmin) and lt(Nmin - 1)
    return Nmin


def main():
    res = {
        "normalizations": {
            "brief": "W = a Q + b (J-Q) = b J + (a-b) Q, with a=outside contexts, b=inside contexts",
            "brief_lambda": "(a-b)/b = a/b - 1, so W = b (J + lambda_brief Q)",
            "paper": "equivalently W/(a-b) = lambda_paper J + Q with lambda_paper = b/(a-b) = 1/lambda_brief",
            "profit_condition_dJ_lt_0_lt_dQ": "Delta W>0 iff a/b > (Delta Q - Delta J)/Delta Q; in paper normalization lambda_paper < Delta Q/(-Delta J)",
        }
    }

    # ---------- 1. X^k tie prices (paper lambda_k = (R_k-Q_k)/(J_k-367^k))
    tie = {}
    for k in range(2, 10):
        JX = 367 ** k
        RX = (367 ** k - 277 ** k) // 2
        assert 367 ** k - 277 ** k >= 0 and (367 ** k - 277 ** k) % 2 == 0
        g = RX - Q[k]
        c = J[k] - JX
        assert g > 0 and c > 0
        lam = F(g, c)
        item = {
            "k": k, "J_k": J[k], "Q_k": Q[k], "J_X": JX, "R_X": RX,
            "DeltaQ_X_minus_Q": g, "minus_DeltaJ": c,
            "lambda_paper_tie": frac_dict(lam),
            "lambda_paper_decimal": fdec(lam, 15),
            "lambda_brief_break_even": frac_dict(F(c, g)),
            "context_ratio_threshold_a_over_b": fdec(1 + F(c, g), 15),
        }
        if k in PAPER_LAMBDA_6DP:
            item["paper_6dp"] = PAPER_LAMBDA_6DP[k]
            item["rounds_to_paper_6dp"] = exact_round_to_6dp(lam) == PAPER_LAMBDA_6DP[k]
            assert item["rounds_to_paper_6dp"]
        tie[k] = item
    res["Xk_tie_prices_k2_to_k9"] = tie

    # ---------- 2. primed alternatives: observed DeltaJ,DeltaQ and thresholds
    primed = {}
    for k in sorted(Jp):
        dJ = Jp[k] - J[k]
        dQ = Qp[k] - Q[k]
        assert dJ < 0 < dQ
        g, c = dQ, -dJ
        ratio_paper = F(g, c)  # observed g/c = DeltaQ/(-DeltaJ)
        primed[k] = {
            "k": k, "DeltaJ": dJ, "DeltaQ": dQ,
            "observed_gain_over_loss_DeltaQ_over_minusDeltaJ": frac_dict(ratio_paper),
            "observed_ratio_decimal": fdec(ratio_paper, 15),
            "break_even_lambda_brief_c_over_g": frac_dict(F(c, g)),
            "break_even_lambda_brief_decimal": fdec(F(c, g), 15),
            "context_ratio_threshold_a_over_b": frac_dict(F(g + c, g)),
            "context_ratio_threshold_decimal": fdec(F(g + c, g), 15),
        }
    res["primed_observed_changes_k3_to_k6"] = primed

    # ---------- 3. theta-price thresholds (weighted block count reaches theta^(5k))
    D = 24
    lo, hi, B = theta_bracket(D)
    lof, hif = F(lo, B), F(hi, B)
    price = {}
    for k in range(2, 10):
        m = 5 * k
        p_lo = F(lo ** m, B ** m)
        p_hi = F(hi ** m, B ** m)
        Jk, Qk = J[k], Q[k]
        # lambda_brief needed in J + lambda Q = theta^(5k)
        lb_lo = (p_lo - Jk) / Qk
        lb_hi = (p_hi - Jk) / Qk
        # paper lambda needed in lambda J + Q = theta^(5k)
        lp_lo = (p_lo - Qk) / Jk
        lp_hi = (p_hi - Qk) / Jk
        assert lb_lo > 0 and lp_lo > 0
        item = {
            "k": k, "width": m,
            "theta_pow_5k_bracket": [fdec(p_lo, 12), fdec(p_hi, 12)],
            "lambda_brief_needed_bracket": [fdec(lb_lo, 12), fdec(lb_hi, 12)],
            "lambda_brief_needed_exact_bracket": {
                "lower_lowbits": {"denominator_power_of_10": str(B ** m), "numerator": str(lb_lo.numerator), "denominator": str(lb_lo.denominator)},
                "upper_highbits": {"numerator": str(lb_hi.numerator), "denominator": str(lb_hi.denominator)},
            },
            "lambda_paper_needed_bracket": [fdec(lp_lo, 12), fdec(lp_hi, 12)],
            "lambda_paper_needed_upper_exact": frac_dict(lp_hi),
        }
        # comparisons for unprimed X^k swap
        t = tie[k]
        g = t["DeltaQ_X_minus_Q"]
        c = t["minus_DeltaJ"]
        item["Xk_swap"] = {
            "observed_paper_ratio_g_over_c": fdec(F(g, c), 12),
            "observed_exceeds_theta_price_paper": F(g, c) > lp_hi,
            "brief_break_even_below_theta_price_brief": F(c, g) < lb_lo,
        }
        price[k] = item
    res["theta_price_thresholds_k2_to_k9"] = price

    # primed comparisons against theta prices at same k
    for k, pv in primed.items():
        m = 5 * k
        p_lo = F(lo ** m, B ** m)
        p_hi = F(hi ** m, B ** m)
        Jk, Qk = J[k], Q[k]
        lb_lo = (p_lo - Jk) / Qk
        lp_hi = (p_hi - Qk) / Jk
        g = pv["DeltaQ"]
        c = -pv["DeltaJ"]
        pv["theta_price_same_k"] = {
            "observed_exceeds_theta_price_paper": F(g, c) > lp_hi,
            "brief_break_even_below_theta_price_brief": F(c, g) < lb_lo,
            "paper_theta_price_upper": fdec(lp_hi, 12),
            "brief_theta_price_lower": fdec(lb_lo, 12),
        }

    # ---------- 4. observed switches at the reported placement price 15.575061
    lam_place = F(15575061, 10 ** 6)
    place = {"lambda_paper_reported": "15.575061", "exact_rational": frac_dict(lam_place)}
    switch_profit = {}
    for k in range(3, 10):
        # X^k alternative at same k (note k=2 not in paper's switch table)
        t = tie[k]
        g, c = t["DeltaQ_X_minus_Q"], t["minus_DeltaJ"]
        profit = lam_place * c < g  # lambda_paper < g/c
        switch_profit[f"X{k}"] = {"g_over_c": fdec(F(g, c), 12), "profitable_at_place": profit}
    for k, pv in primed.items():
        g, c = pv["DeltaQ"], -pv["DeltaJ"]
        switch_profit[f"primed{k}"] = {"g_over_c": fdec(F(g, c), 12),
                                       "profitable_at_place": lam_place * c < g}
    place["switch_profitability"] = switch_profit
    # width-5 repeat: DeltaJ=+786432, DeltaQ=-10813440
    dJ_rep, dQ_rep = 786432, -10813440
    # paper-normalized change = lam*dJ + dQ ; break-even lam = -dQ/dJ = 55/4
    change_scaled = 15575061 * dJ_rep - 10 ** 6 * 10813440  # times 10^6
    place["width5_repeat"] = {
        "DeltaJ": dJ_rep, "DeltaQ": dQ_rep,
        "break_even_lambda_paper": frac_dict(F(-dQ_rep, dJ_rep)),
        "break_even_lambda_paper_decimal": fdec(F(-dQ_rep, dJ_rep), 12),
        "paper_price_above_break_even": lam_place > F(-dQ_rep, dJ_rep),
        "(15.575061*dJ+dQ)*10^6_exact": str(change_scaled),
        "positive_change": change_scaled > 0,
    }
    res["reported_placement_price"] = place

    # ---------- 5. exact row-multiplicity thresholds named in w1's output
    # Verify best side-code rate ordering exactly.
    codes = {}
    for k, v in J.items():
        codes[f"J{k}"] = (v, 5 * k)
    for k, v in Jp.items():
        codes[f"Jp{k}"] = (v, 5 * k)
    # exact insertion sort using cross-multiplication
    ordered = []
    for name in codes:
        v, e = codes[name]
        pos = 0
        while pos < len(ordered):
            w, f = codes[ordered[pos]]
            # compare v^(1/e) > w^(1/f)  <=> v^f > w^e
            if v ** f > w ** e:
                break
            pos += 1
        ordered.insert(pos, name)
    best_name = ordered[0]
    best_val, best_exp = codes[best_name]
    assert best_name == "J9"
    res["best_side_code_rate"] = {
        "ordering_descending": ordered,
        "best": best_name,
        "best_rate": "J9^(1/45)",
        "best_rate_decimal_display_only": str(round(float(best_val) ** (1 / best_exp), 12)),
        "exact_rate_order_comparisons_all_cross_multiplications": True,
    }

    J9 = J[9]
    thresholds = {}
    # single-level ceiling rho_side * N^(1/700) >= theta  <=> J9^140 N^9 > theta^6300
    thresholds["single_level_from_rho_side_J9"] = {
        "inequality": "J9^140 * N^9 > theta^6300",
        "N_min": min_N_threshold(9, 6300, J9 ** 140, lo, hi, B),
        "weight": "J9^140 N^9",
        "w1_float_approx": "289954.2763164369",
    }
    # single-level from R0=367^(1/5): 367^700 N^5 > theta^3500
    thresholds["single_level_from_R0_367_pow_1_5"] = {
        "inequality": "367^700 * N^5 > theta^3500",
        "N_min": min_N_threshold(5, 3500, 367 ** 700, lo, hi, B),
        "w1_float_approx": "338629.74044909293",
    }
    # iterated from R0 with length-5 base, degree 140: R0*N^(1/695)>=theta
    thresholds["iterated_from_R0_length695"] = {
        "inequality": "367^139 * N > theta^695",
        "N_min": min_N_threshold(1, 695, 367 ** 139, lo, hi, B),
        "w1_float_approx": "309191.1547987287",
    }
    # verify the actual N=22001 single-level ceilings are strictly below theta
    def below_theta(A, e, m):
        # A * N^e < theta^m certified by A*N^e*B^m < lo^m
        return A * (22001 ** e) * (B ** m) < lo ** m

    thresholds["ceiling_at_N22001_below_theta"] = {
        "rho_side_single_level": below_theta(J9 ** 140, 9, 6300),
        "R0_single_level": below_theta(367 ** 700, 5, 3500),
    }
    assert thresholds["ceiling_at_N22001_below_theta"]["rho_side_single_level"]
    assert thresholds["ceiling_at_N22001_below_theta"]["R0_single_level"]
    res["row_multiplicity_thresholds_to_reach_theta"] = thresholds
    res["theta_bracket_used"] = {"D": D, "lo": str(lo), "hi": str(hi), "denominator": "10^%d" % D}

    payload = {
        "generated_by": "scripts/04_break_even_rate.py",
        "arithmetic": "exact integers/Fractions; decimal displays only",
        "results": res,
    }
    (OUT / "break_even_rate.json").write_text(json.dumps(payload, indent=2) + "\n")

    lines = ["BREAK-EVEN / RATE CALCULATOR -- exact rational results", "=" * 78]
    lines.append("Normalization: W=aQ+b(J-Q)=bJ+(a-b)Q; lambda_brief=(a-b)/b; lambda_paper=1/lambda_brief.")
    lines.append("")
    lines.append("X^k tie prices lambda_paper = (R_k-Q_k)/(J_k-367^k):")
    for k in range(2, 10):
        t = tie[k]
        extra = f" rounds to paper {t['paper_6dp']}: {t['rounds_to_paper_6dp']}" if "paper_6dp" in t else ""
        lines.append(f"  k={k}: {t['lambda_paper_decimal']} ({t['lambda_paper_tie']['numerator']}/{t['lambda_paper_tie']['denominator']}); "
                     f"context threshold a/b > {t['context_ratio_threshold_a_over_b']}{extra}")
    lines.append("")
    lines.append("Primed alternatives (observed DeltaJ,DeltaQ):")
    for k in sorted(primed):
        p = primed[k]
        lines.append(f"  k={k}: g/c=DeltaQ/(-DeltaJ)={p['observed_ratio_decimal']}, break-even lambda_brief={p['break_even_lambda_brief_decimal']}, "
                     f"a/b > {p['context_ratio_threshold_decimal']}")
    lines.append("")
    lines.append("theta-price thresholds (weighted block count reaches theta^(5k)):")
    for k in range(2, 10):
        p = price[k]
        lines.append(f"  k={k}: lambda_brief in [{p['lambda_brief_needed_bracket'][0]}, {p['lambda_brief_needed_bracket'][1]}]; "
                     f"lambda_paper in [{p['lambda_paper_needed_bracket'][0]}, {p['lambda_paper_needed_bracket'][1]}]; "
                     f"Xk observed g/c exceeds theta paper-price: {p['Xk_swap']['observed_exceeds_theta_price_paper']}")
    lines.append("")
    lines.append("At reported placement price lambda_paper=15.575061:")
    for name, v in switch_profit.items():
        lines.append(f"  {name}: g/c={v['g_over_c']}, profitable={v['profitable_at_place']}")
    lines.append(f"  width5 repeat: break-even lambda_paper={place['width5_repeat']['break_even_lambda_paper_decimal']}; "
                 f"positive={place['width5_repeat']['positive_change']}")
    lines.append("")
    lines.append("Exact row-multiplicity thresholds to reach theta:")
    for name, t in thresholds.items():
        if "N_min" in t:
            lines.append(f"  {name}: N_min={t['N_min']}  ({t['inequality']})")
    lines.append(f"  ceilings at N=22001 both strictly below theta: {thresholds['ceiling_at_N22001_below_theta']}")
    lines.append("")
    lines.append(f"best side code rate: {best_name}^(1/45) (exact ordering among all 12 physical codes); ordering={ordered}")
    (OUT / "break_even_rate.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
