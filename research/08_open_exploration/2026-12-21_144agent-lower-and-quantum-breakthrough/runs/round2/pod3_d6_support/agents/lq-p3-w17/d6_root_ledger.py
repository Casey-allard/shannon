#!/usr/bin/env python3
"""Round-2 d=6 exact root/threshold ledger (lq-p3-w17).

Produces `d6_root_ledger.json` containing:
  * exact certificate that M_min(d=6) = 1198, i.e.
        1197^6 * 10^96 <= 32588407547461085^6 < 1198^6 * 10^96,
    verified with pure integers;
  * certified rational intervals [lo, hi] (width <= 10^-30) for
    M^(1/6), M = 1120..1200, using floor(M^(1/6)*10^30) by integer binary
    search on a^6 <= M*10^180;
  * exact baseline comparison sign and exact integer margin
    M*10^96 - 32588407547461085^6 for every M in the range;
  * auxiliary exact comparison to algebraic vartheta(C7).

No floating point is used for any decision. All decisions use rootcert.py
(pure-integer/Fraction engine, selftested).
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rootcert  # noqa: E402

D = 6
K = 30
DIGITS = 36
C = rootcert.BASELINE_NUM
DEN = rootcert.BASELINE_DEN


def signed_decimal(frac: Fraction, digits: int = 36) -> str:
    """Exact decimal expansion of a signed Fraction (truncate toward zero for
    display; sign preserved)."""
    if frac < 0:
        return "-" + rootcert.fraction_to_decimal(-frac, digits, round_up=False)
    return rootcert.fraction_to_decimal(frac, digits, round_up=False)


def build_ledger(m_lo=1120, m_hi=1200):
    C6 = pow(C, D)
    ten96 = pow(10, 16 * D)
    f6 = rootcert.floor_B_power(D)  # floor(B^6)
    m_min = rootcert.threshold_baseline(D)
    assert f6 == 1197 and m_min == 1198
    # Exact integer certificate for floor(B^6) = 1197:
    #   1197 <= C^6 / 10^96 < 1198
    lower_ok = 1197 * ten96 <= C6
    upper_ok = C6 < 1198 * ten96
    assert lower_ok and upper_ok
    assert 1196 * ten96 < C6
    # root intervals at the boundary
    lo_1197, hi_1197 = rootcert.root_interval(1197, D, K)
    lo_1198, hi_1198 = rootcert.root_interval(1198, D, K)
    assert rootcert.compare_to_baseline_sign(1197, D) == -1
    assert rootcert.compare_to_baseline_sign(1198, D) == 1

    threshold = {
        "d": D,
        "baseline_exact": f"{C}/{DEN}",
        "baseline_decimal": rootcert.BASELINE_STR,
        "definition": "M_min(d) = floor(B^d) + 1 = floor(C^d / 10^(16d)) + 1",
        "floor_B_pow_6_exact": str(f6),
        "M_min_d6_exact": str(m_min),
        "M_min_d6_int": m_min,
        "C_pow_6_exact": str(C6),
        "C_pow_6_digits": len(str(C6)),
        "10_pow_96_exact": str(ten96),
        "certificate_inequalities": {
            "1197_times_10pow96_le_C_pow_6": bool(lower_ok),
            "C_pow_6_lt_1198_times_10pow96": bool(upper_ok),
            "lower_inequality_margin_Cpow6_minus_1197times10pow96": str(C6 - 1197 * ten96),
            "upper_inequality_margin_1198times10pow96_minus_Cpow6": str(1198 * ten96 - C6),
        },
        "exact_check_1197_below_baseline": rootcert.compare_to_baseline_sign(1197, D),
        "exact_check_1198_beats_baseline": rootcert.compare_to_baseline_sign(1198, D),
        "root_interval_1197_k30": {
            "decimal_lo": rootcert.fraction_to_decimal(lo_1197, DIGITS, round_up=False),
            "decimal_hi": rootcert.fraction_to_decimal(hi_1197, DIGITS, round_up=True),
        },
        "root_interval_1198_k30": {
            "decimal_lo": rootcert.fraction_to_decimal(lo_1198, DIGITS, round_up=False),
            "decimal_hi": rootcert.fraction_to_decimal(hi_1198, DIGITS, round_up=True),
        },
    }

    rows = []
    for M in range(m_lo, m_hi + 1):
        lo, hi = rootcert.root_interval(M, D, K)
        a = rootcert.floor_root_scaled(M, D, K)
        exact_dec = pow(a, D) == M * pow(10, K * D)
        bs = rootcert.compare_to_baseline_sign(M, D)
        vs = rootcert.compare_to_vartheta_sign(M, D)
        lhs = M * ten96
        delta = lhs - C6
        assert (delta > 0) == (bs > 0) and (delta < 0) == (bs < 0) and (delta == 0) == (bs == 0)
        gap_lo = lo - rootcert.BASELINE
        gap_hi = hi - rootcert.BASELINE
        # Rational intervals are ordered; gap sign consistent with delta sign.
        rows.append(
            {
                "M": M,
                "d": D,
                "floor_root_times_10pow30": str(a),
                "exact_root_at_k30": bool(exact_dec),
                "root_interval_k30": {
                    "lo_num": str(lo.numerator),
                    "lo_den": str(lo.denominator),
                    "hi_num": str(hi.numerator),
                    "hi_den": str(hi.denominator),
                    "decimal_lo": rootcert.fraction_to_decimal(lo, DIGITS, round_up=False),
                    "decimal_hi": rootcert.fraction_to_decimal(hi, DIGITS, round_up=True),
                    "width_le_1e_minus_30": bool(hi - lo <= Fraction(1, 10**K)),
                },
                "baseline_sign_exact": bs,
                "beats_baseline_exact": bs > 0,
                "below_baseline_exact": bs < 0,
                "delta_M_times_10pow96_minus_C_pow_6": str(delta),
                "root_gap_to_B_interval_decimal": [signed_decimal(gap_lo), signed_decimal(gap_hi)],
                "delta_sign_consistent_with_root_comparison": True,
                "above_vartheta_exact_auxiliary": vs > 0,
                "vartheta_sign_auxiliary": vs,
                "words_to_threshold": max(0, m_min - M),
                "category": (
                    "baseline_beating" if bs > 0 else ("below_baseline_intermediate" if M > 1120 else "base_or_seed_range")
                ),
            }
        )

    return {
        "agent": "lq-p3-w17",
        "pod": "pod3_d6_support",
        "generated_by": "d6_root_ledger.py",
        "task": "task-31 exact threshold/root ledger for d6 push",
        "certification_parameters": {"k_root_interval": K, "width_bound": "1e-30", "d": D},
        "baseline": {
            "exact": f"{C}/{DEN}",
            "decimal": rootcert.BASELINE_STR,
            "comparison_M_rule": "for d=6: M^(1/6) > B iff M*10^96 > 32588407547461085^6",
        },
        "threshold_M_min_d6": threshold,
        "root_rows_M_1120_to_1200": rows,
        "summary": {
            "range": [m_lo, m_hi],
            "count": len(rows),
            "first_M_beating_baseline": min(r["M"] for r in rows if r["beats_baseline_exact"]),
            "last_M_below_baseline": max(r["M"] for r in rows if r["below_baseline_exact"]),
            "all_M_1120_to_1197_below_baseline": all(not r["beats_baseline_exact"] for r in rows if r["M"] <= 1197),
            "all_M_1198_to_1200_beat_baseline": all(r["beats_baseline_exact"] for r in rows if r["M"] >= 1198),
            "all_M_in_range_below_vartheta_auxiliary": all(not r["above_vartheta_exact_auxiliary"] for r in rows),
        },
        "notes": [
            "Pure integer / Fraction arithmetic only; decimal fields are display strings derived by integer digit extraction.",
            "M=1198 is the first certified-baseline-beating size in d=6; M=1120..1197 are intermediate records only.",
            "vartheta(C7) comparisons are auxiliary algebraic reference values, not Theta(C7) claims.",
        ],
    }


def main():
    ledger = build_ledger(1120, 1200)
    out = HERE / "d6_root_ledger.json"
    out.write_text(json.dumps(ledger, indent=2) + "\n", encoding="utf-8")
    t = ledger["threshold_M_min_d6"]
    print("wrote", out)
    print("d=6 M_min =", t["M_min_d6_exact"], "| floor(B^6) =", t["floor_B_pow_6_exact"])
    print("certificate:", t["certificate_inequalities"]["1197_times_10pow96_le_C_pow_6"],
          t["certificate_inequalities"]["C_pow_6_lt_1198_times_10pow96"])
    print("root(1197) ~", t["root_interval_1197_k30"]["decimal_lo"][:22],
          "| root(1198) ~", t["root_interval_1198_k30"]["decimal_lo"][:22])
    s = ledger["summary"]
    print("rows:", s["count"], "range", s["range"],
          "first beat", s["first_M_beating_baseline"], "last below", s["last_M_below_baseline"])
    for M in (1120, 1130, 1150, 1170, 1190, 1197, 1198, 1199, 1200):
        r = next(x for x in ledger["root_rows_M_1120_to_1200"] if x["M"] == M)
        print(f" M={M}: root in [{r['root_interval_k30']['decimal_lo'][:20]}, {r['root_interval_k30']['decimal_hi'][:20]}], "
              f"beatsB={r['beats_baseline_exact']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
