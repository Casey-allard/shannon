#!/usr/bin/env python3
"""Pure-integer lower-bound threshold comparator for Round-2 Pod-3 support.

Baseline (certified audited d=700 checkpoint):
    B = 32588407547461085 / 10**16 = 3.2588407547461085

Exact decision for any positive integers M, d (NO floats / NO Decimal):

    M > B**d   <==>   M * 10**(16*d) > 32588407547461085**d

The least integer beating the baseline in dimension d is
`floor(B**d) + 1 = 32588407547461085**d // 10**(16*d) + 1`.

For d = 6:
    floor(B**6) = 1197, so the minimal baseline-beating size is M >= 1198.
    M = 1118 (seed), M = 1119, and M = 1120 are all strictly below it;
    M > 1120 is a new intermediate integer record but still not a certified
    baseline improvement until M >= 1198.

CLI
---
    # any candidate (M,d)
    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        exact_threshold.py --M 1198 --d 6

    # explicit d=6 threshold certificate (1197 fails, 1198 beats)
    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        exact_threshold.py --verify-d6-threshold

    # self-test
    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        exact_threshold.py --selftest
"""
from __future__ import annotations

import argparse
import json
import sys
from decimal import Decimal, ROUND_HALF_EVEN, localcontext

BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10**16
BASELINE_DECIMAL = "3.2588407547461085"
D6_SEED_M = 1118
D6_PREVIOUS_RECORD_M = 1120
D6_THRESHOLD_M = 1198


def validate_M_d(M: int, d: int) -> None:
    if not isinstance(M, int) or isinstance(M, bool) or M <= 0:
        raise ValueError(f"M must be a positive integer, got {M!r}")
    if not isinstance(d, int) or isinstance(d, bool) or d <= 0:
        raise ValueError(f"d must be a positive integer, got {d!r}")


def baseline_lhs_rhs(M: int, d: int) -> tuple[int, int]:
    validate_M_d(M, d)
    return M * (BASELINE_DEN**d), BASELINE_NUM**d


def beats_baseline(M: int, d: int) -> bool:
    lhs, rhs = baseline_lhs_rhs(M, d)
    return lhs > rhs


def baseline_floor_pow(d: int) -> int:
    if not isinstance(d, int) or isinstance(d, bool) or d <= 0:
        raise ValueError(f"d must be a positive integer, got {d!r}")
    return (BASELINE_NUM**d) // (BASELINE_DEN**d)


def baseline_min_M(d: int) -> int:
    return baseline_floor_pow(d) + 1


def decimal_root_str(M: int, d: int, digits: int = 80) -> str:
    """Display-only 80-digit root M**(1/d) (never used for a decision)."""
    validate_M_d(M, d)
    with localcontext() as ctx:
        ctx.prec = digits + 40
        x = (Decimal(M).ln() / Decimal(d)).exp()
        q = x.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_EVEN)
        return format(q, "f")


def baseline_display(digits: int = 80) -> str:
    with localcontext() as ctx:
        ctx.prec = digits + 20
        v = Decimal(BASELINE_NUM) / Decimal(BASELINE_DEN)
        q = v.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_EVEN)
        return format(q, "f")


def relation(M: int, d: int) -> dict:
    lhs, rhs = baseline_lhs_rhs(M, d)
    cmp = 1 if lhs > rhs else (0 if lhs == rhs else -1)
    rel = ">" if cmp > 0 else ("=" if cmp == 0 else "<=")
    floor_b = baseline_floor_pow(d)
    min_m = floor_b + 1
    out = {
        "M": M,
        "d": d,
        "baseline_fraction": f"{BASELINE_NUM}/{BASELINE_DEN}",
        "baseline_decimal": BASELINE_DECIMAL,
        "exact_integer_test": f"M*10^({16*d}) {rel} {BASELINE_NUM}^{d}",
        "exact_inequality": f"{M}*10^({16*d}) {rel} {BASELINE_NUM}^{d}",
        "lhs_M_times_10_pow_16d": str(lhs),
        "rhs_32588407547461085_pow_d": str(rhs),
        "margin_lhs_minus_rhs": str(lhs - rhs),
        "comparison": cmp,
        "beats_baseline": bool(cmp > 0),
        "baseline_decision_method": "pure Python big-integer arithmetic only",
        "floor_B_pow_d": floor_b,
        "min_M_to_beat_baseline": min_m,
        "M_minus_min_M": M - min_m,
        "deficit_to_baseline_threshold": max(0, min_m - M),
        "root_80_display": decimal_root_str(M, d, 80),
        "baseline_root_80_display": baseline_display(80),
    }
    if d == 6:
        out["d6"] = {
            "seed_M": D6_SEED_M,
            "previous_intermediate_record_M": D6_PREVIOUS_RECORD_M,
            "certified_baseline_threshold_M": D6_THRESHOLD_M,
            "above_seed_M1118": bool(M > D6_SEED_M),
            "above_previous_intermediate_M1120": bool(M > D6_PREVIOUS_RECORD_M),
            "is_new_intermediate_integer_record": bool(
                D6_PREVIOUS_RECORD_M < M < D6_THRESHOLD_M
            ),
            "is_baseline_improvement": bool(M >= D6_THRESHOLD_M),
            "label": (
                "certified baseline improvement"
                if M >= D6_THRESHOLD_M
                else (
                    "new intermediate integer record only (NOT baseline-beating)"
                    if M > D6_PREVIOUS_RECORD_M
                    else "at or below previous intermediate record M=1120"
                )
            ),
        }
    return out


def verify_d6_threshold() -> dict:
    """Exact pure-integer certificate that d=6 minimal baseline-beating M is 1198."""
    floor_b = baseline_floor_pow(6)
    m_min = baseline_min_M(6)
    lhs_min, rhs = baseline_lhs_rhs(D6_THRESHOLD_M, 6)
    lhs_prev = D6_THRESHOLD_M - 1
    lhs_prev, _ = baseline_lhs_rhs(lhs_prev, 6)
    ok = (
        floor_b == 1197
        and m_min == D6_THRESHOLD_M
        and lhs_min > rhs
        and lhs_prev <= rhs
    )
    return {
        "check": "d6_threshold_exact_pure_integer",
        "d": 6,
        "baseline_fraction": f"{BASELINE_NUM}/{BASELINE_DEN}",
        "baseline_decimal": BASELINE_DECIMAL,
        "floor_B_pow_6": floor_b,
        "certified_baseline_threshold_M": m_min,
        "threshold_claim": "M >= 1198 is the least integer beating B^6",
        "exact_test_at_1198": {
            "M": D6_THRESHOLD_M,
            "lhs": str(lhs_min),
            "rhs": str(rhs),
            "beats_baseline": bool(lhs_min > rhs),
            "margin_lhs_minus_rhs": str(lhs_min - rhs),
        },
        "exact_test_at_1197": {
            "M": 1197,
            "lhs": str(lhs_prev),
            "rhs": str(rhs),
            "beats_baseline": bool(lhs_prev > rhs),
            "margin_lhs_minus_rhs": str(lhs_prev - rhs),
        },
        "threshold_certified": bool(ok),
        "seed_1118_beats": beats_baseline(D6_SEED_M, 6),
        "record_1119_beats": beats_baseline(1119, 6),
        "record_1120_beats": beats_baseline(1120, 6),
        "root_80_of_1198": decimal_root_str(1198, 6, 80),
        "root_80_of_1197": decimal_root_str(1197, 6, 80),
        "baseline_root_80": baseline_display(80),
        "note": "Display roots are Decimal-only; the threshold decision is pure integer.",
    }


def selftest() -> dict:
    checks = []

    def chk(name, cond, detail=""):
        checks.append({"name": name, "passed": bool(cond), "detail": str(detail)})
        if not cond:
            raise AssertionError(f"SELFTEST FAILED: {name}: {detail}")

    # d=6 threshold is the central claim
    d6 = verify_d6_threshold()
    chk("d6_threshold_certified", d6["threshold_certified"], d6["floor_B_pow_6"])
    chk("d6_floor_1197", baseline_floor_pow(6) == 1197)
    chk("d6_min_1198", baseline_min_M(6) == 1198)
    chk("d6_1198_beats", beats_baseline(1198, 6))
    chk("d6_1197_fails", not beats_baseline(1197, 6))
    chk("d6_1120_fails", not beats_baseline(1120, 6))
    chk("d6_1119_fails", not beats_baseline(1119, 6))
    chk("d6_1118_fails", not beats_baseline(1118, 6))
    chk("d6_1121_intermediate_only", not beats_baseline(1121, 6))
    chk("d6_1198_is_improvement", relation(1198, 6)["d6"]["is_baseline_improvement"])
    chk(
        "d6_1121_is_new_intermediate",
        relation(1121, 6)["d6"]["is_new_intermediate_integer_record"]
        and not relation(1121, 6)["d6"]["is_baseline_improvement"],
    )
    chk(
        "d6_1120_not_new_intermediate",
        not relation(1120, 6)["d6"]["is_new_intermediate_integer_record"],
    )

    # known targets from the campaign TARGETS.md / Round-1 comparator
    known = {
        4: 113,
        5: 368,
        6: 1198,
        7: 3904,
        8: 12721,
        9: 41455,
        10: 135093,
        11: 440246,
        12: 1434689,
        13: 4675422,
        14: 15236456,
        15: 49653182,
        16: 161811813,
        17: 527318930,
        18: 1718448418,
        19: 5600149739,
        20: 18249996200,
    }
    for d, expected in known.items():
        got = baseline_min_M(d)
        chk(f"min_M_d{d}", got == expected, f"expected {expected}, got {got}")
        chk(
            f"minimality_d{d}",
            beats_baseline(got, d) and not beats_baseline(got - 1, d),
            f"M={got}",
        )

    # small explicit inequalities
    chk("d4_108_fails", not beats_baseline(108, 4))
    chk("d4_113_beats", beats_baseline(113, 4))
    chk("d5_367_fails", not beats_baseline(367, 5))
    chk("d5_368_beats", beats_baseline(368, 5))
    chk("d6_1186_fails", not beats_baseline(1186, 6))
    chk("d7_3865_fails", not beats_baseline(3865, 7))
    chk("d8_12596_fails", not beats_baseline(12596, 8))
    chk("d1_3_fails", not beats_baseline(3, 1))
    chk("d1_4_beats", beats_baseline(4, 1))
    lhs, rhs = baseline_lhs_rhs(1198, 6)
    chk("d6_lhs_exact", lhs == 1198 * 10**96 and rhs == BASELINE_NUM**6, "")
    chk("d6_lhs_gt_rhs", lhs > rhs)

    # root display sanity (not used for decisions)
    r = decimal_root_str(1198, 6, 80)
    chk("d6_root_1198_display", r.startswith("3.2589382857393588384983"), r[:40])
    chk("d6_root_gt_baseline_display", Decimal(r) > Decimal(BASELINE_DECIMAL))

    return {
        "selftest_id": "lq-p3-w01-r2-exact-threshold-selftest-v1",
        "all_passed": True,
        "passed": len(checks),
        "failed": 0,
        "checks": checks,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--M", type=int)
    ap.add_argument("--d", type=int)
    ap.add_argument("--verify-d6-threshold", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--out", default=None)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    if args.selftest:
        res = selftest()
    elif args.verify_d6_threshold:
        res = verify_d6_threshold()
    elif args.M is not None or args.d is not None:
        if args.M is None or args.d is None:
            ap.error("--M and --d must be supplied together")
        res = relation(args.M, args.d)
    else:
        res = verify_d6_threshold()

    text = json.dumps(res, indent=2, sort_keys=True)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(text + "\n")
    if not args.quiet:
        print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
