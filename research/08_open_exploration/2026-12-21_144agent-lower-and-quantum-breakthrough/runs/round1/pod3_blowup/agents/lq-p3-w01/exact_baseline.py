#!/usr/bin/env python3
"""Exact baseline / vartheta threshold comparator for Pod 3, agent lq-p3-w01.

Baseline (certified audited d=700 checkpoint):
    B = 32588407547461085 / 10**16 = 3.2588407547461085 exactly as a rational.

For any positive integers M, d, the baseline comparison is PURE INTEGER:

        M > B**d   <==>   M * 10**(16*d) > 32588407547461085**d

No decimal/float arithmetic is used for this decision.

Auxiliary check (DISPLAY ONLY, never used for a record claim): vartheta(C7) =
7*cos(pi/7)/(1+cos(pi/7)).  We bracket c = 2*cos(pi/7), the unique root of
x**3 - x**2 - 2x + 1 in (1, 2), by exact dyadic rationals L/2**k < c < H/2**k,
then vartheta in [7L/(2**(k+1)+L), 7H/(2**(k+1)+H)].  Raising the exact rational
interval endpoints to the d-th power certifies M > vartheta**d (or its negation)
with exact Fraction/integer arithmetic; the interval is refined until the
decision is unambiguous.  Decimal strings are emitted for display only.

CLI examples
-----------
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      exact_baseline.py --M 368 --d 5
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      exact_baseline.py --table --dmin 4 --dmax 20 --json
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      exact_baseline.py --selftest
"""
from __future__ import annotations

import argparse
import json
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN, localcontext
from fractions import Fraction

BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10**16
BASELINE_DECIMAL = "3.2588407547461085"
VARTHETA_FORMULA = "7*cos(pi/7)/(1+cos(pi/7))"


def validate_M_d(M: int, d: int) -> None:
    if not isinstance(M, int) or isinstance(M, bool) or M <= 0:
        raise ValueError(f"M must be a positive integer, got {M!r}")
    if not isinstance(d, int) or isinstance(d, bool) or d <= 0:
        raise ValueError(f"d must be a positive integer, got {d!r}")


# ---------------------------------------------------------------------------
# Pure-integer baseline comparison
# ---------------------------------------------------------------------------
def baseline_lhs_rhs(M: int, d: int) -> tuple[int, int]:
    """Return (M*10**(16d), 32588407547461085**d)."""
    validate_M_d(M, d)
    return M * (BASELINE_DEN**d), BASELINE_NUM**d


def beats_baseline(M: int, d: int) -> bool:
    """Exact pure-integer decision of M > B**d."""
    lhs, rhs = baseline_lhs_rhs(M, d)
    return lhs > rhs


def baseline_floor_pow(d: int) -> int:
    """Exact floor(B**d) = floor(num**d / den**d)."""
    if not isinstance(d, int) or isinstance(d, bool) or d <= 0:
        raise ValueError(f"d must be a positive integer, got {d!r}")
    return (BASELINE_NUM**d) // (BASELINE_DEN**d)


def baseline_min_M(d: int) -> int:
    """Least positive integer M with M > B**d (pure integer)."""
    return baseline_floor_pow(d) + 1


def baseline_relation(M: int, d: int) -> dict:
    lhs, rhs = baseline_lhs_rhs(M, d)
    beats = lhs > rhs
    rel = ">" if beats else ("=" if lhs == rhs else "<=")
    return {
        "M": M,
        "d": d,
        "baseline": f"{BASELINE_NUM}/{BASELINE_DEN}",
        "baseline_decimal": BASELINE_DECIMAL,
        "exact_inequality": f"{M}*10^(16*{d}) {rel} {BASELINE_NUM}^{d}",
        "lhs": str(lhs),
        "rhs": str(rhs),
        "comparison": (1 if beats else (0 if lhs == rhs else -1)),
        "beats_baseline": beats,
        "floor_B_pow_d": baseline_floor_pow(d),
        "min_M_to_beat_baseline": baseline_min_M(d),
        "M_minus_min_M": M - baseline_min_M(d),
        "margin_lhs_minus_rhs": str(lhs - rhs),
    }


# ---------------------------------------------------------------------------
# Exact algebraic bracket for vartheta(C7) (auxiliary / display only)
# ---------------------------------------------------------------------------
def _f_c_sign(mid: int, k: int) -> int:
    """Sign of f(mid/2**k) * 2**(3k) for f(x)=x^3-x^2-2x+1 (exact integer)."""
    t = k
    return (
        mid**3
        - (mid**2) * (1 << t)
        - 2 * mid * (1 << (2 * t))
        + (1 << (3 * t))
    )


def c_endpoints(bits: int) -> tuple[int, int, int]:
    """Dyadic bracket L < c*2**bits < H for c = 2*cos(pi/7).

    c is the unique root of f(x)=x^3-x^2-2x+1 in (1,2); f(1)=-1<0, f(2)=1>0
    and f is strictly increasing on [1.5,2] (f'(x)=3x^2-2x-2 > 0 there).
    """
    if bits < 1:
        raise ValueError("bits must be >= 1")
    L, H, k = 1, 2, 0  # c in (L/2**k, H/2**k)
    for _ in range(bits):
        t = k + 1
        L2, H2 = L << 1, H << 1
        mid = L + H  # midpoint at denominator 2**t
        if _f_c_sign(mid, t) < 0:
            L, H = mid, H2
        elif _f_c_sign(mid, t) > 0:
            L, H = L2, mid
        else:  # impossible for this cubic (rational-root theorem), kept for safety
            L = H = mid
        k = t
    return L, H, k


def vartheta_rational_interval(bits: int) -> tuple[Fraction, Fraction]:
    """Exact rationals t_lo, t_hi with t_lo < vartheta < t_hi."""
    L, H, k = c_endpoints(bits)
    den = 1 << (k + 1)
    t_lo = Fraction(7 * L, den + L)
    t_hi = Fraction(7 * H, den + H)
    return t_lo, t_hi


def vartheta_compare(M: int, d: int, start_bits: int = 128) -> dict:
    """Exact decision of M > vartheta(C7)**d using rational interval bounds.

    Returns dict with decision and the certified bracket.  Refines the bracket
    geometrically until the interval M is compared against excludes M.  This is
    an AUXILIARY check (vartheta is not the exact integer baseline).
    """
    validate_M_d(M, d)
    bits = start_bits
    while True:
        t_lo, t_hi = vartheta_rational_interval(bits)
        lo_pow = t_lo**d
        hi_pow = t_hi**d
        if M <= lo_pow:
            beats = False
            relation = "<="
            break
        if M >= hi_pow:
            beats = True
            relation = ">"
            break
        bits *= 2
        if bits > 1 << 16:  # defensive; M == vartheta**d is impossible (irrational)
            raise ArithmeticError(
                f"vartheta interval did not separate M={M}, d={d} at bits={bits}"
            )
    return {
        "M": M,
        "d": d,
        "vartheta_formula": VARTHETA_FORMULA,
        "comparison": (1 if beats else -1),
        "relation": relation,
        "beats_vartheta": beats,
        "exact_interval_test": (
            f"M <= ({t_lo})^d" if not beats else f"M >= ({t_hi})^d"
        ),
        "bracket_bits": bits,
        "vartheta_lo_rational": f"{t_lo.numerator}/{t_lo.denominator}",
        "vartheta_hi_rational": f"{t_hi.numerator}/{t_hi.denominator}",
        "note": "auxiliary certified algebraic check; baseline decision is pure integer",
    }


def vartheta_floor_pow(d: int, start_bits: int = 128) -> dict:
    """Exact floor(vartheta**d) and least integer M > vartheta**d."""
    bits = start_bits
    while True:
        t_lo, t_hi = vartheta_rational_interval(bits)
        lo_pow = t_lo**d
        hi_pow = t_hi**d
        a = lo_pow.numerator // lo_pow.denominator
        b = hi_pow.numerator // hi_pow.denominator
        if a == b:
            # a <= t_lo^d <= vartheta^d < t_hi^d < a+1  (strict below a+1)
            M = a + 1
            # verification via interval comparator
            dec = vartheta_compare(M, d, start_bits=bits)
            dec_prev = vartheta_compare(M - 1, d, start_bits=bits) if M - 1 > 0 else None
            return {
                "d": d,
                "floor_vartheta_pow_d": a,
                "min_M_to_beat_vartheta": M,
                "bracket_bits": bits,
                "min_M_beats_vartheta": dec["beats_vartheta"],
                "prev_M_beats_vartheta": (
                    dec_prev["beats_vartheta"] if dec_prev is not None else False
                ),
                "certified": bool(
                    dec["beats_vartheta"]
                    and (dec_prev is None or not dec_prev["beats_vartheta"])
                ),
            }
        bits *= 2
        if bits > 1 << 16:
            raise ArithmeticError(f"could not floor vartheta**{d}")


# ---------------------------------------------------------------------------
# Display helpers (DECIMAL, DISPLAY ONLY)
# ---------------------------------------------------------------------------
def decimal_root_str(M: int, d: int, digits: int = 80) -> str:
    """80-digit Decimal display root M**(1/d); never used for comparisons."""
    validate_M_d(M, d)
    with localcontext() as ctx:
        ctx.prec = digits + 40
        x = (Decimal(M).ln() / Decimal(d)).exp()
        q = x.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_EVEN)
        return format(q, "f")


def vartheta_display(digits: int = 80, bits: int = 400) -> dict:
    """Display-only 80-digit vartheta and certified Decimal bracket."""
    t_lo, t_hi = vartheta_rational_interval(bits)
    mid = (t_lo + t_hi) / 2
    with localcontext() as ctx:
        ctx.prec = digits + 60
        lo_d = Decimal(t_lo.numerator) / Decimal(t_lo.denominator)
        hi_d = Decimal(t_hi.numerator) / Decimal(t_hi.denominator)
        mid_d = Decimal(mid.numerator) / Decimal(mid.denominator)
        quantum = Decimal(1).scaleb(-digits)
        lo_q = lo_d.quantize(quantum, rounding=ROUND_FLOOR)
        hi_q = hi_d.quantize(quantum, rounding=ROUND_CEILING)
        mid_q = mid_d.quantize(quantum, rounding=ROUND_HALF_EVEN)
        return {
            "digits": digits,
            "mid_display": format(mid_q, "f"),
            "certified_decimal_lower": format(lo_q, "f"),
            "certified_decimal_upper": format(hi_q, "f"),
            "bracket_bits": bits,
            "note": "display/auxiliary only; exact comparisons use rational endpoints",
        }


# ---------------------------------------------------------------------------
# Table d = dmin..dmax
# ---------------------------------------------------------------------------
def build_table(dmin: int = 4, dmax: int = 20, ver: bool = True) -> dict:
    if dmin < 1 or dmax < dmin:
        raise ValueError("require 1 <= dmin <= dmax")
    rows = []
    for d in range(dmin, dmax + 1):
        floor_b = baseline_floor_pow(d)
        m_min = floor_b + 1
        # exact integer checks for minimality (no floats anywhere)
        lhs_min, rhs = baseline_lhs_rhs(m_min, d)
        lhs_prev, _ = baseline_lhs_rhs(m_min - 1, d)
        row = {
            "d": d,
            "floor_B_pow_d": floor_b,
            "min_M_to_beat_baseline": m_min,
            "exact_integer_test": {
                "M_min_lhs": str(lhs_min),
                "rhs": str(rhs),
                "M_min_beats": bool(lhs_min > rhs),
                "M_prev_beats": bool(lhs_prev > rhs),
                "minimality_certified": bool(lhs_min > rhs and not (lhs_prev > rhs)),
            },
            "root_80_of_min_M": decimal_root_str(m_min, d, 80),
        }
        if ver:
            vf = vartheta_floor_pow(d)
            row["vartheta_aux"] = {
                "floor_vartheta_pow_d": vf["floor_vartheta_pow_d"],
                "min_M_to_beat_vartheta": vf["min_M_to_beat_vartheta"],
                "min_M_beats_vartheta_certified": vf["certified"],
                "root_80_of_vartheta_min_M": decimal_root_str(
                    vf["min_M_to_beat_vartheta"], d, 80
                ),
                "baseline_min_M_beats_vartheta": vartheta_compare(m_min, d)[
                    "beats_vartheta"
                ],
            }
        rows.append(row)
    out = {
        "baseline": {
            "fraction": f"{BASELINE_NUM}/{BASELINE_DEN}",
            "decimal": BASELINE_DECIMAL,
            "definition": "audited d=700 lower checkpoint Theta(C7) >= 3.2588407547461085",
        },
        "vartheta_aux": {
            "formula": VARTHETA_FORMULA,
            "decimal80": vartheta_display(80),
            "note": "auxiliary certified algebraic interval; NOT the baseline comparator",
        },
        "dmin": dmin,
        "dmax": dmax,
        "table": rows,
    }
    return out


def table_markdown(tab: dict) -> str:
    lines = [
        "# Exact threshold table (Pod 3, lq-p3-w01)",
        "",
        f"Baseline B = {BASELINE_NUM}/{BASELINE_DEN} = {BASELINE_DECIMAL}.",
        "Exact test: M > B^d iff M*10^(16d) > 32588407547461085^d (pure integer).",
        f"Auxiliary vartheta(C7) = {VARTHETA_FORMULA} (certified rational interval).",
        "Roots are 80-digit Decimal display values only; never used for decisions.",
        "",
        "| d | floor(B^d) | min M beating B | M_min exact test | root_80(M_min^(1/d)) | floor(vartheta^d) (aux) | min M beating vartheta (aux) |",
        "|---:|---:|---:|---|---|---:|---:|",
    ]
    for r in tab["table"]:
        ex = r["exact_integer_test"]
        d = r["d"]
        mM = r["min_M_to_beat_baseline"]
        status = "PASS" if (ex["M_min_beats"] and not ex["M_prev_beats"]) else "FAIL"
        e = (
            f"{status}: {mM}*10^{16*d} > 32588407547461085^{d} = "
            f"{ex['M_min_beats']}; {mM-1}*10^{16*d} > ... = {ex['M_prev_beats']}"
        )
        v = r.get("vartheta_aux", {})
        lines.append(
            f"| {d} | {r['floor_B_pow_d']} | {mM} | {e} | "
            f"{r['root_80_of_min_M']} | "
            f"{v.get('floor_vartheta_pow_d','-')} | {v.get('min_M_to_beat_vartheta','-')} |"
        )
    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------
def selftest() -> dict:
    checks = []

    def chk(name, cond, detail=""):
        checks.append({"name": name, "passed": bool(cond), "detail": str(detail)})
        if not cond:
            raise AssertionError(f"SELFTEST FAILED: {name}: {detail}")

    # Known campaign target thresholds (TARGETS.md / COMMON_BRIEF.md)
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
    }
    for d, expected in known.items():
        got = baseline_min_M(d)
        chk(f"target_min_M_d{d}", got == expected, f"expected {expected}, got {got}")
        chk(
            f"target_min_marginal_d{d}",
            beats_baseline(got, d) and not beats_baseline(got - 1, d),
            f"M={got}",
        )

    # d=4: 108 fails, 113 (not 112) first beats.  d=5: 367 fails, 368 beats.
    chk("d4_M108_fails", not beats_baseline(108, 4))
    chk("d4_M112_fails", not beats_baseline(112, 4))
    chk("d4_M113_beats", beats_baseline(113, 4))
    chk("d5_M367_fails", not beats_baseline(367, 5))
    chk("d5_M368_beats", beats_baseline(368, 5))
    chk("d6_M1118_fails", not beats_baseline(1118, 6))
    chk("d6_M1198_beats", beats_baseline(1198, 6))
    # old intermediate milestones must NOT beat certified baseline
    chk("d6_M1186_fails", not beats_baseline(1186, 6))
    chk("d7_M3865_fails", not beats_baseline(3865, 7))
    chk("d8_M12596_fails", not beats_baseline(12596, 8))
    chk("d8_M12143_fails", not beats_baseline(12143, 8))
    chk("d8_M12721_beats", beats_baseline(12721, 8))

    # Exact rational equality boundary sanity: B^1 = num/den, M=3 fails, M=4 beats
    chk("d1_M3_fails", not beats_baseline(3, 1))
    chk("d1_M4_beats", beats_baseline(4, 1))
    # A hypothetical M = ceil(B^d) when B^d integer should fail strict >,
    # tested via rational threshold on d=1: B*10^16 = num exactly.
    chk("d1_lhs", baseline_lhs_rhs(3, 1) == (3 * 10**16, BASELINE_NUM))

    # Auxiliary vartheta floors from MASTER_OBSTRUCTION_MAP section 6 E3:
    # exact rational floors [3, 11, 36, 121, 401, 1333, 4424] for d=1..7.
    vtheta_floors = {1: 3, 2: 11, 3: 36, 4: 121, 5: 401, 6: 1333, 7: 4424}
    for d, expected in vtheta_floors.items():
        vf = vartheta_floor_pow(d)
        chk(
            f"vartheta_floor_d{d}",
            vf["floor_vartheta_pow_d"] == expected
            and vf["min_M_to_beat_vartheta"] == expected + 1
            and vf["certified"],
            f"expected floor {expected}, got {vf}",
        )
        # monotone threshold: vartheta > B, so min M beating vartheta >= min M beating B
        chk(
            f"vartheta_above_baseline_d{d}",
            vf["min_M_to_beat_vartheta"] >= baseline_min_M(d),
            f"v={vf['min_M_to_beat_vartheta']} b={baseline_min_M(d)}",
        )

    # Interval containment sanity: 3.317667207394095 < vartheta < 3.317667207394096
    t_lo, t_hi = vartheta_rational_interval(200)
    chk("vartheta_lo", t_lo < Fraction(3317667207394096, 10**15), str(float(t_lo)))
    chk("vartheta_hi", t_hi > Fraction(3317667207394095, 10**15), str(float(t_hi)))
    chk("vartheta_above_B", t_lo > Fraction(BASELINE_NUM, BASELINE_DEN))

    # Display root sanity: 368**(1/5) ~ 3.259639438693...
    r = decimal_root_str(368, 5, 80)
    chk("root368_d5", r.startswith("3.2596394386"), r[:30])
    r113 = decimal_root_str(113, 4, 80)
    chk("root113_d4", r113.startswith("3.26039043"), r113[:30])

    return {
        "passed": len(checks),
        "failed": 0,
        "all_passed": True,
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--M", type=int, help="candidate integer size M")
    ap.add_argument("--d", type=int, help="dimension d")
    ap.add_argument("--table", action="store_true", help="build dmin..dmax table")
    ap.add_argument("--dmin", type=int, default=4)
    ap.add_argument("--dmax", type=int, default=20)
    ap.add_argument("--no-vartheta", action="store_true")
    ap.add_argument("--json", action="store_true", help="emit JSON")
    ap.add_argument("--out", help="write output (JSON or Markdown) to this path")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)

    if args.selftest:
        res = selftest()
        text = json.dumps(res, indent=2, sort_keys=True)
        if args.out:
            with open(args.out, "w", encoding="utf-8") as fh:
                fh.write(text + "\n")
        print(text)
        return 0

    if args.M is not None or args.d is not None:
        if args.M is None or args.d is None:
            ap.error("--M and --d must be supplied together")
        validate_M_d(args.M, args.d)
        res = {
            "M": args.M,
            "d": args.d,
            "baseline": baseline_relation(args.M, args.d),
            "root_80_display": decimal_root_str(args.M, args.d, 80),
        }
        if not args.no_vartheta:
            res["vartheta_aux"] = vartheta_compare(args.M, args.d)
            res["vartheta_aux"]["root_80_display"] = decimal_root_str(
                args.M, args.d, 80
            )
        text = json.dumps(res, indent=2, sort_keys=True)
        if args.out:
            with open(args.out, "w", encoding="utf-8") as fh:
                fh.write(text + "\n")
        print(text)
        return 0

    tab = build_table(args.dmin, args.dmax, ver=not args.no_vartheta)
    if args.json:
        text = json.dumps(tab, indent=2, sort_keys=True)
    else:
        text = table_markdown(tab)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(text + ("\n" if not text.endswith("\n") else ""))
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
