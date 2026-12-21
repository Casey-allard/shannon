#!/usr/bin/env python3
"""Independent exact integer-threshold audit for the certified lower bound.

Baseline (exact decimal): b = 3.2588407547461085 = p/q (Fraction).

For integers M and d >= 1:
    M > b^d  <=>  M*q^d - p^d > 0            (exact integer arithmetic)
    M^(1/d) < b  <=>  M*q^d - p^d < 0        (exact integer arithmetic)

The least integer M with M > b^d is floor(b^d) + 1 = p^d // q^d + 1,
provided p^d % q^d != 0.  Everything below is checked with Python stdlib only
(Fraction / big-int powers).  Decimal is used solely for display; every
printed root digit comes from an exact integer nth-root binary search of
floor(10^s * M^(1/d)), with a verified truncation error < 10^-s.

Run with:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_thresholds.py
"""

from __future__ import annotations

import hashlib
import re
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

BASELINE_STR = "3.2588407547461085"
EXPECTED_THRESHOLDS = {
    7: 3904,
    8: 12721,
    9: 41455,
    10: 135093,
    11: 440246,
    12: 1434689,
}
# Values as printed in TARGETS.md (12 decimal places).
EXPECTED_TABLE_ROOTS = {
    7: "3.258913474021",
    8: "3.258855894815",
    9: "3.258847982729",
    10: "3.258841848016",
    11: "3.258841362307",
    12: "3.258840818218",
}
BELOW_BASELINE_CORRECTIONS = {8: 12566, 9: 40948}
BELOW_STATED_ROOTS_8DP = {8: "3.25386576", 9: "3.25439527"}
ABOVE_NONMINIMAL = {11: 440247, 12: 1434696}
D10_SEED = 134705
D10_SHORTFALL_CLAIMED = 388
OTHER_SEEDS = {8: 12143, 9: 39636, 10: 134705}

ROOT = Path(__file__).resolve().parents[5]
TARGETS_PATH = ROOT / "TARGETS.md"
BRIEF_PATH = ROOT / "COMMON_BRIEF.md"

CHECKS = 0


def check(condition: bool, message: str) -> None:
    global CHECKS
    if not condition:
        raise AssertionError(message)
    CHECKS += 1


def integer_nth_root(n: int, d: int) -> int:
    """Exact floor(n ** (1/d)) for n >= 0, d >= 2, via integer binary search."""
    if n < 0 or d < 1:
        raise ValueError("domain error")
    if d == 1 or n < 2:
        return n
    hi = 1 << ((n.bit_length() + d - 1) // d)
    lo = 0
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**d <= n:
            lo = mid
        else:
            hi = mid
    if not (lo**d <= n < (lo + 1) ** d):
        raise AssertionError("integer_nth_root bracket failure")
    return lo


def format_scaled(k: int, digits: int) -> str:
    """Format k / 10**digits exactly as a fixed-point decimal string."""
    if digits == 0:
        return str(k)
    s = str(k)
    if len(s) <= digits:
        s = "0" * (digits - len(s) + 1) + s
    return s[:-digits] + "." + s[-digits:]


def root_trunc_string(m: int, d: int, digits: int) -> str:
    """First `digits` decimal digits of m^(1/d), truncated (error <10^-digits)."""
    scaled = integer_nth_root(m * (10 ** (d * digits)), d)
    return format_scaled(scaled, digits)


def root_round_string(m: int, d: int, digits: int) -> str:
    """m^(1/d) correctly rounded (half up) to `digits` decimal places, exactly."""
    base = m * (10 ** (d * digits))
    kept = integer_nth_root(base, d)
    # Compare root*10^digits with kept + 1/2:
    #   (m*10^(d*digits))^(1/d) >= kept + 1/2
    #   <=> m*10^(d*digits) * 2^d >= (2*kept + 1)^d.
    if base * (2**d) >= (2 * kept + 1) ** d:
        kept += 1
    return format_scaled(kept, digits)


def power_relation(m: int, d: int, p: int, q: int) -> int:
    """Sign of m - (p/q)^d, exactly: sign of m*q^d - p^d."""
    val = m * (q**d) - (p**d)
    return (val > 0) - (val < 0)


def decimal_power(p: int, q: int, d: int, precision: int = 110) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = precision
        return (Decimal(p) / Decimal(q)) ** d


def decimal_delta(root_str: str, precision: int = 110) -> Decimal:
    """root_str - baseline, to ~precision digits given root_str truncated."""
    with localcontext() as ctx:
        ctx.prec = precision
        return Decimal(root_str) - Decimal(BASELINE_STR)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_targets_table(text: str) -> dict[int, tuple[int, str]]:
    pattern = re.compile(
        r"^\|\s*(\d+)\s*\|\s*\*\*([\d,]+)\*\*\s*\|\s*([0-9.]+)\s*\|\s*$",
        re.MULTILINE,
    )
    rows: dict[int, tuple[int, str]] = {}
    for match in pattern.finditer(text):
        rows[int(match.group(1))] = (
            int(match.group(2).replace(",", "")),
            match.group(3),
        )
    return rows


def main() -> int:
    baseline = Fraction(BASELINE_STR)
    p, q = baseline.numerator, baseline.denominator
    check(Fraction(p, q) == baseline, "baseline Fraction round-trip")
    check("." in BASELINE_STR and BASELINE_STR == "3.2588407547461085", "baseline string")

    targets_text = TARGETS_PATH.read_text(encoding="utf-8")
    brief_text = BRIEF_PATH.read_text(encoding="utf-8")

    print("=" * 78)
    print("INDEPENDENT EXACT INTEGER-THRESHOLD AUDIT (qd-p6-w18, Pod 6)")
    print("=" * 78)
    print(f"Python: {sys.version.split()[0]}")
    print(f"Exact baseline b = {BASELINE_STR}")
    print(f"  reduced Fraction p/q = {p}/{q}")
    print(f"TARGETS.md   sha256 = {sha256_file(TARGETS_PATH)}")
    print(f"COMMON_BRIEF.md sha256 = {sha256_file(BRIEF_PATH)}")
    check(pow(p, 0) == 1 and q > 0, "positive denominator")

    # ---------- parse and validate the TARGETS.md threshold table ----------
    table = parse_targets_table(targets_text)
    check(set(EXPECTED_THRESHOLDS) <= set(table), "all d=7..12 rows present in TARGETS.md")
    print("\nParameters from TARGETS.md table (must match exact arithmetic):")
    for d, expected_m in EXPECTED_THRESHOLDS.items():
        listed_m, listed_root = table[d]
        check(listed_m == expected_m, f"TARGETS.md M for d={d} equals {expected_m}")
        check(listed_root == EXPECTED_TABLE_ROOTS[d], f"TARGETS.md root for d={d} string")
    print("  table rows parsed and match expected M and 12-digit root strings.")

    # ---------- exact least M > b^d for d = 7..12 ----------
    print("\n" + "-" * 78)
    print("A. LEAST INTEGER M WITH M > b^d  (d = 7..12), exact integer brackets")
    print("-" * 78)
    for d, expected_m in EXPECTED_THRESHOLDS.items():
        P, Q = p**d, q**d
        floor_bd, rem = divmod(P, Q)
        check(rem != 0, f"b^{d} is not an integer")
        least_m = floor_bd + 1

        # Exact bracket: (M-1)*q^d <= p^d < M*q^d, both strict here.
        check((least_m - 1) * Q < P, f"d={d}: (M-1) < b^d strictly")
        check(P < least_m * Q, f"d={d}: b^d < M strictly")
        check(least_m == expected_m, f"d={d}: least M equals expected {expected_m}")
        # Verify M-1 does NOT beat the baseline, and M does.
        check(power_relation(least_m - 1, d, p, q) == -1, f"d={d}: (M-1)^(1/d) < b")
        check(power_relation(least_m, d, p, q) == +1, f"d={d}: M^(1/d) > b")

        bd_dec = decimal_power(p, q, d)
        bd_str = format(bd_dec, ".30f")
        root50 = root_trunc_string(least_m, d, 50)
        root_round12 = root_round_string(least_m, d, 12)
        check(root_round12 == table[d][1], f"d={d}: 12-dp rounding matches TARGETS.md")
        # Root digit bracket: root50 <= M^(1/d) < root50 + 10^-50.
        scaled50 = int(root50.replace(".", ""))
        check(
            scaled50**d <= least_m * 10 ** (50 * d) < (scaled50 + 1) ** d,
            f"d={d}: 50-digit root bracket exact",
        )
        delta = decimal_delta(root50, precision=100)
        check(delta > 0, f"d={d}: root exceeds baseline")
        print(f"d={d:2d}: floor(b^d)={floor_bd}  least M={least_m}  (M-1 root < b < M root)")
        print(f"      b^d              = {bd_str[:60]}...")
        print(f"      M^(1/d) [trunc]  = {root50}  (error < 1e-50)")
        print(f"      M^(1/d) rounded12= {root_round12}  (TARGETS.md lists {table[d][1]})")
        print(f"      root - baseline  = {delta:+.30E}")
        print(f"      TARGETS.md listed root verified: {table[d][1] == root_round12}")
        print(f"      exact check: ({least_m}-1)^(1/{d}) < b < {least_m}^(1/{d})  PASS")

    # ---------- d10 M=134705 seed and 388 shortfall ----------
    print("\n" + "-" * 78)
    print("B. d10 M=134705 SEED IS BELOW BASELINE; SHORTFALL IN M IS 388")
    print("-" * 78)
    check(D10_SEED == 134705, "d10 seed value")
    check(str(D10_SEED) in targets_text and "388" in targets_text, "TARGETS.md states 134705 and 388 short")
    q_pow_10, p_pow_10 = q**10, p**10
    check(D10_SEED * q_pow_10 < p_pow_10, "134705 < b^10 strictly")
    check(power_relation(D10_SEED, 10, p, q) == -1, "134705^(1/10) < b")
    diff_short = EXPECTED_THRESHOLDS[10] - D10_SEED
    check(diff_short == D10_SHORTFALL_CLAIMED == 388, "135093 - 134705 == 388")
    root_seed = root_trunc_string(D10_SEED, 10, 50)
    root_seed_8 = root_round_string(D10_SEED, 10, 8)
    delta_seed = decimal_delta(root_seed, precision=100)
    check(delta_seed < 0, "d10 seed root below baseline")
    bd10 = decimal_power(p, q, 10)
    with localcontext() as ctx:
        ctx.prec = 100
        bd10_minus_seed = bd10 - Decimal(D10_SEED)
    print(f"b^10                     = {bd10:.30f}")
    print(f"134705^(1/10) [trunc 50] = {root_seed}")
    print(f"134705^(1/10) rounded 8  = {root_seed_8}")
    print(f"root - baseline          = {delta_seed:+.30E}")
    print(f"b^10 - 134705            = {bd10_minus_seed:.30f}")
    print(f"threshold 135093 - 134705= {diff_short}   (matches brief's '388 short' PASS)")
    print("134705 < b^10 (exact integer: 134705*q^10 < p^10)          PASS")

    # ---------- corrections: 12566^(1/8), 40948^(1/9) below baseline ----------
    print("\n" + "-" * 78)
    print("C. CORRECTION CHECK: 12566^(1/8) AND 40948^(1/9) ARE BELOW BASELINE")
    print("-" * 78)
    for token in ["12566^(1/8)=3.25386576", "40948^(1/9)=3.25439527"]:
        check(token in targets_text, f"TARGETS.md states {token}")
    for d, seed in BELOW_BASELINE_CORRECTIONS.items():
        Q, P = q**d, p**d
        check(seed * Q < P, f"{seed} < b^{d} strictly")
        check(power_relation(seed, d, p, q) == -1, f"{seed}^(1/{d}) < b")
        check(seed < EXPECTED_THRESHOLDS[d], f"{seed} below threshold {EXPECTED_THRESHOLDS[d]}")
        short = EXPECTED_THRESHOLDS[d] - seed
        root50 = root_trunc_string(seed, d, 50)
        root8 = root_round_string(seed, d, 8)
        root12 = root_round_string(seed, d, 12)
        check(root8 == BELOW_STATED_ROOTS_8DP[d], f"{seed}^(1/{d}) rounds to stated 8-dp root")
        delta = decimal_delta(root50, precision=100)
        check(delta < 0, f"{seed}^(1/{d}) delta below baseline")
        print(f"d={d:2d}: {seed}^(1/{d}) [trunc 50] = {root50}")
        print(f"      rounded8 = {root8} (TARGETS.md states {BELOW_STATED_ROOTS_8DP[d]})")
        print(f"      rounded12= {root12}")
        print(f"      root - baseline = {delta:+.30E}  (< 0 PASS)")
        print(f"      exact: {seed} < b^{d}; M short of threshold {EXPECTED_THRESHOLDS[d]} by {short}")

    # ---------- non-minimal above-baseline values d11=440247, d12=1434696 ----------
    print("\n" + "-" * 78)
    print("D. BRIEF'S d11=440247 / d12=1434696 DO BEAT BASELINE (NON-MINIMAL)")
    print("-" * 78)
    check("440247" in brief_text and "1434696" in brief_text, "COMMON_BRIEF.md states 440247 and 1434696")
    for d, m_val in ABOVE_NONMINIMAL.items():
        check(power_relation(m_val, d, p, q) == +1, f"{m_val}^(1/{d}) > b")
        check(m_val > EXPECTED_THRESHOLDS[d], f"{m_val} above minimal threshold")
        root30 = root_trunc_string(m_val, d, 30)
        root12 = root_round_string(m_val, d, 12)
        delta = decimal_delta(root_trunc_string(m_val, d, 50), precision=100)
        print(f"d={d:2d}: {m_val} > minimal {EXPECTED_THRESHOLDS[d]} by +{m_val - EXPECTED_THRESHOLDS[d]}")
        print(f"      {m_val}^(1/{d}) [trunc 30] = {root30}")
        print(f"      rounded12 = {root12}; root - baseline = {delta:+.30E} (> 0 PASS)")

    # ---------- other known starting points are below baseline ----------
    print("\n" + "-" * 78)
    print("E. OTHER LISTED STARTING POINTS ARE BELOW BASELINE")
    print("-" * 78)
    for d, seed in OTHER_SEEDS.items():
        if (d, seed) == (10, D10_SEED):
            continue
        relation = power_relation(seed, d, p, q)
        check(relation == -1, f"starting point d={d} M={seed} below baseline")
        root20 = root_trunc_string(seed, d, 20)
        delta = decimal_delta(root_trunc_string(seed, d, 50), precision=100)
        print(f"d={d:2d} M={seed}: root [trunc 20] = {root20}; root - baseline = {delta:+.18E}")
        print(f"      shortfall to minimal threshold {EXPECTED_THRESHOLDS[d]}: {EXPECTED_THRESHOLDS[d] - seed}")

    print("\n" + "=" * 78)
    print(f"RESULT: ALL {CHECKS} EXACT/RATIONAL ASSERTIONS PASSED.")
    print("SUMMARY THRESHOLDS: " + ", ".join(f"d{d}={EXPECTED_THRESHOLDS[d]}" for d in EXPECTED_THRESHOLDS))
    print("CORRECTION CONFIRMED: 12566^(1/8) and 40948^(1/9) are below baseline.")
    print("D10 CONFIRMED: 134705^(1/10) is below baseline; 135093 - 134705 = 388.")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
