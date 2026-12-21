#!/usr/bin/env python3
"""Exact-arithmetic check of the C7 lower-bound hierarchy constants.

Reads the defining equations from the read-only ShannonC7 sources, verifies that
the 14 denominators are all 10^15, verifies the 13 strict adjacent inequalities,
and verifies the complement C7 lower-bound comparisons including Stage20Records.
Run with: python3 -B -W error verify_arithmetic.py
"""
from __future__ import annotations

import re
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "ShannonC7").is_dir())
LEAN = ROOT / "ShannonC7"

CHAIN = [
    ("frontier", "FrontierLower.lean", "c7_lower_num", "c7_lower_den"),
    ("portfolio", "PortfolioLower.lean", "c7_portfolio_num", "c7_portfolio_den"),
    ("tandon_m1", "TandonLower.lean", "c7_lower_num_m1", "c7_lower_den_m1"),
    ("parity_peak", "ParityPeakLower.lean", "c7_lower_num_parity_peak", "c7_lower_den_parity_peak"),
    ("w2b", "W2BLower.lean", "c7_lower_num_w2b", "c7_lower_den_w2b"),
    ("s3b", "S3bJ45Lower.lean", "c7_lower_num_s3b", "c7_lower_den_s3b"),
    ("w18", "Wave18Lower.lean", "c7_lower_num_w18", "c7_lower_den_w18"),
    ("w20", "Wave20Lower.lean", "c7_lower_num_w20", "c7_lower_den_w20"),
    ("w21", "Wave21Lower.lean", "c7_lower_num_w21", "c7_lower_den_w21"),
    ("w22", "Wave22Lower.lean", "c7_lower_num_w22", "c7_lower_den_w22"),
    ("w23", "Wave23Lower.lean", "c7_lower_num_w23", "c7_lower_den_w23"),
    ("w24", "Wave24Lower.lean", "c7_lower_num_w24", "c7_lower_den_w24"),
    ("w25", "Wave25Lower.lean", "c7_lower_num_w25", "c7_lower_den_w25"),
    ("w26", "Wave26Lower.lean", "c7_lower_num_w26", "c7_lower_den_w26"),
]

COMPLEMENT = [
    ("compl_frontier", "ComplementLower.lean", "c7_compl_lower_num", "c7_compl_lower_den"),
    ("compl_s20", "Stage20Records.lean", "c7_compl_lower_num_s20", "c7_compl_lower_den_s20"),
]


def read_nat(module_file: str, name: str) -> int:
    text = (LEAN / module_file).read_text(encoding="utf-8")
    m = re.search(rf"^def {re.escape(name)}\s*:\s*ℕ\s*:=\s*(\d+)\s*$", text, re.M)
    if not m:
        raise AssertionError(f"definition {name} not found in {module_file}")
    return int(m.group(1))


def main() -> None:
    values: list[tuple[str, int, int]] = []
    for label, module_file, n_name, d_name in CHAIN:
        num = read_nat(module_file, n_name)
        den = read_nat(module_file, d_name)
        assert den == 10**15, (label, den)
        values.append((label, num, den))
        print(f"{label:12s} {n_name} = {num}  {d_name} = {den}  ~ {num / den:.12f}")

    print("\nstrict adjacent chain checks (cross-multiplied, exact integers):")
    for (l1, n1, d1), (l2, n2, d2) in zip(values, values[1:]):
        assert n1 * d2 < n2 * d1, (l1, l2, n1 * d2, n2 * d1)
        print(f"  PASS {l1:12s} < {l2:12s}   (delta_num = {n2 - n1})")

    # All 14 numerator values are strictly increasing (denominators equal).
    nums = [n for _, n, _ in values]
    assert nums == sorted(nums) and len(set(nums)) == len(nums)

    comp: dict[str, tuple[int, int]] = {}
    print("\ncomplement comparisons:")
    for label, module_file, n_name, d_name in COMPLEMENT:
        num = read_nat(module_file, n_name)
        den = read_nat(module_file, d_name)
        assert den == 10**15, (label, den)
        comp[label] = (num, den)
        print(f"{label:14s} {n_name} = {num}  {d_name} = {den}  ~ {num / den:.12f}")

    bn, bd = comp["compl_frontier"]
    sn, sd = comp["compl_s20"]
    # Stage20 strict improvement over ComplementLower baseline.
    assert bn * sd < sn * bd
    print(f"  PASS compl_frontier < compl_s20  (delta_num = {sn - bn})")
    # Rational brackets for s20.
    assert 2 * sd < sn
    assert sn < 206 * sd // 100
    assert sn < 21 * sd // 10
    print("  PASS 2 < 2056599295491104/10^15 < 2.06")
    # Complement lower bound stays below every C7 lower-bound value.
    fn, fd = values[0][1], values[0][2]
    assert sn * fd < fn * sd
    print("  PASS compl_s20 < frontier (the complement bound is a separate graph)")
    # Exact root comparisons recorded in ComplementLower/Main: 17^(1/4), 35^(1/5) < s20.
    assert 17 * sd**4 < sn**4
    assert 35 * sd**5 < sn**5
    print("  PASS 17^(1/4) < compl_s20 and 35^(1/5) < compl_s20")

    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
