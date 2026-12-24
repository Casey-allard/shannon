#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 13 — Door 2 (Bitwise U_lowe_K6..K8 + Z/256Z C_7^5).

Checks exact pairwise independence in C_7^5 (zero conflicts, all distinct, all coords in 0..6)
and verifies every best witness size & metadata in door2_results.json.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

RES_PATH = Path(__file__).resolve().parent.parent / "door2_lower_bitwise" / "door2_results.json"


def check_c7_5_is(coords: list[list[int]]) -> tuple[bool, int, int]:
    pts = [tuple(int(x) for x in p) for p in coords]
    if any(len(p) != 5 or any(x < 0 or x >= 7 for x in p) for p in pts):
        return False, -1, len(pts)
    if len(set(pts)) != len(pts):
        return False, -2, len(pts)
    bad = 0
    m = len(pts)
    for i in range(m):
        a = pts[i]
        for j in range(i + 1, m):
            b = pts[j]
            if all(((a[k] - b[k]) % 7) in (0, 1, 6) for k in range(5)):
                bad += 1
    return bad == 0, bad, m


def main() -> int:
    failed: list[str] = []

    def check(label: str, cond: bool, detail: str = ""):
        print(f"[{'PASS' if cond else 'FAIL'}] {label}" + (f" ({detail})" if detail else ""))
        if not cond:
            failed.append(f"{label}: {detail}")

    data = json.loads(RES_PATH.read_text())

    # 1. Bit-sliced U_lowe_K6/K7/K8
    expected_n = {"U_lowe_K6": 1946, "U_lowe_K7": 2266, "U_lowe_K8": 2583}
    for g in data["bitsliced"]["graphs"]:
        ok, bad, m = check_c7_5_is(g["best_coords"])
        check(
            f"bitsliced:{g['graph']}",
            ok and bad == 0 and m == g["best_size"] and g["n"] == expected_n[g["graph"]] and m >= 367,
            f"n={g['n']}, best={m}, bad={bad}, kicks={g['total_kicks']}, s23={g['swaps_23_hits']}",
        )

    # 2. CP-SAT 32w U_lowe_K6 >= 368
    cp = data["cpsat_k6_32w"]
    check("cpsat_k6_32w:meta", cp["n"] == 1946 and cp["V6_size"] == 304 and cp["n_cliques"] == 12144 and cp["workers"] == 32,
          f"status={cp['status']}, cliques={cp['n_cliques']}, conflicts={cp['conflicts']}")
    if cp.get("found_368"):
        ok, bad, m = check_c7_5_is(cp["coords"])
        check("cpsat_k6_32w:witness_368", ok and m >= 368, f"size={m}, bad={bad}")

    # 3. Z/256Z full C_7^5 scout
    z = data["z256_c7d5"]
    ok, bad, m = check_c7_5_is(z["best_coords"])
    check(
        "z256_c7d5:witness",
        ok and bad == 0 and m == z["best_size"] and z["n"] == 16807 and m >= 367,
        f"best={m}, bad={bad}, kicks={z['total_kicks']}",
    )

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
