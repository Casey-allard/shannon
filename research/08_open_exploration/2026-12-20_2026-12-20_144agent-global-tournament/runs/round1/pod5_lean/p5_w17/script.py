#!/usr/bin/env python3
"""Verify Bucket23SchattenLock.lean compilation, axioms, and exact rationals."""

from __future__ import annotations

import json
import math
import re
import subprocess
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_BIN = "/opt/homebrew/bin/lean"
LEAN_FILE = HERE.parent / "staging" / "Bucket23SchattenLock.lean"
LOG_FILE = HERE / "compile_axiom.log"
OUT_FILE = HERE / "output.json"

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def strip_lean_comments(src: str) -> str:
    """Remove block (/- ... -/) and line (-- ...) comments."""
    src = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    src = re.sub(r"--[^\n]*", "", src)
    return src


def parse_axioms(output: str) -> dict[str, list[str]]:
    axioms: dict[str, list[str]] = {}
    # Lean may wrap axiom lists across multiple lines.
    for m in re.finditer(
        r"'([^']+)'\s+depends on axioms:\s*\[([^\]]*)\]", output, flags=re.DOTALL
    ):
        name = m.group(1)
        raw = [tok.strip() for tok in m.group(2).split(",") if tok.strip()]
        axioms[name] = raw
    return axioms


def main() -> None:
    assert LEAN_FILE.exists(), f"Missing {LEAN_FILE}"
    source = LEAN_FILE.read_text(encoding="utf-8")
    code_only = strip_lean_comments(source)

    banned_hits = {
        tok: len(re.findall(rf"\b{re.escape(tok)}\b", code_only))
        for tok in ["sorry", "admit", "native_decide", "axiom", "import", "unsafe", "partial"]
    }
    assert all(v == 0 for v in banned_hits.values()), f"Banned tokens found: {banned_hits}"

    proc = subprocess.run(
        [LEAN_BIN, str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    combined = (proc.stdout or "") + (proc.stderr or "")
    LOG_FILE.write_text(combined, encoding="utf-8")
    assert proc.returncode == 0, f"Lean failed (exit {proc.returncode}):\n{combined}"

    axioms = parse_axioms(combined)
    assert len(axioms) >= 20, f"Expected >= 20 axiom audit lines, got {len(axioms)}"
    nonstandard = {
        thm: [a for a in ax if a not in ALLOWED_AXIOMS]
        for thm, ax in axioms.items()
        if any(a not in ALLOWED_AXIOMS for a in ax)
    }
    assert not nonstandard, f"Non-standard axioms detected: {nonstandard}"

    # Independent exact Fraction verification of Lean counterexamples and theta bound.
    c7_s = [Fraction(27, 10), Fraction(1, 10), Fraction(1, 10), Fraction(1, 10)]
    c7_sum = sum(c7_s)
    c7_sum_sq = sum(x * x for x in c7_s)
    assert len(c7_s) == 4 and c7_sum_sq == Fraction(732, 100) >= 7
    assert c7_sum == 3 < Fraction(7, 2)
    assert c7_sum * c7_sum == 9 >= 7

    c5_s = [Fraction(9, 4), Fraction(1, 16), Fraction(1, 16)]
    c5_sum = sum(c5_s)
    c5_sum_sq = sum(x * x for x in c5_s)
    assert len(c5_s) == 3 and c5_sum_sq == Fraction(1298, 256) >= 5
    assert c5_sum == Fraction(19, 8) < Fraction(5, 2)
    assert c5_sum * c5_sum == Fraction(361, 64) >= 5

    theta_c7_upper = Fraction(33176672073940955, 10**16)
    assert theta_c7_upper < Fraction(7, 2)

    # Exact spectral-cap comparison against Bucket 23 (exp124) benchmarks.
    # For C_7, k=2, sigma_max <= 2 and sum sigma_j >= 14:
    # 2 * (sum sqrt(sigma_j))^2 >= 14^2 => (sum sqrt(sigma_j)) / 2 >= 7 / sqrt(2).
    k2_cap2_bound = 7.0 / math.sqrt(2.0)
    # Rank-4 block-diag C_7 matrix diag(J_2, J_2, J_2, 1): sv = (2, 2, 2, 1).
    rk4_p05 = 3.0 * math.sqrt(2.0) + 1.0
    rk4_p02 = 3.0 * (2.0**0.2) + 1.0

    # Exact 50-digit theta(C_7) via bisection on minimal polynomial 8c^3 - 4c^2 - 4c + 1 = 0.
    getcontext().prec = 50
    lo, hi = Decimal("0.9"), Decimal("0.91")
    for _ in range(200):
        mid = (lo + hi) / 2
        if 8 * mid**3 - 4 * mid**2 - 4 * mid + 1 < 0:
            lo = mid
        else:
            hi = mid
    c_pi_7 = (lo + hi) / 2
    theta_c7_dec = 7 * c_pi_7 / (1 + c_pi_7)
    theta_c7 = float(theta_c7_dec)
    assert theta_c7_dec < Decimal("3.3176672073940955") < Decimal("3.5")

    result = {
        "lean_version": subprocess.run(
            [LEAN_BIN, "--version"], capture_output=True, text=True, check=True
        ).stdout.strip(),
        "lean_file": "runs/round1/pod5_lean/staging/Bucket23SchattenLock.lean",
        "exit_code": proc.returncode,
        "banned_token_counts": banned_hits,
        "audited_theorem_count": len(axioms),
        "unique_axioms_used": sorted({a for ax in axioms.values() for a in ax}),
        "nonstandard_axioms": nonstandard,
        "axioms_by_theorem": axioms,
        "exact_rational_checks": {
            "c7_counterexample": {
                "s": [str(x) for x in c7_s],
                "count_pos": len(c7_s),
                "ceil_half_7": 4,
                "sum_w_eq_sum_s_sq": str(c7_sum_sq),
                "sum_s_unsquared": str(c7_sum),
                "sum_s_lt_7_halves": bool(c7_sum < Fraction(7, 2)),
                "quasinorm_sq_sum_s": str(c7_sum * c7_sum),
                "quasinorm_ge_7": bool(c7_sum * c7_sum >= 7),
            },
            "c5_counterexample": {
                "s": [str(x) for x in c5_s],
                "count_pos": len(c5_s),
                "ceil_half_5": 3,
                "sum_w_eq_sum_s_sq": str(c5_sum_sq),
                "sum_s_unsquared": str(c5_sum),
                "sum_s_lt_5_halves": bool(c5_sum < Fraction(5, 2)),
                "quasinorm_sq_sum_s": str(c5_sum * c5_sum),
                "quasinorm_ge_5": bool(c5_sum * c5_sum >= 5),
            },
            "theta_c7_exact_float": theta_c7,
            "theta_c7_upper_bracket": str(theta_c7_upper),
            "theta_c7_lt_3p5": True,
        },
        "exp124_comparison_numerical": {
            "c7_k2_cap2_lower_bound_7_over_sqrt2": k2_cap2_bound,
            "c7_rk4_block_diag_J2x3_1_sum_sv_0p5": rk4_p05,
            "c7_rk4_block_diag_J2x3_1_sum_sv_0p2": rk4_p02,
            "c7_lock_n_over_2": 3.5,
        },
    }
    OUT_FILE.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"OK: {len(axioms)} theorems audited, axioms={result['unique_axioms_used']}, exit=0")


if __name__ == "__main__":
    main()
