#!/usr/bin/env python3
"""Independent verification harness for r2_p5_w18 (Bucket35ConstR.lean).

1. Compiles ../staging/Bucket35ConstR.lean standalone with /opt/homebrew/bin/lean.
2. Checks zero external imports, zero forbidden tokens (sorry/admit/native_decide/axiom/unsafe/partial).
3. Verifies every #print axioms line uses only a subset of {propext, Classical.choice, Quot.sound}.
4. Independently recomputes all exact integer / Fraction identities and d=1..7 margins.
5. Writes compile.log, axioms.log, and output.json in the current agent directory.
"""
from __future__ import annotations

import ast
import hashlib
import json
import math
import re
import subprocess
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = (HERE / "../staging/Bucket35ConstR.lean").resolve()
LEAN_BIN = "/opt/homebrew/bin/lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def strip_lean_comments(src: str) -> str:
    """Remove Lean block comments (/- ... -/) and line comments (-- ...)."""
    out: list[str] = []
    i = 0
    n = len(src)
    depth = 0
    while i < n:
        if depth == 0 and src[i : i + 2] == "/-":
            depth = 1
            i += 2
        elif depth > 0 and src[i : i + 2] == "/-":
            depth += 1
            i += 2
        elif depth > 0 and src[i : i + 2] == "-/":
            depth -= 1
            i += 2
        elif depth == 0 and src[i : i + 2] == "--":
            while i < n and src[i] != "\n":
                i += 1
        elif depth == 0:
            out.append(src[i])
            i += 1
        else:
            i += 1
    return "".join(out)


def zrho_mul(x: tuple[int, int, int], y: tuple[int, int, int]) -> tuple[int, int, int]:
    c0 = x[0] * y[0]
    c1 = x[0] * y[1] + x[1] * y[0]
    c2 = x[0] * y[2] + x[1] * y[1] + x[2] * y[0]
    c3 = x[1] * y[2] + x[2] * y[1]
    c4 = x[2] * y[2]
    return (c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4)


def zrho_add(x: tuple[int, int, int], y: tuple[int, int, int]) -> tuple[int, int, int]:
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def zrho_sub(x: tuple[int, int, int], y: tuple[int, int, int]) -> tuple[int, int, int]:
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def zrho_scale(k: int, x: tuple[int, int, int]) -> tuple[int, int, int]:
    return (k * x[0], k * x[1], k * x[2])


def p_hom(p: int, q: int) -> int:
    return p * p * p - p * p * q - 2 * p * q * q + q * q * q


def main() -> None:
    assert LEAN_FILE.exists(), f"Missing {LEAN_FILE}"
    src = LEAN_FILE.read_text(encoding="utf-8")
    code = strip_lean_comments(src)
    line_count = len(src.splitlines())
    byte_count = len(src.encode("utf-8"))
    sha256 = hashlib.sha256(src.encode("utf-8")).hexdigest()

    # Forbidden-token scan on uncommented code
    forbidden_patterns = {
        "import": r"(?m)^\s*import\b",
        "sorry": r"\bsorry\b",
        "admit": r"\badmit\b",
        "native_decide": r"\bnative_decide\b",
        "axiom_decl": r"(?m)^\s*axiom\b",
        "unsafe": r"\bunsafe\b",
        "partial": r"\bpartial\b",
        "implemented_by": r"\bimplemented_by\b",
        "extern": r"@\[extern\b",
    }
    forbidden_hits = {
        name: len(re.findall(pat, code)) for name, pat in forbidden_patterns.items()
    }
    assert all(v == 0 for v in forbidden_hits.values()), f"Forbidden tokens found: {forbidden_hits}"

    # Compile standalone with Lean 4.32.2
    t0 = time.monotonic()
    proc = subprocess.run(
        [LEAN_BIN, str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    compile_seconds = round(time.monotonic() - t0, 4)

    combined = proc.stdout + proc.stderr
    diagnostics = [
        ln for ln in combined.splitlines()
        if ("error:" in ln or "warning:" in ln)
    ]
    compile_log = (
        f"command: {LEAN_BIN} {LEAN_FILE}\n"
        f"exit_code: {proc.returncode}\n"
        f"runtime_seconds: {compile_seconds}\n"
        f"lines: {line_count}\n"
        f"bytes: {byte_count}\n"
        f"sha256: {sha256}\n"
        f"diagnostic_count: {len(diagnostics)}\n"
    )
    if diagnostics:
        compile_log += "\n".join(diagnostics) + "\n"
    (HERE / "compile.log").write_text(compile_log, encoding="utf-8")

    # Parse #print axioms output
    axiom_lines: list[str] = []
    axiom_records: dict[str, list[str]] = {}
    i = 0
    out_lines = combined.splitlines()
    while i < len(out_lines):
        ln = out_lines[i]
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", ln.strip())
        m_some = re.match(r"^'([^']+)' depends on axioms: \[(.*)$", ln.strip())
        if m_none:
            axiom_lines.append(ln.strip())
            axiom_records[m_none.group(1)] = []
            i += 1
        elif m_some:
            decl = m_some.group(1)
            buf = m_some.group(2)
            full_ln = ln.strip()
            while "]" not in buf and i + 1 < len(out_lines):
                i += 1
                buf += " " + out_lines[i].strip()
                full_ln += " " + out_lines[i].strip()
            inner = buf.split("]", 1)[0]
            axs = [tok.strip() for tok in inner.split(",") if tok.strip()]
            axiom_lines.append(full_ln)
            axiom_records[decl] = axs
            i += 1
        else:
            i += 1

    (HERE / "axioms.log").write_text("\n".join(axiom_lines) + "\n", encoding="utf-8")

    assert proc.returncode == 0, f"Lean compile failed (exit {proc.returncode}): {diagnostics[:5]}"
    assert len(diagnostics) == 0, f"Unexpected Lean diagnostics: {diagnostics[:5]}"
    assert len(axiom_records) >= 40, f"Too few axiom records: {len(axiom_records)}"
    bad_axioms = {
        decl: axs for decl, axs in axiom_records.items()
        if not set(axs).issubset(ALLOWED_AXIOMS)
    }
    assert not bad_axioms, f"Disallowed axioms: {bad_axioms}"

    # Independent exact Z[rho] verification
    one = (1, 0, 0)
    rho = (0, 1, 0)
    vartheta = (-1, 6, -2)
    vartheta_bar = (5, 2, -2)
    u1 = (2, 1, -1)
    assert zrho_add(
        zrho_sub(zrho_sub(zrho_mul(zrho_mul(rho, rho), rho), zrho_mul(rho, rho)), zrho_scale(2, rho)),
        one,
    ) == (0, 0, 0)
    assert zrho_mul(zrho_add((2, 0, 0), rho), vartheta) == zrho_scale(7, rho)
    assert zrho_mul(rho, vartheta_bar) == zrho_add(rho, (2, 0, 0))
    assert zrho_mul(vartheta, vartheta_bar) == (7, 0, 0)
    assert zrho_mul(rho, u1) == one
    assert zrho_mul(vartheta, zrho_add(one, zrho_scale(2, u1))) == (7, 0, 0)
    assert zrho_mul(zrho_add((2, 0, 0), rho), zrho_sub((7, 0, 0), zrho_scale(2, vartheta))) == zrho_scale(
        7, zrho_sub((2, 0, 0), rho)
    )
    assert zrho_mul(zrho_add((2, 0, 0), rho), zrho_sub((14, 0, 0), zrho_scale(4, vartheta))) == zrho_scale(
        14, zrho_sub((2, 0, 0), rho)
    )
    assert zrho_mul(zrho_add((2, 0, 0), rho), zrho_sub((7, 0, 0), vartheta)) == (14, 0, 0)

    # Independent exact cleared-denominator sign & enclosure checks
    r_lo, r_hi, r_den, s9 = 18019377358, 18019377359, 10**10, 10**9
    phom_c_lo = p_hom(9, 5)
    phom_c_hi = p_hom(19, 10)
    phom_t_lo = p_hom(r_lo, r_den)
    phom_t_hi = p_hom(r_hi, r_den)
    assert phom_c_lo == -1 and phom_c_hi == 449
    assert phom_t_lo == -20016156930106633288 and phom_t_hi == 393690177063960679279

    th_lo = Fraction(7 * r_lo, 2 * r_den + r_lo)
    th_hi = Fraction(7 * r_hi, 2 * r_den + r_hi)
    f_lo = Fraction(4 * r_lo, 2 * r_den + r_lo)
    f_hi = Fraction(4 * r_hi, 2 * r_den + r_hi)
    r0_lo = th_lo * th_lo / 7
    r0_hi = th_hi * th_hi / 7
    gap_lo = 14 - 4 * th_hi
    gap_hi = 14 - 4 * th_lo

    assert Fraction(3317667207, s9) < th_lo < th_hi < Fraction(3317667208, s9)
    assert Fraction(1895809832, s9) < f_lo < f_hi < Fraction(1895809833, s9) < 2
    assert Fraction(1572416528, s9) < r0_lo < r0_hi < Fraction(1572416529, s9)
    assert Fraction(729331170, s9) < gap_lo < gap_hi < Fraction(729331171, s9)
    assert 4 * 3317667208 < 14 * s9

    # Verify d=1..7 exact cleared-denominator inequality and float summary
    rho_f = 2.0 * math.cos(math.pi / 7.0)
    th_f = 7.0 * rho_f / (2.0 + rho_f)
    per_d = []
    for d in range(1, 8):
        lhs_int = (4 * 3317667208) ** d
        rhs_int = (14 * s9) ** d
        assert lhs_int < rhs_int
        N = 7 ** d
        M = th_f ** d
        mu_r = ((4.0 * th_f) / 7.0) ** d * M
        bound = (2 ** d) * M
        assert mu_r < bound
        per_d.append({
            "d": d,
            "N": N,
            "M_float": M,
            "r0_float": M * M / N,
            "four_th_over_7_pow_d": (4.0 * th_f / 7.0) ** d,
            "two_pow_d": 2 ** d,
            "muB_dot_r_float": mu_r,
            "rhs_2pow_d_M_float": bound,
            "strict_gap_ratio": ((4.0 * th_f / 7.0) ** d) / (2 ** d),
            "cleared_int_strict_lt": lhs_int < rhs_int,
        })

    # Verify 1D kernel sums and C_5 calibration
    mu_b1 = [2 - min(u, 7 - u) if min(u, 7 - u) <= 1 else 0 for u in range(7)]
    assert mu_b1 == [2, 1, 0, 0, 0, 0, 1] and sum(mu_b1) == 4
    # 1D DFT orthogonality numerical double check
    omega = complex(math.cos(2 * math.pi / 7), math.sin(2 * math.pi / 7))
    dft_max_err = max(abs(sum(omega ** (k * z) for z in range(7))) for k in range(1, 7))
    assert dft_max_err < 1e-13
    s5 = math.sqrt(5.0)
    assert (4 * s5) ** 2 < 10 ** 2 and (4 * s5) ** 2 < 14 ** 2

    # Summary of axiom counts
    zero_axiom_decls = sorted(d for d, axs in axiom_records.items() if len(axs) == 0)
    payload = {
        "agent": "r2_p5_w18",
        "pod": "pod5_lean",
        "bucket": 35,
        "lean_file": "../staging/Bucket35ConstR.lean",
        "lean_version": "4.32.2",
        "exit_code": proc.returncode,
        "compile_seconds": compile_seconds,
        "line_count": line_count,
        "byte_count": byte_count,
        "sha256": sha256,
        "diagnostics": diagnostics,
        "forbidden_hits": forbidden_hits,
        "checked_declarations": len(axiom_records),
        "zero_axiom_declarations": len(zero_axiom_decls),
        "disallowed_axioms": bad_axioms,
        "exact_zrho_checks_passed": True,
        "exact_certificates": {
            "pHom_coarse_lo_9_5": phom_c_lo,
            "pHom_coarse_hi_19_10": phom_c_hi,
            "pHom_tight_lo_18019377358_1e10": phom_t_lo,
            "pHom_tight_hi_18019377359_1e10": phom_t_hi,
            "vartheta_lo_float": float(th_lo),
            "vartheta_hi_float": float(th_hi),
            "four_vartheta_over_7_lo_float": float(f_lo),
            "four_vartheta_over_7_hi_float": float(f_hi),
            "gap_14_minus_4v_lo_float": float(gap_lo),
            "gap_14_minus_4v_hi_float": float(gap_hi),
            "vartheta_sq_over_7_lo_float": float(r0_lo),
            "vartheta_sq_over_7_hi_float": float(r0_hi),
            "sum_muB1": sum(mu_b1),
            "mu_b1": mu_b1,
            "dft_1d_max_non_dc_err": dft_max_err,
        },
        "d1_to_d7_checks": per_d,
        "c5_control": {
            "four_sqrt5_sq": 80,
            "two_times_5_sq": 100,
            "two_times_7_sq": 196,
            "four_sqrt5_over_5": 4.0 * s5 / 5.0,
            "four_sqrt5_over_7": 4.0 * s5 / 7.0,
        },
    }
    (HERE / "output.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(
        f"PASS: exit={proc.returncode}, runtime={compile_seconds}s, "
        f"lines={line_count}, bytes={byte_count}, diagnostics={len(diagnostics)}, "
        f"checked_decls={len(axiom_records)}, zero_axiom_decls={len(zero_axiom_decls)}"
    )


if __name__ == "__main__":
    main()
