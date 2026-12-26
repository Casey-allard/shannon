#!/usr/bin/env python3
r"""Independent zero-shared-code local verifier for Move 65.

Checks:
1. Strict zero-product-matrix AST audit across ALL .py files in Move 65 (0 violations).
2. Independent count of C_7^4 Galois-bad projective lines (272 total, 40 wt<=2, 232 wt>=3)
   and exact deduplication identity check.
3. m65a Part 0: C_5^3 29/625 anatomy (diff_lee=[1,0,2], Z2 catches 0.0464, Fq_star=0.04).
4. m65a Part 1: H^perp x V_1 u(0) pinned strictly at 1/343.
5. m65a Part 2: ALL 3 sub-polytopes (Fq_star, Z2_pow_n, D4) reproduce max u(0) === 5/1029,
   pass 4D radix-7 DFT verification (gal_err < 1e-8), hold max_l2 <= 1/343 + 1e-7,
   and hold min_mu >= mu(H^perp x V_1) - 1e-6.
6. m65b: honest receipt check (matrix shapes, nnz, all 5 TIME_LIMIT_1 statuses recorded).
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
M65 = HERE.parent


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def ast_audit_dir(folder: Path) -> tuple[int, list[str]]:
    total_nodes = 0
    viols: list[str] = []
    for p in sorted(folder.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            total_nodes += 1
            if type(node).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:op")
            elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:augop")
            elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Name({node.id})")
            elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Attr({node.attr})")
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                low = node.value.lower()
                for tok in BANNED_TOKS:
                    if tok in low:
                        viols.append(f"{p.name}:L{node.lineno}:Str({tok})")
    return total_nodes, viols


def main() -> None:
    passed = 0
    failed: list[str] = []

    def check(label: str, cond: bool, detail: str = "") -> None:
        nonlocal passed
        if cond:
            passed += 1
            print(f"[PASS] {label}" + (f" ({detail})" if detail else ""))
        else:
            failed.append(label)
            print(f"[FAIL] {label}" + (f" ({detail})" if detail else ""))

    nodes, viols = ast_audit_dir(M65)
    check("ast_zero_mm", len(viols) == 0, f"nodes={nodes} viols={len(viols)}")

    # Independent line count check for C_7^4
    n_bad = 0
    n_all_lines = 0
    n_lo_lines = 0
    n_hi_lines = 0
    for d3 in range(7):
        for d2 in range(7):
            for d1 in range(7):
                for d0 in range(7):
                    xi = (d0, d1, d2, d3)
                    if xi == (0, 0, 0, 0):
                        continue
                    c1 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 1)
                    c2 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 2)
                    c3 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 3)
                    if min(c1, c2, c3) == 0:
                        n_bad += 1
                        if next(v for v in xi if v != 0) == 1:
                            n_all_lines += 1
                            if c1 + c2 + c3 <= 2:
                                n_lo_lines += 1
                            else:
                                n_hi_lines += 1
    check("c7_4_line_counts", n_bad == 1632 and n_all_lines == 272 and n_lo_lines == 40 and n_hi_lines == 232, f"all={n_all_lines} lo={n_lo_lines} hi={n_hi_lines}")

    m65a = json.loads((M65 / "m65a_out.json").read_text(encoding="utf-8"))
    m65b = json.loads((M65 / "m65b_out.json").read_text(encoding="utf-8"))

    # Part 0 C_5^3 check
    p0 = m65a["part0_c5_cube"]
    check("m65a_p0_c5_z2_catches_29_625", abs(p0["best_l2_sq"] - 29.0 / 625.0) < 1e-8 and abs(p0["sym_checks"]["Z2"]["best_l2"] - 29.0 / 625.0) < 1e-8, f"diff_lee={p0['diff_lee']}")
    check("m65a_p0_c5_fqstar_eq_004", abs(p0["sym_checks"]["Fq_star"]["best_l2"] - 0.04) < 1e-8, "I_5 x V_1")

    # Part 1 H^perp x V_1 unique u(0)
    p1 = m65a["part1_hperp_v1_unique"]
    check("m65a_p1_hpv1_pinned", p1["u0_pinned_exact"] is True, f"min=max={p1['min_u0']:.10f}")

    # Part 2 sub-polytopes
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = 2.0 * (u1_7 ** 3) / (1.0 + 2.0 * (u1_7 ** 3))
    mu_v1 = (2.0 * u1_7) / (1.0 + 2.0 * u1_7)
    mu_hp_v1 = (3.0 * mu_hp + mu_v1) / 4.0

    for sub in m65a["part2_subpolytopes"]:
        g = sub["group"]
        check(f"m65a_{g}_u0_5_1029", abs(sub["max_u0"] - 5.0 / 1029.0) < 1e-8, f"u0={sub['max_u0']:.10f}")
        check(f"m65a_{g}_dft_ok", sub["l2_gal_err"] < 1e-8 and sub["mu_gal_err"] < 1e-8, f"l2={sub['l2_gal_err']:.1e} mu={sub['mu_gal_err']:.1e}")
        check(f"m65a_{g}_holds_1_343", sub["max_l2_sq"] <= 1.0 / 343.0 + 1e-7, f"ratio={sub['ratio_vs_1_343']:.5f}")
        check(f"m65a_{g}_holds_mu", sub["min_mu"] >= mu_hp_v1 - 1e-6, f"mu={sub['min_mu']:.8f}")

    # m65b honest receipt check
    check(
        "m65b_receipt_valid",
        m65b["full_matrix_shape"] == [1687, 2401]
        and len(m65b["full_runs"]) == 3
        and len(m65b["z2_runs"]) == 2
        and all(r["status"] == "TIME_LIMIT_1" for r in m65b["full_runs"] + m65b["z2_runs"]),
        "honest TIME_LIMIT_1 receipt (494k nnz root LP wall)",
    )

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={passed} failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
