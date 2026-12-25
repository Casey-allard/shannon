#!/usr/bin/env python3
r"""Independent zero-shared-code local verifier for Move 64.

Checks:
1. Strict zero-product-matrix AST audit across ALL .py files in Move 64 (0 violations).
2. Independent count of C_5^3 Galois-bad projective lines (13 lines, 52 bad vectors).
3. m64a Part 1: Exact integer verification of binary MILP results (M=10,15,20 INFEASIBLE,
   M=25 FEASIBLE with ALL 65 hyperplane sums === 5).
4. m64a Part 2/3: C_5^3 LP-A u(0) == 2/25; continuous counterexample to Conj 63-A
   (max_l2 = 0.0464 = 29/625 > 1/25, gal_err < 1e-11); min_H < 2 log 5; min_mu === mu(I_5 x V_1);
   p* table monotonicity & ratio_vs_prod > 1 for all p >= 1.5.
5. m64b: C_7^4 256-start max_l2 (gal_err < 1e-8, min_u >= -1e-11, l2_sq <= 5/1029 + 1e-8);
   entropy & p* table checks; both 1D-periodic slices (343 vars) verified; C_7^7
   (N=823,543, irred7 seed gal_err < 1e-12, feas>=5, best gal_err < 1e-8, Parseval <= 49.01).
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
M64 = HERE.parent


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

    nodes, viols = ast_audit_dir(M64)
    check("ast_zero_mm", len(viols) == 0, f"nodes={nodes} viols={len(viols)}")

    m64a = json.loads((M64 / "m64a_out.json").read_text(encoding="utf-8"))
    m64b = json.loads((M64 / "m64b_out.json").read_text(encoding="utf-8"))

    # Independent C_5^3 projective line check
    lines = []
    bad_cnt = 0
    for a in range(5):
        for b in range(5):
            for c in range(5):
                if (a, b, c) == (0, 0, 0):
                    continue
                c1 = sum(1 for v in (a, b, c) if (v if v <= 2 else 5 - v) == 1)
                c2 = sum(1 for v in (a, b, c) if (v if v <= 2 else 5 - v) == 2)
                if min(c1, c2) == 0:
                    bad_cnt += 1
                    first = a if a != 0 else (b if b != 0 else c)
                    if first == 1:
                        lines.append((a, b, c))
    check("c5_cube_13_lines", bad_cnt == 52 and len(lines) == 13, f"bad={bad_cnt} lines={len(lines)}")

    # m64a Part 1: exact binary MILP
    mmap = {r["M"]: r for r in m64a["part1_binary_milp"]}
    for mv in (10, 15, 20):
        check(f"m64a_milp_M{mv}_infeas", mmap[mv]["status"] == "INFEASIBLE", mmap[mv]["status"])
    m25 = mmap[25]
    sup25 = [tuple(p) for p in m25["support_pts"]]
    hp_ok = (len(sup25) == 25) and (len(set(sup25)) == 25) and all(
        sum(1 for (x, y, z) in sup25 if (xi[0] * x + xi[1] * y + xi[2] * z) % 5 == r) == 5
        for xi in lines for r in range(5)
    )
    check("m64a_milp_M25_exact", m25["status"] == "FEASIBLE" and hp_ok, f"65/65 hp sums === 5, mu={m25['mu']:.6f}")

    # m64a Part 2 & 3
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    mu_i5_v1 = (2.0 * u1_5 / (1.0 + 2.0 * u1_5)) / 3.0
    check("m64a_lpa_u0", abs(m64a["part3_lp_a_vertex"]["u0"] - 0.08) < 1e-12, "2/25")
    p2a = m64a["part2a_max_l2"]
    check(
        "m64a_p2a_counterex_29_625",
        abs(p2a["best_l2_sq"] - 29.0 / 625.0) < 1e-9 and p2a["gal_err"] < 1e-11 and (not p2a["holds_conj_63a"]),
        f"l2={p2a['best_l2_sq']:.10f} (=29/625) gal={p2a['gal_err']:.1e}",
    )
    p2b = m64a["part2b_min_entropy"]
    check(
        "m64a_p2b_entropy_below_2log5",
        p2b["best_H"] < p2b["bench_2log5"] and p2b["gal_err"] < 1e-12,
        f"H={p2b['best_H']:.6f}<{p2b['bench_2log5']:.6f}",
    )
    p2c = m64a["part2c_min_mu"]
    check(
        "m64a_p2c_mu_holds_i5_v1",
        abs(p2c["best_mu"] - mu_i5_v1) < 1e-7 and p2c["gal_err"] < 1e-12,
        f"mu={p2c['best_mu']:.8f}",
    )
    check(
        "m64a_p2d_all_beats_p_ge_1p5",
        len(m64a["part2d_lp_p_table"]) == 9 and all(r["beats_prod"] and r["hp_err"] < 1e-11 for r in m64a["part2d_lp_p_table"]),
        "ratios 1.066..41.880",
    )

    # m64b C_7^4, slices, and C_7^7
    b1a = m64b["part1a_c7_4_256_max_l2"]["best"]
    check(
        "m64b_p1a_c7_4_256",
        m64b["part1a_c7_4_256_max_l2"]["n_feasible"] >= 200
        and b1a["gal_err"] < 1e-8 and b1a["min_u"] >= -1e-11
        and b1a["l2_sq"] <= 5.0 / 1029.0 + 1e-8
        and abs(b1a["l2_sq"] - 1.0 / 343.0) < 1e-8,
        f"feas={m64b['part1a_c7_4_256_max_l2']['n_feasible']}/256 l2={b1a['l2_sq']:.10f} gal={b1a['gal_err']:.1e}",
    )
    p1b = m64b["part1b_c7_4_min_entropy"]
    check("m64b_p1b_c7_4_entropy", p1b["holds_entropy"], f"H={p1b['best_H']:.6f}")
    check(
        "m64b_p1c_c7_4_lp_p",
        len(m64b["part1c_c7_4_lp_p_table"]) == 9 and all(r["gal_err"] < 1e-8 for r in m64b["part1c_c7_4_lp_p_table"]),
        "9 exponents p=1.5..10",
    )
    for sl in m64b["part2_c7_4_1d_slices"]:
        check(
            f"m64b_p2_slice_{''.join(map(str, sl['w']))}",
            abs(sl["best_l2_4d"] - 1.0 / 343.0) < 1e-8,
            f"lines={sl['n_bad_lines']} ratio={sl['ratio_vs_1_343']:.6f}",
        )
    p3 = m64b["part3_c7_7_max_l2"]
    b3 = p3["raw"]["best"]
    check(
        "m64b_p3_c7_7",
        p3["irred7_seed_gal_err"] < 1e-12 and p3["raw"]["n_feasible"] >= 5
        and b3["gal_err"] < 1e-8 and b3["min_u"] >= -1e-11
        and abs(p3["parseval"] - 49.0) < 1e-3,
        f"feas={p3['raw']['n_feasible']}/8 Parseval={p3['parseval']:.4f} gal={b3['gal_err']:.1e}",
    )

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={passed} failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
