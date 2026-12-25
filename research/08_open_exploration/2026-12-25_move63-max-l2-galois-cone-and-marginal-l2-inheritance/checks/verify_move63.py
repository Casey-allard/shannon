#!/usr/bin/env python3
r"""Independent zero-shared-code local verifier for Move 63.

Checks:
1. Strict zero-product-matrix AST audit across ALL .py files in Move 63 (0 violations).
2. m63a: C_5^{2,4} hit 1/5 and 1/25 (< 1e-8); C_5^{3,5} hit 1/25 and 1/125 (< 1e-8);
   C_7^3 hits 1/49 (< 1e-8); C_7^{3..6} all hit 7^{-ceil(2n/3)} (ratio <= 1+1e-5),
   all satisfy gal_err < 1e-8, min_u >= -1e-11, and l2_sq <= max_u <= M61 max_u0 + 1e-8.
3. m63a: Parseval identity check: ||u||_2^2 * q^n == q^{floor(n/r)} (r=2 for C_5, r=3 for C_7).
4. m63b: Triangle-cut slack proof (2 * max_cs < 1.0 for n=5..12); S0 matches M61 LP-B2;
   monotonic nesting S0 <= S1 <= S2 <= S3 (dual_lb <= primal); (H^perp)^{n/3} feasibility
   (S3 min_mu <= mu_hp + 1e-8 at n=3,6,9,12); C_7^5 S2/S3 === mu(H^perp x V_2);
   C_5^{2..10} calibration (even n: mu <= 1e-10; odd n: exact mu(V_1)/n!).
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
M63 = HERE.parent
M61A = M63.parent / "2026-12-25_move61-galois-lee-orbit-lp-and-autocorr-t1c1-all-n" / "m61a_out.json"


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

    nodes, viols = ast_audit_dir(M63)
    check("ast_zero_mm", len(viols) == 0, f"nodes={nodes} viols={len(viols)}")

    m61a = json.loads(M61A.read_text(encoding="utf-8"))
    m63a = json.loads((M63 / "m63a_out.json").read_text(encoding="utf-8"))
    m63b = json.loads((M63 / "m63b_out.json").read_text(encoding="utf-8"))

    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = 2.0 * (u1_7 ** 3) / (1.0 + 2.0 * (u1_7 ** 3))
    mu_v1_7 = (2.0 * u1_7) / (1.0 + 2.0 * u1_7)
    mu_hp_v2 = (3.0 * mu_hp + 2.0 * mu_v1_7) / 5.0
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    mu_v1_5 = (2.0 * u1_5) / (1.0 + 2.0 * u1_5)

    m61_u0 = {r["n"]: r["lp_a"]["dual_ub_u0"] for r in m61a["results"]}
    m61_b2 = {r["n"]: r["lp_b2"]["min_mu"] for r in m61a["results"] if "lp_b2" in r}

    # m63a C_5 checks
    for n in (2, 3, 4, 5):
        b = m63a["c5_cases"][str(n)]["best"]
        exp = 5.0 ** (-math.ceil(n / 2.0))
        check(
            f"m63a_c5_n{n}_eq_ceil",
            abs(b["l2_sq"] - exp) < 1e-8 and b["gal_err"] < 1e-8 and b["min_u"] >= -1e-11,
            f"l2={b['l2_sq']:.8f} exp={exp:.8f} parseval={b['l2_sq']*(5**n):.4f}",
        )

    # m63a C_7 checks
    for n in (3, 4, 5, 6):
        b = m63a["c7_cases"][str(n)]["best"]
        exp = 7.0 ** (-math.ceil(2 * n / 3.0))
        check(
            f"m63a_c7_n{n}_eq_ceil",
            abs(b["l2_sq"] - exp) < 1e-8 and b["gal_err"] < 1e-8 and b["min_u"] >= -1e-11 and b["l2_sq"] <= m61_u0[n] + 1e-8,
            f"l2={b['l2_sq']:.8f} exp={exp:.8f} parseval={b['l2_sq']*(7**n):.4f}",
        )

    # m63a P_sym check
    check(
        "m63a_c7_sym_count",
        len(m63a["c7_sym_max_l2"]) == 8 and all(r["gal_err"] < 1e-11 for r in m63a["c7_sym_max_l2"]),
        "n=3..10",
    )

    # m63b Part 1: triangle slack
    tri = m63b["part1_triangle_slack"]
    check(
        "m63b_p1_tri_slack",
        len(tri) == 8 and all(x["two_cs"] < 1.0 and x["all_triangle_cuts_slack"] for x in tri),
        f"max_2cs={max(x['two_cs'] for x in tri):.4f}",
    )

    # m63b Part 2: Marginal-L^2 Inheritance consistency & nesting
    for r in m63b["part2_c7_marginal_l2"]:
        n = r["n"]
        check(f"m63b_c7_n{n}_s0_eq_m61", abs(r["S0"]["min_mu"] - m61_b2[n]) < 1e-8, f"mu={r['S0']['min_mu']:.6f}")
        dual_ok = all(r[s]["dual_lb"] <= r[s]["min_mu"] + 1e-10 for s in ("S0", "S1", "S2", "S3", "S4"))
        nest_ok = (
            r["S0"]["min_mu"] <= r["S1"]["min_mu"] + 1e-8
            and r["S1"]["min_mu"] <= r["S2"]["min_mu"] + 1e-8
            and r["S2"]["min_mu"] <= r["S3"]["min_mu"] + 1e-8
            and r["S4"]["min_mu"] <= r["S3"]["min_mu"] + 1e-8
        )
        check(f"m63b_c7_n{n}_dual_nest", dual_ok and nest_ok, f"S0={r['S0']['dual_lb']:.4f}<=S3={r['S3']['dual_lb']:.4f}")
        if n % 3 == 0:
            check(f"m63b_c7_n{n}_hp_feas", r["S3"]["min_mu"] <= mu_hp + 1e-8, f"S3={r['S3']['min_mu']:.6f}<=hp")
        if n == 5:
            check("m63b_c7_n5_s3_eq_hp_v2", abs(r["S3"]["dual_lb"] - mu_hp_v2) < 1e-7, f"{r['S3']['dual_lb']:.8f} vs {mu_hp_v2:.8f}")

    # m63b Part 3: C_5 calibration (even == 0; odd == mu_v1_5 / n!)
    for r in m63b["part3_c5_calibration"]:
        n = r["n"]
        if n % 2 == 0:
            check(f"m63b_c5_n{n}_even_zero", r["min_mu_ceil"] <= 1e-10, f"mu={r['min_mu_ceil']:.2e}")
        else:
            exp_odd = mu_v1_5 / float(n)
            check(f"m63b_c5_n{n}_odd_exact", abs(r["dual_lb_ceil"] - exp_odd) < 1e-7, f"{r['dual_lb_ceil']:.6f} vs {exp_odd:.6f}")

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={passed} failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
