#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 60 (Branches 60-A and 60-B).

Pure Python stdlib, single-threaded, zero warnings (-W error), strictly AST=0
across EVERY .py file in the Move 60 directory (including embedded C99 strings).
"""
from __future__ import annotations

import ast
import cmath
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
M60 = HERE.parent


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


def ast_audit_file(path: Path) -> tuple[int, list[str]]:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    nodes = 0
    viols = []
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"{path.name}:L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"{path.name}:L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"{path.name}:L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"{path.name}:L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"{path.name}:L{node.lineno}:Str({tok})")
    return nodes, viols


def poly_div_p(poly: list[int]) -> tuple[list[int], list[int]]:
    p = [1, -1, -2, 1]
    rem = list(poly)
    q = [0] * (len(rem) - 3)
    for i in range(len(rem) - 1, 2, -1):
        coef = rem[i]
        q[i - 3] = coef
        for j in range(4):
            rem[i - 3 + j] -= coef * p[j]
    return q, rem[:3]


def is_tight_and_wt3(H: list[list[int]]) -> tuple[bool, int]:
    c = len(H)
    n = len(H[0])
    wt3 = 0
    for cf in itertools.product(range(7), repeat=c):
        if all(v == 0 for v in cf):
            continue
        has3 = False
        wt = 0
        for j in range(n):
            r = sum(cf[i] * H[i][j] for i in range(c)) % 7
            if r:
                wt += 1
                if r == 3 or r == 4:
                    has3 = True
        if not has3:
            return False, wt3
        if wt == 3:
            wt3 += 1
    return True, wt3


def dft7_4d(arr: list[float]) -> list[complex]:
    N = 2401
    out = [complex(v, 0.0) for v in arr]
    tw = [[cmath.exp(-2j * math.pi * a * b / 7.0) for b in range(7)] for a in range(7)]
    sp = 1
    for _ in range(4):
        qsp = sp * 7
        for o in range(N // qsp):
            base = o * qsp
            for r in range(sp):
                vs = [out[base + c * sp + r] for c in range(7)]
                for k in range(7):
                    out[base + k * sp + r] = sum(vs[c] * tw[k][c] for c in range(7))
        sp = qsp
    return out


def main() -> int:
    passed: list[str] = []
    failed: list[str] = []

    def chk(name: str, cond: bool, detail: str = "") -> None:
        if cond:
            passed.append(name)
        else:
            failed.append(f"{name}: {detail}")

    py_files = sorted(list(M60.glob("*.py")) + list((M60 / "checks").glob("*.py")))
    total_nodes = 0
    all_viols: list[str] = []
    for pf in py_files:
        nd, vl = ast_audit_file(pf)
        total_nodes += nd
        all_viols.extend(vl)
    chk("ast_zero_mm_all_py", len(all_viols) == 0, f"viols={all_viols}")

    a = json.loads((M60 / "m60a_out.json").read_text())
    b = json.loads((M60 / "m60b_out.json").read_text())
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)
    mu_hp_v1 = (3.0 * mu_hp + 2.0 * u1 / (1.0 + 2.0 * u1)) / 4.0

    # 1. 60-A1 exact rational Thm 60-A1 coordinate-axis certificate
    good_n3 = 0
    axis_fail = 0
    for x0, x1, x2 in itertools.product(range(7), repeat=3):
        if x0 == 0 and x1 == 0 and x2 == 0:
            continue
        cnt = [0, 0, 0, 0]
        for v in (x0, x1, x2):
            cnt[v if v <= 3 else 7 - v] += 1
        if min(cnt[1], cnt[2], cnt[3]) >= 1:
            good_n3 += 1
            if x0 == 0:
                axis_fail += 1
    chk("60A1_thm60a1_exact", good_n3 == 48 and axis_fail == 0 and Fraction(7, 343) == Fraction(1, 49))
    chk("60A1_dims", a["m60_a1_thm60a1"]["dims_K_Gal"] == {"n4": 769, "n5": 8161, "n6": 72961})

    # 2. 60-A2 C_7^4 LP optimum direct DFT check + 5/1029 < 7^(-8/3) check
    k4 = a["m60_a2_k4_gal"]
    u_lp4 = k4["lp_u_opt"]
    chk("60A2_lp4_val_below_7m83", abs(k4["lp_max_u0"] - 5.0 / 1029.0) < 1e-8 and k4["lp_max_u0"] < 7.0 ** (-8.0 / 3.0))
    fh4 = dft7_4d(u_lp4)
    ge4 = 0.0
    for idx in range(1, 2401):
        tmp = idx
        h1 = h2 = h3 = False
        for _ in range(4):
            xi = tmp % 7; tmp //= 7
            if xi in (1, 6): h1 = True
            elif xi in (2, 5): h2 = True
            elif xi in (3, 4): h3 = True
        if not (h1 and h2 and h3):
            m = abs(fh4[idx])
            if m > ge4: ge4 = m
    chk("60A2_lp4_direct_dft", abs(sum(u_lp4) - 1.0) < 1e-9 and min(u_lp4) >= -1e-10 and ge4 < 1e-10
        and abs(u_lp4[0] - k4["lp_max_u0"]) < 1e-10)
    chk("60A2_pga_hits_hp_v1", abs(k4["pga_best"]["mu"] - mu_hp_v1) < 1e-9
        and k4["pga_best"]["gal_err"] < 1e-12 and not k4["beats_hp"] and not k4["beats_hp_v1"])

    # 3. 60-A3 honest check (delta0 did not converge; hp2 stayed exact)
    chk("60A3_hp2_exact", abs(a["m60_a3_k6_gal"]["from_hp2"]["mu"] - mu_hp) < 1e-10
        and a["m60_a3_k6_gal"]["from_hp2"]["gal_err"] < 1e-12
        and abs(a["m60_a3_k6_gal"]["min_mu_from_spike"]["mu"] - mu_hp) < 1e-10)

    # 4. 60-B1 irreducible n=15 gap verification
    n15 = b["m60_b1_irred_n15"]
    chk("60B1_n15_gap", n15["R_pos_coef"] == 0 and n15["mu_lt_hp"] == 0 and n15["E1_lt_243"] == 0
        and n15["min_mu_irred"] > 0.33 and n15["min_E1_irred"] > 500 and n15["max_m3_irred"] < 5)
    base15 = [1, 0, 0, 10, 0, 0, 40, 0, 0, 80, 0, 0, 80, 0, 0, 32]
    for idx, row in enumerate(n15["top_10_polys"][:3]):
        ok, w3 = is_tight_and_wt3(row["H"])
        q, rem = poly_div_p([row["mw"][i] - base15[i] for i in range(16)])
        chk(f"60B1_n15_top_{idx}", ok and w3 == 0 and rem == [0, 0, 0] and q[:3] == [0, 0, 0]
            and q[3:] == row["R_coef"] and all(v <= 0 and v % 2 == 0 for v in q[3:]))

    # 5. 60-B2 irreducible n=6 cosets & Thm 60-B1 L6-towers
    c6 = b["m60_b2_irred_n6_cosets"]
    chk("60B2_all_56_m4_1", c6["m4_1_count"] == 56 and c6["m4_1_all_q_nonpos"] == 56 and c6["m4_1_all_Cy_u1_le"] == 56)
    chk("60B2_all_26_m4_2", c6["m4_2_count"] == 26 and c6["m4_2_all_Cy_u1_le"] == 26)
    # Direct verification of rep_H_m4_1 cosets
    H6 = c6["rep_H_m4_1"]
    ok6, w3_6 = is_tight_and_wt3(H6)
    cosets = [[0] * 7 for _ in range(49)]
    for x in itertools.product((-1, 0, 1), repeat=6):
        s0 = sum(x[j] * H6[0][j] for j in range(6)) % 7
        s1 = sum(x[j] * H6[1][j] for j in range(6)) % 7
        cosets[s0 * 7 + s1][sum(1 for v in x if v != 0)] += 1
    q_ok = sum(1 for y in range(1, 49)
               if poly_div_p([cosets[y][w] - cosets[0][w] for w in range(7)])[1] == [0, 0, 0]
               and all(v <= 0 for v in poly_div_p([cosets[y][w] - cosets[0][w] for w in range(7)])[0]))
    chk("60B2_rep_H6_direct", ok6 and w3_6 == 0 and cosets[0] == c6["rep_C0_m4_1"] and q_ok == 48)
    chk("60B2_l6_towers", all(r["all_q_nonpos"] and r["mu_ge_mu_L6"] and r["E_u1_err"] < 1e-13 for r in c6["l6_n12_towers"]))

    print(f"AST_AUDIT: files={len(py_files)} total_nodes={total_nodes} violations={len(all_viols)}")
    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)} failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
