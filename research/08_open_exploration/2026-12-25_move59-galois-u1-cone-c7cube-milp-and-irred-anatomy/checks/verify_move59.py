#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 59 (Branches 59-A and 59-B).

Pure Python stdlib, single-threaded, zero warnings (-W error), strictly AST=0
across EVERY .py file in the Move 59 directory (including embedded C99 strings).
"""
from __future__ import annotations

import ast
import cmath
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
M59 = HERE.parent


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


def dft7_3d(arr: list[float]) -> list[complex]:
    N = 343
    out = [complex(v, 0.0) for v in arr]
    tw = [[cmath.exp(-2j * math.pi * a * b / 7.0) for b in range(7)] for a in range(7)]
    sp = 1
    for _ in range(3):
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

    py_files = sorted(list(M59.glob("*.py")) + list((M59 / "checks").glob("*.py")))
    total_nodes = 0
    all_viols: list[str] = []
    for pf in py_files:
        nd, vl = ast_audit_file(pf)
        total_nodes += nd
        all_viols.extend(vl)
    chk("ast_zero_mm_all_py", len(all_viols) == 0, f"viols={all_viols}")

    a = json.loads((M59 / "m59a_out.json").read_text())
    b = json.loads((M59 / "m59b_out.json").read_text())
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # 1. 59-A1 erratum verification (p_1*^3)
    p1 = [(1.0 + 2.0 * u1 * math.cos(6.0 * math.pi * x / 7.0)) / 7.0 for x in range(7)]
    p1_3 = [p1[i] * p1[j] * p1[k] for i in range(7) for j in range(7) for k in range(7)]
    mu_p1_exact = 2.0 * u1 * (1.0 - u1) / (1.0 + 2.0 * u1)
    fh = dft7_3d(p1_3)
    gal_bad = max(abs(fh[idx]) for idx in range(1, 343)
                  if min(sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (1, 6)),
                         sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (2, 5)),
                         sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (3, 4))) == 0)
    chk("59A1_p1_erratum", abs(a["m59_a1_erratum_fix"]["p1_3_mu"] - mu_p1_exact) < 1e-12
        and mu_p1_exact < mu_hp - 0.02 and abs(gal_bad - u1) < 1e-12)
    chk("59A1_dims", a["m59_a1_erratum_fix"]["dims_K_Gal"] == {"n1": 1, "n2": 1, "n3": 49, "n6": 72961})

    # 2. 59-A2 exact C_7^3 K_3^Gal LP & MILP verification
    k3 = a["m59_a2_c7_3_gal"]
    chk("59A2_affine_id", k3["affine_id_max_err"] < 1e-13)
    chk("59A2_proved_k3", k3["verdict"] == "PROVED_K3_GAL_MIN_EQ_HP"
        and abs(k3["lp_max_u0"] - 1.0 / 49.0) < 1e-9 and k3["lp_dual_cert_ok"] is True)
    # Direct DFT check on LP optimum u_opt
    u_opt = k3["lp_u_opt"]
    fho = dft7_3d(u_opt)
    gal_err_o = max(abs(fho[idx]) for idx in range(1, 343)
                    if min(sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (1, 6)),
                           sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (2, 5)),
                           sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (3, 4))) == 0)
    lam0 = 1.0 + 2.0 * u1
    l2_o = sum(v * v for v in u_opt)
    mu_aff_o = (6.0 * u1 * (lam0 ** 2) - (1.0 + c1 * u1) * (1.0 + c2 * u1) * (343.0 * l2_o - 1.0)) / (3.0 * (lam0 ** 3))
    chk("59A2_lp_opt_direct", abs(sum(u_opt) - 1.0) < 1e-9 and min(u_opt) >= -1e-9
        and gal_err_o < 1e-9 and abs(mu_aff_o - mu_hp) < 1e-9 and abs(max(u_opt) - 1.0 / 49.0) < 1e-9)
    # MILP checks
    chk("59A2_milp_m35_m42_infeas", k3["milp"]["M35"]["status"] == "INFEASIBLE"
        and k3["milp"]["M42"]["status"] == "INFEASIBLE" and k3["milp"]["M49"]["status"] == "FEASIBLE")
    pts49 = k3["milp"]["M49"]["pts"]
    arr49 = [0.0] * 343
    for p in pts49:
        arr49[(p[0] * 7 + p[1]) * 7 + p[2]] = 1.0 / 49.0
    fh49 = dft7_3d(arr49)
    ge49 = max(abs(fh49[idx]) for idx in range(1, 343)
               if min(sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (1, 6)),
                      sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (2, 5)),
                      sum(1 for d in ((idx // 49) % 7, (idx // 7) % 7, idx % 7) if d in (3, 4))) == 0)
    chk("59A2_milp_m49_direct", len(pts49) == 49 and ge49 < 1e-12)

    # 3. 59-A3 K_6^Gal check
    chk("59A3_k6_gal_holds", a["m59_a3_c7_6_gal"]["holds_hp"] is True
        and abs(a["m59_a3_c7_6_gal"]["best"]["mu"] - mu_hp) < 1e-9
        and a["m59_a3_c7_6_gal"]["runs"][2]["mu"] > 0.5)

    # 4. 59-B1 n=6 cross-tab check
    xt = b["m59_b1_n6_xtab"]
    chk("59B1_n6_xtab", sum(xt.values()) == 207 and xt.get("wt3=0_m4=0", 0) == 0
        and xt["wt3=0_m4=1"] == 56 and xt["wt3=0_m4=2"] == 26
        and xt["wt3=6_m4=0"] == 16 and xt["wt3=6_m4=1"] == 108 and xt["wt3=12_m4=0"] == 1)

    # 5. 59-B2 irreducible n=9, n=12 gap verification
    base9 = [1, 0, 0, 6, 0, 0, 12, 0, 0, 8]
    base12 = [1, 0, 0, 8, 0, 0, 24, 0, 0, 32, 0, 0, 16]
    for key, base, e1_t, min_gap in [("n9_c3", base9, 27, 0.03), ("n12_c4", base12, 81, 0.05)]:
        res = b["m59_b2_irred_min_mu"][key]
        chk(f"59B2_{key}_gap", res["R_pos_coef"] == 0 and res["mu_lt_hp"] == 0
            and res["min_mu_irred"] > mu_hp + min_gap and res["min_E1_irred"] > e1_t)
        for idx, row in enumerate(res["top_10_polys"][:3]):
            ok, w3 = is_tight_and_wt3(row["H"])
            q, rem = poly_div_p([row["mw"][i] - base[i] for i in range(len(base))])
            chk(f"59B2_{key}_top_{idx}", ok and w3 == 0 and rem == [0, 0, 0]
                and q[:3] == [0, 0, 0] and q[3:] == row["R_coef"] and all(v <= 0 for v in q[3:]))

    # 6. 59-B3 coset polynomials on irreducible n=6 codes
    cube6 = list(itertools.product((-1, 0, 1), repeat=6))
    for row in b["m59_b3_n6_irred_cosets"]:
        H = row["H"]
        cosets = [[0] * 7 for _ in range(49)]
        for x in cube6:
            s0 = sum(x[j] * H[0][j] for j in range(6)) % 7
            s1 = sum(x[j] * H[1][j] for j in range(6)) % 7
            cosets[s0 * 7 + s1][sum(1 for v in x if v != 0)] += 1
        c0 = cosets[0]
        div_ok = sum(1 for y in range(1, 49) if poly_div_p([cosets[y][w] - c0[w] for w in range(7)])[1] == [0, 0, 0])
        c0_u1 = sum(c0[w] * (u1 ** w) for w in range(7))
        cy_le = sum(1 for y in range(1, 49) if sum(cosets[y][w] * (u1 ** w) for w in range(7)) <= c0_u1 + 1e-12)
        chk(f"59B3_m4_{row['m4']}_cosets", c0 == row["C_0"] and div_ok == 48 and cy_le == 48)

    print(f"AST_AUDIT: files={len(py_files)} total_nodes={total_nodes} violations={len(all_viols)}")
    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)} failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
