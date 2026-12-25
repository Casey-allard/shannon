#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 58 (Branches 58-A and 58-B).

Pure Python stdlib, single-threaded, zero warnings (-W error), strictly AST=0
across EVERY .py file in the Move 58 directory (including embedded C99 strings).
"""
from __future__ import annotations

import ast
import cmath
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
M58 = HERE.parent
REPO = M58.parent.parent.parent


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


def eval_mu_c3_py(u: list[float], u1: float) -> tuple[float, float]:
    fh = dft7_3d(u)
    ck = [2.0 * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)]
    lk = [1.0 + u1 * ck[xi] for xi in range(7)]
    sk = [(u1 * ck[xi] / lk[xi]) if (xi < 3 or xi > 4) else 0.0 for xi in range(7)]
    a_val = d_val = max_bad = 0.0
    for idx in range(343):
        p2 = fh[idx].real ** 2 + fh[idx].imag ** 2
        tmp = idx
        nn = 0
        prod = 1.0
        ss = 0.0
        for _ in range(3):
            xi = tmp % 7
            tmp //= 7
            lee = xi if xi <= 3 else 7 - xi
            if lee == 3:
                nn += 1
            else:
                prod *= lk[xi]
                ss += sk[xi]
        if nn == 0:
            if idx != 0:
                max_bad = max(max_bad, math.sqrt(p2))
            a_val += p2 * prod
            d_val += p2 * prod * ss
        elif nn == 1:
            d_val -= p2 * prod
    return d_val / (3.0 * a_val), max_bad


def main() -> int:
    passed: list[str] = []
    failed: list[str] = []

    def chk(name: str, cond: bool, detail: str = "") -> None:
        if cond:
            passed.append(name)
        else:
            failed.append(f"{name}: {detail}")

    py_files = sorted(list(M58.glob("*.py")) + list((M58 / "checks").glob("*.py")))
    total_nodes = 0
    all_viols: list[str] = []
    for pf in py_files:
        nd, vl = ast_audit_file(pf)
        total_nodes += nd
        all_viols.extend(vl)
    chk("ast_zero_mm_all_py", len(all_viols) == 0, f"viols={all_viols}")

    a = json.loads((M58 / "m58a_out.json").read_text())
    b = json.loads((M58 / "m58b_out.json").read_text())
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # 1. 58-A1 exact coset identity check
    cosets = [[0, 0, 0, 0] for _ in range(7)]
    for z in itertools.product((-1, 0, 1), repeat=3):
        cosets[(z[0] + 2 * z[1] + 3 * z[2]) % 7][sum(1 for v in z if v != 0)] += 1
    chk("58A1_coset_identity", cosets[0] == [1, 0, 0, 2] and all(cosets[y] == [0, 1, 2, 1] for y in range(1, 7)))
    chk("58A1_n9_nl_towers", a["m58_a1_fiber_tower_thm"]["all_q_nonpos"] == 6
        and a["m58_a1_fiber_tower_thm"]["bad_rem"] == 0
        and a["m58_a1_fiber_tower_thm"]["max_E_u1_err"] < 1e-13)

    # 2. 58-A2 irreducible tight codes verification (tightness + wt3_perp == 0 + exact div)
    chk("58A2_n6_hist_sum", sum(a["m58_a2_n6_wt3_hist"].values()) == 207 and a["m58_a2_n6_wt3_hist"]["0"] == 82)
    chk("58A2_n6_nontight_viol", a["m58_a2_n6_nontight_m12_0"]["m3_plus_m4_gt_2"] > 1000)

    base9 = [1, 0, 0, 6, 0, 0, 12, 0, 0, 8]
    base12 = [1, 0, 0, 8, 0, 0, 24, 0, 0, 32, 0, 0, 16]
    for key, base, e1_t in [("n9_c3", base9, 27), ("n12_c4", base12, 81)]:
        h = a["m58_a2_irred_hunt"][key]
        chk(f"58A2_{key}_clean", h["irred_total"] > 0 and h["rem_bad"] == 0 and h["R_pos_coef"] == 0
            and h["R_u1_pos"] == 0 and h["E1_lt_3c"] == 0 and h["mu_lt_hp"] == 0)
        for idx, ex in enumerate(h["irred_examples"][:3]):
            ok, w3 = is_tight_and_wt3(ex["H"])
            q, rem = poly_div_p([ex["mw"][i] - base[i] for i in range(len(base))])
            chk(f"58A2_{key}_irred_{idx}", ok and w3 == 0 and rem == [0, 0, 0] and q[:3] == [0, 0, 0]
                and q[3:] == ex["R_coef"] and all(v <= 0 and v % 2 == 0 for v in q[3:]) and sum(ex["mw"]) >= e1_t)

    # 3. 58-A3 n=18, c=6 census exact polynomial checks
    c18 = a["m58_a3_n18_c6"]
    chk("58A3_n18_stats", c18["mitm_self_check_diff"] == 0 and c18["total_tight"] >= 1000
        and c18["n_distinct_polys"] >= 300 and c18["rem_bad"] == 0 and c18["R_pos_coef"] == 0
        and c18["R_u1_pos"] == 0 and c18["R_u2_pos"] == 0 and c18["E1_lt_729"] == 0
        and c18["mu_lt_hp"] == 0 and c18["max_m3"] == 6 and c18["max_m3_plus_m4"] == 6 and c18["min_E1"] == 729)
    base18 = [1, 0, 0, 12, 0, 0, 60, 0, 0, 160, 0, 0, 240, 0, 0, 192, 0, 0, 64]
    for idx, row in enumerate(c18["top_15_polys"]):
        q, rem = poly_div_p([row["mw"][i] - base18[i] for i in range(19)])
        eu = sum(row["mw"][w] * (u1 ** w) for w in range(19))
        mu_chk = sum(w * row["mw"][w] * (u1 ** w) for w in range(19)) / (18.0 * eu)
        chk(f"58A3_poly_{idx}_div", rem == [0, 0, 0] and q[:3] == [0, 0, 0] and q[3:] == row["R_coef"]
            and all(v <= 0 and v % 2 == 0 for v in q[3:]) and abs(mu_chk - row["mu_u1"]) < 1e-10
            and row["m3"] + row["m4"] <= 6 and sum(row["mw"]) >= 729)

    # 4. 58-B continuous u_1-tight cone verification on C_7^3 u_best + avg_d0 DC proxy check
    u_best = b["cone_c3"]["u_best"]
    mu_py, te_py = eval_mu_c3_py(u_best, u1)
    chk("58B_c3_best_py", abs(sum(u_best) - 1.0) < 1e-10 and min(u_best) >= -1e-11
        and te_py < 1e-12 and abs(mu_py - mu_hp) < 1e-10 and abs(mu_py - b["cone_c3"]["min_mu"]) < 1e-10)
    chk("58B_c6_holds", abs(b["cone_c6"]["min_mu"] - mu_hp) < 1e-10 and b["cone_c6"]["tight_err"] < 1e-12
        and b["verdicts"]["continuous_u1_cone"] == "CONTINUOUS_CONE_HOLDS")

    # Independent check of C_7^3 I_33 avg_d0 = DC + S1 + S2
    seed3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
    pts33 = [tuple(int(x) for x in s.split()) for line in seed3.read_text().splitlines() if (s := line.strip()) and not s.startswith("#")]
    arr3 = [0.0] * 343
    for p in pts33:
        arr3[(p[0] * 7 + p[1]) * 7 + p[2]] = 1.0
    fh3 = dft7_3d(arr3)
    ck = [2.0 * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)]
    lk = [1.0 + u1 * ck[xi] for xi in range(7)]
    dk = [(ck[xi] / lk[xi]) if (xi < 3 or xi > 4) else 0.0 for xi in range(7)]
    h0 = l0 = l1 = l2 = 0.0
    for idx in range(343):
        qv = (fh3[idx].real ** 2 + fh3[idx].imag ** 2) / (343.0 * 33.0)
        tmp = idx
        nn = 0
        h1f = h2f = False
        prod = 1.0
        sd = 0.0
        for _ in range(3):
            xi = tmp % 7; tmp //= 7
            lee = xi if xi <= 3 else 7 - xi
            if lee == 3: nn += 1
            else:
                prod *= lk[xi]; sd += dk[xi]
                if lee == 1: h1f = True
                elif lee == 2: h2f = True
        if nn == 0:
            h0 += qv
            t = qv * prod * sd
            if h2f: l2 += t
            elif h1f: l1 += t
            else: l0 += t
    sc = 3.0 * h0 * ((1.0 + 2.0 * u1) ** 2)
    r3 = b["avg_d0_decomp"]["C7^3"]
    chk("58B_avg_d0_c3_py", abs(l0 / sc - r3["dc_share"]) < 1e-12 and abs(l1 / sc - r3["S1_share"]) < 1e-12
        and abs(l2 / sc - r3["S2_share"]) < 1e-12 and abs((l0 + l1 + l2) / sc - r3["avg_d0"]) < 1e-12)
    chk("58B_avg_d0_retired", b["verdicts"]["avg_d0"] == "RETIRED_DC_PROXY"
        and b["avg_d0_decomp"]["C7^6_I10xI10xI10"]["avg_d0"] > b["avg_d0_decomp"]["C7^6"]["avg_d0"]
        and b["avg_d0_decomp"]["C7^6_I33xI33"]["avg_d0"] > b["avg_d0_decomp"]["C7^6"]["avg_d0"])

    print(f"AST_AUDIT: files={len(py_files)} total_nodes={total_nodes} violations={len(all_viols)}")
    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)} failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
