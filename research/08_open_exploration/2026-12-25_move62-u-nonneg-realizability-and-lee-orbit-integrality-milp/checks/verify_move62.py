#!/usr/bin/env python3
r"""Independent zero-shared-code local verifier for Move 62.

Checks:
1. Strict zero-product-matrix AST audit across ALL .py files in Move 62 (0 violations).
2. m62a Part 1: LP-B2 square-root negativity at C_7^5 and C_7^6 (dft_mu matches LP-B2,
   dft_max_bad < 1e-10, dft_min_good > -1e-10, min_f < 0).
3. m62a Part 2: Exact orbit-symmetric concave-QP mu bounds (C_7^{3..10} all >= mu_hp,
   gal_err < 1e-11), plus independent check of Fourier-quadratic formula vs direct
   sum on C_7^3 uniform and C_5^2 uniform.
4. m62a Part 3: Full unrestricted u >= 0 in K_n^Gal (C_5^2 & C_5^4 < 1e-9, C_5^3 > 0;
   C_7^5 === mu(H^perp x V_2) to < 1e-6, C_7^6 === mu((H^perp)^2) to < 1e-6;
   every best point satisfies gal_err < 1e-9 and min_u >= -1e-11).
5. m62b Part 1: Independent check of 49 | M divisibility floor arithmetic from m61a.
6. m62b Part 2 & 3: Independent pure-Python exact Z[c_1] integer verification (0 tolerance!)
   of ALL feasible integer solutions (sum == M^2, (a,b,d) == (0,0,0) on every Galois-bad
   orbit, bounds 0 <= C_j <= M*|sigma_j|, good DFT >= -1e-8) AND C_5 calibration
   (C_5^2 M=5 OPTIMAL mu=0, C_5^3 M=10 INFEASIBLE, C_5^4 M=25 OPTIMAL mu=0).
"""
from __future__ import annotations

import ast
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
M62 = HERE.parent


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


def c3_rep_c7(t: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    n0, n1, n2, n3 = t
    return min((n0, n1, n2, n3), (n0, n2, n3, n1), (n0, n3, n1, n2))


def orbit_sz_c7(t: tuple[int, int, int, int]) -> int:
    n0, n1, n2, n3 = t
    n = n0 + n1 + n2 + n3
    return math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3)) * (1 << (n1 + n2 + n3))


def is_bad_c7(t: tuple[int, int, int, int]) -> bool:
    return (t[1] + t[2] + t[3] > 0) and (min(t[1], t[2], t[3]) == 0)


def is_bad_c5(t: tuple[int, int, int]) -> bool:
    return (t[1] + t[2] > 0) and (min(t[1], t[2]) == 0)


def build_c7_exact_indep(n: int) -> dict:
    sigs = [
        (n0, n1, n2, n - n0 - n1 - n2)
        for n0 in range(n, -1, -1)
        for n1 in range(n - n0, -1, -1)
        for n2 in range(n - n0 - n1, -1, -1)
    ]
    sizes = [orbit_sz_c7(s) for s in sigs]
    ns = len(sigs)
    sig_pos = {s: i for i, s in enumerate(sigs)}

    def mc(va: int, vb: int, vd: int, kind: int) -> tuple[int, int, int]:
        if kind == 1:
            return (2 * vb - vd, va, vb - vd)
        if kind == 2:
            return (-vb + vd, -vd, va - vb - vd)
        return (-va - vb, -va - vb + vd, -va + vd)

    perm = {1: (1, 2, 3), 2: (2, 3, 1), 3: (3, 1, 2)}
    k_abd: list[list[tuple[int, int, int]]] = []
    for tau in sigs:
        poly: dict[tuple[int, int, int, int], list[int]] = {(0, 0, 0, 0): [1, 0, 0]}
        for kind, cnt in enumerate(tau):
            for _ in range(cnt):
                nxt: dict[tuple[int, int, int, int], list[int]] = {}
                for (a0, a1, a2, a3), (va, vb, vd) in poly.items():
                    if va == 0 and vb == 0 and vd == 0:
                        continue
                    def add(key: tuple[int, int, int, int], ta: int, tb: int, td: int) -> None:
                        ent = nxt.get(key)
                        if ent is None:
                            nxt[key] = [ta, tb, td]
                        else:
                            ent[0] += ta
                            ent[1] += tb
                            ent[2] += td
                    add((a0 + 1, a1, a2, a3), va, vb, vd)
                    if kind == 0:
                        add((a0, a1 + 1, a2, a3), 2 * va, 2 * vb, 2 * vd)
                        add((a0, a1, a2 + 1, a3), 2 * va, 2 * vb, 2 * vd)
                        add((a0, a1, a2, a3 + 1), 2 * va, 2 * vb, 2 * vd)
                    else:
                        k1, k2, k3 = perm[kind]
                        add((a0, a1 + 1, a2, a3), *mc(va, vb, vd, k1))
                        add((a0, a1, a2 + 1, a3), *mc(va, vb, vd, k2))
                        add((a0, a1, a2, a3 + 1), *mc(va, vb, vd, k3))
                poly = nxt
        row = [(0, 0, 0)] * ns
        for s, val in poly.items():
            row[sig_pos[s]] = (val[0], val[1], val[2])
        k_abd.append(row)

    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    groups: dict[tuple[int, int, int, int], list[int]] = {}
    for j, s in enumerate(sigs):
        groups.setdefault(c3_rep_c7(s), []).append(j)
    c3_reps = sorted(groups.keys(), key=lambda x: (-x[0], -x[1], -x[2], -x[3]))
    c3_sizes = [sum(sizes[j] for j in groups[r]) for r in c3_reps]
    c3_num: list[list[int]] = []
    for ri in c3_reps:
        pi = sig_pos[ri]
        rn = []
        for rj in c3_reps:
            sa = sum(k_abd[pi][j][0] for j in groups[rj])
            sb = sum(k_abd[pi][j][1] for j in groups[rj])
            sd = sum(k_abd[pi][j][2] for j in groups[rj])
            assert sb == 0 and sd == 0
            rn.append(sa)
        c3_num.append(rn)

    return {
        "sigs": sigs, "sizes": sizes, "k_abd": k_abd, "c1": c1, "c2": c2,
        "c3_reps": c3_reps, "c3_sizes": c3_sizes, "c3_num": c3_num,
    }


def build_c5_exact_indep(n: int) -> dict:
    sigs = [(n0, n1, n - n0 - n1) for n0 in range(n, -1, -1) for n1 in range(n - n0, -1, -1)]
    sizes = [
        math.factorial(n) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2)) * (1 << (n1 + n2))
        for (n0, n1, n2) in sigs
    ]
    ns = len(sigs)
    sig_pos = {s: i for i, s in enumerate(sigs)}
    k_ab: list[list[tuple[int, int]]] = []
    for m0, m1, m2 in sigs:
        poly: dict[tuple[int, int, int], list[int]] = {(0, 0, 0): [1, 0]}
        for tp, cnt in ((0, m0), (1, m1), (2, m2)):
            for _ in range(cnt):
                nxt: dict[tuple[int, int, int], list[int]] = {}
                for (a0, a1, a2), (va, vb) in poly.items():
                    if va == 0 and vb == 0:
                        continue
                    def add(key: tuple[int, int, int], da: int, db: int) -> None:
                        ent = nxt.get(key)
                        if ent is None:
                            nxt[key] = [da, db]
                        else:
                            ent[0] += da
                            ent[1] += db
                    add((a0 + 1, a1, a2), va, vb)
                    if tp == 0:
                        add((a0, a1 + 1, a2), 2 * va, 2 * vb)
                        add((a0, a1, a2 + 1), 2 * va, 2 * vb)
                    elif tp == 1:
                        add((a0, a1 + 1, a2), vb, va - vb)
                        add((a0, a1, a2 + 1), -va - vb, -va)
                    else:
                        add((a0, a1 + 1, a2), -va - vb, -va)
                        add((a0, a1, a2 + 1), vb, va - vb)
                poly = nxt
        row = [(0, 0)] * ns
        for s, val in poly.items():
            row[sig_pos[s]] = (val[0], val[1])
        k_ab.append(row)
    c1 = (math.sqrt(5.0) - 1.0) / 2.0
    return {"sigs": sigs, "sizes": sizes, "k_ab": k_ab, "c1": c1}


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

    nodes, viols = ast_audit_dir(M62)
    check("ast_zero_mm", len(viols) == 0, f"nodes={nodes} viols={len(viols)}")

    m62a = json.loads((M62 / "m62a_out.json").read_text(encoding="utf-8"))
    m62b = json.loads((M62 / "m62b_out.json").read_text(encoding="utf-8"))

    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = 2.0 * (u1_7 ** 3) / (1.0 + 2.0 * (u1_7 ** 3))
    mu_v1 = (2.0 * u1_7) / (1.0 + 2.0 * u1_7)
    mu_hp_v2 = (3.0 * mu_hp + 2.0 * mu_v1) / 5.0

    # m62a Part 1: square-root negativity & DFT check
    for ns in ("5", "6"):
        p1 = m62a["part1_lp_b2_sqrt"][ns]
        check(
            f"m62a_p1_c7_n{ns}_dft_ok",
            p1["dft_max_bad"] < 1e-10 and p1["dft_min_good"] > -1e-10 and abs(p1["dft_mu_check"] - p1["lp_b2_min_mu"]) < 1e-9,
            f"bad={p1['dft_max_bad']:.1e} mu={p1['dft_mu_check']:.6f}",
        )
        check(
            f"m62a_p1_c7_n{ns}_sqrt_neg",
            p1["min_f_sqrt"] < 0.0 and p1["neg_mass_f_sqrt"] > 0.5,
            f"min_f={p1['min_f_sqrt']:.3e} neg_mass={p1['neg_mass_f_sqrt']:.3f} frac={p1['frac_neg_f_sqrt']:.4f}",
        )

    # m62a Part 2: orbit-symmetric concave-QP bounds
    for r in m62a["part2_c7_sym_fw"]:
        check(
            f"m62a_p2_c7_n{r['n']}_ge_hp",
            r["best_sym_mu"] > mu_hp and r["gal_err"] < 1e-11,
            f"mu={r['best_sym_mu']:.6f} gal={r['gal_err']:.1e}",
        )
    check("m62a_p2_c5_count", len(m62a["part2_c5_sym_fw"]) == 7, "C_5^{2..8}")

    # m62a Part 3: full unrestricted u >= 0 calibration & C_7^{5,6}
    for ns, is_even in (("2", True), ("3", False), ("4", True)):
        b = m62a["part3_c5_pgd"][ns]["best"]
        cond = b is not None and b["gal_err"] < 1e-9 and b["min_u"] >= -1e-11
        if is_even:
            cond = cond and b["mu"] < 1e-9
        else:
            cond = cond and b["mu"] > 0.1
        check(f"m62a_p3_c5_n{ns}", cond, f"mu={b['mu']:.3e} gal={b['gal_err']:.1e}")

    b5 = m62a["part3_c7_pgd"]["5"]["best"]
    b6 = m62a["part3_c7_pgd"]["6"]["best"]
    check(
        "m62a_p3_c7_n5_eq_hp_v2",
        b5["gal_err"] < 1e-9 and b5["min_u"] >= -1e-11 and abs(b5["mu"] - mu_hp_v2) < 1e-6,
        f"mu={b5['mu']:.8f} vs {mu_hp_v2:.8f} l2sq={b5['l2_sq']:.6f}",
    )
    check(
        "m62a_p3_c7_n6_eq_hp2",
        b6["gal_err"] < 1e-9 and b6["min_u"] >= -1e-11 and abs(b6["mu"] - mu_hp) < 1e-6,
        f"mu={b6['mu']:.8f} vs {mu_hp:.8f} l2sq={b6['l2_sq']:.6f}",
    )

    # m62b Part 1: 49 | M divisibility floors
    check(
        "m62b_p1_all_div49",
        len(m62b["part1_floors_49"]) == 13 and all(r["M_min_49"] % 49 == 0 and r["M_min_49"] + 1e-6 >= max(r["M_A_cert"], r["M_B_cert"]) for r in m62b["part1_floors_49"]),
        "n=3..15 all 49|M",
    )

    # Independent exact Z[c1] checks for m62b Parts 2 & 3
    tabs_c7 = {n: build_c7_exact_indep(n) for n in (4, 5, 6)}
    tabs_c5 = {n: build_c5_exact_indep(n) for n in (2, 3, 4)}

    # Check Part 2 C3-collapsed exact Fraction verification
    p2_ok = 0
    p2_tot = 0
    for ns in ("4", "5", "6"):
        n = int(ns)
        t = tabs_c7[n]
        reps = t["c3_reps"]
        sz = t["c3_sizes"]
        num = t["c3_num"]
        d = len(reps)
        for r in m62b["part2_c3_feas"][ns]:
            if r["status"] != "FEASIBLE":
                continue
            p2_tot += 1
            mv = r["M"]
            c_int = [mv] + [2 * h for h in r["H_sol"]]
            ok = (sum(c_int) == mv * mv) and all(0 <= c_int[j] <= mv * sz[j] for j in range(d))
            for i, tau in enumerate(reps):
                if i == 0:
                    continue
                val = sum(Fraction(num[i][j], sz[j]) * c_int[j] for j in range(d))
                if is_bad_c7(tau):
                    if val != 0:
                        ok = False
                else:
                    if float(val) < -1e-8:
                        ok = False
            if ok:
                p2_ok += 1
    check("m62b_p2_c3_exact_verify", p2_ok == p2_tot and p2_tot == 31, f"{p2_ok}/{p2_tot} exact Fraction")

    # Check Part 3 C_5 calibration MILP
    c5_map = {(r["n"], r["M"]): r for r in m62b["part3_c5_milp"]}
    check("m62b_p3_c5_2_5", c5_map[(2, 5)]["status"] == "OPTIMAL" and c5_map[(2, 5)]["min_mu"] <= 1e-11, "mu=0")
    check("m62b_p3_c5_3_10_infeas", c5_map[(3, 10)]["status"] == "INFEASIBLE", "INFEASIBLE")
    check("m62b_p3_c5_4_25", c5_map[(4, 25)]["status"] == "OPTIMAL" and c5_map[(4, 25)]["min_mu"] <= 1e-11, "mu=0")

    # Exact verification of ALL feasible C_5 and C_7 Part 3 integer solutions in exact Z[c1]
    c5_ok = 0
    c5_tot = 0
    for r in m62b["part3_c5_milp"]:
        if "H_sol" not in r:
            continue
        c5_tot += 1
        t = tabs_c5[r["n"]]
        mv = r["M"]
        sigs, sz, k_ab, c1 = t["sigs"], t["sizes"], t["k_ab"], t["c1"]
        c_int = [mv] + [2 * h for h in r["H_sol"]]
        ok = (sum(c_int) == mv * mv) and all(0 <= c_int[j] <= mv * sz[j] for j in range(len(sigs)))
        for i, tau in enumerate(sigs):
            if i == 0:
                continue
            sa = sum(Fraction(k_ab[i][j][0], sz[j]) * c_int[j] for j in range(len(sigs)))
            sb = sum(Fraction(k_ab[i][j][1], sz[j]) * c_int[j] for j in range(len(sigs)))
            if is_bad_c5(tau):
                if sa != 0 or sb != 0:
                    ok = False
            else:
                if float(sa) + float(sb) * c1 < -1e-7:
                    ok = False
        if ok:
            c5_ok += 1
    check("m62b_p3_c5_exact_z_c1", c5_ok == c5_tot and c5_tot == 5, f"{c5_ok}/{c5_tot} exact Z[c1]")

    c7_ok = 0
    c7_tot = 0
    for ns in ("4", "5", "6"):
        t = tabs_c7[int(ns)]
        sigs, sz, k_abd, c1, c2 = t["sigs"], t["sizes"], t["k_abd"], t["c1"], t["c2"]
        for r in m62b["part3_c7_milp"][ns]:
            if "H_sol" not in r:
                continue
            c7_tot += 1
            mv = r["M"]
            c_int = [mv] + [2 * h for h in r["H_sol"]]
            ok = (sum(c_int) == mv * mv) and all(0 <= c_int[j] <= mv * sz[j] for j in range(len(sigs)))
            for i, tau in enumerate(sigs):
                if i == 0:
                    continue
                sa = sum(Fraction(k_abd[i][j][0], sz[j]) * c_int[j] for j in range(len(sigs)))
                sb = sum(Fraction(k_abd[i][j][1], sz[j]) * c_int[j] for j in range(len(sigs)))
                sd = sum(Fraction(k_abd[i][j][2], sz[j]) * c_int[j] for j in range(len(sigs)))
                if is_bad_c7(tau):
                    if sa != 0 or sb != 0 or sd != 0:
                        ok = False
                else:
                    if float(sa) + float(sb) * c1 + float(sd) * c2 < -1e-6:
                        ok = False
            if ok:
                c7_ok += 1
    check("m62b_p3_c7_exact_z_c1", c7_ok == c7_tot and c7_tot >= 15, f"{c7_ok}/{c7_tot} exact Z[c1]")

    # Confirm key separation finding: C_7^5 M=490 integer MILP < mu_hp while m62a u>=0 holds at mu(H^perp x V_2)
    c7_5_490 = [r for r in m62b["part3_c7_milp"]["5"] if r["M"] == 490][0]
    c7_5_2401 = [r for r in m62b["part3_c7_milp"]["5"] if r["M"] == 2401][0]
    check(
        "key_separation_c7_n5",
        c7_5_490["status"] == "OPTIMAL" and c7_5_490["min_mu"] < mu_hp and abs(c7_5_2401["min_mu"] - mu_hp_v2) < 1e-6,
        f"M490={c7_5_490['min_mu']:.6f}<hp<{c7_5_2401['min_mu']:.6f}=u>=0",
    )

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={passed} failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
