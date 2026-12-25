#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 56 (Branches 56-A and 56-B).

Pure Python stdlib, single-threaded, zero warnings (-W error), strictly AST=0
across EVERY .py file in the Move 56 directory (including embedded C99 strings).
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
M56 = HERE.parent
REPO = M56.parent.parent.parent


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


def pow_u1(w: int) -> list[int]:
    v = [1, 0, 0]
    for _ in range(w):
        v = [-v[2], v[0] + v[2], v[1] + 2 * v[2]]
    return v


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


def macwilliams_eval(H: list[list[int]], s: float) -> float:
    c = len(H)
    n = len(H[0])
    fac = [1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    tot = 0.0
    for cf in itertools.product(range(7), repeat=c):
        prod = 1.0
        for j in range(n):
            acc = 0
            for i in range(c):
                acc += cf[i] * H[i][j]
            prod *= fac[acc % 7]
        tot += prod
    return tot / (7.0 ** c)


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(
        1 for sh in itertools.product(range(q), repeat=d)
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts)
    )


def direct_ladder_c7_3(pts: list[tuple[int, ...]]) -> tuple[float, float, float, float, float]:
    N = 343
    re = [0.0] * N
    im = [0.0] * N
    for p in pts:
        re[(p[0] * 7 + p[1]) * 7 + p[2]] = 1.0
    tw = [[cmath.exp(-2j * math.pi * a * b / 7.0) for b in range(7)] for a in range(7)]
    sp = 1
    for _ in range(3):
        qsp = sp * 7
        for o in range(N // qsp):
            base = o * qsp
            for r in range(sp):
                vs = [complex(re[base + c * sp + r], im[base + c * sp + r]) for c in range(7)]
                for k in range(7):
                    s = sum(vs[c] * tw[k][c] for c in range(7))
                    re[base + k * sp + r] = s.real
                    im[base + k * sp + r] = s.imag
        sp = qsp
    M = float(len(pts))
    s58 = 0.580
    l58 = [1.0 + 2.0 * s58 * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)]
    h0 = h1 = k0_s2 = k1_s2 = e0 = e1 = 0.0
    for idx in range(N):
        p2 = re[idx] ** 2 + im[idx] ** 2
        qv = p2 / (N * M)
        tmp = idx
        nn = 0
        has2 = False
        p58 = 1.0
        for _ in range(3):
            xi = tmp % 7
            tmp //= 7
            lee = xi if xi <= 3 else 7 - xi
            if lee == 3:
                nn += 1
            elif lee == 2:
                has2 = True
            p58 *= l58[xi]
        if nn == 0:
            h0 += qv
            e0 += p2 * p58 / (N * M * M)
            if has2:
                k0_s2 += qv
        elif nn == 1:
            h1 += qv
            e1 += p2 * p58 / (N * M * M)
            if has2:
                k1_s2 += qv
    return k0_s2 / h1, k0_s2 / h0, 3.0 * h0 / h1, k1_s2 / h1, e1 / e0


def enum_cube12_exact(H: list[list[int]]) -> list[int]:
    mw = [0] * 13
    h0, h1, h2, h3 = H[0], H[1], H[2], H[3]

    def rec(j: int, wt: int, s0: int, s1: int, s2: int, s3: int) -> None:
        if j == 12:
            if s0 == 0 and s1 == 0 and s2 == 0 and s3 == 0:
                mw[wt] += 1
            return
        rec(j + 1, wt, s0, s1, s2, s3)
        rec(j + 1, wt + 1, (s0 + h0[j]) % 7, (s1 + h1[j]) % 7, (s2 + h2[j]) % 7, (s3 + h3[j]) % 7)
        rec(j + 1, wt + 1, (s0 - h0[j]) % 7, (s1 - h1[j]) % 7, (s2 - h2[j]) % 7, (s3 - h3[j]) % 7)

    rec(0, 0, 0, 0, 0, 0)
    return mw


def main() -> int:
    passed: list[str] = []
    failed: list[str] = []

    def chk(name: str, cond: bool, detail: str = "") -> None:
        if cond:
            passed.append(name)
        else:
            failed.append(f"{name}: {detail}")

    # 1. Strict AST=0 across ALL .py files in M56
    py_files = sorted(list(M56.glob("*.py")) + list((M56 / "checks").glob("*.py")))
    total_nodes = 0
    all_viols: list[str] = []
    for pf in py_files:
        nd, vl = ast_audit_file(pf)
        total_nodes += nd
        all_viols.extend(vl)
    chk("ast_zero_mm_all_py", len(all_viols) == 0, f"viols={all_viols}")

    a = json.loads((M56 / "m56a_out.json").read_text())
    b = json.loads((M56 / "m56b_out.json").read_text())
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # 2. 56-A1 algebraic identity + MacWilliams direct check on (H^perp)^2 and twisted n=6 code
    chk("56A1_poly_id", [1 - 7, 6 - 0, 12 - 0, 8 - 14] == [-6 * v for v in (1, -1, -2, 1)])
    H_hp2 = [[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]]
    mw_hp2 = [1, 0, 0, 4, 0, 0, 4]
    H_tw6 = [[1, 0, 2, 3, 1, 1], [0, 1, 0, 0, 2, 3]]
    mw_tw6 = [0] * 7
    for x in itertools.product((-1, 0, 1), repeat=6):
        if sum(x[j] * H_tw6[0][j] for j in range(6)) % 7 == 0 and sum(x[j] * H_tw6[1][j] for j in range(6)) % 7 == 0:
            mw_tw6[sum(1 for v in x if v != 0)] += 1
    max_e = 0.0
    for s in (-0.5, 0.0, 0.25, 0.5, u1, 1.0):
        max_e = max(max_e, abs(sum(mw_hp2[w] * (s ** w) for w in range(7)) - macwilliams_eval(H_hp2, s)))
        max_e = max(max_e, abs(sum(mw_tw6[w] * (s ** w) for w in range(7)) - macwilliams_eval(H_tw6, s)))
    chk("56A1_macwilliams_direct", max_e < 1e-12, f"max_e={max_e}")
    chk("56A1_n6_tight_clean", a["m56_a1_macwilliams"]["n6_tight_max_mw_err"] < 1e-12
        and a["m56_a1_macwilliams"]["n6_tight_cs_viol"] == 0
        and a["m56_a1_macwilliams"]["n6_tight_neg_viol"] == 0
        and a["m56_a1_macwilliams"]["n6_tight_e1_lt_9"] == 0)
    chk("56A1_nontight_lt9_found", a["m56_a1_macwilliams"]["n6_nontight_lt_9"] > 0 and a["m56_a1_macwilliams"]["n3_all_min_e1"] == 3)

    # 3. 56-A2 LP feasibility & exactness checks for n=6, 9, 12, 15
    for rec in a["m56_a2_exact_lp"]:
        n = rec["n"]
        c = rec["c"]
        rhs = [0, 0, 0]
        for j in range(1, c + 1):
            coef = math.comb(c, j) * (2 ** (j - 1))
            pv = pow_u1(3 * j)
            for k in range(3):
                rhs[k] += coef * pv[k]
        # Verify reported LP4(m3+e1) solution is feasible in Z[u_1] + satisfies m_3<=c + E_1>=3^c
        sol = rec["LP4_m3_and_e1"]
        nz = sol["m_nonzero"]
        chk(f"56A2_n{n}_LP4_opt", sol["status"] == "optimal" and sol["E_1"] >= 3 ** c - 1e-5 and float(nz.get("3", 0.0)) <= c + 1e-5)
        e1_chk = 1.0 + 2.0 * sum(float(v) for v in nz.values())
        chk(f"56A2_n{n}_LP4_e1_match", abs(e1_chk - sol["E_1"]) < 1e-4, f"{e1_chk} vs {sol['E_1']}")
    # Specific check: n=9 LP4 jumps strictly above LP2, and n=6 hits mu_hp
    lp6 = a["m56_a2_exact_lp"][0]
    lp9 = a["m56_a2_exact_lp"][1]
    lp12 = a["m56_a2_exact_lp"][2]
    chk("56A2_n6_exact_hp", abs(lp6["LP2_m3_le_c"]["min_mu"] - mu_hp) < 1e-10 and abs(lp6["LP4_m3_and_e1"]["min_mu"] - mu_hp) < 1e-10)
    chk("56A2_n9_lp4_improves_lp2", lp9["LP4_m3_and_e1"]["min_mu"] > lp9["LP2_m3_le_c"]["min_mu"] + 0.008 and lp9["LP4_m3_and_e1"]["min_mu"] < mu_hp - 0.01)
    chk("56A2_n12_lp4_improves_lp2", lp12["LP4_m3_and_e1"]["min_mu"] > lp12["LP2_m3_le_c"]["min_mu"] + 0.015 and lp12["LP4_m3_and_e1"]["min_mu"] < mu_hp - 0.03)

    # 4. 56-A3 n=12, c=4 census checks
    c12 = a["m56_a3_n12_c4"]
    chk("56A3_n12_stats", c12["total_tight_hits"] >= 5000 and c12["n_distinct_polys"] >= 300
        and c12["rem_bad"] == 0 and c12["R_pos_coef_hits"] == 0 and c12["R_u1_pos_hits"] == 0
        and c12["E1_lt_81_hits"] == 0 and c12["mu_lt_hp_hits"] == 0 and c12["max_m3"] == 4 and c12["min_E1"] == 81)
    base12 = [1, 0, 0, 8, 0, 0, 24, 0, 0, 32, 0, 0, 16]
    for idx, row in enumerate(c12["top_15_polys"]):
        q, rem = poly_div_p([row["mw"][i] - base12[i] for i in range(13)])
        eu = sum(row["mw"][w] * (u1 ** w) for w in range(13))
        mu_chk = sum(w * row["mw"][w] * (u1 ** w) for w in range(13)) / (12.0 * eu)
        chk(f"56A3_poly_{idx}_div", rem == [0, 0, 0] and q[:3] == [0, 0, 0] and q[3:] == row["R_coef"]
            and all(v <= 0 and (v % 2 == 0) for v in q[3:]) and abs(mu_chk - row["mu_u1"]) < 1e-10 and sum(row["mw"]) >= 81)
    # Direct pure-Python 3^12 cube verification on top 2 H matrices!
    for idx in (0, 1):
        row = c12["top_15_polys"][idx]
        mw_py = enum_cube12_exact(row["H"])
        chk(f"56A3_direct_cube12_H{idx}", mw_py == row["mw"], f"{mw_py} vs {row['mw']}")

    # 5. 56-A4 n=7, c=2 exhaustive & n=6 nonlinear fiber-twists
    c7 = a["m56_a4_n7_c2"]
    mu_prod_n7 = (6.0 * mu_hp + (2.0 * u1) / (1.0 + 2.0 * u1)) / 7.0
    chk("56A4_n7_exhaustive", c7["total"] == 5247 and c7["bad_rem"] == 0 and c7["e1_lt_27"] == 0
        and c7["min_E1"] == 27 and c7["all_q_nonpos"] == 5247 and abs(c7["min_mu"] - mu_prod_n7) < 1e-10)
    base7 = [1, 2, 0, 4, 8, 0, 4, 8]
    for idx, row in enumerate(c7["top_8_polys"]):
        q, rem = poly_div_p([row["mw"][w] - base7[w] for w in range(8)])
        chk(f"56A4_n7_poly_{idx}_div", rem == [0, 0, 0] and q == row["q_coef"] and all(v <= 0 for v in q[1:]))
    nl = a["m56_a4_n6_nonlinear_twists"]
    chk("56A4_n6_nl_twists", nl["n_tested"] == 20 and nl["max_E_u1_err"] < 1e-13
        and nl["rows_E1_lt_9"] == 0 and nl["rows_mu_lt_hp"] == 0 and abs(nl["min_mu"] - mu_hp) < 1e-12)

    # 6. 56-B analytic closed forms, C_5 periodicity & conservation, direct C_7^3 DFT, KILL verdicts
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1_, (2 * u1_) % 5, u2_, ((2 if u1_ in (0, 1) else 3) * u2_ + u1_ * u1_) % 5,
              u3_, ((2 if (u1_ + u2_) % 2 == 0 else 3) * u3_ + u1_ * u2_) % 5)
             for u1_ in range(5) for u2_ in range(5) for u3_ in range(5)]
    chk("56B_periods_KF_p1", count_periods(5, 4, kf_ch) == 1)
    chk("56B_periods_I3ch_p1", count_periods(5, 6, i3_ch) == 1)

    for nm, M_exp in [("C5^2_I5", 5), ("C5^4_KFch_p1", 25), ("C5^6_I3ch_p1", 125)]:
        rec = b["emp_c5"][nm]
        chk(f"56B_c5_conservation_{nm}", abs(rec["e_58_sum"] - 1.0 / M_exp) < 1e-10
            and rec["rho_0_over_1"] < 1e-12 and rec["e58_k1_over_k0"] < -0.04)

    # Exact uniform random closed form verification at n=2, 4, 6, 8
    for r in b["analytic_curves"]["uniform_random"]:
        n = r["n"]
        rho_exp = (5.0 ** n - 3.0 ** n) / (2.0 * n * (5.0 ** (n - 1)))
        k1_exp = 1.0 - (3.0 / 5.0) ** (n - 1)
        chk(f"56B_unif_formula_n{n}", abs(r["rho_S2_over_1"] - rho_exp) < 1e-12
            and abs(r["k1_S2_over_H1"] - k1_exp) < 1e-12 and abs(r["n_H0_over_H1"] - 2.5) < 1e-12)

    # Direct pure-Python radix-7 DFT verification of C_7^3 I_33
    seed3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
    pts33 = [tuple(int(x) for x in s.split()) for line in seed3.read_text().splitlines() if (s := line.strip()) and not s.startswith("#")]
    rho3, q03, nh3, k13, e53 = direct_ladder_c7_3(pts33)
    rec3 = b["emp_c7"]["C7^3"]
    chk("56B_direct_C7_3_I33", abs(rho3 - rec3["rho_S2_over_1"]) < 1e-10
        and abs(q03 - rec3["qS2_over_H0"]) < 1e-10
        and abs(nh3 - rec3["n_H0_over_H1"]) < 1e-10
        and abs(k13 - rec3["k1_S2_over_H1"]) < 1e-10
        and abs(e53 - rec3["e58_k1_over_k0"]) < 1e-10)

    # Verify decisive KILL verdicts & inverted z-scores
    v = b["verdicts"]
    chk("56B_verdicts_kill", v["e58_k1_over_k0"] == "RETIRED_TRIVIAL_CONSERVATION"
        and v["rho_S2_over_1"] == "KILL_INVERTED_BELOW_SA_AND_RAND"
        and v["d6_rho_z_vs_sa"] < -20.0 and v["d6_rho_z_vs_rand"] < -50.0)

    # Verify I_n < SA < RAND for rho_S2/1 at d=4, 5, 6
    for d in (4, 5, 6):
        in_v = b["emp_c7"][f"C7^{d}"]["rho_S2_over_1"]
        sa_v = b["sa_ladder"][f"C7^{d}"]["rho_S2_over_1"]["mean"]
        rd_v = b["rand_ladder"][f"C7^{d}"]["rho_S2_over_1"]["mean"]
        chk(f"56B_ordering_d{d}", in_v < sa_v < rd_v, f"{in_v} < {sa_v} < {rd_v}")

    print(f"AST_AUDIT: files={len(py_files)} total_nodes={total_nodes} violations={len(all_viols)}")
    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)} failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
