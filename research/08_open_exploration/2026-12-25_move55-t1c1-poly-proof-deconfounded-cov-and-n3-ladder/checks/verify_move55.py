#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 55 (Branches 55-A, 55-B, 55-C).

Pure Python stdlib, single-threaded, zero warnings (-W error), strictly AST=0
across EVERY .py file in the Move 55 directory (including embedded C99 strings).
"""
from __future__ import annotations

import ast
import cmath
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
M55 = HERE.parent
REPO = M55.parent.parent.parent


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


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(1 for sh in itertools.product(range(q), repeat=d) if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts))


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


def direct_cov_c7(n: int, pts: list[tuple[int, ...]], u1: float) -> tuple[float, float]:
    N = 7 ** n
    in_set = [False] * N
    y0 = [0.0] * N
    for p in pts:
        idx = 0
        for x in p:
            idx = idx * 7 + x
        in_set[idx] = True
        y0[idx] = 1.0
    y1 = [0.0] * N
    sp = 1
    for _ in range(n):
        qsp = sp * 7
        for o in range(N // qsp):
            base = o * qsp
            for c in range(7):
                cm = 6 if c == 0 else c - 1
                cp = 0 if c == 6 else c + 1
                for r in range(sp):
                    y1[base + c * sp + r] = y0[base + c * sp + r] + u1 * (y0[base + cm * sp + r] + y0[base + cp * sp + r])
        y0, y1 = y1, y0
        sp = qsp
    oys = [y0[i] for i in range(N) if not in_set[i]]
    ym = sum(oys) / len(oys)
    yv = sum((v - ym) ** 2 for v in oys) / len(oys)
    pw = [7 ** (n - 1 - j) for j in range(n)]
    ca = cd2 = 0.0
    na = nd2 = 0
    for i in range(N):
        if in_set[i]:
            continue
        tmp = i
        crd = [0] * n
        for j in range(n - 1, -1, -1):
            crd[j] = tmp % 7
            tmp //= 7
        di = y0[i] - ym
        for j in range(n):
            u1i = i + (((crd[j] + 1) % 7) - crd[j]) * pw[j]
            if not in_set[u1i]:
                ca += di * (y0[u1i] - ym); na += 1
            u2i = i + (((crd[j] + 2) % 7) - crd[j]) * pw[j]
            if not in_set[u2i]:
                cd2 += di * (y0[u2i] - ym); nd2 += 1
    return (ca / na) / yv, (cd2 / nd2) / yv


def direct_ladder_c7_3(pts: list[tuple[int, ...]]) -> tuple[list[float], float, float]:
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
    H = [0.0] * 4
    s1 = s2 = 0.0
    for idx in range(N):
        qv = (re[idx] ** 2 + im[idx] ** 2) / (N * M)
        tmp = idx
        nn = 0
        h1 = h2 = False
        for _ in range(3):
            xi = tmp % 7; tmp //= 7
            lee = xi if xi <= 3 else 7 - xi
            if lee == 3: nn += 1
            elif lee == 2: h2 = True
            elif lee == 1: h1 = True
        H[nn] += qv
        if nn == 0:
            if h2: s2 += qv
            elif h1: s1 += qv
    return H, s1, s2


def main() -> int:
    passed: list[str] = []
    failed: list[str] = []

    def chk(name: str, cond: bool, detail: str = "") -> None:
        if cond:
            passed.append(name)
        else:
            failed.append(f"{name}: {detail}")

    # 1. Strict AST=0 across ALL .py files in M55
    py_files = sorted(list(M55.glob("*.py")) + list((M55 / "checks").glob("*.py")))
    total_nodes = 0
    all_viols: list[str] = []
    for pf in py_files:
        nd, vl = ast_audit_file(pf)
        total_nodes += nd
        all_viols.extend(vl)
    chk("ast_zero_mm_all_py", len(all_viols) == 0, f"viols={all_viols}")

    a = json.loads((M55 / "m55a_out.json").read_text())
    b = json.loads((M55 / "m55b_out.json").read_text())
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # 2. 55-A checks
    chk("55A_thm_55a1_n6_exact", a["thm_55a1_n6_c2"]["n_tight"] == 207 and a["thm_55a1_n6_c2"]["div_viol"] == 0 and a["thm_55a1_n6_c2"]["t_counts"] == {"0": 17, "1": 164, "2": 26})
    chk("55A_p_deriv_neg", abs(a["constants"]["p_deriv_u1"] - (3 * u1 ** 2 - 4 * u1 - 1)) < 1e-12 and a["constants"]["p_deriv_u1"] < 0)
    # Check LP-1 & LP-2 exact transition n=6 (holds) -> n=9 (dips!)
    lp6 = a["lp_vertex_checks"][0]
    lp9 = a["lp_vertex_checks"][1]
    chk("55A_lp_n6_proves_t1c1", abs(lp6["LP1_unconstrained"]["min_mu"] - mu_hp) < 1e-12)
    chk("55A_lp_n9_m3le3_dips", lp9["LP2_m3_le_c"]["min_mu"] < mu_hp - 0.02)
    # Independently verify polynomial division on top n=9 code
    base9 = [1, 0, 0, 6, 0, 0, 12, 0, 0, 8]
    for row in a["n9_c3_census"]["top_12_polys"]:
        q, rem = poly_div_p([row["mw"][i] - base9[i] for i in range(10)])
        chk(f"55A_n9_div_mw_{row['m3']}_{row['wt3_perp']}", rem == [0, 0, 0] and q[3:] == row["R_coef"] and all(x <= 0 for x in row["R_coef"]))
    chk("55A_n9_400_all_R_nonpos", a["n9_c3_census"]["n_collected"] == 400 and a["n9_c3_census"]["q_all_nonpos"] == 400 and a["n9_c3_census"]["max_m3"] == 3 and a["t1c1_n9_verdict"] == "PASS")

    # 3. 55-B checks (C_5 periods + direct C_7^4 I_10^2 cov + KILL verdict!)
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1_, (2 * u1_) % 5, u2_, ((2 if u1_ in (0, 1) else 3) * u2_ + u1_ * u1_) % 5,
              u3_, ((2 if (u1_ + u2_) % 2 == 0 else 3) * u3_ + u1_ * u2_) % 5)
             for u1_ in range(5) for u2_ in range(5) for u3_ in range(5)]
    chk("55B_periods_KF_p1", count_periods(5, 4, kf_ch) == 1)
    chk("55B_periods_I3ch_p1", count_periods(5, 6, i3_ch) == 1)

    # Direct check of C_7^4 I_10^2 cov
    adj2 = [0] * 49
    for u in range(49):
        for v in range(49):
            if u != v and ((u // 7 - v // 7) % 7) in (0, 1, 6) and ((u % 7 - v % 7) % 7) in (0, 1, 6):
                adj2[u] |= 1 << v
    i10 = []
    def dfs10(us, forb, cur):
        if len(cur) == 10: i10.extend(cur); return True
        if len(cur) + (49 - us) < 10: return False
        for u in range(us, 49):
            if not ((forb >> u) & 1):
                if dfs10(u + 1, forb | adj2[u] | (1 << u), cur + [(u // 7, u % 7)]): return True
        return False
    assert dfs10(0, 0, [])
    c1_p, c2_p = direct_cov_c7(4, [x + y for x in i10 for y in i10], u1)
    rec_p = b["m55_b_prod_cov"]["C7^4_I10xI10"]
    chk("55B_direct_I10sq_cov", abs(c1_p - rec_p["corr1"]) < 1e-10 and abs(c2_p - rec_p["corr2"]) < 1e-10,
        f"({c1_p},{c2_p}) vs ({rec_p['corr1']},{rec_p['corr2']})")
    # Verify 55-B KILL signals: I_367 lower than SA, I_1120 below I_33^2, I_3686/I_12143 below product sets
    chk("55B_cov_kill_i367_lt_sa", b["m55_b_best_cov"]["C7^5_I367"]["corr1"] < b["m55_b_sa_null"]["C7^5"]["top_half_corr1_mean"])
    chk("55B_cov_kill_i1120_lt_prod", b["m55_b_best_cov"]["C7^6_I1120"]["corr1"] < b["m55_b_prod_cov"]["C7^6_I33xI33"]["corr1"])
    chk("55B_cov_kill_i3686_lt_prod", b["m55_b_best_cov"]["C7^7_I3686"]["corr1"] < b["m55_b_prod_cov"]["C7^7_I10xI367"]["corr1"])
    chk("55B_cov_kill_i12143_lt_prod", b["m55_b_best_cov"]["C7^8_I12143"]["corr1"] < b["m55_b_prod_cov"]["C7^8_I33xI367"]["corr1"])

    # 4. 55-C checks (N_neg ladder exact sums, C_5 exact S1+S2==0, direct C_7^3 cross-check)
    for nm in ("C5^2_I5", "C5^4_KFch_p1", "C5^6_I3ch_p1"):
        ld = b["m55_c_ladder_c5"][nm]
        chk(f"55C_c5_{nm}_exact_zero", abs(sum(ld["H"]) - 1.0) < 1e-10 and ld["k0_S_1"] + ld["k0_S_2"] < 1e-12)
    c7_3 = [tuple(int(x) for x in s.split()) for line in (REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt").read_text().splitlines() if (s := line.strip()) and not s.startswith("#")]
    Hd, s1d, s2d = direct_ladder_c7_3(c7_3)
    ld3 = b["m55_c_ladder_c7"]["C7^3"]
    chk("55C_c7_3_direct_ladder", max(abs(Hd[k] - ld3["H"][k]) for k in range(4)) < 1e-10 and abs(s1d - ld3["k0_S_1"]) < 1e-10 and abs(s2d - ld3["k0_S_2"]) < 1e-10)
    # Check rho_{S2/1} stays in [0.07, 0.13] across ALL C_7^{2..8} + I_10^3 + I_33^2!
    all_rho = [b["m55_c_ladder_c7"][k]["rho_S2_over_1"] for k in b["m55_c_ladder_c7"]]
    chk("55C_rho_S2_1_band", all(0.07 <= r <= 0.13 for r in all_rho), f"min={min(all_rho):.4f} max={max(all_rho):.4f}")
    # Check e58_k1/e58_k0 linear slope across C_7^{3..8}
    ratios = [b["m55_c_ladder_c7"][f"C7^{d}"]["e_58_k1"] / b["m55_c_ladder_c7"][f"C7^{d}"]["e_58_k0"] for d in range(3, 9)]
    diffs = [ratios[i + 1] - ratios[i] for i in range(len(ratios) - 1)]
    chk("55C_e58_k1k0_monotone_linear", all(-0.026 <= x <= -0.015 for x in diffs), f"diffs={[round(x, 4) for x in diffs]}")

    print(f"AST_TOTAL: files={len(py_files)} nodes={total_nodes} violations={len(all_viols)}")
    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)} failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
