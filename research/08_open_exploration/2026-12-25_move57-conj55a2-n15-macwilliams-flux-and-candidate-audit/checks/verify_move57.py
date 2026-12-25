#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 57 (Branches 57-A, 57-B, 57-C).

Pure Python stdlib, single-threaded, zero warnings (-W error), strictly AST=0
across EVERY .py file in the Move 57 directory (including embedded C99 strings).
"""
from __future__ import annotations

import ast
import cmath
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
M57 = HERE.parent
REPO = M57.parent.parent.parent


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


def line_formula_direct(H: list[list[int]], s: float) -> float:
    c = len(H)
    n = len(H[0])
    ck = [2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in (1, 2, 3)]
    fac = [1.0 + ck[k - 1] * s for k in (1, 2, 3)]
    ps = 1.0 - s - 2.0 * s * s + s ** 3
    lsum = 0.0
    for cf in itertools.product(range(7), repeat=c):
        lead = 0
        for v in cf:
            if v != 0:
                lead = v
                break
        if lead != 1:
            continue
        cnt = [0, 0, 0, 0]
        for j in range(n):
            r = sum(cf[i] * H[i][j] for i in range(c)) % 7
            cnt[r if r <= 3 else 7 - r] += 1
        m = min(cnt[1], cnt[2], cnt[3])
        a, b, d = cnt[1] - m, cnt[2] - m, cnt[3] - m
        g = (
            (fac[0] ** a) * (fac[1] ** b) * (fac[2] ** d)
            + (fac[0] ** b) * (fac[1] ** d) * (fac[2] ** a)
            + (fac[0] ** d) * (fac[1] ** a) * (fac[2] ** b)
        ) / 3.0
        lsum += ((1.0 + 2.0 * s) ** cnt[0]) * (ps ** (m - 1)) * g
    sub = sum(math.comb(c, k) * (6.0 ** k) * ((1.0 + 2.0 * s) ** (3 * (c - k))) * (ps ** (k - 1)) for k in range(1, c + 1))
    return (6.0 * lsum - sub) / (7.0 ** c)


def mitm_cube15_py(H: list[list[int]]) -> list[int]:
    """Independent pure-Python meet-in-the-middle 3^8 + 3^7 check for n=15, c=5."""
    cnt_L: dict[tuple[int, int, int, int, int], list[int]] = {}
    for xL in itertools.product((0, 1, -1), repeat=8):
        wt = sum(1 for v in xL if v != 0)
        syn = tuple(sum(xL[j] * H[i][j] for j in range(8)) % 7 for i in range(5))
        arr = cnt_L.get(syn)
        if arr is None:
            arr = [0] * 9
            cnt_L[syn] = arr
        arr[wt] += 1
    mw = [0] * 16
    for xR in itertools.product((0, 1, -1), repeat=7):
        wtR = sum(1 for v in xR if v != 0)
        csyn = tuple((-sum(xR[j] * H[i][8 + j] for j in range(7))) % 7 for i in range(5))
        arr = cnt_L.get(csyn)
        if arr is not None:
            for wtL, v in enumerate(arr):
                if v:
                    mw[wtL + wtR] += v
    return mw


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    return sum(
        1 for sh in itertools.product(range(q), repeat=d)
        if all(tuple((p[k] + sh[k]) % q for k in range(d)) in s for p in pts)
    )


def direct_flux_c7_3(pts: list[tuple[int, ...]]) -> tuple[float, float, float, float]:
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
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    ck = [2.0 * math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)]
    lk = [1.0 + u1 * ck[xi] for xi in range(7)]
    dk = [(ck[xi] / lk[xi]) if (xi <= 3 and xi < 3) or (xi >= 5) else 0.0 for xi in range(7)]
    M = float(len(pts))
    h0 = h1 = lhs = rhs = 0.0
    for idx in range(N):
        qv = (re[idx] ** 2 + im[idx] ** 2) / (N * M)
        tmp = idx
        nn = 0
        prod = 1.0
        sd = 0.0
        for _ in range(3):
            xi = tmp % 7
            tmp //= 7
            lee = xi if xi <= 3 else 7 - xi
            if lee == 3:
                nn += 1
            else:
                prod *= lk[xi]
                sd += dk[xi]
        if nn == 0:
            h0 += qv
            lhs += qv * prod * sd
        elif nn == 1:
            h1 += qv
            rhs += qv * prod / u1
    lam0 = 1.0 + 2.0 * u1
    avg_d0 = lhs / (3.0 * h0 * (lam0 ** 2))
    avg_w1 = rhs / ((h1 / u1) * (lam0 ** 2))
    return avg_d0, avg_w1, 3.0 * h0 / h1, abs(lhs - rhs) / max(1.0, abs(lhs))


def main() -> int:
    passed: list[str] = []
    failed: list[str] = []

    def chk(name: str, cond: bool, detail: str = "") -> None:
        if cond:
            passed.append(name)
        else:
            failed.append(f"{name}: {detail}")

    py_files = sorted(list(M57.glob("*.py")) + list((M57 / "checks").glob("*.py")))
    total_nodes = 0
    all_viols: list[str] = []
    for pf in py_files:
        nd, vl = ast_audit_file(pf)
        total_nodes += nd
        all_viols.extend(vl)
    chk("ast_zero_mm_all_py", len(all_viols) == 0, f"viols={all_viols}")

    a = json.loads((M57 / "m57a_out.json").read_text())
    b = json.loads((M57 / "m57b_out.json").read_text())
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    u2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    u3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # 1. 57-A1 line-formula direct check on (H^perp)^2 and twisted n=6 (m4=1)
    H_hp2 = [[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]]
    H_tw6 = [[1, 0, 2, 3, 1, 1], [0, 1, 0, 0, 2, 3]]
    mw_tw6 = [0] * 7
    for x in itertools.product((-1, 0, 1), repeat=6):
        if sum(x[j] * H_tw6[0][j] for j in range(6)) % 7 == 0 and sum(x[j] * H_tw6[1][j] for j in range(6)) % 7 == 0:
            mw_tw6[sum(1 for v in x if v != 0)] += 1
    t_tw6 = mw_tw6[4] // 2
    max_lf = 0.0
    for s in (-0.5, 0.0, 0.25, 0.5, u1, 0.75, 1.0, u2, u3):
        max_lf = max(max_lf, abs(0.0 - line_formula_direct(H_hp2, s)))
        max_lf = max(max_lf, abs(-2.0 * t_tw6 * (s ** 3) - line_formula_direct(H_tw6, s)))
    chk("57A1_line_formula_direct", max_lf < 1e-12 and a["m57_a1_line_formula"]["max_err"] < 1e-12, f"{max_lf}")

    # 2. 57-A2 LP suite verification
    lps = {r["n"]: r for r in a["m57_a2_r_lp_suite"]}
    chk("57A2_n6_j0", lps[6]["j_star_no_e1"] == 0 and abs(lps[6]["LP_R0"]["min_mu"] - mu_hp) < 1e-10)
    chk("57A2_n9_R1_closes", lps[9]["j_star_no_e1"] == 1 and abs(lps[9]["LP_R1"]["min_mu"] - mu_hp) < 1e-10)
    chk("57A2_n12_j4", lps[12]["j_star_no_e1"] == 4 and abs(lps[12]["LP_Rall"]["min_mu"] - mu_hp) < 1e-10)
    chk("57A2_n15_j7", lps[15]["j_star_no_e1"] == 7 and abs(lps[15]["LP_Rall"]["min_mu"] - mu_hp) < 1e-10)

    # 3. 57-A3 n=15, c=5 census + direct pure-Python MITM on top 2 H matrices
    c15 = a["m57_a3_n15_c5"]
    chk("57A3_n15_stats", c15["mitm_self_check_diff"] == 0 and c15["total_tight_hits"] >= 5000
        and c15["n_distinct_polys"] >= 350 and c15["rem_bad"] == 0
        and c15["R_pos_coef_hits"] == 0 and c15["R_u1_pos_hits"] == 0 and c15["R_u2_pos_hits"] == 0
        and c15["E1_lt_243_hits"] == 0 and c15["mu_lt_hp_hits"] == 0
        and c15["max_m3"] == 5 and c15["max_m3_plus_m4"] == 5 and c15["min_E1"] == 243)
    base15 = [1, 0, 0, 10, 0, 0, 40, 0, 0, 80, 0, 0, 80, 0, 0, 32]
    for idx, row in enumerate(c15["top_15_polys"]):
        q, rem = poly_div_p([row["mw"][i] - base15[i] for i in range(16)])
        eu = sum(row["mw"][w] * (u1 ** w) for w in range(16))
        mu_chk = sum(w * row["mw"][w] * (u1 ** w) for w in range(16)) / (15.0 * eu)
        ru1 = sum(q[3 + k] * (u1 ** k) for k in range(10))
        ru2 = sum(q[3 + k] * (u2 ** k) for k in range(10))
        chk(f"57A3_poly_{idx}_div", rem == [0, 0, 0] and q[:3] == [0, 0, 0] and q[3:] == row["R_coef"]
            and all(v <= 0 and (v % 2 == 0) for v in q[3:]) and abs(mu_chk - row["mu_u1"]) < 1e-10
            and abs(ru1 - row["R_u"][0]) < 1e-9 and abs(ru2 - row["R_u"][1]) < 1e-9
            and row["m3"] + row["m4"] <= 5 and sum(row["mw"]) >= 243)
    for idx in (0, 1):
        row = c15["top_15_polys"][idx]
        mw_py = mitm_cube15_py(row["H"])
        chk(f"57A3_direct_mitm15_H{idx}", mw_py == row["mw"], f"mismatch at idx={idx}")

    # 4. 57-A4 n=6 nonlinear fiber-twist quotients
    nlq = a["m57_a4_n6_nl_quotients"]
    chk("57A4_n6_nl_all_nonpos", nlq["n_tested"] == 20 and nlq["bad_rem"] == 0 and nlq["all_q_nonpos"] == 20)

    # 5. 57-B flux balance identity + C_5 periodicity + direct C_7^3 DFT check
    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
             for u in range(5) for v in range(5)]
    i3_ch = [(u1_, (2 * u1_) % 5, u2_, ((2 if u1_ in (0, 1) else 3) * u2_ + u1_ * u1_) % 5,
              u3_, ((2 if (u1_ + u2_) % 2 == 0 else 3) * u3_ + u1_ * u2_) % 5)
             for u1_ in range(5) for u2_ in range(5) for u3_ in range(5)]
    chk("57B_periods_KF_p1", count_periods(5, 4, kf_ch) == 1)
    chk("57B_periods_I3ch_p1", count_periods(5, 6, i3_ch) == 1)
    chk("57B_global_flux_err", b["max_flux_rel_err"] < 1e-12 and b["max_ratio_err"] < 1e-12)
    for nm in ("C5^2_I5", "C5^4_KFch_p1", "C5^6_I3ch_p1"):
        chk(f"57B_c5_d0_eq_2_{nm}", abs(b["flux_c5"][nm]["avg_deriv_0"] - 2.0) < 1e-10)
    seed3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
    pts33 = [tuple(int(x) for x in s.split()) for line in seed3.read_text().splitlines() if (s := line.strip()) and not s.startswith("#")]
    d0_3, w1_3, nh_3, fe_3 = direct_flux_c7_3(pts33)
    rec3 = b["flux_c7"]["C7^3"]
    chk("57B_direct_C7_3_flux", fe_3 < 1e-13 and abs(d0_3 - rec3["avg_deriv_0"]) < 1e-10
        and abs(w1_3 - rec3["avg_wt_1"]) < 1e-10 and abs(nh_3 - rec3["n_H0_over_H1"]) < 1e-10)
    chk("57B_verdict", b["flux_verdict"] == "FLUX_EXACT_ATTENUATION_EXPLAINED")

    # 6. 57-C independent verification of all 5 user candidate numbers
    exp_vals = {
        "146097^(1/10)": (146097.0 ** 0.1, "IN_CORRIDOR"),
        "23/7": (23.0 / 7.0, "IN_CORRIDOR"),
        "160/49": (160.0 / 49.0, "IN_CORRIDOR"),
        "343/104": (343.0 / 104.0, "IN_CORRIDOR"),
        "(28 + 2/7)^(1/3)": ((198.0 / 7.0) ** (1.0 / 3.0), "BELOW_LB"),
    }
    for row in b["candidate_audit_57c"]["candidates"]:
        ev, est = exp_vals[row["label"]]
        chk(f"57C_{row['label']}", abs(row["value"] - ev) < 1e-12 and row["status"] == est)

    print(f"AST_AUDIT: files={len(py_files)} total_nodes={total_nodes} violations={len(all_viols)}")
    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={len(passed)} failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    raise SystemExit(main())
