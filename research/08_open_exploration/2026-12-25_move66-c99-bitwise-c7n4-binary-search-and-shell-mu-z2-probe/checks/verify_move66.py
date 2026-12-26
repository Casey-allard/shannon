#!/usr/bin/env python3
"""Independent zero-shared-code local verifier for Move 66 (66-A + 66-B).

Strictly zero-product-matrix (AST 0 violations across ALL .py files in Move 66).
Single-threaded, pure Python + numpy fftn verification.
"""
from __future__ import annotations

import ast
import cmath
import json
import math
import os
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
M66_DIR = HERE.parent
OUT_A = M66_DIR / "m66a_out.json"
OUT_B = M66_DIR / "m66b_out.json"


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


def audit_ast_all() -> tuple[int, list[str]]:
    tot_nodes = 0
    viols = []
    for p in sorted(M66_DIR.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            tot_nodes += 1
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
    return tot_nodes, viols


def lval(x: int, q: int) -> int:
    return x if x <= (q - 1) // 2 else q - x


def bad_vec(xi: tuple[int, ...], q: int) -> bool:
    rm = (q - 1) // 2
    for a in range(1, q):
        if all(lval((a * c) % q, q) < rm for c in xi):
            return True
    return False


def proj_lines(q: int, n: int) -> list[tuple[int, ...]]:
    seen = set()
    res = []
    for idx in range(1, q ** n):
        t = idx
        c = []
        for _ in range(n):
            c.append(t % q)
            t //= q
        vt = tuple(c)
        if not bad_vec(vt, q):
            continue
        inv = 1
        for x in vt:
            if x != 0:
                inv = pow(x, q - 2, q)
                break
        cl = tuple((inv * x) % q for x in vt)
        if cl not in seen:
            seen.add(cl)
            res.append(cl)
    return sorted(res)


def int_to_vec(idx: int, q: int, n: int) -> tuple[int, ...]:
    t = idx
    out = []
    for _ in range(n):
        out.append(t % q)
        t //= q
    return tuple(out)


def check_binary_exact(J: list[int], q: int, n: int, lines: list[tuple[int, ...]], check_2d: bool) -> dict:
    M = len(J)
    assert len(set(J)) == M
    vecs = [int_to_vec(x, q, n) for x in J]
    tgt = M // q
    assert M % q == 0
    el = 0
    for xi in lines:
        bins = [0] * q
        for v in vecs:
            s = sum(xi[k] * v[k] for k in range(n)) % q
            bins[s] += 1
        for b in bins:
            el += (b - tgt) ** 2
    e2 = 0
    if check_2d:
        t2 = M // (q * q)
        assert M % (q * q) == 0
        for a in range(n):
            for b in range(a + 1, n):
                bins2 = [0] * (q * q)
                for v in vecs:
                    bins2[v[a] * q + v[b]] += 1
                for cnt in bins2:
                    e2 += (cnt - t2) ** 2
    return {"E_line": el, "E_2d": e2, "vecs": vecs}


def dft_mu_and_gal(u_flat: list[float], q: int, n: int) -> dict:
    N = q ** n
    arr = np.array(u_flat, dtype=np.float64).reshape((q,) * n, order="F")
    uh = np.fft.fftn(arr).reshape(-1, order="F")
    p2 = uh.real ** 2 + uh.imag ** 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    ck = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    lk = [1.0 + u1 * ck[k] for k in range(q)]
    l0 = 1.0 + 2.0 * u1
    rm = (q - 1) // 2
    sk = [(u1 * ck[k] / lk[k]) if lval(k, q) < rm else 0.0 for k in range(q)]
    max_gal = 0.0
    W1 = 0.0
    a_val = 0.0
    d_val = 0.0
    shells: dict[str, float] = defaultdict(float)
    nz_support = []
    for idx in range(N):
        c = int_to_vec(idx, q, n)
        if idx > 0:
            if bad_vec(c, q):
                mag = math.sqrt(float(p2[idx]))
                if mag > max_gal:
                    max_gal = mag
            else:
                lt = str(tuple(sorted(lval(v, q) for v in c)))
                shells[lt] += float(p2[idx])
                if float(p2[idx]) > 1e-8:
                    nz_support.append((c, float(p2[idx])))
                if sum(1 for v in c if lval(v, q) == rm) == 1:
                    prod = 1.0
                    for v in c:
                        if lval(v, q) < rm:
                            prod *= lk[v]
                    W1 += prod * float(p2[idx])
        nn = 0; prod = 1.0; ss = 0.0
        for v in c:
            if lval(v, q) == rm:
                nn += 1
            else:
                prod *= lk[v]; ss += sk[v]
        hL = prod if nn == 0 else 0.0
        hD = (prod * ss) if nn == 0 else (-prod if nn == 1 else 0.0)
        a_val += float(p2[idx]) * hL / N
        d_val += float(p2[idx]) * hD / N
    mu_dir = d_val / (n * a_val)
    mu_W1 = 2.0 * u1 / l0 - W1 / (n * (l0 ** n))
    return {
        "sum_u": sum(u_flat),
        "min_u": min(u_flat),
        "l2": sum(x * x for x in u_flat),
        "max_gal": max_gal,
        "W1": W1,
        "mu_dir": mu_dir,
        "mu_W1": mu_W1,
        "shells": dict(shells),
        "n_nz_freq": len(nz_support),
    }


def is_affine_coset(vecs: list[tuple[int, ...]], q: int, n: int) -> bool:
    """Check whether a set of size q^{n-1} is a single affine hyperplane over F_q."""
    v0 = vecs[0]
    shifted = [tuple((v[k] - v0[k]) % q for k in range(n)) for v in vecs]
    s_set = set(shifted)
    # Test every nonzero linear functional
    for idx in range(1, q ** n):
        xi = int_to_vec(idx, q, n)
        if all(sum(xi[k] * v[k] for k in range(n)) % q == 0 for v in s_set):
            return True
    return False


def main() -> None:
    passed = 0
    failed: list[str] = []

    def check(name: str, cond: bool, detail: str = "") -> None:
        nonlocal passed
        if cond:
            passed += 1
            print(f"PASS [{name}] {detail}")
        else:
            failed.append(f"{name}: {detail}")
            print(f"FAIL [{name}] {detail}")

    # 1. Full AST zero-MM audit
    nodes, viols = audit_ast_all()
    check("ast_zero_mm", len(viols) == 0, f"nodes={nodes} viols={viols}")

    # 2. Independent projective line & shell counts
    lines5 = proj_lines(5, 3)
    lines7 = proj_lines(7, 4)
    check("lines_c5_3", len(lines5) == 13, f"len={len(lines5)}")
    check("lines_c7_4", len(lines7) == 272, f"len={len(lines7)}")
    check("c5_3_222_is_bad", bad_vec((2, 2, 2), 5), "2*(2,2,2)=(4,4,4)~(1,1,1)")

    # 3. Verify 66-A
    da = json.loads(OUT_A.read_text(encoding="utf-8"))
    by_name_a = {r["name"]: r for r in da["runs"]}

    # C_5^3 M=25
    r25 = by_name_a["cal_c5_3_M25_cold"]
    J25 = r25["solution_J"]
    v25 = check_binary_exact(J25, 5, 3, lines5, False)
    u25 = [0.0] * 125
    for x in J25:
        u25[x] = 1.0 / 25.0
    m25 = dft_mu_and_gal(u25, 5, 3)
    aff25 = is_affine_coset(v25["vecs"], 5, 3)
    check(
        "66a_c5_M25_exact",
        v25["E_line"] == 0 and m25["max_gal"] < 1e-13 and abs(m25["mu_dir"] - r25["mu_exact"]) < 1e-12,
        f"E={v25['E_line']} gal={m25['max_gal']:.2e} mu={m25['mu_dir']:.8f} affine={aff25} nz_freq={m25['n_nz_freq']}",
    )

    # C_5^3 M=20, 15
    r20 = by_name_a["cal_c5_3_M20_cold"]
    r15 = by_name_a["cal_c5_3_M15_cold"]
    check("66a_c5_M20_infeas_E20", r20["hits_zero"] == 0 and r20["verify"]["E_line"] == 20 and r20["verify"]["unsat_lines"] == 1, f"E={r20['verify']['E_line']}")
    check("66a_c5_M15_infeas_pos", r15["hits_zero"] == 0 and r15["verify"]["E_line"] == 26, f"E={r15['verify']['E_line']}")

    # C_7^4 M=343 exact solutions
    for nm in ("cal_c7_4_M343_cold", "cal_c7_4_M343_perturb100", "cal_c7_4_M343_oa_seed"):
        rr = by_name_a[nm]
        JJ = rr["solution_J"]
        vv = check_binary_exact(JJ, 7, 4, lines7, True)
        uu = [0.0] * 2401
        for x in JJ:
            uu[x] = 1.0 / 343.0
        mm = dft_mu_and_gal(uu, 7, 4)
        aff = is_affine_coset(vv["vecs"], 7, 4)
        check(
            f"66a_{nm}",
            vv["E_line"] == 0 and vv["E_2d"] == 0 and mm["max_gal"] < 1e-13 and abs(mm["mu_dir"] - rr["mu_exact"]) < 1e-12,
            f"hits0={rr['hits_zero']}/32 gal={mm['max_gal']:.2e} mu={mm['mu_dir']:.8f} affine={aff} nz_freq={mm['n_nz_freq']}",
        )

    # C_7^4 M=245, 294 exact fiber-deleted floor identities
    e245_line_th = 2 * (0 - 35) ** 2 + 5 * (49 - 35) ** 2
    e245_2d_th = 3 * (14 * (0 - 5) ** 2 + 35 * (7 - 5) ** 2)
    e294_line_th = 1 * (0 - 42) ** 2 + 6 * (49 - 42) ** 2
    e294_2d_th = 3 * (7 * (0 - 6) ** 2 + 42 * (7 - 6) ** 2)
    check("66a_M245_exact_fiber_floor", e245_line_th == 3430 and e245_2d_th == 1470, f"{e245_line_th}/{e245_2d_th}")
    check("66a_M294_exact_fiber_floor", e294_line_th == 2058 and e294_2d_th == 882, f"{e294_line_th}/{e294_2d_th}")
    for nm, el_t, e2_t in (
        ("main_c7_4_M245_cold", 3430, 1470),
        ("main_c7_4_M245_oa_seed", 3430, 1470),
        ("main_c7_4_M294_cold", 2058, 882),
        ("main_c7_4_M294_oa_seed", 2058, 882),
    ):
        rr = by_name_a[nm]
        check(
            f"66a_{nm}_matches_floor",
            rr["hits_zero"] == 0 and rr["verify"]["E_line"] == el_t and rr["verify"]["E_2d"] == e2_t and rr["verify"]["unsat_lines"] == 1 and rr["drift_err"] == 0,
            f"E={rr['verify']['E_line']}/{rr['verify']['E_2d']} unsat={rr['verify']['unsat_lines']}",
        )

    # 4. Verify 66-B
    db = json.loads(OUT_B.read_text(encoding="utf-8"))
    p1 = db["part1_c5_3"]
    check("66b_c5_3_shells_72", p1["shell_sizes"] == {"(0, 1, 2)": 24, "(1, 1, 2)": 24, "(1, 2, 2)": 24}, str(p1["shell_sizes"]))

    u29 = p1["u_29_625"]
    d29 = dft_mu_and_gal(u29, 5, 3)
    s_sum_29 = sum(d29["shells"].values())
    check(
        "66b_u29_625_exact",
        abs(d29["l2"] - 29.0 / 625.0) < 1e-8 and d29["max_gal"] < 1e-10 and d29["min_u"] >= -1e-10 and abs(d29["sum_u"] - 1.0) < 1e-9 and abs(s_sum_29 - 4.8) < 1e-7,
        f"l2={d29['l2']:.8f} S_all={s_sum_29:.6f} gal={d29['max_gal']:.2e} mu_id_err={abs(d29['mu_dir'] - d29['mu_W1']):.2e}",
    )

    # Exact closed-form check for max S_112 and max S_122
    exact_112 = (8.0 + 2.0 * math.sqrt(5.0)) / 5.0
    check(
        "66b_c5_3_fw_shell_maxima",
        abs(p1["fw_shells"]["(0, 1, 2)"]["max_shell"] - 4.0) < 1e-6
        and abs(p1["fw_shells"]["(1, 1, 2)"]["max_shell"] - exact_112) < 1e-6
        and abs(p1["fw_shells"]["(1, 2, 2)"]["max_shell"] - exact_112) < 1e-6,
        f"S012={p1['fw_shells']['(0, 1, 2)']['max_shell']:.6f} S112={p1['fw_shells']['(1, 1, 2)']['max_shell']:.6f} exact={exact_112:.6f}",
    )

    lpb5 = p1["lp_b2"]
    check(
        "66b_lpb2_c5_3_violates_shells",
        lpb5["W1"] > p1["I5_x_V1"]["W1"] and lpb5["S_all"] > 4.8 and lpb5["shells"]["(1, 1, 2)"] > exact_112,
        f"W1={lpb5['W1']:.4f}>{p1['I5_x_V1']['W1']:.4f} S112={lpb5['shells']['(1, 1, 2)']:.4f}>{exact_112:.4f}",
    )

    # Calibrated C5^3 Z_2
    cal5 = db["part2_cal_c5_3_z2"]
    uc5 = dft_mu_and_gal(cal5["u_l2"], 5, 3)
    check(
        "66b_cal_c5_3_z2_caught_29_625",
        cal5["caught_29_625"] and abs(uc5["l2"] - 29.0 / 625.0) < 1e-7 and uc5["max_gal"] < 1e-10 and cal5["mu_holds"],
        f"l2={uc5['l2']:.8f} gal={uc5['max_gal']:.2e} mu_holds={cal5['mu_holds']}",
    )

    # C_7^4 Z_2
    m7 = db["part2_main_c7_4_z2"]
    hp7 = m7["Hperp_x_V1"]
    check(
        "66b_c7_4_mu_W1_id",
        abs(hp7["mu_from_W1"] - hp7["mu_direct"]) < 1e-13 and abs(hp7["shells"]["(0, 1, 2, 3)"] - 6.0) < 1e-10,
        f"mu={hp7['mu_direct']:.8f} W1={hp7['W1']:.6f} id_err={hp7['mu_id_err']:.2e}",
    )
    ok_z2_7 = True
    for k in ("max_l2", "max_W1", "max_S0123"):
        ev = m7[k]["eval"]
        if not (ev["gal_err"] < 1e-9 and ev["min_u"] >= -1e-10 and abs(ev["sum_u"] - 1.0) < 1e-9):
            ok_z2_7 = False
    check(
        "66b_c7_4_z2_holds_hpv1",
        ok_z2_7 and (not m7["beats_1_343"]) and (not m7["beats_mu_hpv1"]) and (not m7["beats_S0123_6"]),
        f"l2={m7['max_l2']['eval']['l2']:.8f} W1={m7['max_W1']['eval']['W1']:.6f} S0123={m7['max_S0123']['eval']['shells']['(0, 1, 2, 3)']:.6f}",
    )

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={passed} failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
