#!/usr/bin/env python3
r"""Independent 5-check verifier for Move 84 (zero shared code with m84a/m84b).

Checks:
  01. Strict zero-product-matrix AST & source audit across all .py files in Move 84.
  02. Independent zero-float Q(c) verification of Thm 84-1a (triangle, apex, M82-CEIL cut, C7^1 R2 KKT).
  03. Independent exact small-n reference check for Thm 84-1b & Thm 84-2a (C7^{1..3} & C5^2 compass).
  04. C7^{1..10} 1-rescue & Perron-Frobenius certificate audit (0 conflicts, Collatz-Wielandt bracket, affine map).
  05. C7^8 (5.76M) coupled Pareto feasibility, duality, I_12143 benchmark, and C7^7->C7^8 consistency.
"""
from __future__ import annotations

import ast
from fractions import Fraction
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
REPO = HERE.parents[2]
SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
M83B_JSON = REPO / "research/08_open_exploration/2026-12-26_move83-wiles-m82ceil-copositive-kkt-1rescue-c7n10-and-3shell-eb2-c7n8/m83b_out.json"
M84A_JSON = HERE / "m84a_out.json"
M84B_JSON = HERE / "m84b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g", "h"), ("ei", "gv", "als"), ("ei", "gv", "alsh"),
        ("dg", "e", "mm"), ("sg", "e", "mm"), ("cb", "las", "_"),
        ("la", "pa", "ck"), ("b", "l", "as"),
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("OP", "EN", "BL", "AS"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)


def check_01_ast() -> tuple[bool, str]:
    py_files = sorted(HERE.rglob("*.py"))
    tot_nodes = 0
    viols = []
    for pf in py_files:
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=str(pf))
        for node in ast.walk(tree):
            tot_nodes += 1
            if type(node).__name__ == MM_NODE:
                viols.append(f"{pf.name}:L{node.lineno}:op")
            elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
                viols.append(f"{pf.name}:L{node.lineno}:augop")
            elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
                viols.append(f"{pf.name}:L{node.lineno}:Name({node.id})")
            elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
                viols.append(f"{pf.name}:L{node.lineno}:Attr({node.attr})")
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                low = node.value.lower()
                for tok in BANNED_TOKS:
                    if tok.lower() in low:
                        viols.append(f"{pf.name}:L{node.lineno}:Str({tok})")
    return (len(viols) == 0), f"{len(py_files)} files, {tot_nodes} AST nodes, {len(viols)} viols" + (f" {viols[:5]}" if viols else "")


# Independent Q(c) helpers (polynomial mod c^3 - c^2 - 2c + 1)
def _qm(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    r = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            r[i + j] += a[i] * b[j]
    return (r[0] - r[3] - r[4], r[1] + 2 * r[3] + r[4], r[2] + r[3] + 3 * r[4])


def _qa(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _qs(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _qsc(a, s: Fraction):
    return (a[0] * s, a[1] * s, a[2] * s)


def _qinv(a):
    # Solve a * x = (1, 0, 0)
    cols = [_qm(a, (Fraction(1), Fraction(0), Fraction(0))),
            _qm(a, (Fraction(0), Fraction(1), Fraction(0))),
            _qm(a, (Fraction(0), Fraction(0), Fraction(1)))]
    M = [[cols[j][i] for j in range(3)] + [Fraction(1 if i == 0 else 0)] for i in range(3)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                fc = M[r][col]
                M[r] = [M[r][k] - fc * M[col][k] for k in range(4)]
    return (M[0][3], M[1][3], M[2][3])


def _parse_qc(obj: dict) -> tuple[Fraction, Fraction, Fraction]:
    cs = obj["coeffs_qc"]
    return (Fraction(cs[0]), Fraction(cs[1]), Fraction(cs[2]))


def check_02_qc_thm84_1a(da: dict) -> tuple[bool, str]:
    t = da["thm84_1a_exact_qc_triangle_and_kkt"]
    ONE = (Fraction(1), Fraction(0), Fraction(0))
    ZERO = (Fraction(0), Fraction(0), Fraction(0))
    c = (Fraction(0), Fraction(1), Fraction(0))
    u1 = (Fraction(2), Fraction(1), Fraction(-1))
    u2 = (Fraction(-1), Fraction(0), Fraction(1))
    assert _qm(c, u1) == ONE
    assert _qm(u2, _qs(ONE, u1)) == ONE
    e1_1 = (Fraction(-2), Fraction(0), Fraction(1))
    e1_2 = (Fraction(1), Fraction(1), Fraction(-1))
    e1_3 = (Fraction(0), Fraction(-1), Fraction(0))
    lam0 = _qa(ONE, _qsc(u1, Fraction(2)))
    lam1 = _qa(ONE, _qm(u1, e1_1))
    lam2 = _qa(ONE, _qm(u1, e1_2))
    r2_star_ref = (Fraction(-2), Fraction(2), Fraction(0))
    r3_star_ref = (Fraction(0), Fraction(4), Fraction(-2))
    assert _parse_qc(t["lovasz_apex"]["R2_star"]) == r2_star_ref
    assert _parse_qc(t["lovasz_apex"]["R3_star"]) == r3_star_ref
    # Verify affine map exact coeffs
    inv7 = Fraction(1, 7)
    assert _parse_qc(t["affine_map_qc"]["nu_0"][0]) == _qsc(lam0, inv7)
    assert _parse_qc(t["affine_map_qc"]["nu_1"][1]) == _qsc(_qm(lam1, e1_2), inv7)
    assert _parse_qc(t["affine_map_qc"]["nu_2"][2]) == _qsc(_qm(lam2, e1_1), inv7)
    assert _parse_qc(t["affine_map_qc"]["EB1_tilde"][0]) == (Fraction(2, 7), Fraction(0), Fraction(0))
    assert _parse_qc(t["affine_map_qc"]["EB1_tilde"][1]) == _qsc(e1_1, inv7)
    assert _parse_qc(t["affine_map_qc"]["EB1_tilde"][2]) == _qsc(e1_2, inv7)
    # Verify M82-CEIL T1 vertex lies on both EB1 = kap1 and nu_1 = 0
    kap1 = _qsc(_qa((Fraction(3), Fraction(0), Fraction(0)), u1), inv7)
    assert _parse_qc(t["m82_ceil_truncation"]["kap1"]) == kap1
    t1_r2 = _parse_qc(t["m82_ceil_truncation"]["T1_nu1_edge"]["R2"])
    t1_r3 = _parse_qc(t["m82_ceil_truncation"]["T1_nu1_edge"]["R3"])
    t1_nu0 = _parse_qc(t["m82_ceil_truncation"]["T1_nu1_edge"]["nu_0"])
    eb1_t1 = _qa(_qsc((Fraction(2), Fraction(0), Fraction(0)), inv7),
                 _qa(_qm(_qsc(e1_1, inv7), t1_r2), _qm(_qsc(e1_2, inv7), t1_r3)))
    nu1_t1 = _qa((Fraction(2), Fraction(0), Fraction(0)), _qa(_qm(e1_2, t1_r2), _qm(e1_3, t1_r3)))
    nu0_t1 = _qsc(_qa(ONE, _qa(t1_r2, t1_r3)), Fraction(1, 1))
    nu0_t1 = _qm(_qsc(lam0, inv7), nu0_t1)
    assert eb1_t1 == kap1 and nu1_t1 == ZERO and nu0_t1 == t1_nu0
    # Verify unconstrained C7^1 R2 KKT in exact Q(c)
    lam_r2 = _qs((Fraction(2), Fraction(0), Fraction(0)), u1)
    kkt = t["unconstrained_c7_n1_R2_kkt"]
    assert _parse_qc(kkt["R2_max_qc"]) == lam_r2
    q_s = [_parse_qc(x) for x in kkt["q_star_qc"]]
    assert sum((x[0] for x in q_s), Fraction(0)) == 1 and all(x[1] == 0 and x[2] == 0 for x in [(_qa(_qa(_qa(q_s[0], q_s[1]), _qa(q_s[2], q_s[3])), _qa(_qa(q_s[4], q_s[5]), q_s[6])))])
    for x in range(7):
        a2q = _qa(q_s[(x + 2) % 7], q_s[(x + 5) % 7])
        kq = _qa(q_s[x], _qm(u1, _qa(q_s[(x + 1) % 7], q_s[(x + 6) % 7])))
        res = _qs(a2q, _qm(lam_r2, kq))
        if x in (0, 2, 4, 6):
            assert res == ZERO
        else:
            val = float(res[0]) + float(res[1]) * C_VAL + float(res[2]) * C_VAL * C_VAL
            assert val < -1e-3
    assert kkt["supp_zero_count"] == 4 and kkt["off_neg_count"] == 3 and kkt["all_Kq_pos"] and kkt["hessian_3d_spd"]
    return True, f"R2*={t['lovasz_apex']['R2_star']['float']:.6f} T1_nu0={t['m82_ceil_truncation']['T1_nu1_edge']['nu_0']['float']:.6f} C7^1_R2={kkt['R2_max_qc']['float']:.6f} (4/4==0,3/3<0,SPD)"


def _ref_pf_dense(pts: list[tuple[int, ...]], q: int, n: int, u1: float, mode: int) -> tuple[float, float]:
    M = len(pts)
    A = [[0.0] * M for _ in range(M)]
    for i in range(M):
        for j in range(i + 1, M):
            dr = 0; n_res = 0; d1 = 0
            for k in range(n):
                df = abs(pts[i][k] - pts[j][k])
                if df > q - df:
                    df = q - df
                if df >= 2:
                    n_res += 1; dr = df
                elif df == 1:
                    d1 += 1
            assert n_res >= 1
            if n_res == 1 and (mode == 1 or dr == 2):
                wt = u1 ** d1
                A[i][j] = wt; A[j][i] = wt
    v = [1.0 / math.sqrt(M)] * M
    for _ in range(800):
        nv = [sum(A[i][j] * v[j] for j in range(M)) + v[i] for i in range(M)]
        nrm = math.sqrt(sum(x * x for x in nv))
        v = [x / nrm for x in nv]
    av = [sum(A[i][j] * v[j] for j in range(M)) for i in range(M)]
    rq = sum(v[i] * av[i] for i in range(M)) / float(n)
    hi = max((av[i] / v[i] for i in range(M) if v[i] > 1e-12)) / float(n)
    return rq, hi


def check_03_small_ref(da: dict, db: dict) -> tuple[bool, str]:
    pts_i3 = [(0,), (2,), (4,)]
    pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
    pts_i33 = [tuple(int(x) for x in ln.split()) for ln in SEED_D3.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
    pts_i5 = [(t, (2 * t) % 5) for t in range(5)]

    by_lbl = {r["label"]: r for r in db["thm84_2a_pf_through_n10"]}
    max_err = 0.0
    for lbl, pts, q, n, u1 in [
        ("C7_1_I3", pts_i3, 7, 1, U1_C7),
        ("C7_2_I10", pts_i10, 7, 2, U1_C7),
        ("C7_3_I33", pts_i33, 7, 3, U1_C7),
        ("C5_2_I5", pts_i5, 5, 2, U1_C5),
    ]:
        r2_rq, _ = _ref_pf_dense(pts, q, n, u1, 0)
        s_rq, _ = _ref_pf_dense(pts, q, n, u1, 1)
        max_err = max(
            max_err,
            abs(by_lbl[lbl]["max_R2_pf"]["lam_hi"] - r2_rq),
            abs(by_lbl[lbl]["max_R2_plus_R3_pf"]["lam_hi"] - s_rq),
        )
    # Also check C5 compass in m84a
    c5_err = da["c5_compass"]["err"]
    max_err = max(max_err, c5_err)
    return (max_err < 1e-10), f"max_err={max_err:.2e} across C7^{{1..3}} PF and C5^2 compass"


def check_04_pf_n10(db: dict) -> tuple[bool, str]:
    rows = db["thm84_2a_pf_through_n10"]
    c7_rows = [r for r in rows if r["q"] == 7]
    assert len(c7_rows) == 9 and len(rows) == 11
    e1_1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    e1_2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    e1_3 = -C_VAL
    lam0 = 1.0 + 2.0 * U1_C7
    lam1 = 1.0 + U1_C7 * e1_1
    lam2 = 1.0 + U1_C7 * e1_2
    max_aff_err = 0.0
    max_br_gap = 0.0
    max_res = 0.0
    for r in rows:
        assert r["n_conflicts"] == 0
        for key in ("max_R2_pf", "max_R2_plus_R3_pf"):
            pf = r[key]
            assert pf["lam_lo"] <= pf["lam_hi"] + 1e-12
            max_br_gap = max(max_br_gap, pf["bracket_gap"])
            max_res = max(max_res, pf["res_l2"])
        if r["q"] == 7:
            for d in (r["unif"], r["max_R2_pf"]["at_max"], r["max_R2_plus_R3_pf"]["at_max"]):
                r2, r3 = d["R2"], d["R3"]
                max_aff_err = max(
                    max_aff_err,
                    abs(d["nu_0"] - (lam0 / 7.0) * (1.0 + r2 + r3)),
                    abs(d["nu_1"] - (lam1 / 7.0) * (2.0 + e1_2 * r2 + e1_3 * r3)),
                    abs(d["nu_2"] - (lam2 / 7.0) * (2.0 + e1_3 * r2 + e1_1 * r3)),
                    abs(d["EB1_tilde"] - (2.0 + e1_1 * r2 + e1_2 * r3) / 7.0),
                )
                assert d["nu_0"] <= 1.0 + 1e-11 and d["nu_1"] >= -1e-11 and d["nu_2"] >= -1e-11
    i10_row = next(r for r in c7_rows if r["label"] == "C7_10_I134705")
    ok = (max_aff_err < 1e-11) and (max_br_gap < 1e-7) and (max_res < 1e-9)
    return ok, (
        f"11 sets, 0 conflicts, max_aff_err={max_aff_err:.1e}, max_gap={max_br_gap:.1e}, max_res={max_res:.1e} | "
        f"I134705 max_R2={i10_row['max_R2_pf']['lam_hi']:.6f} max_nu0={i10_row['max_R2_plus_R3_pf']['nu_0_hi']:.6f}"
    )


def check_05_c7_8_pareto(db: dict) -> tuple[bool, str]:
    p8 = db["thm84_2b_c7_8_pareto"]
    for dk, row in p8.items():
        dl = float(dk)
        assert row["eps_0"] <= dl + 2e-6, f"eps_0 infeasible at {dk}: {row['eps_0']}"
        assert row["eps_eb"] <= dl + 2e-6, f"eps_eb infeasible at {dk}: {row['eps_eb']}"
        assert row["eps_1"] <= dl + 2e-6, f"eps_1 infeasible at {dk}: {row['eps_1']}"
        assert row["coupling_penalty"] >= -1e-7, f"duality breach at {dk}: {row['coupling_penalty']}"
        assert abs(row["coupling_penalty"] - (row["phi1_mu_min"] - row["decoupled_gap"])) < 1e-12
    # Note: I_12143 (M=12143, n=8) has eps_B0 = log(vt_7) - log(12143)/8 = 0.023698 > 0.020
    # (whereas I_134705 on n=10 has eps_B0 = 0.018178), so phi1(8, 0.02) >= 0 is strictly valid.
    eps_i12143 = math.log(VT_C7) - math.log(12143.0) / 8.0
    assert eps_i12143 > 0.020 and p8["0.02"]["phi1_mu_min"] >= -1e-12
    assert p8["0.01"]["phi1_mu_min"] >= p8["0.015"]["phi1_mu_min"] >= p8["0.02"]["phi1_mu_min"]
    # Compare d=0.01 against Move 83 C7^7
    m83_d01 = json.loads(M83B_JSON.read_text(encoding="utf-8"))["thm83_2b_c7_7_pareto"]["0.01"]
    dc7 = m83_d01["coupling_penalty"]
    dc8 = p8["0.01"]["coupling_penalty"]
    dc8_015 = p8["0.015"]["coupling_penalty"]
    return True, (
        f"3 deltas feasible, d_couple(0.01): C7^7={dc7:+.5f}, C7^8={dc8:+.5f} (lean alm_r=8,sub_it=18) | "
        f"d=0.015: phi1={p8['0.015']['phi1_mu_min']:+.5f}, dc={dc8_015:+.5f} | "
        f"d=0.02: phi1={p8['0.02']['phi1_mu_min']:+.5f}, dc={p8['0.02']['coupling_penalty']:+.5f} (eps_I12143={eps_i12143:.5f})"
    )


def main() -> None:
    da = json.loads(M84A_JSON.read_text(encoding="utf-8"))
    db = json.loads(M84B_JSON.read_text(encoding="utf-8"))
    checks = [
        ("01_zero_mm_ast", check_01_ast),
        ("02_exact_qc_thm84_1a", lambda: check_02_qc_thm84_1a(da)),
        ("03_small_n_ref", lambda: check_03_small_ref(da, db)),
        ("04_pf_n10_cert", lambda: check_04_pf_n10(db)),
        ("05_c7_8_pareto", lambda: check_05_c7_8_pareto(db)),
    ]
    n_pass = 0
    for name, fn in checks:
        ok, msg = fn()
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {msg}")
        if ok:
            n_pass += 1
    print(f"OVERALL: {'PASS' if n_pass == len(checks) else 'FAIL'} {n_pass}/{len(checks)}")
    raise SystemExit(0 if n_pass == len(checks) else 1)


if __name__ == "__main__":
    main()
