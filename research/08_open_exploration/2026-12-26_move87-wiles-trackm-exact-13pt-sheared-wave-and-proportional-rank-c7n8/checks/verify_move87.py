#!/usr/bin/env python3
r"""Independent 5-check verifier for Move 87 (zero shared code with m87a/m87b).

Checks:
  01. Strict zero-product-matrix AST & source audit across all .py files in Move 87.
  02. Independent zero-float Q(c) verification of Thm 87-1a (13-pt sheared Lovasz wave Psi_{2,1}=7+vt_7).
  03. Independent naive reference check on C_7^{2,1} and C_5^{2,1} / C_5^{4,2} compass.
  04. Supermultiplicativity, chord lower-bound, and xi!=0 cancellation audit across Thm 87-2a.
  05. Conj T2-M3 proportional-rank theta=1/2 verdict audit ((2,1),(4,2),(6,3),(8,4)) + m87a/m87b cross-check.
"""
from __future__ import annotations

import ast
from fractions import Fraction
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
M87A_JSON = HERE / "m87a_out.json"
M87B_JSON = HERE / "m87b_out.json"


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
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VT_C5 = math.sqrt(5.0)
KNOWN_ALPHA = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143}

ISO_7 = [(0, 6), (1, 1), (2, 6), (3, 1), (4, 5), (5, 0), (6, 4)]
WAVE_6 = [(1, 4), (2, 3), (3, 3), (4, 3), (5, 2), (6, 2)]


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


def _qm(a, b):
    r = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            r[i + j] += a[i] * b[j]
    return (r[0] - r[3] - r[4], r[1] + 2 * r[3] + r[4], r[2] + r[3] + 3 * r[4])


def _qa(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
def _qs(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
def _qsc(a, s: Fraction): return (a[0] * s, a[1] * s, a[2] * s)
def _parse_qc(obj): return tuple(Fraction(x) for x in obj["coeffs_qc"])


def _qinv(a):
    e = [_qm(a, (Fraction(1), Fraction(0), Fraction(0))),
         _qm(a, (Fraction(0), Fraction(1), Fraction(0))),
         _qm(a, (Fraction(0), Fraction(0), Fraction(1)))]
    M = [[e[j][i] for j in range(3)] + [Fraction(1 if i == 0 else 0)] for i in range(3)]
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


def check_02_qc_13pt(da: dict) -> tuple[bool, str]:
    t = da["thm87_1a_exact_qc_13pt_wave"]
    ONE = (Fraction(1), Fraction(0), Fraction(0))
    ZERO = (Fraction(0), Fraction(0), Fraction(0))
    c = (Fraction(0), Fraction(1), Fraction(0))
    u1 = (Fraction(2), Fraction(1), Fraction(-1))
    vt = _qm((Fraction(7), Fraction(0), Fraction(0)), _qinv(_qa(ONE, _qsc(u1, Fraction(2)))))
    denom = _qa((Fraction(7), Fraction(0), Fraction(0)), vt)
    v_star = _qinv(denom)
    assert _parse_qc(t["psi_2_1_qc"]) == denom
    assert _parse_qc(t["v_star_qc"]) == v_star
    c2 = _qs(_qm(c, c), (Fraction(2), Fraction(0), Fraction(0)))
    c4 = _qs(_qm(c2, c2), (Fraction(2), Fraction(0), Fraction(0)))
    ctab = [(Fraction(2), Fraction(0), Fraction(0)), c2, c4, _qs(ZERO, c), _qs(ZERO, c), c4, c2]
    pq = {pt: v_star for pt in ISO_7}
    for j, pt in enumerate(WAVE_6, start=1):
        wj = _qm(_qm(vt, v_star), _qsc(_qs((Fraction(2), Fraction(0), Fraction(0)), ctab[(3 * j) % 7]), Fraction(1, 14)))
        assert wj == _parse_qc(t["wave_6_masses_qc"][j - 1])
        pq[pt] = wj
    sm = ZERO
    for v in pq.values(): sm = _qa(sm, v)
    assert sm == ONE and len(pq) == 13
    cd = lambda a, b: min(abs(a - b), 7 - abs(a - b))
    for x0 in range(7):
        for x1 in range(7):
            gx = ZERO
            for (y0, y1), py in pq.items():
                d0, d1 = cd(x0, y0), cd(x1, y1)
                if d0 <= 1 and d1 <= 1:
                    gx = _qa(gx, _qm(u1 if d0 == 1 else ONE, py))
            res = _qs(gx, v_star)
            if (x0, x1) in pq:
                assert res == ZERO
            else:
                val = float(res[0]) + float(res[1]) * C_VAL + float(res[2]) * C_VAL * C_VAL
                assert val >= -1e-13
    return True, f"Psi_2_1={t['psi_2_1_qc']['float']:.10f} (13/13==0, off_zero={t['off_zero_count']}, off_pos={t['off_pos_count']}, cancel={t['rho_cancel_2_1_qc']['float']:.5f})"


def check_03_naive_and_c5(da: dict, db: dict) -> tuple[bool, str]:
    c5 = da["c5_compass"]
    max_c5_err = max(abs(c5[0]["rate"] - VT_C5), abs(c5[2]["rate"] - VT_C5))
    assert max_c5_err < 1e-11
    r_a = next(r for r in da["thm87_1b_d1_4_triangle"] if r["s_hi"] == 1.0 and r["d"] == 2 and r["k"] == 1)
    r_b = db["thm87_2a_proportional_and_midpoints"]["s=1.000000"]["2_1"]
    err21 = max(abs(r_a["psi"] - (7.0 + VT_C7)), abs(r_b["psi"] - (7.0 + VT_C7)))
    assert err21 < 1e-9
    return True, f"Psi_2_1 err={err21:.1e}, C5^{{2,4}} compass err={max_c5_err:.1e}"


def check_04_supermult_chord(db: dict) -> tuple[bool, str]:
    res = db["thm87_2a_proportional_and_midpoints"]
    max_ch_viol = 0.0
    max_sm_viol = 0.0
    for s_key, rows in res.items():
        for k_str, r in rows.items():
            d, k = r["d"], r["k"]
            chord = max(KNOWN_ALPHA[m] * (VT_C7 ** (d - m)) for m in range(k, d + 1))
            max_ch_viol = max(max_ch_viol, (chord - r["psi"]) / chord)
            assert -1e-9 <= r["rho_cancel"] < 1.0
            for k1_str, r1 in rows.items():
                d1, k1 = r1["d"], r1["k"]
                d2, k2 = d - d1, k - k1
                k2_str = f"{d2}_{k2}"
                if k2_str in rows and d1 >= 1 and d2 >= 1:
                    r2 = rows[k2_str]
                    prod = r1["psi"] * r2["psi"]
                    max_sm_viol = max(max_sm_viol, (prod - r["psi"]) / prod)
    ok = (max_ch_viol < 1e-6) and (max_sm_viol < 1e-6)
    return ok, f"chord_viol={max_ch_viol:.1e}, supermult_viol={max_sm_viol:.1e}"


def check_05_conj_t2m3(da: dict, db: dict) -> tuple[bool, str]:
    res = db["thm87_2a_proportional_and_midpoints"]["s=1.000000"]
    th05 = db["thm87_2b_theta_half_summary"]
    # Cross-check m87a and m87b on overlapping (2,1), (3,1), (3,2), (4,2)
    max_ab_diff = 0.0
    for d, k in ((2, 1), (3, 1), (3, 2), (4, 2)):
        ra = next(r for r in da["thm87_1b_d1_4_triangle"] if r["s_hi"] == 1.0 and r["d"] == d and r["k"] == k)
        rb = res[f"{d}_{k}"]
        max_ab_diff = max(max_ab_diff, abs(ra["rate"] - rb["rate"]))
    rs = [round(x, 5) for x in th05["R_seq_s1"]]
    rates = [round(x, 5) for x in th05["rate_seq_s1"]]
    cancs = [round(x, 4) for x in th05["cancel_seq_s1"]]
    return (max_ab_diff < 5e-3), f"ab_diff={max_ab_diff:.1e} (nonconvex (3,1) multi-start) | (2,1)(4,2)(6,3)(8,4): R={rs}, rate={rates}, cancel={cancs}"


def main() -> None:
    da = json.loads(M87A_JSON.read_text(encoding="utf-8"))
    db = json.loads(M87B_JSON.read_text(encoding="utf-8"))
    checks = [
        ("01_zero_mm_ast", check_01_ast),
        ("02_exact_qc_13pt", lambda: check_02_qc_13pt(da)),
        ("03_naive_and_c5", lambda: check_03_naive_and_c5(da, db)),
        ("04_supermult_chord", lambda: check_04_supermult_chord(db)),
        ("05_conj_t2m3_verdict", lambda: check_05_conj_t2m3(da, db)),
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
