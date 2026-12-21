#!/usr/bin/env python3
"""Independent Python 3.15 exact-arithmetic cross-verification for RefutePod1c.lean."""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path


def build_c7() -> list[list[bool]]:
    return [[(i - j) % 7 in (1, 6) for j in range(7)] for i in range(7)]


def complement(g: list[list[bool]]) -> list[list[bool]]:
    n = len(g)
    return [[(i != j) and not g[i][j] for j in range(n)] for i in range(n)]


def disj_k1(g: list[list[bool]]) -> list[list[bool]]:
    n = len(g)
    out = [[False] * (n + 1) for _ in range(n + 1)]
    for i in range(n):
        for j in range(n):
            out[i][j] = g[i][j]
    return out


def strong_prod(g: list[list[bool]], h: list[list[bool]]) -> list[list[bool]]:
    m, n = len(g), len(h)
    out = [[False] * (m * n) for _ in range(m * n)]
    for u1 in range(m):
        for v1 in range(n):
            p = u1 * n + v1
            for u2 in range(m):
                for v2 in range(n):
                    q = u2 * n + v2
                    if p != q and (u1 == u2 or g[u1][u2]) and (v1 == v2 or h[v1][v2]):
                        out[p][q] = True
    return out


def is_indep(g: list[list[bool]], verts: list[int]) -> bool:
    if len(set(verts)) != len(verts):
        return False
    return all(not g[a][b] for a in verts for b in verts)


def is_cohom(g: list[list[bool]], h: list[list[bool]], f: list[int]) -> bool:
    m = len(g)
    for u in range(m):
        for v in range(m):
            if u != v and not g[u][v]:
                if f[u] == f[v] or h[f[u]][f[v]]:
                    return False
    return True


def p_vt(t: Fraction) -> Fraction:
    return t**3 + 7 * t**2 - 49 * t + 49


def main() -> int:
    c = Fraction(30685, 100000)
    assert c == Fraction(6137, 20000)
    c_inv = Fraction(1, 1) / c
    lb = Fraction(3317667, 1000000)
    ub = Fraction(3317668, 1000000)
    exact_prod = c * lb
    assert exact_prod == Fraction(20360522379, 20000000000)
    assert exact_prod > Fraction(1018, 1000) > 1

    # Cubic minimal polynomial checks
    for r in range(-5, 6):
        assert (
            (7 * r) ** 3 + 7 * (7 * r) ** 2 * (2 + r) - 49 * (7 * r) * (2 + r) ** 2 + 49 * (2 + r) ** 3
            == 392 * (r**3 - r**2 - 2 * r + 1)
        )
    p_lb = p_vt(lb)
    p_ub = p_vt(ub)
    p_inv_c = p_vt(c_inv)
    assert p_lb < 0 < p_ub
    assert p_inv_c < 0

    # Float check against closed form
    vt7_f = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    assert float(lb) < vt7_f < float(ub)

    # Exact rational 7x7 TH(C7) PSD certificate via LDL^T
    e2 = Fraction(501211, 625000)
    e3 = Fraction(3568959, 10000000)
    assert 1 + 2 * e2 + 2 * e3 == lb
    b_val = lb / 7

    M = [[Fraction(0)] * 7 for _ in range(7)]
    for i in range(7):
        for j in range(7):
            d = (i - j) % 7
            M[i][j] = Fraction(1) if d == 0 else (e2 if d in (2, 5) else (e3 if d in (3, 4) else Fraction(0)))
    S = [[M[i][j] - b_val for j in range(7)] for i in range(7)]
    L = [[Fraction(1 if i == j else 0) for j in range(6)] for i in range(6)]
    D = [Fraction(0)] * 6
    for j in range(6):
        D[j] = S[j][j] - sum(L[j][k] ** 2 * D[k] for k in range(j))
        assert D[j] > 0
        for i in range(j + 1, 6):
            L[i][j] = (S[i][j] - sum(L[i][k] * L[j][k] * D[k] for k in range(j))) / D[j]
    L7 = L + [[-sum(L[i][k] for i in range(6)) for k in range(6)]]
    for i in range(7):
        for j in range(7):
            assert sum(D[k] * L7[i][k] * L7[j][k] for k in range(6)) == S[i][j]

    # Graph checks
    c7 = build_c7()
    cb7 = complement(c7)
    cb7_k1 = disj_k1(cb7)
    incl = list(range(7))
    assert is_cohom(cb7, cb7_k1, incl)
    p77 = strong_prod(c7, cb7)
    p78 = strong_prod(c7, cb7_k1)
    diag7 = [k * 7 + k for k in range(7)]
    diag8 = [k * 8 + k for k in range(7)]
    set10 = diag8 + [0 * 8 + 7, 2 * 8 + 7, 4 * 8 + 7]
    assert is_indep(p77, diag7)
    assert is_indep(p78, diag8)
    assert is_indep(p78, set10)
    assert all(M[i][j] == 0 for i in range(7) for j in range(7) if c7[i][j])
    assert all(M[i][i] == 1 for i in range(7))

    result = {
        "c_pod1c": str(c),
        "c_pod1c_float": float(c),
        "c_inv": str(c_inv),
        "c_inv_float": float(c_inv),
        "varthetaC7_lb": str(lb),
        "varthetaC7_ub": str(ub),
        "varthetaC7_float": vt7_f,
        "c_times_lb": str(exact_prod),
        "c_times_lb_float": float(exact_prod),
        "c_times_vartheta_float": float(c) * vt7_f,
        "p_vt_lb": str(p_lb),
        "p_vt_ub": str(p_ub),
        "p_vt_inv_c": str(p_inv_c),
        "ldlt_pivots_positive": True,
        "ldlt_pivots_float": [float(d) for d in D],
        "ldlt_exact_reconstruction_max_err": 0,
        "incl_is_cohom": True,
        "diag7_is_indep": True,
        "diag8_is_indep": True,
        "set10_is_indep": True,
        "all_assertions_passed": True,
    }
    out_path = Path(__file__).with_name("output.json")
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
