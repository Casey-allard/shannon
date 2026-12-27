#!/usr/bin/env python3
r"""Move 88-A: Exact Zero-Float Q(c) CP_7 Obstruction for H_theta(C_7) and
K(u_1), Exact Q(sqrt(5)) C_5 Contrast (Thm 88-1a), Exact Q(c) Gram Matrix H_2
of Move 87's 13-Point Sheared Wave, and d = 1..4 (d, 1) & (d, 2) Anatomy on
C_7 and C_5 (Thm 88-1b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
"""
from __future__ import annotations

import argparse
import ast
import ctypes
from fractions import Fraction
from itertools import combinations
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
OUT_PATH = HERE / "m88a_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
SQRT5 = math.sqrt(5.0)
U1_C5 = (SQRT5 - 1.0) / 2.0
VT_C5 = SQRT5
KNOWN_ALPHA_C7 = {1: 3, 2: 10, 3: 33, 4: 108}

L_C_RAT = Fraction(1801937735804838, 10**15)
U_C_RAT = Fraction(1801937735804839, 10**15)
L_S5_RAT = Fraction(2236067977499789, 10**15)
U_S5_RAT = Fraction(2236067977499790, 10**15)

ISO_7 = [(0, 6), (1, 1), (2, 6), (3, 1), (4, 5), (5, 0), (6, 4)]
WAVE_6 = [(1, 4), (2, 3), (3, 3), (4, 3), (5, 2), (6, 2)]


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


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


# ================= EXACT FIELDS Q(c) AND Q(sqrt(5)) =================

def _f(x: int | Fraction) -> Fraction:
    return x if isinstance(x, Fraction) else Fraction(x)


def solve_linear_frac(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    m = len(b)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = col
        while piv < m and M[piv][col] == 0:
            piv += 1
        assert piv < m
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1):
            M[col][j] /= pv
        for r in range(m):
            if r != col and M[r][col] != 0:
                fc = M[r][col]
                for j in range(col, m + 1):
                    M[r][j] -= fc * M[col][j]
    return [M[i][m] for i in range(m)]


class Qc:
    __slots__ = ("a",)

    def __init__(self, a0: int | Fraction = 0, a1: int | Fraction = 0, a2: int | Fraction = 0):
        self.a = (_f(a0), _f(a1), _f(a2))

    def is_zero(self) -> bool:
        return self.a[0] == 0 and self.a[1] == 0 and self.a[2] == 0

    def __eq__(self, o: object) -> bool:
        if isinstance(o, Qc):
            return self.a == o.a
        if isinstance(o, (int, Fraction)):
            return self.a == (_f(o), Fraction(0), Fraction(0))
        return False

    def __add__(self, o: "Qc | int | Fraction") -> "Qc":
        b = o.a if isinstance(o, Qc) else (_f(o), Fraction(0), Fraction(0))
        return Qc(self.a[0] + b[0], self.a[1] + b[1], self.a[2] + b[2])

    def __sub__(self, o: "Qc | int | Fraction") -> "Qc":
        b = o.a if isinstance(o, Qc) else (_f(o), Fraction(0), Fraction(0))
        return Qc(self.a[0] - b[0], self.a[1] - b[1], self.a[2] - b[2])

    def __neg__(self) -> "Qc":
        return Qc(-self.a[0], -self.a[1], -self.a[2])

    def __mul__(self, o: "Qc | int | Fraction") -> "Qc":
        if not isinstance(o, Qc):
            s = _f(o)
            return Qc(self.a[0] * s, self.a[1] * s, self.a[2] * s)
        p = [Fraction(0)] * 5
        for i in range(3):
            for j in range(3):
                p[i + j] += self.a[i] * o.a[j]
        return Qc(p[0] - p[3] - p[4], p[1] + 2 * p[3] + p[4], p[2] + p[3] + 3 * p[4])

    def inv(self) -> "Qc":
        cols = [self * Qc(1, 0, 0), self * Qc(0, 1, 0), self * Qc(0, 0, 1)]
        M = [[cols[j].a[i] for j in range(3)] for i in range(3)]
        sol = solve_linear_frac(M, [Fraction(1), Fraction(0), Fraction(0)])
        return Qc(sol[0], sol[1], sol[2])

    def __truediv__(self, o: "Qc | int | Fraction") -> "Qc":
        if not isinstance(o, Qc):
            s = _f(o)
            return Qc(self.a[0] / s, self.a[1] / s, self.a[2] / s)
        return self * o.inv()

    def to_float(self) -> float:
        return float(self.a[0]) + float(self.a[1]) * C_VAL + float(self.a[2]) * (C_VAL * C_VAL)

    def to_interval(self) -> tuple[Fraction, Fraction]:
        a0, a1, a2 = self.a
        lc2, uc2 = L_C_RAT * L_C_RAT, U_C_RAT * U_C_RAT
        lo = a0 + (a1 * L_C_RAT if a1 >= 0 else a1 * U_C_RAT) + (a2 * lc2 if a2 >= 0 else a2 * uc2)
        hi = a0 + (a1 * U_C_RAT if a1 >= 0 else a1 * L_C_RAT) + (a2 * uc2 if a2 >= 0 else a2 * lc2)
        return lo, hi

    def summary(self) -> dict:
        lo, hi = self.to_interval()
        return {"coeffs_qc": [str(x) for x in self.a], "lo_float": float(lo), "hi_float": float(hi), "float": self.to_float()}


class Qs:
    """Exact quadratic field Q(sqrt(5))."""
    __slots__ = ("a0", "a1")

    def __init__(self, a0: int | Fraction = 0, a1: int | Fraction = 0):
        self.a0 = _f(a0)
        self.a1 = _f(a1)

    def is_zero(self) -> bool:
        return self.a0 == 0 and self.a1 == 0

    def __eq__(self, o: object) -> bool:
        if isinstance(o, Qs):
            return self.a0 == o.a0 and self.a1 == o.a1
        if isinstance(o, (int, Fraction)):
            return self.a0 == _f(o) and self.a1 == 0
        return False

    def __add__(self, o: "Qs | int | Fraction") -> "Qs":
        if isinstance(o, Qs):
            return Qs(self.a0 + o.a0, self.a1 + o.a1)
        return Qs(self.a0 + _f(o), self.a1)

    def __sub__(self, o: "Qs | int | Fraction") -> "Qs":
        if isinstance(o, Qs):
            return Qs(self.a0 - o.a0, self.a1 - o.a1)
        return Qs(self.a0 - _f(o), self.a1)

    def __neg__(self) -> "Qs":
        return Qs(-self.a0, -self.a1)

    def __mul__(self, o: "Qs | int | Fraction") -> "Qs":
        if isinstance(o, Qs):
            return Qs(self.a0 * o.a0 + 5 * self.a1 * o.a1, self.a0 * o.a1 + self.a1 * o.a0)
        s = _f(o)
        return Qs(self.a0 * s, self.a1 * s)

    def __truediv__(self, o: "Qs | int | Fraction") -> "Qs":
        if isinstance(o, Qs):
            den = o.a0 * o.a0 - 5 * o.a1 * o.a1
            assert den != 0
            return Qs((self.a0 * o.a0 - 5 * self.a1 * o.a1) / den, (self.a1 * o.a0 - self.a0 * o.a1) / den)
        s = _f(o)
        return Qs(self.a0 / s, self.a1 / s)

    def to_float(self) -> float:
        return float(self.a0) + float(self.a1) * SQRT5

    def to_interval(self) -> tuple[Fraction, Fraction]:
        lo = self.a0 + (self.a1 * L_S5_RAT if self.a1 >= 0 else self.a1 * U_S5_RAT)
        hi = self.a0 + (self.a1 * U_S5_RAT if self.a1 >= 0 else self.a1 * L_S5_RAT)
        return lo, hi

    def summary(self) -> dict:
        lo, hi = self.to_interval()
        return {"coeffs_qs": [str(self.a0), str(self.a1)], "lo_float": float(lo), "hi_float": float(hi), "float": self.to_float()}


def det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def circ_d(a: int, b: int, q: int) -> int:
    d = abs(a - b)
    return min(d, q - d)


def prove_thm88_1a() -> dict:
    # --- Part A: C_7 exact Q(c) certificate ---
    c = Qc(0, 1, 0)
    # Confirm minimal polynomial c^3 - c^2 - 2c + 1 == 0
    assert (c * c * c - c * c - c * 2 + 1).is_zero()
    # Bracket sanity for c: f(c) = c^3 - c^2 - 2c + 1 changes sign on [L_C_RAT, U_C_RAT]
    f_lo = L_C_RAT**3 - L_C_RAT**2 - 2 * L_C_RAT + 1
    f_hi = U_C_RAT**3 - U_C_RAT**2 - 2 * U_C_RAT + 1
    assert f_lo < 0 and f_hi > 0

    u1 = c.inv()
    assert u1 == Qc(2, 1, -1)
    vt = Qc(7) / (Qc(1) + u1 * 2)
    assert vt == Qc(-1, 6, -2)
    c2 = c * c - 2
    c4 = c2 * c2 - 2
    cos_tab = [Qc(2), c2, c4, -c, -c, c4, c2]

    # Exact H_theta(C_7) circulant row: H_{0, d} = (1 + u1 * 2*cos(6*pi*d/7)) / 49
    row7 = [(Qc(1) + u1 * cos_tab[(3 * d) % 7]) / 49 for d in range(7)]
    assert row7[1].is_zero() and row7[6].is_zero()
    assert row7[2] == row7[5] and row7[3] == row7[4]
    assert row7[0] == vt.inv() / 7
    assert row7[0].to_interval()[0] > 0
    assert row7[2].to_interval()[0] > 0
    assert row7[3].to_interval()[0] > 0

    H7 = [[row7[(j - i) % 7] for j in range(7)] for i in range(7)]
    sum_H7 = sum((H7[i][j] for i in range(7) for j in range(7)), Qc(0))
    tr_H7 = sum((H7[i][i] for i in range(7)), Qc(0))
    L_edge_H7 = sum((H7[i][(i + 1) % 7] + H7[i][(i + 6) % 7] for i in range(7)), Qc(0))
    assert sum_H7 == Qc(1)
    assert tr_H7 == vt.inv()
    assert L_edge_H7.is_zero()

    # Exact DFT spectrum of H_theta(C_7) in Qc: mode 0 -> 1/7, modes +-3 -> u1/7, modes +-1, +-2 -> 0
    dft_eigs = []
    for r in range(7):
        lam = sum((row7[d] * (cos_tab[(r * d) % 7] / 2) for d in range(7)), Qc(0))
        if r == 0:
            assert lam == Qc(Fraction(1, 7))
        elif r in (3, 4):
            assert lam == u1 / 7
        else:
            assert lam.is_zero()
        dft_eigs.append(lam.to_float())

    # Exact rank-3 annihilator: (A(C_7) + c*I) * H_theta == ((2 + c)/49) * J
    target_val = (Qc(2) + c) / 49
    for i in range(7):
        for j in range(7):
            lhs = H7[(i + 1) % 7][j] + H7[(i + 6) % 7][j] + c * H7[i][j]
            assert lhs == target_val

    # Basis check: columns 0, 1, 2 restricted to EVERY 3-row subset {i, j, k} have nonzero exact Qc det!
    n_triples = 0
    n_nonsing = 0
    min_abs_det_lo = Fraction(10**9)
    for comb in combinations(range(7), 3):
        n_triples += 1
        sub = [[H7[r][col] for col in (0, 1, 2)] for r in comb]
        d3 = det3(sub)
        assert not d3.is_zero(), f"Singular 3x3 minor at rows {comb}!"
        lo, hi = d3.to_interval()
        assert lo > 0 or hi < 0, f"Interval crosses 0 at {comb}"
        abs_lo = lo if lo > 0 else -hi
        if abs_lo < min_abs_det_lo:
            min_abs_det_lo = abs_lo
        n_nonsing += 1
    assert n_triples == 35 and n_nonsing == 35

    # Exact 1-line AM-GM proof that K(u_1(C_7)) is NOT in CP_7: 2*u1 > 1 <=> 14*u1 > 7
    two_u1_minus_1 = u1 * 2 - 1
    assert two_u1_minus_1.to_interval()[0] > 0

    # --- Part B: C_5 exact Q(sqrt(5)) certificate & d=2 K_1(C_5) hit ---
    s5 = Qs(0, 1)
    assert s5 * s5 == Qs(5)
    assert L_S5_RAT * L_S5_RAT < 5 and U_S5_RAT * U_S5_RAT > 5
    u1_5 = (s5 - 1) / 2
    vt_5 = s5
    c5_tab = [Qs(2), (s5 - 1) / 2, -(s5 + 1) / 2, -(s5 + 1) / 2, (s5 - 1) / 2]
    row5 = [(Qs(1) + u1_5 * c5_tab[(2 * d) % 5]) / 25 for d in range(5)]
    assert row5[1].is_zero() and row5[4].is_zero()
    assert row5[2] == row5[3] and row5[2].to_interval()[0] > 0
    H5 = [[row5[(j - i) % 5] for j in range(5)] for i in range(5)]
    assert sum((H5[i][j] for i in range(5) for j in range(5)), Qs(0)) == Qs(1)
    assert sum((H5[i][i] for i in range(5)), Qs(0)) == Qs(1) / vt_5
    # Rank-3 annihilator for C_5: (A(C_5) + phi*I) * H5 == ((2 + phi)/25) * J, phi = (1+s5)/2
    phi = (Qs(1) + s5) / 2
    tgt5 = (Qs(2) + phi) / 25
    for i in range(5):
        for j in range(5):
            assert H5[(i + 1) % 5][j] + H5[(i + 4) % 5][j] + phi * H5[i][j] == tgt5
    # All 10 triples nonsingular => H_theta(C_5) not in CP_5 (3 <= |supp(b)| <= 2)
    c5_nonsing = 0
    for comb in combinations(range(5), 3):
        d3 = det3([[H5[r][col] for col in (0, 1, 2)] for r in comb])
        assert not d3.is_zero()
        lo, hi = d3.to_interval()
        assert lo > 0 or hi < 0
        c5_nonsing += 1
    assert c5_nonsing == 10
    # Exact I_5 permutation realization at d = 2: (sqrt(5)/25) * P^T K(u1_5) P == H_theta(C_5)
    for y1 in range(5):
        for y2 in range(5):
            x1 = (2 * y1) % 5
            x2 = (2 * y2) % 5
            dist = circ_d(x1, x2, 5)
            k_ent = Qs(1) if dist == 0 else (u1_5 if dist == 1 else Qs(0))
            assert (vt_5 / 25) * k_ent == H5[y1][y2]
    assert (u1_5 * 2 - 1).to_interval()[0] > 0

    return {
        "c7": {
            "u1": u1.summary(),
            "vt7": vt.summary(),
            "inv_vt7": vt.inv().summary(),
            "H_theta_row": [x.summary() for x in row7],
            "H_theta_float": [[H7[i][j].to_float() for j in range(7)] for i in range(7)],
            "dft_spectrum": dft_eigs,
            "sum_exact_1": True,
            "L_edge_exact_0": True,
            "rank3_annihilator_exact_zero": True,
            "triples_total": n_triples,
            "triples_nonsingular": n_nonsing,
            "min_abs_det_lo": float(min_abs_det_lo),
            "cp7_obstruction_ineq": "5 <= |supp(b)| <= 3",
            "H_theta_not_in_CP7": True,
            "K_u1_two_u1_minus_1": two_u1_minus_1.summary(),
            "K_u1_not_in_CP7": True,
            "cp7_motzkin_straus_floor": 3.0,
            "ratio_d2_over_d0": (row7[2] / row7[0]).to_float(),
            "ratio_d3_over_d0": (row7[3] / row7[0]).to_float(),
            "H_theta_row_coeffs_qc": [[str(v) for v in x.a] for x in row7],
        },
        "c5": {
            "u1": u1_5.summary(),
            "vt5": vt_5.summary(),
            "H_theta_row": [x.summary() for x in row5],
            "triples_nonsingular": c5_nonsing,
            "cp5_obstruction_ineq": "3 <= |supp(b)| <= 2",
            "H_theta_not_in_CP5": True,
            "K_u1_not_in_CP5": True,
            "exact_K1_realization_at_d2": True,
            "exact_d2_perm": "y -> 2y mod 5",
            "exact_d2_residual_zero": True,
        },
    }


def exact_H2_wave13() -> dict:
    c = Qc(0, 1, 0)
    u1 = c.inv()
    vt = Qc(7) / (Qc(1) + u1 * 2)
    c2 = c * c - 2
    c4 = c2 * c2 - 2
    cos_tab = [Qc(2), c2, c4, -c, -c, c4, c2]
    v_star = (Qc(7) + vt).inv()

    p = [[Qc(0) for _ in range(7)] for _ in range(7)]
    for x0, x1 in ISO_7:
        p[x0][x1] = v_star
    for j_idx, (x0, x1) in enumerate(WAVE_6, start=1):
        p[x0][x1] = (vt * v_star) * ((Qc(2) - cos_tab[(3 * j_idx) % 7]) / 14)

    assert sum((p[x0][x1] for x0 in range(7) for x1 in range(7)), Qc(0)) == Qc(1)

    # Exact G_2[y, y'] = sum_{x0, x0'} p[x0, y] * K(u1)[x0, x0'] * p[x0', y']
    G2 = [[Qc(0) for _ in range(7)] for _ in range(7)]
    for y in range(7):
        for yp in range(7):
            s = Qc(0)
            for x0 in range(7):
                px = p[x0][y]
                if px.is_zero():
                    continue
                for dx in (0, 1, 6):
                    x0p = (x0 + dx) % 7
                    py = p[x0p][yp]
                    if py.is_zero():
                        continue
                    s = s + px * py * (Qc(1) if dx == 0 else u1)
            G2[y][yp] = s

    # Verify exact Gram identity <K(1), G_2> == 1 / (7 + vt_7) == v_star
    gram_val = Qc(0)
    for y in range(7):
        for dy in (0, 1, 6):
            gram_val = gram_val + G2[y][(y + dy) % 7]
    assert gram_val == v_star

    H2 = [[vt * G2[y][yp] for yp in range(7)] for y in range(7)]
    tr_H2 = sum((H2[y][y] for y in range(7)), Qc(0))
    L_edge_H2 = sum((H2[y][(y + 1) % 7] + H2[y][(y + 6) % 7] for y in range(7)), Qc(0))
    sum_H2 = sum((H2[y][yp] for y in range(7) for yp in range(7)), Qc(0))
    S_marg_H2 = sum_H2 - Qc(1)
    assert tr_H2 + L_edge_H2 == vt * v_star
    assert S_marg_H2.is_zero() or S_marg_H2.to_interval()[0] > 0

    # Circulant average of H_2
    H2_circ_row = [sum((H2[y][(y + d) % 7] for y in range(7)), Qc(0)) / 7 for d in range(7)]
    row7_theta = [(Qc(1) + u1 * cos_tab[(3 * d) % 7]) / 49 for d in range(7)]
    frob_sq = sum(((H2_circ_row[(j - i) % 7] - row7_theta[(j - i) % 7]) * (H2_circ_row[(j - i) % 7] - row7_theta[(j - i) % 7]) for i in range(7) for j in range(7)), Qc(0))

    # Build float p21
    p21_f = np.array([[p[x0][x1].to_float() for x1 in range(7)] for x0 in range(7)], dtype=np.float64).ravel()
    return {
        "psi_2_1": (Qc(7) + vt).summary(),
        "L1_2": ((Qc(7) + vt) / vt).summary(),
        "gram_id_exact_zero": True,
        "tr_H2": tr_H2.summary(),
        "L_edge_H2": L_edge_H2.summary(),
        "S_marg_H2": S_marg_H2.summary(),
        "tr_plus_Ledge_eq_inv_L1_exact": True,
        "H2_circ_row": [x.summary() for x in H2_circ_row],
        "H2_float": [[H2[i][j].to_float() for j in range(7)] for i in range(7)],
        "frob_circ_to_H_theta": math.sqrt(max(0.0, frob_sq.to_float())),
        "frob_sq_qc": frob_sq.summary(),
        "ratio_d2_over_d0": (H2_circ_row[2] / H2_circ_row[0]).to_float(),
        "ratio_d3_over_d0": (H2_circ_row[3] / H2_circ_row[0]).to_float(),
        "p21_flat": p21_f.tolist(),
    }


# ================= LOCAL SINGLE-THREADED C99 ENGINE =================

C_M88A_SRC = r"""
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt, double *cand) {
    double ymax = -1e300; int imax = 0;
    for (int i = 0; i < N; i++) if (y[i] > ymax) { ymax = y[i]; imax = i; }
    double lo = ymax - 1.0; int M = 0;
    for (int i = 0; i < N; i++) if (y[i] > lo) cand[M++] = y[i];
    if (M <= 1) { memset(x, 0, (size_t)N * sizeof(double)); x[imax] = 1.0; return; }
    int vl = 1, vtl = 0; v[0] = cand[0]; double rho = cand[0] - 1.0;
    for (int i = 1; i < M; i++) {
        double yi = cand[i];
        if (yi > rho) {
            rho += (yi - rho) / (double)(vl + 1);
            if (rho > yi - 1.0) v[vl++] = yi;
            else { for (int k = 0; k < vl; k++) vt[vtl++] = v[k]; v[0] = yi; vl = 1; rho = yi - 1.0; }
        }
    }
    for (int k = 0; k < vtl; k++) { double vk = vt[k]; if (vk > rho) { v[vl++] = vk; rho += (vk - rho) / (double)vl; } }
    int removed;
    do {
        removed = 0; int active = vl, w = 0;
        for (int k = 0; k < vl; k++) {
            double vk = v[k];
            if (vk > rho) v[w++] = vk;
            else { active--; if (active > 0) rho += (rho - vk) / (double)active; removed = 1; }
        }
        vl = w;
    } while (removed && vl > 0);
    double s = 0.0;
    for (int i = 0; i < N; i++) { double z = y[i] - rho; double xv = (z > 0.0) ? z : 0.0; x[i] = xv; s += xv; }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) { double inv = 1.0 / s; for (int i = 0; i < N; i++) x[i] *= inv; }
}

static void apply_mix(const double *p, double *g_out, double *tmp, int q, int d, int k, int N, double u1, double s_hi) {
    if (d == 0) { g_out[0] = p[0]; return; }
    const double *src = p;
    double *dst = (d % 2 == 1) ? g_out : tmp;
    int st = 1;
    for (int j = d - 1; j >= 0; j--) {
        double sw = (j >= d - k) ? s_hi : u1;
        int blk = st * q, nblk = N / blk;
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            for (int c = 0; c < q; c++) {
                const double *g0 = src + base + c * st;
                const double *gp = src + base + ((c + 1) % q) * st;
                const double *gm = src + base + ((c + q - 1) % q) * st;
                double *og = dst + base + c * st;
                for (int r = 0; r < st; r++) og[r] = g0[r] + sw * (gp[r] + gm[r]);
            }
        }
        src = dst; dst = (src == g_out) ? tmp : g_out; st *= q;
    }
}

void m88a_eval_mix(int q, int d, int k, double u1, double s_hi, const double *p, double *out_z) {
    int N = 1; for (int j = 0; j < d; j++) N *= q;
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    apply_mix(p, g, tmp, q, d, k, N, u1, s_hi);
    double z = 0.0;
    for (int i = 0; i < N; i++) z += p[i] * g[i];
    out_z[0] = z;
    free(g); free(tmp);
}

void m88a_extract_gram_k1(int q, int d, double u1, const double *p, double *G_out) {
    int Ns = 1; for (int j = 0; j < d - 1; j++) Ns *= q;
    double *slice = (double *)malloc((size_t)Ns * sizeof(double));
    double *qbuf = (double *)malloc((size_t)q * (size_t)Ns * sizeof(double));
    double *tmp = (double *)malloc((size_t)Ns * sizeof(double));
    for (int y = 0; y < q; y++) {
        for (int x = 0; x < Ns; x++) slice[x] = p[x * q + y];
        apply_mix(slice, qbuf + (size_t)y * (size_t)Ns, tmp, q, d - 1, 0, Ns, u1, u1);
    }
    for (int y = 0; y < q; y++) {
        for (int yp = y; yp < q; yp++) {
            const double *qy = qbuf + (size_t)yp * (size_t)Ns;
            double s = 0.0;
            for (int x = 0; x < Ns; x++) s += p[x * q + y] * qy[x];
            G_out[y * q + yp] = s;
            G_out[yp * q + y] = s;
        }
    }
    free(slice); free(qbuf); free(tmp);
}

void m88a_min_mix(int q, int d, int k, double u1, double s_hi, int max_it, double *p, double *out_val) {
    int N = 1; for (int j = 0; j < d; j++) N *= q;
    double *g = (double *)malloc((size_t)N * sizeof(double)), *gt = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double)), *pt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double)), *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double)), *scand = (double *)malloc((size_t)N * sizeof(double));
    apply_mix(p, g, tmp, q, d, k, N, u1, s_hi);
    double fv = 0.0; for (int i = 0; i < N; i++) fv += p[i] * g[i];
    double hist[6]; for (int m = 0; m < 6; m++) hist[m] = fv;
    double alpha = 0.5;
    for (int it = 0; it < max_it; it++) {
        double pg = 0.0; for (int i = 0; i < N; i++) pg += p[i] * (2.0 * g[i]);
        double rk = -1e30, rs = 0.0;
        for (int i = 0; i < N; i++) {
            double di = pg - 2.0 * g[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= 1e-12 * (1.0 + fabs(fv))) break;
        double ref = hist[0]; for (int m = 1; m < 6; m++) if (hist[m] > ref) ref = hist[m];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 14; bt++) {
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * (2.0 * g[i]);
            proj_simplex(N, y, pt, sv, svt, scand);
            double gd = 0.0; for (int i = 0; i < N; i++) gd += 2.0 * g[i] * (pt[i] - p[i]);
            apply_mix(pt, gt, tmp, q, d, k, N, u1, s_hi);
            double fvt = 0.0; for (int i = 0; i < N; i++) fvt += pt[i] * gt[i];
            if (fvt <= ref + 1e-4 * gd || fvt < fv - 1e-15) {
                memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, g, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(g, gt, (size_t)N * sizeof(double));
                fv = fvt; hist[(it + 1) & 5] = fv;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i], yi = 2.0 * (g[i] - gp[i]);
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) alpha = fmin(1e4, fmax(1e-7, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                else alpha = fmin(1e4, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-15) break;
        }
        if (!acc) break;
    }
    int sc = 0;
    for (int i = 0; i < N; i++) if (p[i] > 1e-8) sc++;
    out_val[0] = fv; out_val[1] = (double)sc;
    free(g); free(gt); free(tmp); free(gp); free(pp); free(pt); free(y); free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m88a_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m88a_engine.c"
    so_path = tmp_dir / "m88a_engine.so"
    c_path.write_text(C_M88A_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(
        ["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    lib._tmp_dir = tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    lib.m88a_eval_mix.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, dp]
    lib.m88a_extract_gram_k1.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, dp, dp]
    lib.m88a_min_mix.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp]
    return lib


def load_seed_txt(path: Path) -> list[list[int]]:
    return [
        [int(x) for x in ln.split()]
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]


def make_ind(pts, q: int, n: int) -> np.ndarray:
    v = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for cd in pt:
            ix = ix * q + int(cd)
        v[ix] = 1.0
    return v / float(np.sum(v))


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    out = np.empty(len(a) * len(b), dtype=np.float64)
    nb = len(b)
    for i in range(len(a)):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def prod_mix_grouped(p1: np.ndarray, d1: int, k1: int, p2: np.ndarray, d2: int, k2: int, q: int = 7) -> np.ndarray:
    n1u = q ** (d1 - k1); n1s = q ** k1
    n2u = q ** (d2 - k2); n2s = q ** k2
    raw = prod_vec(p1, p2).reshape(n1u, n1s, n2u, n2s)
    return np.ascontiguousarray(np.transpose(raw, (0, 2, 1, 3))).ravel()


def gram_metrics(H: np.ndarray, H_theta: np.ndarray, q: int, L1: float) -> dict:
    tr = float(np.trace(H))
    L_edge = float(sum(H[y, (y + 1) % q] + H[y, (y + q - 1) % q] for y in range(q)))
    S_marg = float(np.sum(H) - 1.0)
    row_circ = [float(sum(H[y, (y + d) % q] for y in range(q)) / float(q)) for d in range(q)]
    H_circ = np.array([[row_circ[(j - i) % q] for j in range(q)] for i in range(q)], dtype=np.float64)
    frob = float(math.sqrt(np.sum((H_circ - H_theta) ** 2)))
    frob_raw = float(math.sqrt(np.sum((H - H_theta) ** 2)))
    out = {
        "tr_H": tr,
        "L_edge": L_edge,
        "S_marg": S_marg,
        "tr_plus_Ledge_err": abs((tr + L_edge) - 1.0 / L1),
        "H_circ_row": row_circ,
        "frob_circ_to_H_theta": frob,
        "frob_raw_to_H_theta": frob_raw,
        "ratio_d2_over_d0": row_circ[2] / row_circ[0] if row_circ[0] > 0 else 0.0,
        "ratio_d3_over_d0": row_circ[3] / row_circ[0] if (q >= 7 and row_circ[0] > 0) else 0.0,
    }
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m88a] AST check: {ast_info}", flush=True)

    t88_1a = prove_thm88_1a()
    print(
        f"[m88a] Thm 88-1a PASS: C7 35/35 nonsing (min|det|_lo={t88_1a['c7']['min_abs_det_lo']:.3e}) "
        f"H_theta not in CP_7, K(u1) not in CP_7 | C5 10/10 nonsing, exact d=2 realization!",
        flush=True,
    )
    h2_info = exact_H2_wave13()
    p21_flat = np.array(h2_info.pop("p21_flat"), dtype=np.float64)
    print(
        f"[m88a] Exact H_2(wave13): L1(2)={h2_info['L1_2']['float']:.10f} "
        f"tr={h2_info['tr_H2']['float']:.8f} L_edge={h2_info['L_edge_H2']['float']:.8f} "
        f"S_marg={h2_info['S_marg_H2']['float']:.8f} frob={h2_info['frob_circ_to_H_theta']:.8f}",
        flush=True,
    )

    if args.selftest:
        print(f"[m88a] Selftest PASS in {time.perf_counter()-t0:.2f}s", flush=True)
        return

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    def eval_m(q: int, d: int, k: int, u1: float, s_hi: float, p: np.ndarray) -> float:
        oz = np.zeros(1, dtype=np.float64)
        lib.m88a_eval_mix(q, d, k, u1, s_hi, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), oz.ctypes.data_as(dp))
        return float(oz[0])

    def extract_g(q: int, d: int, u1: float, p: np.ndarray) -> np.ndarray:
        G = np.zeros((q, q), dtype=np.float64)
        lib.m88a_extract_gram_k1(q, d, u1, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), G.ctypes.data_as(dp))
        return G

    def opt_m(q: int, d: int, k: int, u1: float, s_hi: float, p0: np.ndarray, max_it: int) -> tuple[float, int, np.ndarray]:
        p = np.ascontiguousarray(p0 / float(np.sum(p0)), dtype=np.float64)
        ov = np.zeros(2, dtype=np.float64)
        lib.m88a_min_mix(q, d, k, u1, s_hi, max_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), int(ov[1]), p

    try:
        H7_theta = np.array(t88_1a["c7"]["H_theta_float"], dtype=np.float64)
        row5_theta = [x["float"] for x in t88_1a["c5"]["H_theta_row"]]
        H5_theta = np.array([[row5_theta[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.float64)

        pts_i3 = [[0], [2], [4]]
        pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
        pts_i33 = load_seed_txt(SEED_D3)
        pts_i108 = load_seed_txt(SEED_D4)
        is_vecs = {
            1: make_ind(pts_i3, 7, 1),
            2: make_ind(pts_i10, 7, 2),
            3: make_ind(pts_i33, 7, 3),
            4: make_ind(pts_i108, 7, 4),
        }

        rng = np.random.default_rng(20261288)
        u7 = np.full(7, 1.0 / 7.0, dtype=np.float64)
        u5 = np.full(5, 1.0 / 5.0, dtype=np.float64)
        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]
        p_i5 = make_ind(pts_i5, 5, 2)

        # C_7 d = 1..4 for k = 1
        c7_k1 = {}
        w_k1: dict[int, np.ndarray] = {}
        for d in (1, 2, 3, 4):
            N = 7 ** d
            seeds: list[tuple[str, np.ndarray]] = []
            if d == 1:
                seeds.append(("I3", is_vecs[1]))
            elif d == 2:
                seeds.append(("wave13", p21_flat))
                seeds.append(("U_x_I3", prod_vec(u7, is_vecs[1])))
                seeds.append(("I10", is_vecs[2]))
            else:
                seeds.append(("mono_lift", prod_vec(u7, w_k1[d - 1])))
                seeds.append(("pert_mono_05", 0.95 * prod_vec(u7, w_k1[d - 1]) + 0.05 * (rng.random(N) + 0.01)))
                seeds.append(("pert_mono_25", 0.75 * prod_vec(u7, w_k1[d - 1]) + 0.25 * (rng.random(N) + 0.01)))
                seeds.append(("U_x_wave13", prod_vec(np.full(7 ** (d - 2), 1.0 / (7 ** (d - 2))), p21_flat)))
                for ax in range(d):
                    arr = is_vecs[d].reshape((7,) * d)
                    perm = [i for i in range(d) if i != ax] + [ax]
                    p_ax = np.ascontiguousarray(np.transpose(arr, perm)).ravel()
                    seeds.append((f"I_{KNOWN_ALPHA_C7[d]}_ax{ax}", p_ax))
                    seeds.append((f"pI_{KNOWN_ALPHA_C7[d]}_ax{ax}", 0.85 * p_ax + 0.15 * (rng.random(N) + 0.01)))
                seeds.append((f"I_{KNOWN_ALPHA_C7[d-2]}_x_wave13", prod_vec(is_vecs[d - 2], p21_flat)))
            n_rand = 250 if d == 3 else (60 if d <= 2 else 40)
            for ri in range(n_rand):
                u = rng.random(N)
                seeds.append((f"rand_{ri}", (u ** 4) + 1e-5 if ri % 3 == 1 else ((u ** 2) + 1e-3 if ri % 3 == 2 else (u + 0.01))))
            bv = 1e300; bsc = 0; bp = seeds[0][1]; bsrc = ""
            m_it = 700 if d <= 3 else 500
            for tag, ps in seeds:
                zr = eval_m(7, d, 1, U1_C7, 1.0, ps / float(np.sum(ps)))
                if zr < bv:
                    bv = zr; bsc = int(np.sum(ps > 1e-8 * np.sum(ps))); bp = ps / float(np.sum(ps)); bsrc = f"raw_{tag}"
                zv, scv, pv = opt_m(7, d, 1, U1_C7, 1.0, ps, m_it)
                if zv < bv:
                    bv = zv; bsc = scv; bp = pv; bsrc = tag
            w_k1[d] = bp
            psi = 1.0 / bv
            L1 = psi / (VT_C7 ** (d - 1))
            G = extract_g(7, d, U1_C7, bp)
            g_id = float(sum(G[y, (y + dy) % 7] for y in range(7) for dy in (0, 1, 6)))
            gram_err = abs(g_id - bv)
            H = (VT_C7 ** (d - 1)) * G
            gm = gram_metrics(H, H7_theta, 7, L1)
            row = {
                "d": d, "k": 1, "N": N, "min_val": bv, "psi": psi, "L1": L1,
                "rate": psi ** (1.0 / d), "supp_cnt": bsc, "best_seed": bsrc,
                "gram_id_err": gram_err, "H_full": H.tolist(), **gm,
            }
            c7_k1[str(d)] = row
            print(
                f"[m88a] C7 ({d},1): L1={L1:.8f} Psi={psi:.6f} tr={gm['tr_H']:.6f} "
                f"L_edge={gm['L_edge']:.6f} S_marg={gm['S_marg']:.6f} frob={gm['frob_circ_to_H_theta']:.6f} "
                f"gerr={gram_err:.2e} src={bsrc}",
                flush=True,
            )

        # C_7 d = 2..4 for k = 2
        c7_k2 = {}
        w_k2: dict[int, np.ndarray] = {}
        for d in (2, 3, 4):
            N = 7 ** d
            seeds = [(f"I_{KNOWN_ALPHA_C7[d]}", is_vecs[d])]
            if d == 2:
                seeds.append(("I3_x_I3", prod_vec(is_vecs[1], is_vecs[1])))
            else:
                seeds.append(("mono_lift", prod_vec(u7, w_k2[d - 1])))
                seeds.append(("pert_mono_10", 0.90 * prod_vec(u7, w_k2[d - 1]) + 0.10 * (rng.random(N) + 0.01)))
                for d1 in range(1, d):
                    d2 = d - d1
                    if d1 <= d2:
                        seeds.append((f"split_{d1}_{d2}", prod_mix_grouped(w_k1[d1], d1, 1, w_k1[d2], d2, 1)))
            n_rand = 24 if d <= 3 else 12
            for ri in range(n_rand):
                seeds.append((f"rand_{ri}", rng.random(N) + 0.01))
            bv = 1e300; bsc = 0; bp = seeds[0][1]; bsrc = ""
            m_it = 600 if d <= 3 else 450
            for tag, ps in seeds:
                zr = eval_m(7, d, 2, U1_C7, 1.0, ps / float(np.sum(ps)))
                if zr < bv:
                    bv = zr; bsc = int(np.sum(ps > 1e-8 * np.sum(ps))); bp = ps / float(np.sum(ps)); bsrc = f"raw_{tag}"
                zv, scv, pv = opt_m(7, d, 2, U1_C7, 1.0, ps, m_it)
                if zv < bv:
                    bv = zv; bsc = scv; bp = pv; bsrc = tag
            w_k2[d] = bp
            psi = 1.0 / bv
            L2 = math.sqrt(psi / (VT_C7 ** (d - 2)))
            c7_k2[str(d)] = {
                "d": d, "k": 2, "N": N, "min_val": bv, "psi": psi, "L2": L2,
                "rate": psi ** (1.0 / d), "supp_cnt": bsc, "best_seed": bsrc,
            }
            print(f"[m88a] C7 ({d},2): L2={L2:.8f} Psi={psi:.6f} src={bsrc}", flush=True)

        # C_5 compass check d = 1..4 for k = 1
        c5_k1 = {}
        for d in (1, 2, 3, 4):
            if d == 1:
                p5 = make_ind([(0,), (2,)], 5, 1)
            else:
                p5 = prod_vec(np.full(5 ** (d - 2), 1.0 / (5 ** (d - 2))), p_i5) if d > 2 else p_i5
            bv = eval_m(5, d, 1, U1_C5, 1.0, p5)
            psi = 1.0 / bv
            L1 = psi / (VT_C5 ** (d - 1))
            G5 = extract_g(5, d, U1_C5, p5)
            g_id5 = float(sum(G5[y, (y + dy) % 5] for y in range(5) for dy in (0, 1, 4)))
            H5 = (VT_C5 ** (d - 1)) * G5
            gm5 = gram_metrics(H5, H5_theta, 5, L1)
            c5_k1[str(d)] = {
                "d": d, "k": 1, "psi": psi, "L1": L1,
                "gram_id_err": abs(g_id5 - bv), **gm5,
            }
            if d >= 2:
                assert abs(L1 - VT_C5) < 1e-12
                assert abs(gm5["L_edge"]) < 1e-13
                assert abs(gm5["frob_circ_to_H_theta"]) < 1e-13
        print("[m88a] C5 compass exact: d=2,3,4 all hit L1=sqrt(5), L_edge=0, frob=0", flush=True)

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "thm88_1a_cp7_obstruction": t88_1a,
            "thm88_1b_exact_H2_wave13": h2_info,
            "thm88_1b_c7_k1_d1_4": c7_k1,
            "thm88_1b_c7_k2_d2_4": c7_k2,
            "thm88_1b_c5_k1_d1_4": c5_k1,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m88a] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
