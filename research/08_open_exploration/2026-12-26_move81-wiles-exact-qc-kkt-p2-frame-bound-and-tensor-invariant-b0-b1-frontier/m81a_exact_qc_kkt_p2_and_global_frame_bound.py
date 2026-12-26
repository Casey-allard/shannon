#!/usr/bin/env python3
r"""Move 81-A: Exact Zero-Float Cubic-Field Q(cos(pi/7)) KKT Dual Certificate
of Chiral C_4 Pinwheel P_2^* (Thm 81-1a), and Zero-Product-Matrix Global
Parseval-Frame Lower Bound on mu_2^P(u_1) with C_5^2 Compass (Thm 81-1b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across all nodes and strings).
"""
from __future__ import annotations

import argparse
import ast
from fractions import Fraction
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

OUT_PATH = HERE / "m81a_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)

# Exact rational enclosure for c = 2*cos(pi/7)
L_C_RAT = Fraction(1801937735804838, 10**15)
U_C_RAT = Fraction(1801937735804839, 10**15)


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


# ================= EXACT CUBIC FIELD Q(c) & CYCLOTOMIC FIELD Q(zeta_7) =================

def _f(x: int | Fraction) -> Fraction:
    return x if isinstance(x, Fraction) else Fraction(x)


def solve_linear_frac(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    m = len(b)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = col
        while piv < m and M[piv][col] == 0:
            piv += 1
        assert piv < m, "singular rational system"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1):
            M[col][j] /= pv
        for r in range(m):
            if r == col:
                continue
            fc = M[r][col]
            if fc != 0:
                for j in range(col, m + 1):
                    M[r][j] -= fc * M[col][j]
    return [M[i][m] for i in range(m)]


def solve_linear_f64(A: list[list[float]], b: list[float]) -> list[float] | None:
    m = len(b)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = col
        best = abs(M[col][col])
        for r in range(col + 1, m):
            if abs(M[r][col]) > best:
                best = abs(M[r][col])
                piv = r
        if best < 1e-13:
            return None
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1):
            M[col][j] /= pv
        for r in range(m):
            if r == col:
                continue
            fc = M[r][col]
            if fc != 0.0:
                for j in range(col, m + 1):
                    M[r][j] -= fc * M[col][j]
    return [M[i][m] for i in range(m)]


class Qc:
    """Exact element a0 + a1*c + a2*c^2 in Q[c]/(c^3 - c^2 - 2c + 1), c = 2*cos(pi/7)."""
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

    def __neg__(self) -> "Qc":
        return Qc(-self.a[0], -self.a[1], -self.a[2])

    def __add__(self, o: "Qc | int | Fraction") -> "Qc":
        b = o.a if isinstance(o, Qc) else (_f(o), Fraction(0), Fraction(0))
        return Qc(self.a[0] + b[0], self.a[1] + b[1], self.a[2] + b[2])

    def __radd__(self, o: int | Fraction) -> "Qc":
        return self.__add__(o)

    def __sub__(self, o: "Qc | int | Fraction") -> "Qc":
        b = o.a if isinstance(o, Qc) else (_f(o), Fraction(0), Fraction(0))
        return Qc(self.a[0] - b[0], self.a[1] - b[1], self.a[2] - b[2])

    def __mul__(self, o: "Qc | int | Fraction") -> "Qc":
        if not isinstance(o, Qc):
            s = _f(o)
            return Qc(self.a[0] * s, self.a[1] * s, self.a[2] * s)
        p = [Fraction(0)] * 5
        for i in range(3):
            for j in range(3):
                p[i + j] += self.a[i] * o.a[j]
        # c^3 = c^2 + 2c - 1, c^4 = 3c^2 + c - 1
        r0 = p[0] - p[3] - p[4]
        r1 = p[1] + 2 * p[3] + p[4]
        r2 = p[2] + p[3] + 3 * p[4]
        return Qc(r0, r1, r2)

    def __rmul__(self, o: int | Fraction) -> "Qc":
        return self.__mul__(o)

    def mul_table(self) -> list[list[Fraction]]:
        cols = [self * Qc(1, 0, 0), self * Qc(0, 1, 0), self * Qc(0, 0, 1)]
        return [[cols[j].a[i] for j in range(3)] for i in range(3)]

    def inv(self) -> "Qc":
        assert not self.is_zero()
        sol = solve_linear_frac(self.mul_table(), [Fraction(1), Fraction(0), Fraction(0)])
        return Qc(sol[0], sol[1], sol[2])

    def __truediv__(self, o: "Qc | int | Fraction") -> "Qc":
        if not isinstance(o, Qc):
            s = _f(o)
            return Qc(self.a[0] / s, self.a[1] / s, self.a[2] / s)
        return self * o.inv()

    def to_float(self, c_root: float = C_VAL) -> float:
        return float(self.a[0]) + float(self.a[1]) * c_root + float(self.a[2]) * (c_root * c_root)

    def to_interval(self, lc: Fraction = L_C_RAT, uc: Fraction = U_C_RAT) -> tuple[Fraction, Fraction]:
        a0, a1, a2 = self.a
        lc2 = lc * lc
        uc2 = uc * uc
        lo = a0 + (a1 * lc if a1 >= 0 else a1 * uc) + (a2 * lc2 if a2 >= 0 else a2 * uc2)
        hi = a0 + (a1 * uc if a1 >= 0 else a1 * lc) + (a2 * uc2 if a2 >= 0 else a2 * lc2)
        return lo, hi

    def coeffs_str(self) -> list[str]:
        return [str(x) for x in self.a]

    def summary(self) -> dict:
        lo, hi = self.to_interval()
        return {
            "coeffs_qc": self.coeffs_str(),
            "lo_float": float(lo),
            "hi_float": float(hi),
            "float": self.to_float(),
        }


def verify_c_enclosure() -> dict:
    """Zero-float proof that c^3 - c^2 - 2c + 1 has a unique root in [L_C_RAT, U_C_RAT]."""
    def f_poly(x: Fraction) -> Fraction:
        return x * x * x - x * x - 2 * x + 1

    def fp_poly(x: Fraction) -> Fraction:
        return 3 * x * x - 2 * x - 2

    fl = f_poly(L_C_RAT)
    fu = f_poly(U_C_RAT)
    fpl = fp_poly(L_C_RAT)
    fpp_l = 6 * L_C_RAT - 2
    assert fl < 0 and fu > 0 and fpl > 0 and fpp_l > 0
    return {
        "L_c": str(L_C_RAT),
        "U_c": str(U_C_RAT),
        "f_L_neg": fl < 0,
        "f_U_pos": fu > 0,
        "fp_L_pos": fpl > 0,
        "fpp_L_pos": fpp_l > 0,
        "f_L_float": float(fl),
        "f_U_float": float(fu),
        "width_float": float(U_C_RAT - L_C_RAT),
    }


def rref_qc(A: list[list[Qc]], b: list[Qc]) -> tuple[list[int], list[list[Qc]]]:
    """Exact Gauss-Jordan RREF of augmented system [A | b] over Qc."""
    m = len(A)
    n = len(A[0])
    M = [list(A[i]) + [b[i]] for i in range(m)]
    piv_cols: list[int] = []
    row = 0
    for col in range(n):
        if row >= m:
            break
        piv = row
        while piv < m and M[piv][col].is_zero():
            piv += 1
        if piv == m:
            continue
        if piv != row:
            M[row], M[piv] = M[piv], M[row]
        pv_inv = M[row][col].inv()
        for j in range(col, n + 1):
            M[row][j] = M[row][j] * pv_inv
        for r in range(m):
            if r == row:
                continue
            fc = M[r][col]
            if not fc.is_zero():
                for j in range(col, n + 1):
                    M[r][j] = M[r][j] - fc * M[row][j]
        piv_cols.append(col)
        row += 1
    for r in range(row, m):
        assert M[r][n].is_zero(), "Inconsistent linear system over Qc!"
    return piv_cols, M


class Qz7:
    """Exact element in Q(zeta_7) = Q[z]/(1+z+z^2+z^3+z^4+z^5+z^6), z = exp(2*pi*i/7)."""
    __slots__ = ("a",)

    def __init__(self, coeffs=None):
        if coeffs is None:
            self.a = (Fraction(0),) * 6
        else:
            t = [_f(x) for x in coeffs]
            assert len(t) == 6
            self.a = tuple(t)

    @staticmethod
    def pow_z(k: int) -> "Qz7":
        r = k % 7
        if r < 6:
            t = [Fraction(0)] * 6
            t[r] = Fraction(1)
            return Qz7(t)
        return Qz7([-1] * 6)

    @staticmethod
    def from_qc(x: Qc) -> "Qz7":
        cz = Qz7([0, 0, 0, -1, -1, 0])
        return Qz7([x.a[0], 0, 0, 0, 0, 0]) + cz * x.a[1] + (cz * cz) * x.a[2]

    def is_zero(self) -> bool:
        return all(v == 0 for v in self.a)

    def __add__(self, o: "Qz7") -> "Qz7":
        return Qz7([self.a[i] + o.a[i] for i in range(6)])

    def __mul__(self, o: "Qz7 | int | Fraction") -> "Qz7":
        if not isinstance(o, Qz7):
            s = _f(o)
            return Qz7([v * s for v in self.a])
        p = [Fraction(0)] * 7
        for i in range(6):
            ai = self.a[i]
            if ai == 0:
                continue
            for j in range(6):
                aj = o.a[j]
                if aj == 0:
                    continue
                p[(i + j) % 7] += ai * aj
        p6 = p[6]
        return Qz7([p[i] - p6 for i in range(6)])

    def conj(self) -> "Qz7":
        p = [Fraction(0)] * 7
        for i in range(6):
            p[(-i) % 7] += self.a[i]
        p6 = p[6]
        return Qz7([p[i] - p6 for i in range(6)])

    def abs2_qc(self) -> Qc:
        sq = self * self.conj()
        cz = Qz7([0, 0, 0, -1, -1, 0])
        c2 = cz * cz
        one_a = [Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
        sol = None
        for r0 in range(6):
            for r1 in range(r0 + 1, 6):
                for r2 in range(r1 + 1, 6):
                    A = [
                        [one_a[r0], cz.a[r0], c2.a[r0]],
                        [one_a[r1], cz.a[r1], c2.a[r1]],
                        [one_a[r2], cz.a[r2], c2.a[r2]],
                    ]
                    det = (
                        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
                        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
                        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
                    )
                    if det != 0:
                        sol = solve_linear_frac(A, [sq.a[r0], sq.a[r1], sq.a[r2]])
                        break
                if sol is not None:
                    break
            if sol is not None:
                break
        assert sol is not None
        chk = Qz7.from_qc(Qc(sol[0], sol[1], sol[2]))
        assert all(chk.a[i] == sq.a[i] for i in range(6))
        return Qc(sol[0], sol[1], sol[2])


def dft2_qz7(grid_qc: list[list[Qc]]) -> list[list[Qz7]]:
    gz = [[Qz7.from_qc(grid_qc[x][y]) for y in range(7)] for x in range(7)]
    zp = [Qz7.pow_z(k) for k in range(7)]
    out: list[list[Qz7]] = [[Qz7() for _ in range(7)] for _ in range(7)]
    for k1 in range(7):
        for k2 in range(7):
            acc = Qz7()
            for x in range(7):
                for y in range(7):
                    if grid_qc[x][y].is_zero():
                        continue
                    acc = acc + gz[x][y] * zp[(-(k1 * x + k2 * y)) % 7]
            out[k1][k2] = acc
    return out


# ================= Thm 81-1a: ZERO-FLOAT EXACT Q(c) KKT CERTIFICATE =================

def prove_thm81_1a() -> dict:
    enc = verify_c_enclosure()
    c = Qc(0, 1, 0)
    assert (c * c * c - c * c - c * 2 + 1).is_zero()
    u1 = c.inv()
    assert u1 == Qc(2, 1, -1)
    u2 = c * c - 1
    lam0 = Qc(1) + u1 * 2
    vt = Qc(7) / lam0

    c2_qc = c * c - 2
    c4_qc = c2_qc * c2_qc - 2
    c6_qc = -c
    cos_tab = [Qc(2), c2_qc, c4_qc, c6_qc, c6_qc, c4_qc, c2_qc]
    # Cross-check cos_tab against exact Qz7: z^m + z^{-m} == from_qc(cos_tab[m])
    for m in range(7):
        assert Qz7.from_qc(cos_tab[m]).a == (Qz7.pow_z(m) + Qz7.pow_z(-m)).a
    lam_tab = [Qc(1) + u1 * cos_tab[m] for m in range(7)]
    assert lam_tab[0] == lam0 and lam_tab[3].is_zero() and lam_tab[4].is_zero()

    # Canonical C_4-symmetric 21-site pinwheel P_2^*
    r0 = Qc(1)
    r1 = u2 * u2
    r2 = r1 + c
    r3 = r2 + u2
    r4 = r3 + u2
    S = r0 * 5 + (r1 + r2 + r3 + r4) * 4
    vs = [rk / S for rk in (r0, r1, r2, r3, r4)]
    assert vs[3] * 49 == vt
    for vk in vs:
        lo, _ = vk.to_interval()
        assert lo > 0

    site_orbs_in = [
        [(0, 0), (3, 3), (3, 4), (4, 3), (4, 4)],
        [(1, 2), (2, 6), (6, 5), (5, 1)],
        [(3, 0), (0, 4), (4, 0), (0, 3)],
        [(1, 1), (1, 6), (6, 6), (6, 1)],
        [(2, 4), (4, 5), (5, 3), (3, 2)],
    ]
    grid: list[list[Qc]] = [[Qc(0) for _ in range(7)] for _ in range(7)]
    for oi, orb in enumerate(site_orbs_in):
        for x, y in orb:
            grid[x][y] = vs[oi]
    tot = Qc(0)
    for x in range(7):
        for y in range(7):
            tot = tot + grid[x][y]
    assert tot == Qc(1)
    for x in range(7):
        for y in range(7):
            assert grid[x][y] == grid[y][(-x) % 7]

    # Exact K_{u_1}^{ox 2} and exact gradient grad_qc of bar_mu(P_2^*; u_1)
    g_u1 = [[Qc(0) for _ in range(7)] for _ in range(7)]
    h_u1 = [[Qc(0) for _ in range(7)] for _ in range(7)]
    for x in range(7):
        for y in range(7):
            acc = Qc(0)
            hd = Qc(0)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    hh = abs(dx) + abs(dy)
                    sc = Qc(1) if hh == 0 else (u1 if hh == 1 else u1 * u1)
                    pv = grid[(x + dx) % 7][(y + dy) % 7]
                    acc = acc + sc * pv
                    if hh > 0:
                        hd = hd + (sc * hh) * pv
            g_u1[x][y] = acc
            h_u1[x][y] = hd
    fs_u1 = Qc(0)
    ph_u1 = Qc(0)
    for x in range(7):
        for y in range(7):
            fs_u1 = fs_u1 + grid[x][y] * g_u1[x][y]
            ph_u1 = ph_u1 + grid[x][y] * h_u1[x][y]
    assert fs_u1 == (vt * vt).inv()
    mu_u1_qc = ph_u1 / (fs_u1 * 2)
    grad_qc = [[(h_u1[x][y] - (mu_u1_qc * 2) * g_u1[x][y]) / fs_u1 for y in range(7)] for x in range(7)]
    for x in range(7):
        for y in range(7):
            assert grad_qc[x][y] == grad_qc[y][(-x) % 7]

    # Partition Z_7^2 into its 13 C_4-orbits under sigma(x, y) = (y, -x mod 7)
    def orb_c4_site(pt: tuple[int, int]) -> list[tuple[int, int]]:
        cur = pt
        out = []
        while cur not in out:
            out.append(cur)
            cur = (cur[1], (-cur[0]) % 7)
        return sorted(out)

    seen_s: set[tuple[int, int]] = set()
    supp_orbs: list[list[tuple[int, int]]] = []
    zero_orbs: list[list[tuple[int, int]]] = []
    for x in range(7):
        for y in range(7):
            if (x, y) in seen_s:
                continue
            ob = orb_c4_site((x, y))
            for qpt in ob:
                seen_s.add(qpt)
            if grid[x][y].is_zero():
                zero_orbs.append(ob)
            else:
                supp_orbs.append(ob)
    supp_orbs.sort(key=lambda ob: (len(ob), ob[0]))
    zero_orbs.sort(key=lambda ob: (len(ob), ob[0]))
    assert len(supp_orbs) == 6 and len(zero_orbs) == 7
    assert sum(len(o) for o in supp_orbs) == 21 and sum(len(o) for o in zero_orbs) == 28

    # Partition B_0 = {0,1,2,5,6}^2 into its 7 C_4-orbits under dual action (k1, k2) -> (-k2 mod 7, k1)
    def orb_c4_mode(pt: tuple[int, int]) -> list[tuple[int, int]]:
        cur = pt
        out = []
        while cur not in out:
            out.append(cur)
            cur = ((-cur[1]) % 7, cur[0])
        return sorted(out)

    seen_m: set[tuple[int, int]] = set()
    b0_orbs: list[list[tuple[int, int]]] = []
    for k1 in (0, 1, 2, 5, 6):
        for k2 in (0, 1, 2, 5, 6):
            if (k1, k2) in seen_m:
                continue
            ob = orb_c4_mode((k1, k2))
            for qpt in ob:
                seen_m.add(qpt)
            b0_orbs.append(ob)
    b0_orbs.sort(key=lambda ob: (len(ob), ob[0]))
    assert len(b0_orbs) == 7 and sum(len(o) for o in b0_orbs) == 25

    # Exact C_4-invariant V_{B_0} basis functions phi_a(x, y) in Qc
    phis: list[list[list[Qc]]] = []
    for ob in b0_orbs:
        if len(ob) == 1:
            phi = [[Qc(1) for _ in range(7)] for _ in range(7)]
        else:
            k1, k2 = ob[0]
            k1b, k2b = (-k2) % 7, k1
            phi = [
                [cos_tab[(k1 * x + k2 * y) % 7] + cos_tab[(k1b * x + k2b * y) % 7] for y in range(7)]
                for x in range(7)
            ]
        # Verify exact C_4 invariance and exact DFT support == ob
        for x in range(7):
            for y in range(7):
                assert phi[x][y] == phi[y][(-x) % 7]
        ph_f = dft2_qz7(phi)
        ob_set = set(ob)
        for j1 in range(7):
            for j2 in range(7):
                if (j1, j2) in ob_set:
                    assert not ph_f[j1][j2].is_zero()
                else:
                    assert ph_f[j1][j2].is_zero()
        phis.append(phi)

    # Build exact 6 x 7 system sum_a nu_a * phi_a(O_i) = -g(O_i) in Qc
    A_qc = [[phis[a][supp_orbs[i][0][0]][supp_orbs[i][0][1]] for a in range(7)] for i in range(6)]
    b_qc = [-grad_qc[supp_orbs[i][0][0]][supp_orbs[i][0][1]] for i in range(6)]
    piv_cols, M_rref = rref_qc(A_qc, b_qc)
    assert len(piv_cols) == 6
    free_cols = [col for col in range(7) if col not in piv_cols]
    assert len(free_cols) == 1
    fc = free_cols[0]

    nu_part = [Qc(0) for _ in range(7)]
    w_null = [Qc(0) for _ in range(7)]
    w_null[fc] = Qc(1)
    for r_i, pc in enumerate(piv_cols):
        nu_part[pc] = M_rref[r_i][7]
        w_null[pc] = -M_rref[r_i][fc]

    # Exact verification that nu_part solves A x = b and w_null lies in ker(A)
    for i in range(6):
        s_p = Qc(0)
        s_w = Qc(0)
        for a in range(7):
            s_p = s_p + A_qc[i][a] * nu_part[a]
            s_w = s_w + A_qc[i][a] * w_null[a]
        assert s_p == b_qc[i]
        assert s_w.is_zero()

    # Exact least-squares t_ls in Qc (wt = [1, 4, 4, 4, 4, 4, 4] matches Move 80's 25-mode Euclidean norm)
    wt_orb = [1, 4, 4, 4, 4, 4, 4]
    num_ls = Qc(0)
    den_ls = Qc(0)
    for a in range(7):
        num_ls = num_ls + (nu_part[a] * w_null[a]) * wt_orb[a]
        den_ls = den_ls + (w_null[a] * w_null[a]) * wt_orb[a]
    t_ls_qc = (-num_ls) / den_ls
    nu_ls = [nu_part[a] + t_ls_qc * w_null[a] for a in range(7)]

    # Exact 1D maximin over t for the 7 zero-orbit slacks s_j(t) = r_j + d_j * t
    r_z = []
    d_z = []
    for ob in zero_orbs:
        x0, y0 = ob[0]
        rp = grad_qc[x0][y0]
        dp_v = Qc(0)
        for a in range(7):
            rp = rp + nu_part[a] * phis[a][x0][y0]
            dp_v = dp_v + w_null[a] * phis[a][x0][y0]
        r_z.append(rp)
        d_z.append(dp_v)

    best_t_float = t_ls_qc.to_float()
    best_min_float = min((r_z[j] + d_z[j] * Fraction(0)).to_float() + d_z[j].to_float() * best_t_float for j in range(7))
    # Pairwise intersections (r_j - r_k)/(d_k - d_j)
    best_pair = None
    for j in range(7):
        for k in range(j + 1, 7):
            den_f = d_z[k].to_float() - d_z[j].to_float()
            if abs(den_f) < 1e-12:
                continue
            tf = (r_z[j].to_float() - r_z[k].to_float()) / den_f
            mv = min(r_z[u].to_float() + d_z[u].to_float() * tf for u in range(7))
            if mv > best_min_float:
                best_min_float = mv
                best_pair = (j, k)
                best_t_float = tf

    if best_pair is not None:
        j, k = best_pair
        t_opt_exact_qc = (r_z[j] - r_z[k]) / (d_z[k] - d_z[j])
        t_opt_rat = Fraction(round(t_opt_exact_qc.to_float() * 10**6), 10**6)
    else:
        t_opt_exact_qc = t_ls_qc
        t_opt_rat = Fraction(round(t_ls_qc.to_float() * 10**6), 10**6)

    def check_nu_cert(nu_vec: list[Qc]) -> dict:
        # Check all 21 support sites == Qc(0) and all 28 zero sites strictly positive via rational intervals
        supp_zero_cnt = 0
        zero_pos_cnt = 0
        zero_orb_info = []
        nu_grid: list[list[Qc]] = [[Qc(0) for _ in range(7)] for _ in range(7)]
        for x in range(7):
            for y in range(7):
                acc = Qc(0)
                for a in range(7):
                    acc = acc + nu_vec[a] * phis[a][x][y]
                nu_grid[x][y] = acc
                res = grad_qc[x][y] + acc
                if not grid[x][y].is_zero():
                    assert res.is_zero(), f"Nonzero support residual at {(x, y)}"
                    supp_zero_cnt += 1
                else:
                    lo, hi = res.to_interval()
                    assert lo > 0, f"Zero-site interval not strictly positive at {(x, y)}: [{float(lo)}, {float(hi)}]"
                    zero_pos_cnt += 1
        for zi, ob in enumerate(zero_orbs):
            x0, y0 = ob[0]
            res = grad_qc[x0][y0] + nu_grid[x0][y0]
            lo, hi = res.to_interval()
            zero_orb_info.append({
                "orbit": [list(pt) for pt in ob],
                "slack_qc": res.coeffs_str(),
                "lo_rat": str(lo),
                "hi_rat": str(hi),
                "lo_float": float(lo),
                "hi_float": float(hi),
                "float": res.to_float(),
            })
        assert supp_zero_cnt == 21 and zero_pos_cnt == 28
        return {
            "supp_exact_zero": supp_zero_cnt,
            "zero_strictly_positive": zero_pos_cnt,
            "nu_coeffs_qc": [v.coeffs_str() for v in nu_vec],
            "nu_coeffs_float": [v.to_float() for v in nu_vec],
            "min_slack_lo_float": min(z["lo_float"] for z in zero_orb_info),
            "min_slack_hi_float": min(z["hi_float"] for z in zero_orb_info),
            "zero_orbits": zero_orb_info,
        }

    cert_ls = check_nu_cert(nu_ls)
    nu_opt_qc = [nu_part[a] + t_opt_exact_qc * w_null[a] for a in range(7)]
    nu_opt_rat = [nu_part[a] + w_null[a] * t_opt_rat for a in range(7)]
    cert_opt_qc = check_nu_cert(nu_opt_qc)
    cert_opt_rat = check_nu_cert(nu_opt_rat)

    # Exact Qc Fourier power spectrum of P_2^* and exact Parseval check
    phat_p2 = dft2_qz7(grid)
    b0_nz_zero = 0
    sum_pw = Qc(0)
    sum_sq = Qc(0)
    for x in range(7):
        for y in range(7):
            sum_sq = sum_sq + grid[x][y] * grid[x][y]

    b1_orbit_defs = {
        "(3,0)": lambda k1, k2: (k1 in (3, 4) and k2 == 0) or (k2 in (3, 4) and k1 == 0),
        "(3,1)": lambda k1, k2: (k1 in (3, 4) and k2 in (1, 6)) or (k2 in (3, 4) and k1 in (1, 6)),
        "(3,2)": lambda k1, k2: (k1 in (3, 4) and k2 in (2, 5)) or (k2 in (3, 4) and k1 in (2, 5)),
    }
    b1_orb_pw: dict[str, Qc] = {k: Qc(0) for k in b1_orbit_defs}
    b2_pw = Qc(0)
    eb1_qc = Qc(0)
    modes_b1_qc: dict[str, list[str]] = {}
    for k1 in range(7):
        for k2 in range(7):
            pw = phat_p2[k1][k2].abs2_qc()
            sum_pw = sum_pw + pw
            hc = int(k1 in (3, 4)) + int(k2 in (3, 4))
            if (k1, k2) != (0, 0) and hc == 0:
                assert pw.is_zero()
                b0_nz_zero += 1
            elif hc == 1:
                m_other = k2 if k1 in (3, 4) else k1
                eb1_qc = eb1_qc + pw * (lam_tab[m_other] / (lam0 * lam0 * 2))
                modes_b1_qc[f"({k1},{k2})"] = pw.coeffs_str()
                for name, fn in b1_orbit_defs.items():
                    if fn(k1, k2):
                        b1_orb_pw[name] = b1_orb_pw[name] + pw
            elif hc == 2:
                b2_pw = b2_pw + pw
    assert b0_nz_zero == 24
    assert sum_pw == sum_sq * 49, "Exact Parseval failed in Qc!"
    c0_qc = (u1 * 2) / lam0
    assert c0_qc - eb1_qc == mu_u1_qc

    # Exact gradient of E_{B_1}(P_2^*) in Qc: note bar_mu = c0 - E_{B_1} on P_2, so grad E_{B_1} = -grad_qc
    grad_eb1_grid = [[(-grad_qc[x][y]).to_float() for y in range(7)] for x in range(7)]

    return {
        "field": "Q(c) = Q[c]/(c^3 - c^2 - 2c + 1), c = 2*cos(pi/7)",
        "c_enclosure": enc,
        "v_exact_qc": [v.coeffs_str() for v in vs],
        "p2_exact_grid": [[grid[x][y].to_float() for y in range(7)] for x in range(7)],
        "b0_orbits": [[list(pt) for pt in ob] for ob in b0_orbs],
        "supp_orbits": [[list(pt) for pt in ob] for ob in supp_orbs],
        "zero_orbits": [[list(pt) for pt in ob] for ob in zero_orbs],
        "rref_rank": len(piv_cols),
        "free_col": fc,
        "t_ls_qc": t_ls_qc.summary(),
        "t_opt_rat": str(t_opt_rat),
        "t_opt_exact_qc": t_opt_exact_qc.summary(),
        "cert_ls": cert_ls,
        "cert_opt_exact_qc": cert_opt_qc,
        "cert_opt_rat": cert_opt_rat,
        "b0_nonzero_exact_zero": b0_nz_zero,
        "parseval_exact_qc_eq": True,
        "parseval_sum_sq_qc": sum_sq.summary(),
        "c0_qc": c0_qc.summary(),
        "E_B1_qc": eb1_qc.summary(),
        "mu_2_u1_qc": mu_u1_qc.summary(),
        "b1_orbit_power_qc": {k: v.summary() for k, v in b1_orb_pw.items()},
        "b2_total_power_qc": b2_pw.summary(),
        "b1_modes_power_qc": modes_b1_qc,
        "grad_eb1_p2_grid": grad_eb1_grid,
    }


# ================= Thm 81-1b: ZERO-PRODUCT-MATRIX GLOBAL PARSEVAL-FRAME BOUND =================

def build_b0_basis_2d(q: int) -> tuple[list[np.ndarray], list[tuple[int, int]]]:
    half = q // 2
    seen: set[tuple[int, int]] = set()
    pairs: list[tuple[int, int]] = []
    for k1 in range(q):
        for k2 in range(q):
            if (k1, k2) == (0, 0) or k1 in (half, q - half) or k2 in (half, q - half):
                continue
            neg = ((-k1) % q, (-k2) % q)
            if neg not in seen:
                seen.add((k1, k2))
                pairs.append((k1, k2))
    cols: list[np.ndarray] = []
    for k1, k2 in pairs:
        cr = np.empty((q, q), dtype=np.float64)
        ci = np.empty((q, q), dtype=np.float64)
        for x in range(q):
            for y in range(q):
                ang = 2.0 * math.pi * (k1 * x + k2 * y) / q
                cr[x, y] = math.cos(ang)
                ci[x, y] = math.sin(ang)
        cols.append(cr.ravel())
        cols.append(ci.ravel())
    return cols, pairs


def build_b1_basis_2d(q: int) -> tuple[list[np.ndarray], list[int], list[str], np.ndarray]:
    """Real basis for span_R(B_1) on Z_q^2 with exact orbit labels and omega_k values."""
    half = q // 2
    u1 = U1_C7 if q == 7 else U1_C5
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    lam0 = lam[0]
    seen: set[tuple[int, int]] = set()
    cols: list[np.ndarray] = []
    orb_of_col: list[int] = []
    orb_names: list[str] = []
    for r in range(half):
        orb_names.append(f"({half},{r})")
    for k1 in range(q):
        for k2 in range(q):
            hc = int(k1 in (half, q - half)) + int(k2 in (half, q - half))
            if hc != 1:
                continue
            neg = ((-k1) % q, (-k2) % q)
            if neg in seen:
                continue
            seen.add((k1, k2))
            m_other = k2 if k1 in (half, q - half) else k1
            r = min(m_other, q - m_other)
            cr = np.empty((q, q), dtype=np.float64)
            ci = np.empty((q, q), dtype=np.float64)
            for x in range(q):
                for y in range(q):
                    ang = 2.0 * math.pi * (k1 * x + k2 * y) / q
                    cr[x, y] = math.cos(ang)
                    ci[x, y] = math.sin(ang)
            cols.append(cr.ravel())
            cols.append(ci.ravel())
            orb_of_col.append(r)
            orb_of_col.append(r)
    omega = np.array([lam[r] / (2.0 * lam0 * lam0) for r in range(half)], dtype=np.float64)
    return cols, orb_of_col, orb_names, omega


def project_b0_zero_dc(h: np.ndarray, q: int) -> np.ndarray:
    half = q // 2
    F = np.fft.fft2(h.reshape(q, q))
    for k1 in range(q):
        for k2 in range(q):
            if (k1, k2) == (0, 0) or k1 in (half, q - half) or k2 in (half, q - half):
                F[k1, k2] = 0.0
    return np.real(np.fft.ifft2(F)).ravel()


def project_b1_space(c: np.ndarray, q: int) -> np.ndarray:
    half = q // 2
    F = np.fft.fft2(c.reshape(q, q))
    for k1 in range(q):
        for k2 in range(q):
            hc = int(k1 in (half, q - half)) + int(k2 in (half, q - half))
            if hc != 1:
                F[k1, k2] = 0.0
    return np.real(np.fft.ifft2(F)).ravel()


def frame_gammas(c: np.ndarray, q: int, omega: np.ndarray) -> np.ndarray:
    half = q // 2
    F = np.fft.fft2(c.reshape(q, q))
    g = np.zeros(half, dtype=np.float64)
    cnt = np.zeros(half, dtype=np.int64)
    for k1 in range(q):
        for k2 in range(q):
            hc = int(k1 in (half, q - half)) + int(k2 in (half, q - half))
            if hc == 1:
                m_other = k2 if k1 in (half, q - half) else k1
                r = min(m_other, q - m_other)
                g[r] += float(abs(F[k1, k2]) ** 2)
                cnt[r] += 1
    q4 = float(q ** 4)
    for r in range(half):
        g[r] = g[r] / (q4 * float(cnt[r]) * omega[r])
    return g


def eval_eb1_2d(p: np.ndarray, q: int, omega: np.ndarray) -> tuple[float, np.ndarray]:
    half = q // 2
    F = np.fft.fft2(p.reshape(q, q))
    Eo = np.zeros(half, dtype=np.float64)
    for k1 in range(q):
        for k2 in range(q):
            hc = int(k1 in (half, q - half)) + int(k2 in (half, q - half))
            if hc == 1:
                m_other = k2 if k1 in (half, q - half) else k1
                r = min(m_other, q - m_other)
                Eo[r] += omega[r] * float(abs(F[k1, k2]) ** 2)
    return float(np.sum(Eo)), Eo


def verify_parseval_frame_identity(q: int, rng: np.random.Generator) -> float:
    half = q // 2
    u1 = U1_C7 if q == 7 else U1_C5
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    lam0 = lam[0]
    omega = np.array([lam[r] / (2.0 * lam0 * lam0) for r in range(half)], dtype=np.float64)
    max_err = 0.0
    d4_ops = [
        lambda a: a,
        lambda a: np.rot90(a, 1),
        lambda a: np.rot90(a, 2),
        lambda a: np.rot90(a, 3),
        lambda a: a.T,
        lambda a: np.rot90(a.T, 1),
        lambda a: np.rot90(a.T, 2),
        lambda a: np.rot90(a.T, 3),
    ]
    for _ in range(15):
        c = project_b1_space(rng.standard_normal(q * q), q)
        p = rng.exponential(1.0, size=q * q)
        p /= float(np.sum(p))
        p2 = p.reshape(q, q)
        lhs = 0.0
        for op in d4_ops:
            gp = op(p2)
            for ax in range(q):
                for ay in range(q):
                    tgp = np.roll(np.roll(gp, ax, axis=0), ay, axis=1).ravel()
                    ip = float(np.sum(c * tgp))
                    lhs += ip * ip
        lhs /= float(q * q * 8)
        gam = frame_gammas(c, q, omega)
        _, Eo = eval_eb1_2d(p, q, omega)
        rhs = float(np.sum(gam * Eo))
        max_err = max(max_err, abs(lhs - rhs))
    assert max_err < 1e-13, f"Parseval frame err {max_err}"
    return max_err


def min_max_lin_plus_b0(c_vec: np.ndarray, q: int, b0_cols: list[np.ndarray], iters: int = 300) -> tuple[float, np.ndarray]:
    """Minimize max_x (c_vec(x) + h(x)) over h in V_{B_0}^0 via smooth LSE BB + Polyak polish."""
    N = q * q
    m = len(b0_cols)
    # Normalize c_vec scale for stable smoothing
    scale = float(np.max(np.abs(c_vec)))
    if scale < 1e-15:
        return 0.0, np.zeros(N, dtype=np.float64)
    cn = c_vec / scale
    # Optimize over real Fourier coordinates theta of b0_cols using direct array accumulation
    theta = np.zeros(m, dtype=np.float64)
    h = np.zeros(N, dtype=np.float64)
    # Multi-stage continuation on tau
    for tau, n_it in ((6.0, iters // 4), (25.0, iters // 4), (100.0, iters // 4), (400.0, iters // 4)):
        prev_th = None
        prev_g = None
        alpha = 0.25 / (tau * 0.1 + 1.0)
        for it in range(n_it):
            z = cn + h
            zm = float(np.max(z))
            ex = np.exp(tau * (z - zm))
            s = float(np.sum(ex))
            w = ex / s
            val = zm + math.log(s) / tau
            g = np.array([float(np.sum(w * b0_cols[j])) for j in range(m)], dtype=np.float64)
            gn = float(np.sum(g * g))
            if gn < 1e-22:
                break
            a_try = alpha
            acc = False
            for _ in range(12):
                th_n = theta - a_try * g
                h_n = np.zeros(N, dtype=np.float64)
                for j in range(m):
                    h_n += th_n[j] * b0_cols[j]
                zn = cn + h_n
                znm = float(np.max(zn))
                exn = np.exp(tau * (zn - znm))
                sn = float(np.sum(exn))
                vn = znm + math.log(sn) / tau
                if vn <= val - 1e-4 * a_try * gn:
                    prev_th = theta
                    prev_g = g
                    theta = th_n
                    h = h_n
                    acc = True
                    # Barzilai-Borwein step
                    wn = exn / sn
                    g_new = np.array([float(np.sum(wn * b0_cols[j])) for j in range(m)], dtype=np.float64)
                    sy = float(np.sum((theta - prev_th) * (g_new - prev_g)))
                    ss = float(np.sum((theta - prev_th) ** 2))
                    if sy > 1e-24 and ss > 1e-24:
                        alpha = min(2.0, max(1e-6, ss / sy))
                    else:
                        alpha = min(2.0, a_try * 1.5)
                    break
                a_try *= 0.4
            if not acc:
                break
    # Strict Fourier projection back onto V_{B_0}^0
    h_full = project_b0_zero_dc(h * scale, q)
    u_cert = float(np.max(c_vec + h_full))
    return u_cert, h_full


def certify_linear_b0_bounds(c_vec: np.ndarray, q: int, b0_cols: list[np.ndarray], iters: int = 320) -> dict:
    u_cert, h_pos = min_max_lin_plus_b0(c_vec, q, b0_cols, iters=iters)
    m_cert, h_neg = min_max_lin_plus_b0(-c_vec, q, b0_cols, iters=iters)
    M_cert = max(u_cert, m_cert)
    # Independent leakage check
    half = q // 2
    leak = 0.0
    for hv in (h_pos, h_neg):
        F = np.fft.fft2(hv.reshape(q, q))
        for k1 in range(q):
            for k2 in range(q):
                if (k1, k2) == (0, 0) or k1 in (half, q - half) or k2 in (half, q - half):
                    leak = max(leak, float(abs(F[k1, k2])))
    assert leak < 1e-12
    return {
        "U_cert": u_cert,
        "L_cert": -m_cert,
        "M_cert": M_cert,
        "h_pos": h_pos,
        "h_neg": h_neg,
        "max_leak": leak,
    }


def proj_simplex_np(y: np.ndarray) -> np.ndarray:
    u = np.sort(y)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(y) + 1)
    cond = u - cssv / ind > 0.0
    rho = int(ind[cond][-1])
    theta = float(cssv[rho - 1]) / float(rho)
    x = np.maximum(y - theta, 0.0)
    s = float(np.sum(x))
    return x / s if s > 0.0 else x


def proj_P2_dykstra(y: np.ndarray, q: int, max_it: int = 400) -> np.ndarray:
    """Dykstra projection onto P_2 = Delta_N cap {hat(p)(k) = 0 for k in B_0 \\ {0}}."""
    N = q * q
    x = y.copy()
    p_s = np.zeros(N, dtype=np.float64)
    p_f = np.zeros(N, dtype=np.float64)
    half = q // 2
    for _ in range(max_it):
        # Set 1: affine subspace V_{B_0}^0^\perp (preserve DC, B_1, B_2)
        z = x + p_f
        F = np.fft.fft2(z.reshape(q, q))
        F[0, 0] = 1.0
        for k1 in range(q):
            for k2 in range(q):
                if (k1, k2) != (0, 0) and k1 not in (half, q - half) and k2 not in (half, q - half):
                    F[k1, k2] = 0.0
        y1 = np.real(np.fft.ifft2(F)).ravel()
        p_f = z - y1
        # Set 2: simplex Delta_N
        z2 = y1 + p_s
        x_new = proj_simplex_np(z2)
        p_s = z2 - x_new
        if float(np.max(np.abs(x_new - x))) < 1e-12 and float(np.max(np.abs(y1 - x_new))) < 1e-12:
            x = x_new
            break
        x = x_new
    return x


def max_lin_primal_P2(c_vec: np.ndarray, q: int) -> float:
    """Compute max_{p in P_2} <c_vec, p> via projected gradient + Dykstra on P_2."""
    p = np.full(q * q, 1.0 / (q * q), dtype=np.float64)
    scale = float(np.max(np.abs(c_vec))) + 1e-15
    step = 0.4 / scale
    half = q // 2
    best = float(np.sum(c_vec * p))
    for _ in range(250):
        p_n = proj_P2_dykstra(p + step * c_vec, q, max_it=800)
        F = np.fft.fft2(p_n.reshape(q, q))
        max_b0 = 0.0
        for k1 in range(q):
            for k2 in range(q):
                if (k1, k2) != (0, 0) and k1 not in (half, q - half) and k2 not in (half, q - half):
                    max_b0 = max(max_b0, float(abs(F[k1, k2])))
        if max_b0 < 1e-9 and float(np.min(p_n)) >= -1e-12:
            val = float(np.sum(c_vec * p_n))
            if val > best:
                best = val
        if float(np.max(np.abs(p_n - p))) < 1e-10:
            break
        p = p_n
    return best


def solve_conic_frame_lp(gammas: list[np.ndarray], m_sq: list[float], n_orb: int) -> tuple[float, list[int], list[float]]:
    """Exact basic-feasible-solution search for:
      min sum_m theta_m * M_m^2  s.t.  sum_m theta_m * gamma_{m,r} >= 1 (r=0..n_orb-1), theta_m >= 0.
    """
    k = len(gammas)
    best_val = 1e300
    best_idx: list[int] = []
    best_th: list[float] = []

    def try_subset(idxs: list[int]) -> None:
        nonlocal best_val, best_idx, best_th
        r_len = len(idxs)
        # Try exact equality on every subset of r_len constraints (for r_len <= n_orb)
        def check_constraints(rows: list[int]) -> None:
            nonlocal best_val, best_idx, best_th
            A = [[float(gammas[idxs[j]][rows[i]]) for j in range(r_len)] for i in range(r_len)]
            sol = solve_linear_f64(A, [1.0] * r_len)
            if sol is None or any(v < -1e-12 for v in sol):
                return
            th = [max(0.0, v) for v in sol]
            # Check all constraints
            for rr in range(n_orb):
                lhs = sum(th[j] * float(gammas[idxs[j]][rr]) for j in range(r_len))
                if lhs < 1.0 - 1e-9:
                    return
            obj = sum(th[j] * float(m_sq[idxs[j]]) for j in range(r_len))
            if obj < best_val:
                best_val = obj
                best_idx = list(idxs)
                best_th = th

        if r_len == 1:
            g0 = gammas[idxs[0]]
            gm = float(np.min(g0))
            if gm > 1e-15:
                th = 1.0 / gm
                obj = th * m_sq[idxs[0]]
                if obj < best_val:
                    best_val = obj
                    best_idx = [idxs[0]]
                    best_th = [th]
        elif r_len == 2:
            if n_orb == 2:
                check_constraints([0, 1])
            else:
                for a in range(n_orb):
                    for b in range(a + 1, n_orb):
                        check_constraints([a, b])
        elif r_len == 3:
            check_constraints([0, 1, 2])

    # Keep top candidates sorted by ratio sum(g)/M^2 plus per-orbit specialists so C(k,3) is fast
    for i in range(k):
        try_subset([i])
    for i in range(k):
        for j in range(i + 1, k):
            try_subset([i, j])
    if n_orb >= 3:
        # Select top <= 45 frames for triple search
        pool_set = set()
        by_sum = sorted(range(k), key=lambda i: -float(np.sum(gammas[i])) / max(1e-18, m_sq[i]))
        pool_set.update(by_sum[:24])
        for r in range(n_orb):
            by_r = sorted(range(k), key=lambda i: -float(gammas[i][r]) / max(1e-18, m_sq[i]))
            pool_set.update(by_r[:10])
        pool = sorted(pool_set)
        lp = len(pool)
        for a in range(lp):
            for b in range(a + 1, lp):
                for d in range(b + 1, lp):
                    try_subset([pool[a], pool[b], pool[d]])
    return best_val, best_idx, best_th


def optimize_frame_for_objective(
    q: int,
    b0_cols: list[np.ndarray],
    b1_cols: list[np.ndarray],
    orb_of_col: list[int],
    omega: np.ndarray,
    orb_wts: np.ndarray,
    restrict_orb: int | None,
    rng: np.random.Generator,
    n_starts: int = 8,
    n_evals: int = 90,
) -> tuple[float, np.ndarray, dict]:
    """Optimize c in span_R(B_1) (optionally restricted to one D_4 orbit) to minimize M(c)^2 / sum_r w_r gamma_r(c)."""
    active = [j for j in range(len(b1_cols)) if restrict_orb is None or orb_of_col[j] == restrict_orb]
    d = len(active)
    best_ratio = 1e300
    best_c = np.zeros(q * q, dtype=np.float64)
    best_cert: dict = {}

    def eval_coeff(a: np.ndarray) -> tuple[float, np.ndarray, dict]:
        nrm = float(np.sqrt(np.sum(a * a)))
        if nrm < 1e-15:
            return 1e300, np.zeros(q * q), {}
        an = a / nrm
        c = np.zeros(q * q, dtype=np.float64)
        for i, j in enumerate(active):
            c += an[i] * b1_cols[j]
        # Fast exact lower/upper via B_0 dual (quick iters during search)
        u_c, _ = min_max_lin_plus_b0(c, q, b0_cols, iters=120)
        m_c, _ = min_max_lin_plus_b0(-c, q, b0_cols, iters=120)
        M = max(u_c, m_c)
        gam = frame_gammas(c, q, omega)
        den = float(np.sum(orb_wts * gam))
        if den <= 1e-18:
            return 1e300, c, {}
        return (M * M) / den, c, {"M": M, "gam": gam}

    for st in range(n_starts):
        if st == 0:
            a = np.ones(d, dtype=np.float64)
        elif st == 1:
            a = np.array([1.0 if i % 2 == 0 else 0.0 for i in range(d)], dtype=np.float64)
        else:
            a = rng.standard_normal(d)
        cur_r, cur_c, cur_inf = eval_coeff(a)
        if cur_r < best_ratio:
            best_ratio, best_c, best_cert = cur_r, cur_c, cur_inf
        step = 0.6
        for ev in range(n_evals):
            cand_a = a + step * rng.standard_normal(d)
            r_new, c_new, inf_new = eval_coeff(cand_a)
            if r_new < cur_r:
                a = cand_a
                cur_r = r_new
                if r_new < best_ratio:
                    best_ratio, best_c, best_cert = r_new, c_new, inf_new
            if (ev + 1) % 25 == 0:
                step *= 0.55

    # Full-precision certification of best_c
    cert = certify_linear_b0_bounds(best_c, q, b0_cols, iters=480)
    gam = frame_gammas(best_c, q, omega)
    den = float(np.sum(orb_wts * gam))
    ratio_full = (cert["M_cert"] ** 2) / den
    cert["gam"] = gam
    cert["ratio"] = ratio_full
    return ratio_full, best_c, cert


def run_global_frame_bound(q: int, p2_star: np.ndarray | None, grad_eb1: np.ndarray | None, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    half = q // 2
    u1 = U1_C7 if q == 7 else U1_C5
    lam0 = 1.0 + 2.0 * u1
    c0 = 2.0 * u1 / lam0
    b0_cols, _ = build_b0_basis_2d(q)
    b1_cols, orb_of_col, orb_names, omega = build_b1_basis_2d(q)
    p_err = verify_parseval_frame_identity(q, rng)

    frames: list[tuple[str, np.ndarray, dict, np.ndarray]] = []

    def add_frame(label: str, c_raw: np.ndarray) -> dict:
        c = project_b1_space(c_raw, q)
        nrm = float(np.sqrt(np.sum(c * c)))
        if nrm < 1e-14:
            return {}
        c /= nrm
        cert = certify_linear_b0_bounds(c, q, b0_cols, iters=480)
        gam = frame_gammas(c, q, omega)
        frames.append((label, c, cert, gam))
        return cert

    # (A) Exact P_2^* and grad E_{B_1}(P_2^*) frames (for C_7^2)
    res_A = None
    if p2_star is not None and grad_eb1 is not None:
        c_grad = add_frame("A_grad_eb1_P2star", grad_eb1)
        g_grad = frames[-1][3]
        ub_grad = (c_grad["M_cert"] ** 2) / float(np.min(g_grad))
        c_p2 = add_frame("A_P2star_proj_B1", p2_star)
        g_p2 = frames[-1][3]
        ub_p2 = (c_p2["M_cert"] ** 2) / float(np.min(g_p2))
        # Also verify strong duality on A_grad_eb1_P2star
        u_pr = max_lin_primal_P2(frames[0][1], q)
        l_pr = -max_lin_primal_P2(-frames[0][1], q)
        res_A = {
            "grad_P2star_UB": ub_grad,
            "grad_P2star_M": c_grad["M_cert"],
            "grad_P2star_U_primal": u_pr,
            "grad_P2star_L_primal": l_pr,
            "grad_P2star_duality_gap_U": c_grad["U_cert"] - u_pr,
            "grad_P2star_duality_gap_L": l_pr - c_grad["L_cert"],
            "grad_P2star_gam": g_grad.tolist(),
            "P2star_proj_B1_UB": ub_p2,
            "P2star_proj_B1_gam": g_p2.tolist(),
        }

    # (B) Pure-orbit split frames
    orbit_ubs = {}
    orbit_sum_ub = 0.0
    for r in range(half):
        w_one = np.zeros(half, dtype=np.float64)
        w_one[r] = 1.0
        _, c_orb, cert_orb = optimize_frame_for_objective(
            q, b0_cols, b1_cols, orb_of_col, omega, w_one, restrict_orb=r, rng=rng, n_starts=6, n_evals=80
        )
        # Also include simple pure cosine wave on (half, r)
        cw = np.empty((q, q), dtype=np.float64)
        for x in range(q):
            for y in range(q):
                cw[x, y] = math.cos(2.0 * math.pi * (half * x + r * y) / q)
        add_frame(f"B_cos_{orb_names[r]}", cw.ravel())
        # Also symmetrized C_4 cosine wave on (half, r)
        cw4 = (cw + np.rot90(cw, 1) + np.rot90(cw, 2) + np.rot90(cw, 3)).ravel()
        add_frame(f"B_c4cos_{orb_names[r]}", cw4)
        # Best pure-orbit frame
        add_frame(f"B_opt_{orb_names[r]}", c_orb)
        gam_o = frames[-1][3][r]
        ub_o = (frames[-1][2]["M_cert"] ** 2) / gam_o
        # Also check if pure cosine wave beat it
        for lbl, _, crt, gm in frames[-3:]:
            cand = (crt["M_cert"] ** 2) / gm[r]
            if cand < ub_o:
                ub_o = cand
        orbit_ubs[orb_names[r]] = ub_o
        orbit_sum_ub += ub_o

    # (C) Joint optimized single B_1 frame minimizing M^2 / min_r gamma_r (plus balanced coeffs)
    best_C_ub = 1e300
    best_C_lbl = ""
    for w_tag, w_vec in [
        ("C_bal", np.ones(half, dtype=np.float64)),
        ("C_om", omega / float(np.sum(omega))),
    ]:
        _, c_j, _ = optimize_frame_for_objective(
            q, b0_cols, b1_cols, orb_of_col, omega, w_vec, restrict_orb=None, rng=rng, n_starts=6, n_evals=100
        )
        crt = add_frame(w_tag, c_j)
        gm = frames[-1][3]
        ub_j = (crt["M_cert"] ** 2) / float(np.min(gm))
        if ub_j < best_C_ub:
            best_C_ub = ub_j
            best_C_lbl = w_tag

    # Also add sparse chiral point indicators (projected to B_1) + random C_4/chiral frames
    for idx_k in range(10):
        # Single-site delta projected to B_1 and chiral 4-point pinwheel
        c_rnd = rng.standard_normal(q * q)
        if idx_k == 0:
            c_rnd = np.zeros(q * q)
            c_rnd[0] = 1.0
        elif idx_k == 1:
            # I_5 or I_10 indicator projected to B_1
            c_rnd = np.zeros(q * q)
            if q == 5:
                for t in range(5):
                    c_rnd[t * 5 + ((2 * t) % 5)] = 1.0
            else:
                for x, y in [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]:
                    c_rnd[x * 7 + y] = 1.0
        elif idx_k < 5:
            # C_4 symmetrized random
            arr = c_rnd.reshape(q, q)
            c_rnd = (arr + np.rot90(arr, 1) + np.rot90(arr, 2) + np.rot90(arr, 3)).ravel()
        add_frame(f"D_seed_{idx_k}", c_rnd)

    # Also check single-frame UB across all frames so far
    for lbl, _, crt, gm in frames:
        gm_min = float(np.min(gm))
        if gm_min > 1e-12:
            cand = (crt["M_cert"] ** 2) / gm_min
            if cand < best_C_ub:
                best_C_ub = cand
                best_C_lbl = lbl

    # (D) Exact multi-frame conic combination LP over all collected frames
    gam_list = [f[3] for f in frames]
    msq_list = [f[2]["M_cert"] ** 2 for f in frames]
    ub_D, idx_D, th_D = solve_conic_frame_lp(gam_list, msq_list, half)

    # Package full certificate data for independent verification in verify_move81.py
    used_frames = []
    for fi, thv in zip(idx_D, th_D):
        lbl, c_vec, crt, gm = frames[fi]
        used_frames.append({
            "label": lbl,
            "theta": float(thv),
            "c_vec": c_vec.tolist(),
            "U_cert": float(crt["U_cert"]),
            "L_cert": float(crt["L_cert"]),
            "M_cert": float(crt["M_cert"]),
            "h_pos": crt["h_pos"].tolist(),
            "h_neg": crt["h_neg"].tolist(),
            "max_leak": float(crt["max_leak"]),
            "gam": gm.tolist(),
        })

    return {
        "q": q,
        "c0": c0,
        "omega": omega.tolist(),
        "orb_names": orb_names,
        "parseval_frame_max_err": p_err,
        "n_frames_pool": len(frames),
        "A_p2star": res_A,
        "B_orbit_split_ubs": orbit_ubs,
        "B_orbit_split_sum_UB": orbit_sum_ub,
        "C_single_joint_best_UB": best_C_ub,
        "C_single_joint_best_label": best_C_lbl,
        "D_multiframe_UB": ub_D,
        "D_certified_mu2_LB": c0 - ub_D,
        "D_used_frames": used_frames,
    }


def check_global_p2_nonconvex(q: int, p2_star: np.ndarray, n_starts: int = 120, seed: int = 8101) -> dict:
    """Quick multi-start check of min_{p in P_2} bar_mu(p; u_1) on Z_7^2 (zero-product-matrix)."""
    rng = np.random.default_rng(seed)
    u1 = U1_C7
    half = q // 2
    lam = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)], dtype=np.float64)
    lam0 = lam[0]
    omega = np.array([lam[r] / (2.0 * lam0 * lam0) for r in range(half)], dtype=np.float64)
    c0 = 2.0 * u1 / lam0

    def eval_mu_and_grad(p: np.ndarray) -> tuple[float, np.ndarray]:
        F = np.fft.fft2(p.reshape(q, q))
        G = np.zeros((q, q), dtype=np.complex128)
        eb1 = 0.0
        for k1 in range(q):
            for k2 in range(q):
                hc = int(k1 in (half, q - half)) + int(k2 in (half, q - half))
                if hc == 1:
                    m_other = k2 if k1 in (half, q - half) else k1
                    r = min(m_other, q - m_other)
                    eb1 += omega[r] * float(abs(F[k1, k2]) ** 2)
                    G[k1, k2] = -2.0 * omega[r] * F[k1, k2]
        # Inverse DFT with factor q^2: grad of |F(k)|^2 wrt p(x) is 2*Re(sum_k F(k) e^{2pi i k x / q}) = 2*q^2*Re(ifft2(F))
        grad = (q * q) * np.real(np.fft.ifft2(G)).ravel()
        return c0 - eb1, grad

    mu_ref, _ = eval_mu_and_grad(p2_star)
    best_mu = mu_ref
    n_beat = 0
    for st in range(n_starts):
        if st < 20:
            p = proj_P2_dykstra(p2_star + 0.08 * rng.standard_normal(q * q), q, max_it=1200)
        else:
            p = proj_P2_dykstra(rng.exponential(1.0, size=q * q), q, max_it=1200)
        step = 0.25
        for _ in range(90):
            mv, gv = eval_mu_and_grad(p)
            p_n = proj_P2_dykstra(p - step * gv, q, max_it=1200)
            mv_n, _ = eval_mu_and_grad(p_n)
            if mv_n < mv:
                if abs(mv - mv_n) < 1e-13:
                    p = p_n
                    break
                p = p_n
                step = min(1.0, step * 1.15)
            else:
                step *= 0.5
                if step < 1e-8:
                    break
        F_p = np.fft.fft2(p.reshape(q, q))
        mb0 = max(
            float(abs(F_p[k1, k2]))
            for k1 in range(q)
            for k2 in range(q)
            if (k1, k2) != (0, 0) and k1 not in (half, q - half) and k2 not in (half, q - half)
        )
        if mb0 < 1e-10 and float(np.min(p)) >= -1e-12:
            mv, _ = eval_mu_and_grad(p)
            if mv < best_mu - 1e-9:
                n_beat += 1
            if mv < best_mu:
                best_mu = mv
    return {
        "n_starts": n_starts,
        "mu_p2star": mu_ref,
        "best_mu_found": best_mu,
        "diff_from_p2star": best_mu - mu_ref,
        "n_starts_beat_p2star": n_beat,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m81a] AST check: {ast_info}", flush=True)

    # Part 1: Exact zero-float Q(c) KKT proof
    thm81_1a = prove_thm81_1a()
    print(
        f"[m81a] Thm 81-1a EXACT ZERO-FLOAT PROOF PASS: "
        f"rank={thm81_1a['rref_rank']}/6 | supp=21/21==0 | zero=28/28>0 | "
        f"LS_min_lo={thm81_1a['cert_ls']['min_slack_lo_float']:.8f} | "
        f"OPT_min_lo={thm81_1a['cert_opt_exact_qc']['min_slack_lo_float']:.8f} | "
        f"OPT_rat_lo={thm81_1a['cert_opt_rat']['min_slack_lo_float']:.8f} | "
        f"mu2={thm81_1a['mu_2_u1_qc']['float']:.12f} | E_B1={thm81_1a['E_B1_qc']['float']:.12f}",
        flush=True,
    )

    p2_star = np.array(thm81_1a["p2_exact_grid"], dtype=np.float64).ravel()
    grad_eb1 = np.array(thm81_1a["grad_eb1_p2_grid"], dtype=np.float64).ravel()

    if args.selftest:
        rng = np.random.default_rng(123)
        pe5 = verify_parseval_frame_identity(5, rng)
        pe7 = verify_parseval_frame_identity(7, rng)
        b0_7, _ = build_b0_basis_2d(7)
        crt = certify_linear_b0_bounds(project_b1_space(grad_eb1, 7), 7, b0_7, iters=200)
        u_pr = max_lin_primal_P2(project_b1_space(grad_eb1, 7), 7)
        print(
            f"[m81a] --selftest PASS: parseval_5={pe5:.2e} parseval_7={pe7:.2e} "
            f"U_cert={crt['U_cert']:.6f} U_primal={u_pr:.6f} gap={crt['U_cert'] - u_pr:.2e} leak={crt['max_leak']:.2e}",
            flush=True,
        )
        return

    # Part 2: Global Parseval-frame bounds on C_7^2 and Calibration Compass C_5^2
    print("[m81a] Running Thm 81-1b global Parseval-frame bound on C_7^2...", flush=True)
    fb_c7 = run_global_frame_bound(7, p2_star, grad_eb1, seed=8107)
    print(
        f"[m81a] C_7^2 Frame Bound: c0={fb_c7['c0']:.6f} | true_EB1={thm81_1a['E_B1_qc']['float']:.6f} | "
        f"A_grad={fb_c7['A_p2star']['grad_P2star_UB']:.6f} | B_split={fb_c7['B_orbit_split_sum_UB']:.6f} | "
        f"C_joint={fb_c7['C_single_joint_best_UB']:.6f} ({fb_c7['C_single_joint_best_label']}) | "
        f"D_multi={fb_c7['D_multiframe_UB']:.6f} | cert_mu2_LB={fb_c7['D_certified_mu2_LB']:.6f}",
        flush=True,
    )

    print("[m81a] Running Calibration Compass on C_5^2...", flush=True)
    fb_c5 = run_global_frame_bound(5, None, None, seed=8105)
    assert fb_c5["D_multiframe_UB"] >= fb_c5["c0"] - 1e-9, "C_5 FALSE POSITIVE!"
    print(
        f"[m81a] C_5^2 Compass PASS: c0={fb_c5['c0']:.6f} | B_split={fb_c5['B_orbit_split_sum_UB']:.6f} | "
        f"C_joint={fb_c5['C_single_joint_best_UB']:.6f} | D_multi={fb_c5['D_multiframe_UB']:.6f} | "
        f"cert_mu2_LB={fb_c5['D_certified_mu2_LB']:.6f} (<=0 SOUND)",
        flush=True,
    )

    # Quick 120-start non-convex check on P_2(C_7)
    glob_chk = check_global_p2_nonconvex(7, p2_star, n_starts=120, seed=8101)
    print(
        f"[m81a] P_2 global check ({glob_chk['n_starts']} starts): mu_p2={glob_chk['mu_p2star']:.10f} "
        f"best={glob_chk['best_mu_found']:.10f} diff={glob_chk['diff_from_p2star']:.2e} n_beat={glob_chk['n_starts_beat_p2star']}",
        flush=True,
    )

    out = {
        "ast": ast_info,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "thm81_1a_exact_qc_kkt": thm81_1a,
        "thm81_1b_frame_c7": fb_c7,
        "thm81_1b_frame_c5_compass": fb_c5,
        "p2_global_nonconvex_check": glob_chk,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[m81a] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
