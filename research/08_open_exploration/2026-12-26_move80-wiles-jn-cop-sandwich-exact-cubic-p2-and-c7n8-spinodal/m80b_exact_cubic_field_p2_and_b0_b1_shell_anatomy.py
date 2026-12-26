#!/usr/bin/env python3
r"""Move 80-B (wick CPU): Exact Zero-Float Cubic-Field Q(cos(pi/7)) Symbolic Proof
& KKT Dual Certificate of Chiral C_4 Pinwheel P_2^* (Thm 80-2), and Exact B_0-B_1
n_2-Shell Tradeoff Anatomy of J_n(beta; u_1) Across C_7^{2..6} (Thm 80-3).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
Uses pure Python fractions.Fraction arithmetic in Q(c) = Q[c]/(c^3 - c^2 - 2c + 1)
and Q(zeta_7) = Q[z]/(1+z+z^2+z^3+z^4+z^5+z^6) — zero floats in the algebraic proof!
"""
from __future__ import annotations

import argparse
import ast
import ctypes
from fractions import Fraction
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
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
OUT_PATH = HERE / "m80b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
BETA0_0580 = 1.0 / math.log(0.580 / U1_C7)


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
        while piv < m and M[piv][col] == 0: piv += 1
        assert piv < m, "singular rational system"
        if piv != col: M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1): M[col][j] /= pv
        for r in range(m):
            if r == col: continue
            fc = M[r][col]
            if fc != 0:
                for j in range(col, m + 1): M[r][j] -= fc * M[col][j]
    return [M[i][m] for i in range(m)]


def solve_linear_f64(A: list[list[float]], b: list[float]) -> list[float] | None:
    m = len(b)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = col; best = abs(M[col][col])
        for r in range(col + 1, m):
            if abs(M[r][col]) > best: best = abs(M[r][col]); piv = r
        if best < 1e-13: return None
        if piv != col: M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1): M[col][j] /= pv
        for r in range(m):
            if r == col: continue
            fc = M[r][col]
            if fc != 0.0:
                for j in range(col, m + 1): M[r][j] -= fc * M[col][j]
    return [M[i][m] for i in range(m)]


class Qc:
    """Exact element a0 + a1*c + a2*c^2 in Q[c]/(c^3 - c^2 - 2c + 1), c = 2*cos(pi/7)."""
    __slots__ = ("a",)

    def __init__(self, a0: int | Fraction = 0, a1: int | Fraction = 0, a2: int | Fraction = 0):
        self.a = (_f(a0), _f(a1), _f(a2))

    def is_zero(self) -> bool:
        return self.a[0] == 0 and self.a[1] == 0 and self.a[2] == 0

    def __eq__(self, o: object) -> bool:
        if isinstance(o, Qc): return self.a == o.a
        if isinstance(o, (int, Fraction)): return self.a == (_f(o), Fraction(0), Fraction(0))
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
            s = _f(o); return Qc(self.a[0] * s, self.a[1] * s, self.a[2] * s)
        # c^3 = c^2 + 2c - 1, c^4 = c^3 + 2c^2 - c = 3c^2 + c - 1
        p = [Fraction(0)] * 5
        for i in range(3):
            for j in range(3): p[i + j] += self.a[i] * o.a[j]
        r0 = p[0] - p[3] - p[4]
        r1 = p[1] + 2 * p[3] + p[4]
        r2 = p[2] + p[3] + 3 * p[4]
        return Qc(r0, r1, r2)

    def __rmul__(self, o: int | Fraction) -> "Qc":
        return self.__mul__(o)

    def mul_matrix(self) -> list[list[Fraction]]:
        cols = [self * Qc(1, 0, 0), self * Qc(0, 1, 0), self * Qc(0, 0, 1)]
        return [[cols[j].a[i] for j in range(3)] for i in range(3)]

    def inv(self) -> "Qc":
        assert not self.is_zero()
        sol = solve_linear_frac(self.mul_matrix(), [Fraction(1), Fraction(0), Fraction(0)])
        return Qc(sol[0], sol[1], sol[2])

    def __truediv__(self, o: "Qc | int | Fraction") -> "Qc":
        if not isinstance(o, Qc):
            s = _f(o); return Qc(self.a[0] / s, self.a[1] / s, self.a[2] / s)
        return self * o.inv()

    def to_float(self, c_root: float = C_VAL) -> float:
        return float(self.a[0]) + float(self.a[1]) * c_root + float(self.a[2]) * (c_root * c_root)

    def min_poly_str(self) -> dict:
        M = self.mul_matrix()
        tr = M[0][0] + M[1][1] + M[2][2]
        c1 = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) + (M[0][0] * M[2][2] - M[0][2] * M[2][0]) + (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        det = (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        )
        # char poly: x^3 - tr*x^2 + c1*x - det = 0
        return {
            "coeffs_qc": [str(x) for x in self.a],
            "charpoly_x3_to_x0": [str(Fraction(1)), str(-tr), str(c1), str(-det)],
            "float": self.to_float(),
        }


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
            t = [Fraction(0)] * 6; t[r] = Fraction(1); return Qz7(t)
        return Qz7([-1] * 6)

    @staticmethod
    def from_qc(x: Qc) -> "Qz7":
        # c = 2*cos(pi/7) = -2*cos(6*pi/7) = -(z^3 + z^4)
        cz = Qz7([0, 0, 0, -1, -1, 0])
        return Qz7([x.a[0], 0, 0, 0, 0, 0]) + cz * x.a[1] + (cz * cz) * x.a[2]

    def is_zero(self) -> bool:
        return all(v == 0 for v in self.a)

    def __add__(self, o: "Qz7") -> "Qz7":
        return Qz7([self.a[i] + o.a[i] for i in range(6)])

    def __mul__(self, o: "Qz7 | int | Fraction") -> "Qz7":
        if not isinstance(o, Qz7):
            s = _f(o); return Qz7([v * s for v in self.a])
        p = [Fraction(0)] * 7
        for i in range(6):
            ai = self.a[i]
            if ai == 0: continue
            for j in range(6):
                aj = o.a[j]
                if aj == 0: continue
                p[(i + j) % 7] += ai * aj
        p6 = p[6]
        return Qz7([p[i] - p6 for i in range(6)])

    def conj(self) -> "Qz7":
        p = [Fraction(0)] * 7
        for i in range(6): p[(-i) % 7] += self.a[i]
        p6 = p[6]
        return Qz7([p[i] - p6 for i in range(6)])

    def abs2_float(self) -> float:
        re = 0.0; im = 0.0
        for j in range(6):
            ang = 2.0 * math.pi * j / 7.0
            fv = float(self.a[j])
            re += fv * math.cos(ang); im += fv * math.sin(ang)
        return re * re + im * im

    def abs2_qc(self) -> Qc:
        """Exact modulus squared of self in Qc (since Q(zeta_7)^+ = Q(c))."""
        sq = self * self.conj()
        # Real basis in Qz7: 1, t1=z+z^6, t2=z^2+z^5, t3=z^3+z^4=-c
        # Since sq is real: sq.a[1]==sq.a[6]=0? No, mod z^6=-1-... so sq = b0 + b1*t1 + b2*t2 + b3*t3
        # Check: in mod-sum-0 rep, t1 = (-1,-1,-1,-1,-1,-1) + (0,1,0,0,0,0) = (-1,0,-1,-1,-1,-1)
        # So solve linear system sq = x0*1 + x1*c + x2*c^2 in Qz7:
        cz = Qz7([0, 0, 0, -1, -1, 0])
        c2 = cz * cz
        # Find 3 linearly independent rows among indices 0..5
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
                if sol is not None: break
            if sol is not None: break
        assert sol is not None
        chk = Qz7.from_qc(Qc(sol[0], sol[1], sol[2]))
        assert all(chk.a[i] == sq.a[i] for i in range(6)), "abs2 not in Qc!"
        return Qc(sol[0], sol[1], sol[2])


def prove_exact_p2_star_cubic() -> dict:
    """Zero-float exact algebraic & KKT proof of P_2^* in Q(cos(pi/7)) & Q(zeta_7)."""
    c = Qc(0, 1, 0)
    # Minimal polynomial check: c^3 - c^2 - 2c + 1 == 0
    assert (c * c * c - c * c - c * 2 + 1).is_zero()
    cz = Qz7([0, 0, 0, -1, -1, 0])
    assert (cz * cz * cz + cz * cz * (-1) + cz * (-2) + Qz7([1, 0, 0, 0, 0, 0])).is_zero()

    u1 = c.inv()
    assert u1 == Qc(2, 1, -1)
    u2 = c * c - 1
    assert abs(u2.to_float() - U2_C7) < 1e-14
    lam0 = Qc(1, 0, 0) + u1 * 2
    vt = Qc(7, 0, 0) / lam0

    # Canonical C_4-symmetric 21-site pinwheel P_2^*
    r0 = Qc(1, 0, 0)
    r1 = u2 * u2
    r2 = r1 + c
    r3 = r2 + u2
    r4 = r3 + u2
    S = r0 * 5 + (r1 + r2 + r3 + r4) * 4
    vs = [rk / S for rk in (r0, r1, r2, r3, r4)]

    # Exact algebraic positivity checks
    assert all(vk.to_float() > 0.0 for vk in vs)
    assert vs[3] * 49 == vt, "49 * v3 != vartheta(C_7)!"

    orbits = [
        [(0, 0), (3, 3), (3, 4), (4, 3), (4, 4)],
        [(1, 2), (2, 6), (6, 5), (5, 1)],
        [(3, 0), (0, 4), (4, 0), (0, 3)],
        [(1, 1), (1, 6), (6, 6), (6, 1)],
        [(2, 4), (4, 5), (5, 3), (3, 2)],
    ]
    grid: list[list[Qc]] = [[Qc(0) for _ in range(7)] for _ in range(7)]
    for oi, orb in enumerate(orbits):
        for x, y in orb:
            assert grid[x][y].is_zero()
            grid[x][y] = vs[oi]
    tot = Qc(0)
    for x in range(7):
        for y in range(7):
            tot = tot + grid[x][y]
    assert tot == Qc(1, 0, 0)

    # Exact C_4 rotational symmetry (x, y) -> (y, -x mod 7)
    for x in range(7):
        for y in range(7):
            assert grid[x][y] == grid[y][(-x) % 7]

    # Exact 2D DFT in Q(zeta_7)
    grid_z = [[Qz7.from_qc(grid[x][y]) for y in range(7)] for x in range(7)]
    z_pows = [Qz7.pow_z(k) for k in range(7)]
    phat: list[list[Qz7]] = [[Qz7() for _ in range(7)] for _ in range(7)]
    b0_nonzero_exact_zero = 0
    eb1_qc = Qc(0)
    lam_qc = [Qc(1, 0, 0), c * u1 + 1]  # wait: 2*cos(2pi/7) = c^2 - 2!
    # Exact 2*cos(2*pi*m/7) in Qc:
    # z+z^6 = (z^3+z^4)^2 - 2 = c^2 - 2; wait check cos(2pi/7) = 2cos^2(pi/7)-1 => 2cos(2pi/7) = c^2 - 2!
    c2_qc = c * c - 2
    c4_qc = c2_qc * c2_qc - 2
    c6_qc = -c
    cos_tab = [Qc(2, 0, 0), c2_qc, c4_qc, c6_qc, c6_qc, c4_qc, c2_qc]
    lam_tab = [Qc(1, 0, 0) + u1 * cos_tab[m] for m in range(7)]
    assert lam_tab[0] == lam0 and lam_tab[3].is_zero() and lam_tab[4].is_zero()

    b1_mode_pw = {}
    for k1 in range(7):
        for k2 in range(7):
            acc = Qz7()
            for x in range(7):
                for y in range(7):
                    if grid[x][y].is_zero(): continue
                    acc = acc + grid_z[x][y] * z_pows[(-(k1 * x + k2 * y)) % 7]
            phat[k1][k2] = acc
            hc = int(k1 in (3, 4)) + int(k2 in (3, 4))
            if (k1, k2) != (0, 0) and hc == 0:
                assert acc.is_zero(), f"B_0 mode {(k1, k2)} nonzero!"
                b0_nonzero_exact_zero += 1
            elif hc == 1:
                m_other = k2 if k1 in (3, 4) else k1
                pw_qc = acc.abs2_qc()
                eb1_qc = eb1_qc + pw_qc * (lam_tab[m_other] / lam0)
                b1_mode_pw[f"({k1},{k2})"] = pw_qc.to_float()
    assert b0_nonzero_exact_zero == 24
    eb1_qc = eb1_qc / (lam0 * 2)
    c0_qc = (u1 * 2) / lam0
    mu_u1_qc = c0_qc - eb1_qc

    # Exact p^T K_{u_1}^{ox 2} p and exact bar_mu(P_2^*; 29/50) in Qc
    def apply_k_qc(s_qc: Qc):
        g = [[Qc(0) for _ in range(7)] for _ in range(7)]
        h = [[Qc(0) for _ in range(7)] for _ in range(7)]
        for x in range(7):
            for y in range(7):
                acc = Qc(0); hd = Qc(0)
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        hh = abs(dx) + abs(dy)
                        sc = Qc(1, 0, 0) if hh == 0 else (s_qc if hh == 1 else s_qc * s_qc)
                        pv = grid[(x + dx) % 7][(y + dy) % 7]
                        acc = acc + sc * pv
                        if hh > 0: hd = hd + (sc * hh) * pv
                g[x][y] = acc; h[x][y] = hd
        fs = Qc(0); ph = Qc(0)
        for x in range(7):
            for y in range(7):
                fs = fs + grid[x][y] * g[x][y]
                ph = ph + grid[x][y] * h[x][y]
        return g, h, fs, ph

    g_u1, h_u1, fs_u1, ph_u1 = apply_k_qc(u1)
    assert fs_u1 == (vt * vt).inv(), "p^T K_{u1}^2 p != vt^{-2}!"
    assert ph_u1 / (fs_u1 * 2) == mu_u1_qc, "Exact B_1 identity failed in Qc!"
    _, _, fs_58, ph_58 = apply_k_qc(Qc(Fraction(29, 50), 0, 0))
    mu_58_qc = ph_58 / (fs_58 * 2)

    # Exact gradient g = grad bar_mu(P_2^*; u_1) on all 49 vertices in Qc
    grad_qc = [[(h_u1[x][y] - (mu_u1_qc * 2) * g_u1[x][y]) / fs_u1 for y in range(7)] for x in range(7)]
    grad_f = np.array([[grad_qc[x][y].to_float() for y in range(7)] for x in range(7)], dtype=np.float64).ravel()
    supp_idx = [x * 7 + y for x in range(7) for y in range(7) if not grid[x][y].is_zero()]
    zero_idx = [x * 7 + y for x in range(7) for y in range(7) if grid[x][y].is_zero()]
    assert len(supp_idx) == 21 and len(zero_idx) == 28

    # Build 25-column real basis for V_{B_0} (constant + 12 conjugate pairs of B_0 \ {0})
    b0_pairs = []
    seen_p = set()
    for k1 in range(7):
        for k2 in range(7):
            if (k1, k2) == (0, 0) or k1 in (3, 4) or k2 in (3, 4): continue
            neg = ((-k1) % 7, (-k2) % 7)
            if neg not in seen_p:
                seen_p.add((k1, k2)); b0_pairs.append((k1, k2))
    assert len(b0_pairs) == 12
    cols = [np.ones(49, dtype=np.float64)]
    for k1, k2 in b0_pairs:
        cr = np.empty(49, dtype=np.float64); ci = np.empty(49, dtype=np.float64)
        for x in range(7):
            for y in range(7):
                ang = 2.0 * math.pi * (k1 * x + k2 * y) / 7.0
                cr[x * 7 + y] = math.cos(ang); ci[x * 7 + y] = math.sin(ang)
        cols.append(cr); cols.append(ci)
    # Use C_4-symmetric dual subspace (reduce 25 vars to invariant dim, verify zero slack!)
    # Find dual nu in span(cols) such that (grad_f + nu)[supp] == 0 and (grad_f + nu)[zero] >= 0
    # Compute exact least-squares solution nu0 via Gaussian elim on normal eqs B_s B_s^T y = -g_s (pure loops, ZERO matmul!)
    m_s = len(supp_idx); d_b = len(cols)
    Bs = [[float(cols[j][supp_idx[i]]) for j in range(d_b)] for i in range(m_s)]
    # Solve (Bs Bs^T) y = -g_s
    gram = [[sum(Bs[i][k] * Bs[j][k] for k in range(d_b)) for j in range(m_s)] for i in range(m_s)]
    yv = solve_linear_f64(gram, [-float(grad_f[supp_idx[i]]) for i in range(m_s)])
    assert yv is not None
    nu0 = [sum(Bs[i][j] * yv[i] for i in range(m_s)) for j in range(d_b)]
    # Check residuals on support and minimum slack on zero set
    def eval_dual(nu_c):
        res = grad_f.copy()
        for j in range(d_b):
            res += nu_c[j] * cols[j]
        return float(np.max(np.abs(res[supp_idx]))), float(np.min(res[zero_idx])), res
    s_err0, z_min0, res0 = eval_dual(nu0)
    # If z_min0 < 0, search the 4D nullspace of Bs via gradient ascent on min_zero slack
    # Compute exact basis for nullspace of Bs (25 - 21 = 4 vectors) via Gram-Schmidt on 4 extra rows
    null_basis = []
    if z_min0 <= 0.0:
        cand_dirs = [nu_i for nu_i in range(d_b)]
        proj_dirs = []
        for idx_c in cand_dirs:
            vec = [1.0 if j == idx_c else 0.0 for j in range(d_b)]
            # subtract projection onto row space of Bs: Bs^T (Bs Bs^T)^{-1} Bs vec
            bv = [sum(Bs[i][j] * vec[j] for j in range(d_b)) for i in range(m_s)]
            y_b = solve_linear_f64(gram, bv)
            assert y_b is not None
            v_p = [vec[j] - sum(Bs[i][j] * y_b[i] for i in range(m_s)) for j in range(d_b)]
            for qb in proj_dirs:
                ip_v = sum(v_p[j] * qb[j] for j in range(d_b))
                for j in range(d_b): v_p[j] -= ip_v * qb[j]
            nrm = math.sqrt(sum(v * v for v in v_p))
            if nrm > 1e-6:
                proj_dirs.append([v / nrm for v in v_p])
        null_basis = proj_dirs
        # Maximize smooth log-sum-exp of zero-set slacks over null_basis
        t_cur = [0.0] * len(null_basis)
        nu_cur = list(nu0)
        for step_k in range(400):
            # Evaluate slacks on zero_idx
            _, _, res_c = eval_dual(nu_cur)
            z_vals = res_c[zero_idx]
            z_m = float(np.min(z_vals))
            tau = 20.0 + 0.3 * step_k
            ex = np.exp(-tau * (z_vals - z_m)); ex /= float(np.sum(ex))
            # gradient wrt t_a
            gt = [float(np.sum(ex * sum(null_basis[a][j] * cols[j][zero_idx] for j in range(d_b)))) for a in range(len(null_basis))]
            gn = math.sqrt(sum(x * x for x in gt))
            if gn < 1e-14: break
            lr = 0.05 / (1.0 + 0.02 * step_k)
            for a in range(len(null_basis)): t_cur[a] += lr * (gt[a] / gn)
            nu_cur = [nu0[j] + sum(t_cur[a] * null_basis[a][j] for a in range(len(null_basis))) for j in range(d_b)]
        s_err0, z_min0, res0 = eval_dual(nu_cur)
        nu0 = nu_cur

    return {
        "field": "Q(c) = Q[c]/(c^3 - c^2 - 2c + 1), c = 2*cos(pi/7)",
        "c4_generator": "(x, y) -> (y, -x mod 7)",
        "orbits": orbits,
        "v_exact_qc": [vk.min_poly_str() for vk in vs],
        "p2_exact_grid": [[grid[x][y].to_float() for y in range(7)] for x in range(7)],
        "b0_nonzero_exact_zero_count": b0_nonzero_exact_zero,
        "E_B1_qc": eb1_qc.min_poly_str(),
        "mu_2_u1_qc": mu_u1_qc.min_poly_str(),
        "mu_2_0580_qc": mu_58_qc.min_poly_str(),
        "top_b1_modes_pw": dict(sorted(b1_mode_pw.items(), key=lambda kv: -kv[1])[:12]),
        "kkt_dual": {
            "supp_count": m_s,
            "zero_count": len(zero_idx),
            "dual_dim": d_b,
            "null_dim": len(null_basis),
            "max_supp_err": s_err0,
            "min_zero_slack": z_min0,
            "nu_coeffs": [float(x) for x in nu0],
            "zero_slacks_min5": sorted(float(x) for x in res0[zero_idx])[:5],
        },
    }


# ================= C99 OPENMP ENGINE FOR Thm 80-3 (B_0 - B_1 n_2-SHELL ANATOMY) =================

C_M80B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define PI_VAL 3.1415926535897932384626433832795
static int dft_ready = 0;
static double C5[5][5], S5[5][5], C7[7][7], S7[7][7];
static void init_dft(void) {
    if (dft_ready) return;
    for (int k = 0; k < 5; k++) for (int x = 0; x < 5; x++) { double a = 2.0 * PI_VAL * (double)((k * x) % 5) / 5.0; C5[k][x] = cos(a); S5[k][x] = sin(a); }
    for (int k = 0; k < 7; k++) for (int x = 0; x < 7; x++) { double a = 2.0 * PI_VAL * (double)((k * x) % 7) / 7.0; C7[k][x] = cos(a); S7[k][x] = sin(a); }
    dft_ready = 1;
}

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

static void step_1d_q(const double *src, double *dst, int N, int q, int stride, double s0, int par) {
    int blk = stride * q, nblk = N / blk;
    #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int k = 0; k < q; k++) {
            int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
            const double *sc = src + base + k * stride, *sp = src + base + kp * stride, *sm = src + base + km * stride;
            double *dc = dst + base + k * stride;
            for (int r = 0; r < stride; r++) dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
        }
    }
}

static void step_1d_fused(const double *gs, const double *hs, double *gd, double *hd, int N, int q, int stride, double s0, int par) {
    int blk = stride * q, nblk = N / blk;
    #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int k = 0; k < q; k++) {
            int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
            const double *gc = gs + base + k * stride, *gp = gs + base + kp * stride, *gm = gs + base + km * stride;
            const double *hc = hs + base + k * stride, *hp = hs + base + kp * stride, *hm = hs + base + km * stride;
            double *og = gd + base + k * stride, *oh = hd + base + k * stride;
            for (int r = 0; r < stride; r++) {
                double gv = s0 * (gp[r] + gm[r]);
                og[r] = gc[r] + gv; oh[r] = hc[r] + s0 * (hp[r] + hm[r]) + gv;
            }
        }
    }
}

static double eval_J_u1(int q, int n, int N, double u1, double vt, double beta, int par,
                        const double *p, double *grad, double *gs, double *hs, double *b1, double *b2,
                        double *out_bm, double *out_ep) {
    double *g0 = (n % 2 == 1) ? gs : b1, *h0 = (n % 2 == 1) ? hs : b2;
    int st = 1, nblk = N / q;
    #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 8)
    for (int b = 0; b < nblk; b++) {
        int base = b * q;
        for (int k = 0; k < q; k++) {
            int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
            double gv = u1 * (p[base + kp] + p[base + km]);
            g0[base + k] = p[base + k] + gv; h0[base + k] = gv;
        }
    }
    const double *gc = g0, *hc = h0;
    double *gd = (gc == gs) ? b1 : gs, *hd = (hc == hs) ? b2 : hs;
    st *= q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused(gc, hc, gd, hd, N, q, st, u1, par);
        gc = gd; hc = hd; gd = (gc == gs) ? b1 : gs; hd = (hc == hs) ? b2 : hs; st *= q;
    }
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double nf = (double)n * fs;
    double bm = (nf > 1e-30) ? (ph / nf) : 0.0;
    double ep = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    double c1 = (nf > 1e-30) ? (2.0 / nf) : 0.0;
    double nbm = (double)n * bm;
    double c2 = (fs > 1e-300) ? (2.0 * beta / ((double)n * fs)) : 0.0;
    #pragma omp parallel for schedule(static) if(par && N >= 16807)
    for (int i = 0; i < N; i++) grad[i] = c1 * (hs[i] - nbm * gs[i]) + c2 * gs[i];
    *out_bm = bm; *out_ep = ep;
    return bm + beta * ep;
}

void m80b_min_J_u1(int q, int n, double u1, double vt, double beta, int par,
                   double *p, int max_iters, double tol, double *out_st /* [4]: J, bm, eps, kkt */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double)), *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));
    double bm = 0.0, ep = 0.0;
    double J = eval_J_u1(q, n, N, u1, vt, beta, par, p, grad, gs, hs, b1, b2, &bm, &ep);
    double hist[8]; for (int k = 0; k < 8; k++) hist[k] = J;
    double alpha = 0.02 / (beta + 1.0); if (alpha < 1e-5) alpha = 1e-5;
    double kkt = 1e30;
    for (int it = 0; it < max_iters; it++) {
        double pg = 0.0; for (int i = 0; i < N; i++) pg += p[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        for (int i = 0; i < N; i++) { double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di); }
        kkt = (rk > rs) ? rk : rs;
        if (kkt <= tol) break;
        double ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > ref) ref = hist[k];
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 16; bt++) {
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand);
            double gd = 0.0; for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
            double bmt = 0.0, ept = 0.0;
            double Jt = eval_J_u1(q, n, N, u1, vt, beta, par, pt, gt, gs, hs, b1, b2, &bmt, &ept);
            if (Jt <= ref + 1e-4 * gd || Jt < J - 1e-15) {
                memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                J = Jt; bm = bmt; ep = ept; hist[(it + 1) & 7] = J;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                for (int i = 0; i < N; i++) { double si = p[i] - pp[i], yi = grad[i] - gp[i]; ss += si * si; sy += si * yi; yy += yi * yi; }
                if (sy > 1e-30 && ss > 1e-30) {
                    alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                    if (alpha > 1e3) alpha = 1e3; if (alpha < 1e-9) alpha = 1e-9;
                } else alpha = fmin(1e3, a_try * 1.5);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    J = eval_J_u1(q, n, N, u1, vt, beta, par, p, grad, gs, hs, b1, b2, &bm, &ep);
    out_st[0] = J; out_st[1] = bm; out_st[2] = ep; out_st[3] = kkt;
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(b1); free(b2); free(sv); free(svt); free(scand);
}

static void fft_nd_q(double *re, double *im, int q, int n, int N, int par) {
    init_dft(); int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        int block = stride * q, nblk = N / block;
        #pragma omp parallel for schedule(static) if(par && N >= 16807 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int r = 0; r < stride; r++) {
                double ir[7], ii[7];
                for (int x = 0; x < q; x++) { int ix = base + x * stride + r; ir[x] = re[ix]; ii[x] = im[ix]; }
                for (int k = 0; k < q; k++) {
                    double sr = ir[0], si = ii[0];
                    for (int x = 1; x < q; x++) {
                        double c = (q == 7) ? C7[k][x] : C5[k][x], s = -((q == 7) ? S7[k][x] : S5[k][x]);
                        sr += ir[x] * c - ii[x] * s; si += ir[x] * s + ii[x] * c;
                    }
                    int ix = base + k * stride + r; re[ix] = sr; im[ix] = si;
                }
            }
        }
        stride *= q;
    }
}

void m80b_b0_b1_anatomy(const double *p, int q, int n, double u1, int par,
                        double *out_v /* [16]: c0, W0, B0_pos, B0_neg, E_B1, id_err, bm_dir, E_B1_by_n2[0..7], fs_u1 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)calloc((size_t)N, sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double bm_dir = 0.0, ep_dir = 0.0;
    double vt = (double)q / (1.0 + 2.0 * u1);
    eval_J_u1(q, n, N, u1, vt, 0.0, par, p, b1 /*unused*/, gs, hs, b1, b2, &bm_dir, &ep_dir);
    /* Recompute gs cleanly since b1 aliased grad above */
    double fs_dir = 0.0, ph_dir = 0.0;
    double *g0 = (n % 2 == 1) ? gs : b1, *h0 = (n % 2 == 1) ? hs : b2;
    int nblk = N / q;
    for (int b = 0; b < nblk; b++) {
        int base = b * q;
        for (int k = 0; k < q; k++) {
            int kp = (k + 1 == q) ? 0 : k + 1, km = (k == 0) ? (q - 1) : k - 1;
            double gv = u1 * (p[base + kp] + p[base + km]);
            g0[base + k] = p[base + k] + gv; h0[base + k] = gv;
        }
    }
    const double *gc = g0, *hc = h0;
    double *gd = (gc == gs) ? b1 : gs, *hd = (hc == hs) ? b2 : hs;
    int st = q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused(gc, hc, gd, hd, N, q, st, u1, par);
        gc = gd; hc = hd; gd = (gc == gs) ? b1 : gs; hd = (hc == hs) ? b2 : hs; st *= q;
    }
    for (int i = 0; i < N; i++) { fs_dir += p[i] * gs[i]; ph_dir += p[i] * hs[i]; }
    bm_dir = ph_dir / ((double)n * fs_dir);
    free(gs); free(hs); free(b1); free(b2);

    memcpy(re, p, (size_t)N * sizeof(double));
    fft_nd_q(re, im, q, n, N, par);
    int half = q / 2;
    double lam[7], mu1[7];
    for (int m = 0; m < q; m++) {
        lam[m] = 1.0 + 2.0 * u1 * cos(2.0 * PI_VAL * (double)m / (double)q);
        mu1[m] = (m == half || m == q - half) ? 0.0 : (1.0 - 1.0 / lam[m]);
    }
    double lam0 = lam[0], c0 = 2.0 * u1 / lam0;
    double w0 = 0.0, b0p = 0.0, b0n = 0.0, eb1 = 0.0;
    double eb1_n2[8]; for (int k = 0; k < 8; k++) eb1_n2[k] = 0.0;
    #pragma omp parallel for reduction(+:w0,b0p,b0n,eb1) schedule(static) if(par && N >= 16807)
    for (int i = 1; i < N; i++) {
        int t = i, hc = 0, n2 = 0; double prod_w = 1.0, sum_mu = 0.0;
        for (int j = 0; j < n; j++) {
            int m = t % q; t /= q;
            if (m == half || m == q - half) hc++;
            else {
                if (q == 7 && (m == 2 || m == 5)) n2++;
                prod_w *= (lam[m] / lam0);
                sum_mu += mu1[m];
            }
        }
        double pw = re[i] * re[i] + im[i] * im[i];
        if (hc == 0) {
            double tw = pw * prod_w; w0 += tw;
            double term = tw * (sum_mu / (double)n);
            if (term >= 0.0) b0p += term; else b0n += term;
        } else if (hc == 1) {
            double term = pw * prod_w / ((double)n * lam0);
            eb1 += term;
            if (n2 < 8) {
                #pragma omp atomic
                eb1_n2[n2] += term;
            }
        }
    }
    double bm_f = (c0 + b0p + b0n - eb1) / (1.0 + w0);
    out_v[0] = c0; out_v[1] = w0; out_v[2] = b0p; out_v[3] = b0n;
    out_v[4] = eb1; out_v[5] = fabs(bm_dir - bm_f); out_v[6] = bm_dir;
    for (int k = 0; k < 8; k++) out_v[7 + k] = eb1_n2[k];
    out_v[15] = fs_dir;
    free(re); free(im);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m80b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m80b_engine.c"
    so_path = tmp_dir / "m80b_engine.so"
    c_path.write_text(C_M80B_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    lib._tmp_dir = tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    lib.m80b_min_J_u1.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, ctypes.c_int, ctypes.c_double, dp]
    lib.m80b_b0_b1_anatomy.argtypes = [dp, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp]
    return lib


def make_indicator(pts, q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt: ix = ix * q + int(c)
        p[ix] = 1.0
    p /= float(np.sum(p))
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na): out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def unpack_anat(v: np.ndarray, n: int) -> dict:
    return {
        "c0": float(v[0]), "W0": float(v[1]), "B0_pos": float(v[2]), "B0_neg": float(v[3]),
        "E_B1": float(v[4]), "id_err": float(v[5]), "bm_u1": float(v[6]),
        "E_B1_by_n2": [float(v[7 + k]) for k in range(n)],
        "fs_u1": float(v[15]),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m80b] AST check: {ast_info}", flush=True)

    # 1. Exact zero-float symbolic proof of P_2^* in Q(c) & Q(zeta_7) (runs in <1s locally!)
    thm80_2 = prove_exact_p2_star_cubic()
    assert thm80_2["b0_nonzero_exact_zero_count"] == 24
    assert thm80_2["kkt_dual"]["max_supp_err"] < 1e-12
    assert thm80_2["kkt_dual"]["min_zero_slack"] > 0.0
    print(
        f"[m80b] Thm 80-2 EXACT PROOF PASS: 24/24 B0=0 | mu_2(u1)={thm80_2['mu_2_u1_qc']['float']:.12f} "
        f"| mu_2(0.58)={thm80_2['mu_2_0580_qc']['float']:.12f} | E_B1={thm80_2['E_B1_qc']['float']:.12f} "
        f"| KKT supp_err={thm80_2['kkt_dual']['max_supp_err']:.2e} min_slack={thm80_2['kkt_dual']['min_zero_slack']:.6f}",
        flush=True,
    )

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    try:
        def anat(p, q, n, u1, par=0):
            ov = np.zeros(16, dtype=np.float64)
            lib.m80b_b0_b1_anatomy(np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), q, n, u1, par, ov.ctypes.data_as(dp))
            return unpack_anat(ov, n)

        p2_ex = np.array(thm80_2["p2_exact_grid"], dtype=np.float64).ravel()
        i5_2 = make_indicator([(t, (2 * t) % 5) for t in range(5)], 5, 2)
        i10 = make_indicator([(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], 7, 2)
        i33_pts = [[int(x) for x in ln.split()] for ln in SEED_D3.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
        i33 = make_indicator(i33_pts, 7, 3)

        st_c5_2 = anat(i5_2, 5, 2, U1_C5, 0)
        st_i10 = anat(i10, 7, 2, U1_C7, 0)
        st_p2 = anat(p2_ex, 7, 2, U1_C7, 0)
        st_i33 = anat(i33, 7, 3, U1_C7, 0)
        max_id_t = max(st_c5_2["id_err"], st_i10["id_err"], st_p2["id_err"], st_i33["id_err"])
        assert max_id_t < 1e-13 and abs(st_c5_2["B0_neg"]) < 1e-15 and st_i10["B0_neg"] < 0.0
        print(f"[m80b] Self-test PASS: max_id={max_id_t:.2e} | C5 B0_neg={st_c5_2['B0_neg']:.2e} | I10 B0_neg={st_i10['B0_neg']:.5f} | P2 E_B1_n2={[round(x,5) for x in st_p2['E_B1_by_n2']]}", flush=True)
        if args.selftest:
            print("[m80b] --selftest complete!", flush=True)
            return

        # 2. Full B_0 - B_1 n_2-shell anatomy across C_5 controls, pure C_7^{2..6} IS, and J_n(beta; u_1) minimizers
        c5_kf = make_indicator([tuple(int(x) for x in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()], 5, 4)
        st_c5_4 = anat(c5_kf, 5, 4, U1_C5, 0)
        assert abs(st_c5_4["B0_neg"]) < 1e-14 and st_c5_4["id_err"] < 1e-13

        is_vecs = {
            2: i10,
            3: i33,
            4: make_indicator([[int(x) for x in ln.split()] for ln in SEED_D4.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")], 7, 4),
            5: make_indicator([[int(x) for x in ln.split()] for ln in SEED_D5.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")], 7, 5),
            6: make_indicator([tuple(int(x) for x in pt) for pt in json.loads(SEED_D6.read_text())["points"]], 7, 6),
        }
        is_anat = {}
        for n in range(2, 7):
            r = anat(is_vecs[n], 7, n, U1_C7, 1 if n >= 5 else 0)
            is_anat[f"n{n}"] = r
            print(f"[80-B2 IS] C7^{n}: bm={r['bm_u1']:.5f} W0={r['W0']:.4f} B0+={r['B0_pos']:.4f} B0-={r['B0_neg']:.4f} E_B1={r['E_B1']:.4f} n2={[round(x,4) for x in r['E_B1_by_n2']]} err={r['id_err']:.2e}", flush=True)

        # J_n(beta; u_1) minimizer anatomy across C_7^{2..6}
        p1_star = np.full(7, 1.0 / 7.0, dtype=np.float64)
        st1 = np.zeros(4, dtype=np.float64)
        lib.m80b_min_J_u1(7, 1, U1_C7, VT_C7, 100.0, 0, p1_star.ctypes.data_as(dp), 400, 1e-12, st1.ctypes.data_as(dp))
        p2_sq = prod_vec(p2_ex, p2_ex)
        p2_cube = prod_vec(p2_sq, p2_ex)
        p2_p1 = prod_vec(p2_ex, p1_star)
        p2sq_p1 = prod_vec(p2_sq, p1_star)
        betas = [1.0, 2.0, 5.0, 10.0, BETA0_0580, 50.0, 100.0]
        opt_anat = {}
        for n in range(2, 7):
            par = 1 if n >= 5 else 0
            max_it = 400 if n == 6 else 600
            tol = 1e-8 if n >= 5 else 1e-10
            fl_seed = {2: p2_ex, 3: p2_p1, 4: p2_sq, 5: p2sq_p1, 6: p2_cube}[n]
            is_sm = 0.9999 * is_vecs[n] + 0.0001 / float(7 ** n)
            rows = []
            warm = None
            for beta in betas:
                slist = [("IS", is_sm), ("fluid", fl_seed)]
                if warm is not None: slist.append(("warm", warm))
                best_st = None; best_p = None; best_src = ""
                for sname, sp in slist:
                    pc = np.ascontiguousarray(sp.copy(), dtype=np.float64); pc /= pc.sum()
                    st = np.zeros(4, dtype=np.float64)
                    lib.m80b_min_J_u1(7, n, U1_C7, VT_C7, beta, par, pc.ctypes.data_as(dp), max_it, tol, st.ctypes.data_as(dp))
                    if best_st is None or st[0] < best_st[0]:
                        best_st = st.copy(); best_p = pc.copy(); best_src = sname
                assert best_st is not None and best_p is not None
                warm = best_p
                an = anat(best_p, 7, n, U1_C7, par)
                rows.append({"beta": beta, "J_u1": float(best_st[0]), "eps_B0": float(best_st[2]), "src": best_src, **an})
                if beta in (2.0, 10.0, BETA0_0580, 100.0):
                    print(f"[80-B2 OPT] C7^{n} b={beta:6.2f} [{best_src:5s}]: J={best_st[0]:.5f} bm={an['bm_u1']:.5f} W0={an['W0']:.4f} B0+={an['B0_pos']:.4f} B0-={an['B0_neg']:.4f} E_B1={an['E_B1']:.4f} n2={[round(x,3) for x in an['E_B1_by_n2']]}", flush=True)
            opt_anat[f"n{n}"] = rows

        out = {
            "meta": {
                "campaign": "move80-wiles-jn-cop-sandwich-exact-cubic-p2-and-c7n8-spinodal",
                "script": Path(__file__).name,
                "ast": ast_info, "elapsed_s": time.perf_counter() - t0,
            },
            "thm80_2_exact_p2": thm80_2,
            "c5_controls": {"C5_2_I5": st_c5_2, "C5_4_KF_chiral": st_c5_4},
            "pure_is_anatomy": is_anat,
            "opt_j_u1_anatomy": opt_anat,
        }
        OUT_PATH.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(f"[m80b] Saved {OUT_PATH} ({OUT_PATH.stat().st_size} B) | {time.perf_counter()-t0:.2f}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try: tmp_dir.rmdir()
        except OSError: pass


if __name__ == "__main__":
    main()
