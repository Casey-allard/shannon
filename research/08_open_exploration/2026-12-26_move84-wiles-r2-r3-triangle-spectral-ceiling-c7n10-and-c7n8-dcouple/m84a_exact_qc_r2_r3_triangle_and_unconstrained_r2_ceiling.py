#!/usr/bin/env python3
r"""Move 84-A: Exact Zero-Float Q(c) 2D (R2, R3) Independent-Set Triangle,
M82-CEIL Apex Truncation, and Unconstrained C_7^1 R2 KKT (Thm 84-1a);
2D Reachable (R2, R3) Region on C_7^{1..4}, Odd-Cycle Unconstrained R2 Jump
Dichotomy (C_5, C_7, C_9, C_11), and C_5 Calibration Compass (Thm 84-1b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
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
SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
OUT_PATH = HERE / "m84a_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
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


# ================= EXACT CUBIC FIELD Q(c) =================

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
        return {
            "coeffs_qc": [str(x) for x in self.a],
            "lo_float": float(lo),
            "hi_float": float(hi),
            "float": self.to_float(),
        }


def is_spd_cholesky_qc(M: list[list[Qc]]) -> tuple[bool, list[dict]]:
    """Exact zero-float LDL^T certificate for a symmetric Qc matrix (checks all pivots > 0 on [L_c, U_c])."""
    m = len(M)
    L = [[Qc(0) for _ in range(m)] for _ in range(m)]
    D = [Qc(0) for _ in range(m)]
    piv_info = []
    ok = True
    for i in range(m):
        L[i][i] = Qc(1)
        acc = M[i][i]
        for k in range(i):
            acc = acc - L[i][k] * L[i][k] * D[k]
        D[i] = acc
        lo, hi = acc.to_interval()
        if lo <= 0:
            ok = False
        piv_info.append(acc.summary())
        for j in range(i + 1, m):
            s = M[j][i]
            for k in range(i):
                s = s - L[j][k] * L[i][k] * D[k]
            L[j][i] = s / acc if not acc.is_zero() else Qc(0)
    return ok, piv_info


# ================= Thm 84-1a: EXACT ZERO-FLOAT Q(c) 2D (R2, R3) TRIANGLE & R2 KKT =================

def prove_thm84_1a() -> dict:
    # Certify c = 2*cos(pi/7) in (L_C_RAT, U_C_RAT) via Sturm / monotonicity of c^3 - c^2 - 2c + 1
    f_poly = lambda x: x * x * x - x * x - 2 * x + 1
    assert f_poly(L_C_RAT) < 0 < f_poly(U_C_RAT)
    assert (3 * L_C_RAT * L_C_RAT - 2 * L_C_RAT - 2) > 0 and (6 * L_C_RAT - 2) > 0

    c = Qc(0, 1, 0)
    u1 = c.inv()
    u2 = c * c - 1
    assert u1 == Qc(2, 1, -1)
    assert (Qc(1) - u1) == u2.inv()
    th = Qc(7) * c / (Qc(2) + c)
    assert th == Qc(7) / (Qc(1) + u1 * 2)

    # Circulant eigenvalues e1_m = 2*cos(2*pi*m/7)
    e1_1 = c * c - 2
    e1_2 = Qc(1) + c - c * c
    e1_3 = -c
    assert (Qc(1) + e1_1 + e1_2 + e1_3).is_zero()

    lam0 = Qc(1) + u1 * 2
    lam1 = Qc(1) + u1 * e1_1
    lam2 = Qc(1) + u1 * e1_2
    lam3 = Qc(1) + u1 * e1_3
    assert lam3.is_zero()

    # Exact affine maps (1, R2, R3) -> (nu_0, nu_1, nu_2, EB1_tilde) on ANY IS I subset C_7^{ox n}
    nu0_c = [lam0 / 7, lam0 / 7, lam0 / 7]
    nu1_c = [(lam1 * 2) / 7, (lam1 * e1_2) / 7, (lam1 * e1_3) / 7]
    nu2_c = [(lam2 * 2) / 7, (lam2 * e1_3) / 7, (lam2 * e1_1) / 7]
    # fb1 = P_3 = (1/7)*(2*I + e1_3*A1 + e1_1*A2 + e1_2*A3)
    eb1_c = [Qc(2, 0, 0) / 7, e1_1 / 7, e1_2 / 7]

    # Exact identity 1: nu_0 + nu_1 + nu_2 == 1 identically in (1, R2, R3)
    for k in range(3):
        sm = nu0_c[k] + nu1_c[k] + nu2_c[k]
        assert sm == (Qc(1) if k == 0 else Qc(0)), f"nu sum mismatch at k={k}"

    # Exact identity 2: c_0*nu_0 + c_1*nu_1 + c_2*nu_2 - EB1_tilde == 0 identically (since u1*A1 = (lam-1)P_012 - P_3 = 0 on IS)
    c0 = (u1 * 2) / lam0
    c1 = (u1 * e1_1) / lam1
    c2 = (u1 * e1_2) / lam2
    for k in range(3):
        sm = c0 * nu0_c[k] + c1 * nu1_c[k] + c2 * nu2_c[k] - eb1_c[k]
        assert sm.is_zero(), f"mu identity mismatch at k={k}"

    # Verify nu_0[1] == 1 / th
    assert nu0_c[0] == th.inv() and nu0_c[1] == th.inv() and nu0_c[2] == th.inv()

    # Exact Lovasz apex (R2*, R3*) solving nu_1 = 0, nu_2 = 0
    det = e1_2 * e1_1 - e1_3 * e1_3
    r2_star = (e1_3 * 2 - e1_1 * 2) / det
    r3_star = (e1_2 * (-2) + e1_3 * 2) / det
    assert r2_star == Qc(-2, 2, 0)
    assert r3_star == Qc(0, 4, -2)
    assert (r2_star + r3_star) == (th - Qc(1))
    assert (r3_star / r2_star) == (Qc(1) - u1)
    assert (r3_star / r2_star) == u2.inv()
    # Evaluate all 4 invariants at apex
    eval_aff = lambda cs, r2, r3: cs[0] + cs[1] * r2 + cs[2] * r3
    assert eval_aff(nu0_c, r2_star, r3_star) == Qc(1)
    assert eval_aff(nu1_c, r2_star, r3_star).is_zero()
    assert eval_aff(nu2_c, r2_star, r3_star).is_zero()
    assert eval_aff(eb1_c, r2_star, r3_star) == c0

    # Other two vertices of the universal (R2, R3) triangle:
    # V_12: nu_0 = 0, nu_1 = 0 => R2 + R3 = -1, impossible since R2, R3 >= 0!
    # So the nonnegative quadrant intersected with nu_1 >= 0, nu_2 >= 0 is a bounded 4-gon:
    # V0 = (0, 0)
    # V_r2max_nu1 = intersect nu_1 = 0 with R3 = 0 => R2 = -2 / e1_2 = 2 * u2
    # V_r3max_nu1 = intersect nu_1 = 0 with R2 = 0 => R3 = -2 / e1_3 = 2 * u1
    # V_r2max_nu2 = intersect nu_2 = 0 with R3 = 0 => R2 = -2 / e1_3 = 2 * u1
    # V_r3max_nu2 = intersect nu_2 = 0 with R2 = 0 => R3 = -2 / e1_1
    r2_at_r3z_nu1 = Qc(-2) / e1_2  # 2*u2 = 4.494 (outside nu_2 >= 0!)
    r2_at_r3z_nu2 = Qc(-2) / e1_3  # 2*u1 = 1.109916 (active bound on R3 = 0!)
    r3_at_r2z_nu1 = Qc(-2) / e1_3  # 2*u1 = 1.109916 (active bound on R2 = 0!)
    r3_at_r2z_nu2 = Qc(-2) / e1_1  # negative since e1_1 > 0
    assert r2_at_r3z_nu1 == u2 * 2
    assert r2_at_r3z_nu2 == u1 * 2
    assert r3_at_r2z_nu1 == u1 * 2
    # Confirm V_2z = (2*u1, 0) has nu_1 > 0 and nu_2 = 0, and V_3z = (0, 2*u1) has nu_1 = 0 and nu_2 > 0
    assert eval_aff(nu1_c, u1 * 2, Qc(0)).to_interval()[0] > 0
    assert eval_aff(nu2_c, u1 * 2, Qc(0)).is_zero()
    assert eval_aff(nu1_c, Qc(0), u1 * 2).is_zero()
    assert eval_aff(nu2_c, Qc(0), u1 * 2).to_interval()[0] > 0

    # Check exact linear implication from nu_1 >= 0:
    # 2 + e1_2*R2 + e1_3*R3 >= 0  =>  R3 <= (-2 - e1_2*R2) / e1_3 = 2*u1 + (-e1_2/e1_3)*R2
    # Since e1_2 = -(1 - u1) and e1_3 = -1/u1, slope_nu1 = -e1_2/e1_3 = -u1*(1 - u1) = u1^2 - u1 < 0!
    slope_nu1 = -e1_2 / e1_3
    assert slope_nu1 == u1 * u1 - u1
    assert slope_nu1.to_interval()[1] < 0
    # So nu_1 >= 0 gives R3 <= 2*u1 + slope_nu1 * R2, hence
    # R2 + R3 <= 2*u1 + (1 + slope_nu1) * R2!
    # Check 1 + slope_nu1 = 1 - u1 + u1^2:
    one_plus_slope_nu1 = Qc(1) + slope_nu1
    assert one_plus_slope_nu1 == Qc(1) - u1 + u1 * u1
    assert one_plus_slope_nu1.to_interval()[0] > 0
    # Check at R2 = R2*: 2*u1 + one_plus_slope_nu1 * R2* == th - 1!
    assert (u1 * 2 + one_plus_slope_nu1 * r2_star) == (th - Qc(1))

    # Also check nu_2 >= 0 line: 2 + e1_3*R2 + e1_1*R3 >= 0 => R3 >= (-2 - e1_3*R2)/e1_1 = -2/e1_1 + (c/e1_1)*R2
    slope_nu2 = -e1_3 / e1_1
    intercept_nu2 = Qc(-2) / e1_1
    assert slope_nu2.to_interval()[0] > 0
    assert (intercept_nu2 + slope_nu2 * r2_star) == r3_star

    # Exact M82-CEIL apex truncation: EB1(R2, R3) = kap1 = (3 + u1)/7
    kap1 = (Qc(3) + u1) / 7
    def intersect_lines(a1: Qc, b1: Qc, c1r: Qc, a2: Qc, b2: Qc, c2r: Qc) -> tuple[Qc, Qc]:
        # a1*x + b1*y = c1r, a2*x + b2*y = c2r
        dd = a1 * b2 - a2 * b1
        return (c1r * b2 - c2r * b1) / dd, (a1 * c2r - a2 * c1r) / dd

    # Intersection of EB1 = kap1 with nu_1 = 0:
    t1_r2, t1_r3 = intersect_lines(eb1_c[1], eb1_c[2], kap1 - eb1_c[0], nu1_c[1], nu1_c[2], -nu1_c[0])
    # Intersection of EB1 = kap1 with nu_2 = 0:
    t2_r2, t2_r3 = intersect_lines(eb1_c[1], eb1_c[2], kap1 - eb1_c[0], nu2_c[1], nu2_c[2], -nu2_c[0])
    assert eval_aff(eb1_c, t1_r2, t1_r3) == kap1 and eval_aff(nu1_c, t1_r2, t1_r3).is_zero()
    assert eval_aff(eb1_c, t2_r2, t2_r3) == kap1 and eval_aff(nu2_c, t2_r2, t2_r3).is_zero()
    t1_nu0 = eval_aff(nu0_c, t1_r2, t1_r3)
    t2_nu0 = eval_aff(nu0_c, t2_r2, t2_r3)
    # Check exact M82-CEIL truncated upper bounds on R2 and nu_0 (max over vertices V0, V_2z, V_3z, T1, T2)
    assert t1_r2.to_interval()[0] > t2_r2.to_interval()[1]
    assert t1_nu0.to_interval()[0] > t2_nu0.to_interval()[1]
    # Note: Verify the 3rd edge (EB1 = kap1) cuts off the Lovasz apex strictly!
    assert (r2_star - t1_r2).to_interval()[0] > 0
    assert (Qc(1) - t1_nu0).to_interval()[0] > 0
    # Verify exact EB1(I_3_opt) = (3 + u1)/7 lies on the truncation edge!
    # At I_3_opt: q* = (u1/2, 0, 1 - u1, 0, u1/2, 0, 0)
    a_i3 = u1 / 2
    b_i3 = Qc(1) - u1
    z_i3 = a_i3 * a_i3 * 2 + b_i3 * b_i3
    r2_i3 = (a_i3 * b_i3 * 4) / z_i3
    r3_i3 = (a_i3 * a_i3 * 2) / z_i3
    assert eval_aff(eb1_c, r2_i3, r3_i3) == kap1
    assert eval_aff(nu1_c, r2_i3, r3_i3).to_interval()[0] > 0
    assert eval_aff(nu2_c, r2_i3, r3_i3).to_interval()[0] > 0

    # Exact zero-float Q(c) KKT certificate for unconstrained C_7^1 max R2(p) = 2 - u1 = 1 + 1/u2!
    # Support {0, 2, 4, 6}: q* = (1, 0, u2, 0, u2, 0, 1) / (2*(1 + u2))
    lam_r2_c7n1 = Qc(2) - u1
    assert lam_r2_c7n1 == Qc(1) + u2.inv()
    norm_q = (Qc(1) + u2) * 2
    q_r2 = [Qc(1) / norm_q, Qc(0), u2 / norm_q, Qc(0), u2 / norm_q, Qc(0), Qc(1) / norm_q]
    assert sum(q_r2, Qc(0)) == Qc(1)
    a2_q = [Qc(0)] * 7
    k_q = [Qc(0)] * 7
    res_q = [Qc(0)] * 7
    supp_r2_zero = 0
    off_r2_neg = 0
    all_kq_pos = True
    for x in range(7):
        a2_q[x] = q_r2[(x + 2) % 7] + q_r2[(x + 5) % 7]
        k_q[x] = q_r2[x] + u1 * (q_r2[(x + 1) % 7] + q_r2[(x + 6) % 7])
        res_q[x] = a2_q[x] - lam_r2_c7n1 * k_q[x]
        if k_q[x].to_interval()[0] <= 0:
            all_kq_pos = False
        if x in (0, 2, 4, 6):
            assert res_q[x].is_zero(), f"Nonzero on-support residual at x={x}"
            supp_r2_zero += 1
        else:
            assert res_q[x].to_interval()[1] < 0, f"Off-support residual not negative at x={x}"
            off_r2_neg += 1
    assert supp_r2_zero == 4 and off_r2_neg == 3 and all_kq_pos

    # Check exact Rayleigh quotient value on q_r2
    num_q = sum((q_r2[x] * a2_q[x] for x in range(7)), Qc(0))
    den_q = sum((q_r2[x] * k_q[x] for x in range(7)), Qc(0))
    assert (num_q / den_q) == lam_r2_c7n1

    # Check exact 3D tangent-space Hessian -(A2 - lam_r2_c7n1 * K_{u1}) on support {0, 2, 4, 6} is SPD in exact Qc!
    # Basis vectors in R^4 indexed by (0, 2, 4, 6) summing to 0:
    # e0 = (1, -1, 0, 0), e1 = (0, 1, -1, 0), e2 = (0, 0, 1, -1)
    supp_idx = [0, 2, 4, 6]
    basis = [
        [Qc(1), Qc(-1), Qc(0), Qc(0)],
        [Qc(0), Qc(1), Qc(-1), Qc(0)],
        [Qc(0), Qc(0), Qc(1), Qc(-1)],
    ]
    def circ_dist(a: int, b: int) -> int:
        d = abs(a - b)
        return min(d, 7 - d)
    M4 = [[Qc(0) for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4):
            dd = circ_dist(supp_idx[i], supp_idx[j])
            a2_ij = Qc(1) if dd == 2 else Qc(0)
            k_ij = Qc(1) if dd == 0 else (u1 if dd == 1 else Qc(0))
            M4[i][j] = lam_r2_c7n1 * k_ij - a2_ij
    H3 = [[Qc(0) for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            acc = Qc(0)
            for i in range(4):
                for j in range(4):
                    acc = acc + basis[a][i] * M4[i][j] * basis[b][j]
            H3[a][b] = acc
    hess_spd, hess_pivs = is_spd_cholesky_qc(H3)
    assert hess_spd, "3D tangent Hessian of C_7^1 unconstrained R2 maximizer not strictly PD!"

    # Also verify exact C_7^1 I_3 restricted max R2 = sqrt(2) at (1, sqrt(2), 1)/(2 + sqrt(2))
    # (Check algebraically via (2 + r^2)*sqrt(2) - 4*r = sqrt(2)*(r - sqrt(2))^2 >= 0!)
    s2 = math.sqrt(2.0)
    p_i3 = [1.0, 0.0, s2, 0.0, 1.0, 0.0, 0.0]
    sp = sum(p_i3)
    p_i3 = [x / sp for x in p_i3]
    r2_i3_max = sum(p_i3[i] * (p_i3[(i + 2) % 7] + p_i3[(i + 5) % 7]) for i in range(7)) / sum(p_i3[i] * p_i3[i] for i in range(7))
    assert abs(r2_i3_max - s2) < 1e-14

    # Check exact implication at R2 = 1.4694 (n=2 unconstrained max) and at R2 = 1.4182 (I_10 max)
    implied_nu0_at_r2 = lambda r2v: (1.0 + 2.0 * U1_C7 + (1.0 - U1_C7 + U1_C7 * U1_C7) * r2v) / VT_C7

    return {
        "field_cert": {"L_c": str(L_C_RAT), "U_c": str(U_C_RAT), "f_L_neg": True, "f_U_pos": True},
        "affine_map_qc": {
            "nu_0": [x.summary() for x in nu0_c],
            "nu_1": [x.summary() for x in nu1_c],
            "nu_2": [x.summary() for x in nu2_c],
            "EB1_tilde": [x.summary() for x in eb1_c],
        },
        "identities_exact_zero": {
            "nu_sum_eq_1": True,
            "c_nu_eq_0": True,
            "nu0_coeff_eq_inv_theta": True,
        },
        "lovasz_apex": {
            "R2_star": r2_star.summary(),
            "R3_star": r3_star.summary(),
            "R2_plus_R3_eq_theta_minus_1": True,
            "R3_over_R2_eq_1_minus_u1": True,
            "EB1_at_apex_eq_c0": c0.summary(),
        },
        "triangle_vertices_active": {
            "V0": [Qc(0).summary(), Qc(0).summary()],
            "V_2z_nu2": [r2_at_r3z_nu2.summary(), Qc(0).summary()],
            "V_3z_nu1": [Qc(0).summary(), r3_at_r2z_nu1.summary()],
            "nu1_edge_slope": slope_nu1.summary(),
            "nu2_edge_slope": slope_nu2.summary(),
            "nu2_edge_intercept": intercept_nu2.summary(),
            "one_plus_slope_nu1": one_plus_slope_nu1.summary(),
        },
        "m82_ceil_truncation": {
            "kap1": kap1.summary(),
            "T1_nu1_edge": {"R2": t1_r2.summary(), "R3": t1_r3.summary(), "nu_0": t1_nu0.summary()},
            "T2_nu2_edge": {"R2": t2_r2.summary(), "R3": t2_r3.summary(), "nu_0": t2_nu0.summary()},
            "I3_opt_point": {"R2": r2_i3.summary(), "R3": r3_i3.summary()},
            "R2_gap_cut_by_m82ceil": (r2_star - t1_r2).summary(),
            "nu0_gap_cut_by_m82ceil": (Qc(1) - t1_nu0).summary(),
        },
        "unconstrained_c7_n1_R2_kkt": {
            "R2_max_qc": lam_r2_c7n1.summary(),
            "q_star_support": [0, 2, 4, 6],
            "q_star_qc": [x.summary() for x in q_r2],
            "supp_zero_count": supp_r2_zero,
            "off_neg_count": off_r2_neg,
            "all_Kq_pos": all_kq_pos,
            "max_off_res_hi": max(float(res_q[x].to_interval()[1]) for x in (1, 3, 5)),
            "hessian_3d_spd": hess_spd,
            "hessian_3d_pivots": hess_pivs,
            "i3_max_R2_sqrt2": r2_i3_max,
        },
        "implication_preview": {
            "at_R2_uncon_n1": implied_nu0_at_r2(lam_r2_c7n1.to_float()),
            "at_R2_sqrt2": implied_nu0_at_r2(s2),
            "at_R2_apex": implied_nu0_at_r2(r2_star.to_float()),
        },
    }


# ================= C99 FUSED STENCIL ENGINE FOR Thm 84-1b =================

C_M84A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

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

static void step_1d_fused_a2(const double *gs, const double *hs, double *gd, double *hd,
                             int N, int q, int stride, double u1, const double *ctp, int is_init) {
    int blk = stride * q, nblk = N / blk;
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int k = 0; k < q; k++) {
            int i1 = (k + 1) % q, im1 = (k + q - 1) % q;
            int i2 = (k + 2) % q, im2 = (k + q - 2) % q;
            int i3 = (k + 3) % q, im3 = (k + q - 3) % q;
            const double *g0 = gs + base + k * stride;
            const double *g1 = gs + base + i1 * stride, *gm1 = gs + base + im1 * stride;
            const double *g2 = gs + base + i2 * stride, *gm2 = gs + base + im2 * stride;
            const double *g3 = gs + base + i3 * stride, *gm3 = gs + base + im3 * stride;
            double *og = gd + base + k * stride, *oh = hd + base + k * stride;
            double c2 = ctp[2], c3 = (q >= 7) ? ctp[3] : 0.0;
            if (is_init) {
                for (int r = 0; r < stride; r++) {
                    og[r] = g0[r] + u1 * (g1[r] + gm1[r]);
                    double av = c2 * (g2[r] + gm2[r]);
                    if (q >= 7) av += c3 * (g3[r] + gm3[r]);
                    oh[r] = av;
                }
            } else {
                const double *h0 = hs + base + k * stride;
                const double *h1 = hs + base + i1 * stride, *hm1 = hs + base + im1 * stride;
                for (int r = 0; r < stride; r++) {
                    og[r] = g0[r] + u1 * (g1[r] + gm1[r]);
                    double av = c2 * (g2[r] + gm2[r]);
                    if (q >= 7) av += c3 * (g3[r] + gm3[r]);
                    oh[r] = (h0[r] + u1 * (h1[r] + hm1[r])) + av;
                }
            }
        }
    }
}

static void apply_fused_a2(const double *p, double *gs, double *hs, double *b1, double *b2,
                           int q, int n, int N, double u1, const double *ctp) {
    double *g0 = (n % 2 == 1) ? gs : b1, *h0 = (n % 2 == 1) ? hs : b2;
    step_1d_fused_a2(p, p, g0, h0, N, q, 1, u1, ctp, 1);
    const double *gc = g0, *hc = h0;
    double *gd = (gc == gs) ? b1 : gs, *hd = (hc == hs) ? b2 : hs;
    int st = q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused_a2(gc, hc, gd, hd, N, q, st, u1, ctp, 0);
        gc = gd; hc = hd; gd = (gc == gs) ? b1 : gs; hd = (hc == hs) ? b2 : hs; st *= q;
    }
}

void m84a_eval_lin_r(int q, int n, double u1, const double *ctp, const double *p, double *out_v /* [2]: val, Z */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    apply_fused_a2(p, gs, hs, b1, b2, q, n, N, u1, ctp);
    double fs = 0.0, ph = 0.0;
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    out_v[0] = (fs > 1e-300) ? (ph / ((double)n * fs)) : 0.0;
    out_v[1] = fs;
    free(gs); free(hs); free(b1); free(b2);
}

void m84a_max_lin_r(int q, int n, double u1, const double *ctp, const int8_t *mask,
                    int max_it, double *p, double *out_v /* [2]: best_val, Z */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *grad = (double *)malloc((size_t)N * sizeof(double));
    double *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double));
    double *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double));
    double *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    int M = 0;
    if (mask) { for (int i = 0; i < N; i++) if (mask[i]) M++; }
    double *pm = mask ? (double *)malloc((size_t)M * sizeof(double)) : NULL;
    double *ym = mask ? (double *)malloc((size_t)M * sizeof(double)) : NULL;

    apply_fused_a2(p, gs, hs, b1, b2, q, n, N, u1, ctp);
    double fs = 0.0, ph = 0.0;
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double rv = ph / ((double)n * fs);
    double c1 = 2.0 / ((double)n * fs), nr = (double)n * rv;
    for (int i = 0; i < N; i++) grad[i] = -c1 * (hs[i] - nr * gs[i]);
    double alpha = 0.25;

    for (int it = 0; it < max_it; it++) {
        double pg = 0.0, rk = -1e30, rs = 0.0;
        for (int i = 0; i < N; i++) {
            if (mask && !mask[i]) continue;
            pg += p[i] * grad[i];
        }
        for (int i = 0; i < N; i++) {
            if (mask && !mask[i]) continue;
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= 1e-11) break;
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 16; bt++) {
            if (!mask) {
                for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                proj_simplex(N, y, pt, sv, svt, scand);
            } else {
                int w = 0;
                for (int i = 0; i < N; i++) if (mask[i]) ym[w++] = p[i] - a_try * grad[i];
                proj_simplex(M, ym, pm, sv, svt, scand);
                w = 0;
                for (int i = 0; i < N; i++) pt[i] = mask[i] ? pm[w++] : 0.0;
            }
            double gd = 0.0;
            for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
            apply_fused_a2(pt, gs, hs, b1, b2, q, n, N, u1, ctp);
            double fst = 0.0, pht = 0.0;
            for (int i = 0; i < N; i++) { fst += pt[i] * gs[i]; pht += pt[i] * hs[i]; }
            double rvt = (fst > 1e-300) ? (pht / ((double)n * fst)) : -1e300;
            if (-rvt <= -rv + 1e-4 * gd || rvt > rv + 1e-15) {
                double c1t = 2.0 / ((double)n * fst), nrt = (double)n * rvt;
                for (int i = 0; i < N; i++) gt[i] = -c1t * (hs[i] - nrt * gs[i]);
                memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                rv = rvt; fs = fst;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                for (int i = 0; i < N; i++) {
                    if (mask && !mask[i]) continue;
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) {
                    alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                    if (alpha > 1e2) alpha = 1e2;
                    if (alpha < 1e-9) alpha = 1e-9;
                } else alpha = fmin(1e2, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    out_v[0] = rv; out_v[1] = fs;
    if (pm) free(pm);
    if (ym) free(ym);
    free(gs); free(hs); free(b1); free(b2);
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m84a_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m84a_engine.c"
    so_path = tmp_dir / "m84a_engine.so"
    c_path.write_text(C_M84A_SRC, encoding="utf-8")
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
    bp = ctypes.POINTER(ctypes.c_int8)
    lib.m84a_eval_lin_r.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, dp, dp, dp]
    lib.m84a_max_lin_r.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, dp, bp, ctypes.c_int, dp, dp]
    return lib


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    out = np.empty(len(a) * len(b), dtype=np.float64)
    nb = len(b)
    for i in range(len(a)):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def make_mask(pts, q: int, n: int) -> np.ndarray:
    mk = np.zeros(q ** n, dtype=np.int8)
    for pt in pts:
        ix = 0
        for coord in pt:
            ix = ix * q + int(coord)
        mk[ix] = 1
    return mk


def load_seed_txt(path: Path) -> list[list[int]]:
    return [
        [int(x) for x in ln.split()]
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]


def c7_invariants_from_r(r2: float, r3: float) -> dict:
    e1_1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    e1_2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    e1_3 = -C_VAL
    lam0 = 1.0 + 2.0 * U1_C7
    lam1 = 1.0 + U1_C7 * e1_1
    lam2 = 1.0 + U1_C7 * e1_2
    return {
        "R2": r2,
        "R3": r3,
        "nu_0": (lam0 / 7.0) * (1.0 + r2 + r3),
        "nu_1": (lam1 / 7.0) * (2.0 + e1_2 * r2 + e1_3 * r3),
        "nu_2": (lam2 / 7.0) * (2.0 + e1_3 * r2 + e1_1 * r3),
        "EB1_tilde": (2.0 + e1_1 * r2 + e1_2 * r3) / 7.0,
    }


def cycle_lovasz_apex_r2(q: int) -> dict:
    """Compute Lovasz apex (R_2*, R_3*, ..., R_h*) for odd cycle C_q by solving nu_m = 0 for m=1..h-1."""
    h = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    # System for d in 2..h: sum_{d=2}^h 2*cos(2*pi*m*d/q) * R_d = -2 for m = 1..h-1
    sz = h - 1
    A = [[2.0 * math.cos(2.0 * math.pi * m * (d + 2) / q) for d in range(sz)] for m in range(1, h)]
    b = [Fraction(-2)] * sz
    # Pure float Gaussian elimination (small sz <= 4)
    M = [[A[i][j] for j in range(sz)] + [-2.0] for i in range(sz)]
    for col in range(sz):
        piv = max(range(col, sz), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, sz + 1):
            M[col][j] /= pv
        for r in range(sz):
            if r != col:
                fc = M[r][col]
                for j in range(col, sz + 1):
                    M[r][j] -= fc * M[col][j]
    rs = [M[i][sz] for i in range(sz)]
    assert abs(sum(rs) - (vt - 1.0)) < 1e-12
    return {
        "q": q, "u1": u1, "vartheta": vt,
        "R2_star": rs[0],
        "R_star_all": {str(d + 2): rs[d] for d in range(sz)},
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m84a] AST check: {ast_info}", flush=True)

    thm1a = prove_thm84_1a()
    print(
        f"[m84a] Thm 84-1a EXACT Qc PASS: R2*={thm1a['lovasz_apex']['R2_star']['float']:.10f} "
        f"R3*={thm1a['lovasz_apex']['R3_star']['float']:.10f} | "
        f"M82-CEIL T1: R2={thm1a['m82_ceil_truncation']['T1_nu1_edge']['R2']['float']:.6f}, "
        f"nu0={thm1a['m82_ceil_truncation']['T1_nu1_edge']['nu_0']['float']:.6f} | "
        f"C7^1 uncon R2={thm1a['unconstrained_c7_n1_R2_kkt']['R2_max_qc']['float']:.10f} (4/4==0, 3/3<0, Hessian SPD={thm1a['unconstrained_c7_n1_R2_kkt']['hessian_3d_spd']})",
        flush=True,
    )

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    bp = ctypes.POINTER(ctypes.c_int8)
    null_bp = ctypes.cast(0, bp)
    c_arr = lambda vals: np.ascontiguousarray(vals, dtype=np.float64)

    def eval_r(p: np.ndarray, q: int, n: int, u1: float, ctp: list[float]) -> float:
        ov = np.zeros(2, dtype=np.float64)
        lib.m84a_eval_lin_r(q, n, u1, c_arr(ctp).ctypes.data_as(dp), np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0])

    def opt_r(p0: np.ndarray, q: int, n: int, u1: float, ctp: list[float], mask: np.ndarray | None, max_it: int) -> tuple[float, np.ndarray]:
        p = np.ascontiguousarray(p0.copy(), dtype=np.float64)
        p /= float(np.sum(p))
        ov = np.zeros(2, dtype=np.float64)
        mp = null_bp if mask is None else np.ascontiguousarray(mask, dtype=np.int8).ctypes.data_as(bp)
        lib.m84a_max_lin_r(q, n, u1, c_arr(ctp).ctypes.data_as(dp), mp, max_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), p

    try:
        c_r2 = [0.0, 0.0, 1.0, 0.0]
        c_r3 = [0.0, 0.0, 0.0, 1.0]
        # Verify exact C_7^1 unconstrained R2 against C99 engine
        u2_f = U2_C7
        q1_star = np.array([1.0, 0.0, u2_f, 0.0, u2_f, 0.0, 1.0], dtype=np.float64)
        q1_star /= float(np.sum(q1_star))
        r2_check = eval_r(q1_star, 7, 1, U1_C7, c_r2)
        assert abs(r2_check - (2.0 - U1_C7)) < 1e-14

        # Verify C_5^2 I_5 calibration compass
        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]
        mk_i5 = make_mask(pts_i5, 5, 2)
        p_i5 = mk_i5.astype(np.float64) / float(np.sum(mk_i5))
        r2_c5_i5 = eval_r(p_i5, 5, 2, U1_C5, c_r2)
        r2_c5_star = VT_C5 - 1.0
        assert abs(r2_c5_i5 - r2_c5_star) < 1e-14

        if args.selftest:
            print(f"[m84a] Self-test PASS: r2_c7n1_err={abs(r2_check - (2.0 - U1_C7)):.1e}, C5_I5_R2={r2_c5_i5:.12f} (apex={r2_c5_star:.12f})", flush=True)
            return

        # ---------- Thm 84-1b Part 1: Odd-Cycle Unconstrained R2 Jump Dichotomy ----------
        rng = np.random.default_rng(20261226)
        odd_rows = []
        for q in (5, 7, 9, 11):
            apex = cycle_lovasz_apex_r2(q)
            u1 = apex["u1"]
            # n = 1 unconstrained max R2 (60 random starts)
            best1 = -1e300
            best_p1 = None
            for t in range(60):
                p0 = rng.random(q) + 0.05
                v, pv = opt_r(p0, q, 1, u1, c_r2, None, 1500)
                if v > best1:
                    best1 = v; best_p1 = pv
            if q == 7:
                v_ex, p_ex = opt_r(q1_star, 7, 1, u1, c_r2, None, 500)
                if v_ex > best1:
                    best1 = v_ex; best_p1 = p_ex
            assert best_p1 is not None
            # n = 2 unconstrained max R2 (120 starts including tensor seed q1^ox2)
            best2 = -1e300
            beats_n1 = 0
            tensor_seed = prod_vec(best_p1, best_p1)
            vt_seed, _ = opt_r(tensor_seed, q, 2, u1, c_r2, None, 1200)
            best2 = max(best2, vt_seed)
            for t in range(120):
                p0 = rng.random(q * q) + 0.02
                v, _ = opt_r(p0, q, 2, u1, c_r2, None, 900)
                if v > best1 + 1e-7:
                    beats_n1 += 1
                if v > best2:
                    best2 = v
            row = {
                "q": q,
                "u1": u1,
                "vartheta": apex["vartheta"],
                "R2_star_apex": apex["R2_star"],
                "R_star_all": apex["R_star_all"],
                "n1_uncon_max_R2": best1,
                "n1_gap_below_apex": apex["R2_star"] - best1,
                "n2_uncon_max_R2": best2,
                "n2_jump": best2 - best1,
                "n2_gap_below_apex": apex["R2_star"] - best2,
                "n2_rand_beats_n1": beats_n1,
                "n2_rand_total": 120,
                "n1_supp_size": int(np.sum(best_p1 > 1e-6)),
            }
            odd_rows.append(row)
            print(
                f"[m84a] 84-1b odd C_{q:2d}: apex={row['R2_star_apex']:.6f} | n1={best1:.6f} -> n2={best2:.6f} "
                f"(jump={row['n2_jump']:+.6f}, gap={row['n2_gap_below_apex']:+.6f}, beats={beats_n1}/120)",
                flush=True,
            )

        # ---------- Thm 84-1b Part 2: 2D Reachable (R2, R3) Frontier on C_7^{1..4} IS ----------
        pts_i3 = [[0], [2], [4]]
        pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
        pts_i33 = load_seed_txt(SEED_D3)
        pts_i108 = load_seed_txt(SEED_D4)
        e1_1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
        e1_2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
        kap1_f = (3.0 + U1_C7) / 7.0

        frontier_rows = []
        n_angles = 24
        for label, pts, n in [
            ("C7_1_I3", pts_i3, 1),
            ("C7_2_I10", pts_i10, 2),
            ("C7_3_I33", pts_i33, 3),
            ("C7_4_I108", pts_i108, 4),
        ]:
            mk = make_mask(pts, 7, n)
            M = len(pts)
            p_unif = mk.astype(np.float64) / float(M)
            ur2 = eval_r(p_unif, 7, n, U1_C7, c_r2)
            ur3 = eval_r(p_unif, 7, n, U1_C7, c_r3)
            uinv = c7_invariants_from_r(ur2, ur3)
            pts_2d = []
            max_r2 = -1e300; max_r3 = -1e300; max_nu0 = -1e300; max_eb1 = -1e300
            min_nu1 = 1e300; min_nu2 = 1e300
            all_inside = True
            all_below_m82 = True
            for k in range(n_angles):
                th = 2.0 * math.pi * k / float(n_angles)
                ct, st = math.cos(th), math.sin(th)
                ctp = [0.0, 0.0, ct, st]
                # Best across uniform + 4 random IS starts
                best_obj = -1e300
                best_p = p_unif
                for trial in range(5):
                    if trial == 0:
                        p0 = p_unif.copy()
                    else:
                        rv = rng.random(len(p_unif)) + 0.05
                        p0 = rv * mk.astype(np.float64)
                    obj, pv = opt_r(p0, 7, n, U1_C7, ctp, mk, 450 if n <= 3 else 260)
                    if obj > best_obj:
                        best_obj = obj; best_p = pv
                r2v = eval_r(best_p, 7, n, U1_C7, c_r2)
                r3v = eval_r(best_p, 7, n, U1_C7, c_r3)
                inv = c7_invariants_from_r(r2v, r3v)
                if inv["nu_0"] > 1.0 + 1e-10 or inv["nu_1"] < -1e-10 or inv["nu_2"] < -1e-10:
                    all_inside = False
                if inv["EB1_tilde"] > kap1_f + 1e-10:
                    all_below_m82 = False
                max_r2 = max(max_r2, r2v)
                max_r3 = max(max_r3, r3v)
                max_nu0 = max(max_nu0, inv["nu_0"])
                max_eb1 = max(max_eb1, inv["EB1_tilde"])
                min_nu1 = min(min_nu1, inv["nu_1"])
                min_nu2 = min(min_nu2, inv["nu_2"])
                pts_2d.append({"angle_deg": round(math.degrees(th), 1), **inv})
            # Also explicitly hit exact EB1 direction (e1_1, e1_2) and nu_0 direction (1, 1)
            for tag, ctp in [("exact_max_nu0", [0.0, 0.0, 1.0, 1.0]), ("exact_max_EB1", [0.0, 0.0, e1_1, e1_2])]:
                best_obj = -1e300; best_p = p_unif
                for trial in range(6):
                    p0 = p_unif.copy() if trial == 0 else (rng.random(len(p_unif)) + 0.05) * mk.astype(np.float64)
                    obj, pv = opt_r(p0, 7, n, U1_C7, ctp, mk, 500 if n <= 3 else 300)
                    if obj > best_obj:
                        best_obj = obj; best_p = pv
                r2v = eval_r(best_p, 7, n, U1_C7, c_r2)
                r3v = eval_r(best_p, 7, n, U1_C7, c_r3)
                inv = c7_invariants_from_r(r2v, r3v)
                if inv["EB1_tilde"] > kap1_f + 1e-10:
                    all_below_m82 = False
                max_r2 = max(max_r2, r2v); max_r3 = max(max_r3, r3v)
                max_nu0 = max(max_nu0, inv["nu_0"]); max_eb1 = max(max_eb1, inv["EB1_tilde"])
                min_nu1 = min(min_nu1, inv["nu_1"]); min_nu2 = min(min_nu2, inv["nu_2"])
                pts_2d.append({"tag": tag, **inv})

            row = {
                "label": label, "n": n, "M": M,
                "unif": uinv,
                "max_R2": max_r2, "max_R3": max_r3,
                "max_nu_0": max_nu0, "max_EB1_tilde": max_eb1,
                "min_nu_1": min_nu1, "min_nu_2": min_nu2,
                "all_inside_triangle": all_inside,
                "all_below_m82ceil": all_below_m82,
                "frontier_samples": pts_2d,
            }
            frontier_rows.append(row)
            print(
                f"[m84a] 84-1b frontier {label:10s}: max_R2={max_r2:.6f} max_R3={max_r3:.6f} "
                f"max_nu0={max_nu0:.6f} max_EB1={max_eb1:.6f} inside={all_inside} below_m82={all_below_m82}",
                flush=True,
            )

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "c5_compass": {
                "C5_2_I5_R2": r2_c5_i5,
                "C5_R2_star": r2_c5_star,
                "err": abs(r2_c5_i5 - r2_c5_star),
            },
            "thm84_1a_exact_qc_triangle_and_kkt": thm1a,
            "thm84_1b_odd_cycle_uncon_R2_jump": odd_rows,
            "thm84_1b_c7_2d_frontier": frontier_rows,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m84a] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
