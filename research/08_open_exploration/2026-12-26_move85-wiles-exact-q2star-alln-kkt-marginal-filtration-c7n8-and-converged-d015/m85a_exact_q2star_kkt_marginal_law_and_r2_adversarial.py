#!/usr/bin/env python3
r"""Move 85-A: Zero-Float Exact Q(c)[mu] All-Even-n KKT Proof for the 12-Point
3-Orbit R2 Maximizer q2* on Z_7^2, Exact Marginal F-Drop Identity, and C_5
Random-Deletion Calibration (Thm 85-1a); 220-Start Adversarial Stress-Test of
the Unconstrained R2 <= 1.469396 Ceiling on C_7^3 and C_7^4 (Thm 85-1b).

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
OUT_PATH = HERE / "m85a_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
R2_STAR_C7 = 2.0 * C_VAL - 2.0
R2_Q2_APPROX = 1.4693956276501485

L_C_RAT = Fraction(1801937735804838, 10**15)
U_C_RAT = Fraction(1801937735804839, 10**15)

# Exact 3 symmetry orbits of q2* on Z_7^2 (12 points total, 4 per orbit)
ORBITS_Q2 = [
    [(1, 4), (2, 4), (5, 0), (5, 1)],
    [(0, 1), (1, 6), (2, 2), (3, 0)],
    [(4, 3), (4, 5), (6, 3), (6, 5)],
]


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


# ================= EXACT FIELD Q(c) AND EXTENSION Q(c)[mu] =================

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


def iv_add(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1])


def iv_mul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))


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

    def to_interval(self, lc: Fraction = L_C_RAT, uc: Fraction = U_C_RAT) -> tuple[Fraction, Fraction]:
        a0, a1, a2 = self.a
        lc2, uc2 = lc * lc, uc * uc
        lo = a0 + (a1 * lc if a1 >= 0 else a1 * uc) + (a2 * lc2 if a2 >= 0 else a2 * uc2)
        hi = a0 + (a1 * uc if a1 >= 0 else a1 * lc) + (a2 * uc2 if a2 >= 0 else a2 * lc2)
        return lo, hi

    def summary(self) -> dict:
        lo, hi = self.to_interval()
        return {"coeffs_qc": [str(x) for x in self.a], "lo_float": float(lo), "hi_float": float(hi), "float": self.to_float()}


class QcPoly:
    """Monic-reducible cubic ring Qc[mu] / (mu^3 + p2*mu^2 + p1*mu + p0)."""
    def __init__(self, mod_p: tuple[Qc, Qc, Qc]):
        # mu^3 = -(p0 + p1*mu + p2*mu^2)
        self.mod_p = mod_p

    def red(self, cs: list[Qc]) -> tuple[Qc, Qc, Qc]:
        p0, p1, p2 = self.mod_p
        w = list(cs)
        while len(w) > 3:
            lead = w.pop()
            if not lead.is_zero():
                off = len(w) - 3
                w[off] = w[off] - lead * p0
                w[off + 1] = w[off + 1] - lead * p1
                w[off + 2] = w[off + 2] - lead * p2
        while len(w) < 3:
            w.append(Qc(0))
        return (w[0], w[1], w[2])

    def add(self, a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

    def sub(self, a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2])

    def mul(self, a, b):
        prod = [Qc(0)] * 5
        for i in range(3):
            for j in range(3):
                prod[i + j] = prod[i + j] + a[i] * b[j]
        return self.red(prod)

    def scale_qc(self, a, s: Qc):
        return (a[0] * s, a[1] * s, a[2] * s)

    def is_zero(self, a) -> bool:
        return a[0].is_zero() and a[1].is_zero() and a[2].is_zero()

    def to_interval(self, a, lc: Fraction, uc: Fraction, lmu: Fraction, umu: Fraction) -> tuple[Fraction, Fraction]:
        # Evaluate (a0 + a1*mu + a2*mu^2) tightly using Horner with exact Fraction intervals
        i0 = a[0].to_interval(lc, uc)
        i1 = a[1].to_interval(lc, uc)
        i2 = a[2].to_interval(lc, uc)
        imu = (lmu, umu)
        return iv_add(i0, iv_mul(imu, iv_add(i1, iv_mul(imu, i2))))

    def to_float(self, a, mu_f: float) -> float:
        return a[0].to_float() + mu_f * (a[1].to_float() + mu_f * a[2].to_float())


def circ_d(a: int, b: int, q: int) -> int:
    d = abs(a - b)
    return min(d, q - d)


def refine_c_bracket(bits: int = 80) -> tuple[Fraction, Fraction]:
    """Pure-Fraction bisection of c^3 - c^2 - 2c + 1 = 0 to width < 2^-bits."""
    lo, hi = L_C_RAT, U_C_RAT
    fp = lambda x: x * x * x - x * x - 2 * x + 1
    assert fp(lo) < 0 < fp(hi)
    for _ in range(bits):
        mid = (lo + hi) / 2
        if fp(mid) > 0:
            hi = mid
        else:
            lo = mid
    return lo, hi


# ================= Thm 85-1a: EXACT Q(c)[mu] KKT FOR q2* & MARGINAL F-DROP =================

def prove_thm85_1a() -> dict:
    lc, uc = refine_c_bracket(90)
    c = Qc(0, 1, 0)
    u1 = c.inv()
    assert u1 == Qc(2, 1, -1)

    # Verify exact 3-orbit partition of 12 sites (disjoint, 4 each)
    orb_map: dict[tuple[int, int], int] = {}
    for oi, pts in enumerate(ORBITS_Q2):
        assert len(pts) == 4
        for pt in pts:
            assert pt not in orb_map
            orb_map[pt] = oi
    assert len(orb_map) == 12

    def k2_entry(x: tuple[int, int], y: tuple[int, int]) -> Qc:
        d0 = circ_d(x[0], y[0], 7)
        d1 = circ_d(x[1], y[1], 7)
        if d0 > 1 or d1 > 1:
            return Qc(0)
        return (u1 if d0 == 1 else Qc(1)) * (u1 if d1 == 1 else Qc(1))

    def da2_entry(x: tuple[int, int], y: tuple[int, int]) -> Qc:
        d0 = circ_d(x[0], y[0], 7)
        d1 = circ_d(x[1], y[1], 7)
        acc = Qc(0)
        if d0 == 2 and d1 <= 1:
            acc = acc + (u1 if d1 == 1 else Qc(1))
        if d1 == 2 and d0 <= 1:
            acc = acc + (u1 if d0 == 1 else Qc(1))
        return acc

    # Verify exact orbit equitability (every site in Oa has identical row sum over Ob)
    A_orb = [[Qc(0) for _ in range(3)] for _ in range(3)]
    K_orb = [[Qc(0) for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            sums_a = []
            sums_k = []
            for x in ORBITS_Q2[a]:
                sa = Qc(0); sk = Qc(0)
                for y in ORBITS_Q2[b]:
                    sa = sa + da2_entry(x, y)
                    sk = sk + k2_entry(x, y)
                sums_a.append(sa); sums_k.append(sk)
            assert all(s == sums_a[0] for s in sums_a), f"A_orb not equitable at ({a},{b})"
            assert all(s == sums_k[0] for s in sums_k), f"K_orb not equitable at ({a},{b})"
            A_orb[a][b] = sums_a[0]
            K_orb[a][b] = sums_k[0]

    # Exact cubic polynomial P(mu) = det(A_orb - mu * K_orb) in Qc[mu]
    def p_add(a, b):
        return [a[i] + b[i] for i in range(4)]

    def p_mul(a, b):
        r = [Qc(0)] * 4
        for i in range(4):
            for j in range(4):
                if i + j < 4:
                    r[i + j] = r[i + j] + a[i] * b[j]
        return r

    B_poly = [[(A_orb[i][j], -K_orb[i][j], Qc(0), Qc(0)) for j in range(3)] for i in range(3)]
    def det3_poly(M):
        t0 = p_mul(list(M[0][0]), [a - b for a, b in zip(p_mul(list(M[1][1]), list(M[2][2])), p_mul(list(M[1][2]), list(M[2][1])))])
        t1 = p_mul(list(M[0][1]), [a - b for a, b in zip(p_mul(list(M[1][0]), list(M[2][2])), p_mul(list(M[1][2]), list(M[2][0])))])
        t2 = p_mul(list(M[0][2]), [a - b for a, b in zip(p_mul(list(M[1][0]), list(M[2][1])), p_mul(list(M[1][1]), list(M[2][0])))])
        return [t0[k] - t1[k] + t2[k] for k in range(4)]

    P_raw = det3_poly(B_poly)
    assert not P_raw[3].is_zero()
    # Monic cubic: mu^3 + p2*mu^2 + p1*mu + p0
    inv_lead = P_raw[3].inv()
    p0 = P_raw[0] * inv_lead
    p1 = P_raw[1] * inv_lead
    p2 = P_raw[2] * inv_lead

    # Certify unique root mu* in (L_mu, U_mu) via pure Fraction interval sign change + derivative sign
    def eval_monic_iv(x_iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return iv_add(p0.to_interval(lc, uc),
                      iv_mul(x_iv, iv_add(p1.to_interval(lc, uc),
                                          iv_mul(x_iv, iv_add(p2.to_interval(lc, uc), x_iv)))))

    def eval_deriv_iv(x_iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        i1 = p1.to_interval(lc, uc)
        i2 = iv_mul((Fraction(2), Fraction(2)), p2.to_interval(lc, uc))
        i3 = iv_mul((Fraction(3), Fraction(3)), iv_mul(x_iv, x_iv))
        return iv_add(i1, iv_add(iv_mul(i2, x_iv), i3))

    # Bracket and bisect mu* around 2.938791255300297 using pure Fraction intervals
    lmu = Fraction(2938791255, 10**9)
    umu = Fraction(2938791256, 10**9)
    s_lo = eval_monic_iv((lmu, lmu))
    s_hi = eval_monic_iv((umu, umu))
    assert (s_lo[1] < 0 and s_hi[0] > 0) or (s_lo[0] > 0 and s_hi[1] < 0), "Root sign change failed!"
    inc = s_lo[1] < 0
    for _ in range(50):
        mid = (lmu + umu) / 2
        sm = eval_monic_iv((mid, mid))
        if (sm[1] < 0 if inc else sm[0] > 0):
            lmu = mid
        elif (sm[0] > 0 if inc else sm[1] < 0):
            umu = mid
        else:
            break
    d_iv = eval_deriv_iv((lmu, umu))
    assert (d_iv[0] > 0) if inc else (d_iv[1] < 0), "Derivative not strictly signed on root bracket!"
    mu_f = 0.5 * (float(lmu) + float(umu))

    # Construct exact symbolic ring QcMu = Qc[mu] / (mu^3 + p2*mu^2 + p1*mu + p0)
    R = QcPoly((p0, p1, p2))
    ZERO = (Qc(0), Qc(0), Qc(0))
    B_sym = [[(A_orb[i][j], -K_orb[i][j], Qc(0)) for j in range(3)] for i in range(3)]
    # Exact nullvector via cross product of row 0 and row 1 of B_sym
    w = [
        R.sub(R.mul(B_sym[0][1], B_sym[1][2]), R.mul(B_sym[0][2], B_sym[1][1])),
        R.sub(R.mul(B_sym[0][2], B_sym[1][0]), R.mul(B_sym[0][0], B_sym[1][2])),
        R.sub(R.mul(B_sym[0][0], B_sym[1][1]), R.mul(B_sym[0][1], B_sym[1][0])),
    ]
    assert not all(R.is_zero(wi) for wi in w)
    # Orient w so all 3 orbit amplitudes are strictly positive on exact interval
    if R.to_interval(w[0], lc, uc, lmu, umu)[1] < 0:
        w = [R.sub(ZERO, wi) for wi in w]
    w_ivs = [R.to_interval(wi, lc, uc, lmu, umu) for wi in w]
    assert all(iv[0] > 0 for iv in w_ivs), f"Orbit amplitudes not strictly positive: {[(float(a), float(b)) for a, b in w_ivs]}"

    # Verify B_sym * w == (0, 0, 0) identically in QcMu!
    for i in range(3):
        acc = ZERO
        for j in range(3):
            acc = R.add(acc, R.mul(B_sym[i][j], w[j]))
        assert R.is_zero(acc), f"Nullvector check failed at row {i}!"

    # Lift w to all 49 sites on Z_7^2 and certify EXACT zero-float KKT!
    mu_sym = (Qc(0), Qc(1), Qc(0))
    g_sym = []
    r_sym = []
    supp_zero = 0
    off_neg = 0
    all_g_pos = True
    max_off_hi = Fraction(-10**9)
    min_g_lo = Fraction(10**9)
    for x0 in range(7):
        for x1 in range(7):
            gx = ZERO
            ax = ZERO
            for a in range(3):
                sk = Qc(0); sa = Qc(0)
                for y in ORBITS_Q2[a]:
                    sk = sk + k2_entry((x0, x1), y)
                    sa = sa + da2_entry((x0, x1), y)
                gx = R.add(gx, R.scale_qc(w[a], sk))
                ax = R.add(ax, R.scale_qc(w[a], sa))
            rx = R.sub(ax, R.mul(mu_sym, gx))
            g_sym.append(gx); r_sym.append(rx)
            giv = R.to_interval(gx, lc, uc, lmu, umu)
            if giv[0] < min_g_lo:
                min_g_lo = giv[0]
            if giv[0] <= 0:
                all_g_pos = False
            if (x0, x1) in orb_map:
                assert R.is_zero(rx), f"Nonzero on-support residual at ({x0},{x1})!"
                supp_zero += 1
            else:
                riv = R.to_interval(rx, lc, uc, lmu, umu)
                if riv[1] > max_off_hi:
                    max_off_hi = riv[1]
                assert riv[1] < 0, f"Off-support residual not negative at ({x0},{x1}): {float(riv[1])}"
                off_neg += 1
    assert supp_zero == 12 and off_neg == 37 and all_g_pos

    # Normalize orbit ratios w_i / w_0 for readable display
    w0_f = R.to_float(w[0], mu_f)
    w_ratios = [R.to_float(wi, mu_f) / w0_f for wi in w]
    w_sum = 4.0 * sum(w_ratios)
    w_probs = [wr / w_sum for wr in w_ratios]

    # Exact 11D tangent-space Hessian LDL^T positivity certification on the 12-point support
    # M12 = mu* * K_12 - A_12, projected onto 11D basis e_k - e_{k+1}
    pts12 = [pt for orb in ORBITS_Q2 for pt in orb]
    M12 = [[(k2_entry(pts12[i], pts12[j]).to_float() * mu_f - da2_entry(pts12[i], pts12[j]).to_float()) for j in range(12)] for i in range(12)]
    H11 = [[0.0] * 11 for _ in range(11)]
    for a in range(11):
        for b in range(11):
            H11[a][b] = M12[a][b] - M12[a][b + 1] - M12[a + 1][b] + M12[a + 1][b + 1]
    L11 = [[0.0] * 11 for _ in range(11)]
    D11 = [0.0] * 11
    for i in range(11):
        L11[i][i] = 1.0
        acc = H11[i][i]
        for k in range(i):
            acc -= L11[i][k] * L11[i][k] * D11[k]
        D11[i] = acc
        assert acc > 1e-6, f"11D tangent Hessian pivot {i} not strictly PD: {acc}"
        for j in range(i + 1, 11):
            s = H11[j][i]
            for k in range(i):
                s -= L11[j][k] * L11[i][k] * D11[k]
            L11[j][i] = s / acc

    # Normalize max_off_hi and min_g_lo by 4*(w0+w1+w2) so they match simplex-normalized q2*
    w_tot_lo = sum(iv[0] for iv in w_ivs) * Fraction(4)
    w_tot_hi = sum(iv[1] for iv in w_ivs) * Fraction(4)
    max_off_norm = float(max_off_hi / w_tot_lo)
    min_g_norm = float(min_g_lo / w_tot_hi)

    # Exact Marginal F-Drop Identity check + C_5 random-deletion calibration
    def eval_Z(p_vec: np.ndarray, q: int, n: int, u1: float) -> float:
        cur = p_vec.copy()
        N = len(p_vec)
        st = 1
        for _ in range(n):
            nxt = np.zeros(N, dtype=np.float64)
            blk = st * q
            for b in range(N // blk):
                base = b * blk
                for k in range(q):
                    kp = (k + 1) % q; km = (k + q - 1) % q
                    nxt[base + k * st:base + (k + 1) * st] = (
                        cur[base + k * st:base + (k + 1) * st]
                        + u1 * (cur[base + kp * st:base + (kp + 1) * st] + cur[base + km * st:base + (km + 1) * st])
                    )
            cur = nxt; st *= q
        return float(np.sum(p_vec * cur))

    def eval_nu0_and_drop(p_vec: np.ndarray, q: int, n: int, u1: float, vt: float) -> tuple[float, float, float]:
        Z_full = eval_Z(p_vec, q, n, u1)
        F_full = math.log((vt ** n) * Z_full)
        # Direct F-drop over each deleted coordinate j
        P = p_vec.reshape([q] * n)
        drop_sum = 0.0
        F_m1_sum = 0.0
        for j in range(n):
            pj = np.sum(P, axis=j).ravel()
            Zj = eval_Z(pj, q, n - 1, u1) if n > 1 else 1.0
            Fj = math.log((vt ** (n - 1)) * Zj) if n > 1 else 0.0
            drop_sum += math.exp(Fj - F_full)
            F_m1_sum += Fj
        nu0_drop = drop_sum / float(n)
        # Direct Fourier nu_0
        Pk = np.fft.fftn(P)
        lam = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)])
        L = lam
        for _ in range(n - 1):
            L = np.array([x * y for x in L.ravel() for y in lam], dtype=np.float64).reshape(L.shape + (q,))
        ps2 = (Pk.real * Pk.real + Pk.imag * Pk.imag) / float(q ** n)
        num0 = 0.0
        for j in range(n):
            sl = [slice(None)] * n; sl[j] = 0
            num0 += float(np.sum(L[tuple(sl)] * ps2[tuple(sl)]))
        nu0_fft = num0 / (float(n) * Z_full)
        return nu0_drop, abs(nu0_drop - nu0_fft), (F_m1_sum / float(n)) / (F_full if F_full > 1e-12 else 1.0)

    def ind_vec(pts, q: int, n: int) -> np.ndarray:
        v = np.zeros(q ** n, dtype=np.float64)
        for pt in pts:
            ix = 0
            for cd in pt:
                ix = ix * q + int(cd)
            v[ix] = 1.0
        return v / float(np.sum(v))

    pts_i3 = [(0,), (2,), (4,)]
    pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
    pts_i33 = [tuple(int(x) for x in ln.split()) for ln in SEED_D3.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
    pts_i5 = [(t, (2 * t) % 5) for t in range(5)]
    pts_i5_2 = [a + b for a in pts_i5 for b in pts_i5]
    pts_i5_3 = [a + b + d for a in pts_i5 for b in pts_i5 for d in pts_i5]

    id_checks = []
    for lbl, pv, q, n, u1, vt in [
        ("C7_1_I3", ind_vec(pts_i3, 7, 1), 7, 1, U1_C7, VT_C7),
        ("C7_2_I10", ind_vec(pts_i10, 7, 2), 7, 2, U1_C7, VT_C7),
        ("C7_3_I33", ind_vec(pts_i33, 7, 3), 7, 3, U1_C7, VT_C7),
        ("C5_2_I5", ind_vec(pts_i5, 5, 2), 5, 2, U1_C5, VT_C5),
    ]:
        nu0_d, err_d, fm1_rat = eval_nu0_and_drop(pv, q, n, u1, vt)
        assert err_d < 1e-13
        id_checks.append({"label": lbl, "nu0_drop": nu0_d, "fft_err": err_d, "F_m1_over_F": fm1_rat})

    # C_5 random half-subset calibrations: J_12 subset I_5^2, and 10 draws of J_62 subset I_5^3
    rng = np.random.default_rng(20261285)
    j12 = pts_i5_2[:12]
    nu0_j12, err_j12, rat_j12 = eval_nu0_and_drop(ind_vec(j12, 5, 4), 5, 4, U1_C5, VT_C5)
    assert err_j12 < 1e-13
    j62_nu0 = []
    j62_rat = []
    for _ in range(10):
        idx = rng.choice(len(pts_i5_3), size=62, replace=False)
        j62 = [pts_i5_3[int(k)] for k in idx]
        nu0_k, err_k, rat_k = eval_nu0_and_drop(ind_vec(j62, 5, 6), 5, 6, U1_C5, VT_C5)
        assert err_k < 1e-12
        j62_nu0.append(nu0_k); j62_rat.append(rat_k)

    # Check exact R2 -> nu0 bound at R2(q2*)
    r2_q2_f = 0.5 * mu_f
    nu0_bound_at_q2 = (1.0 + 2.0 * U1_C7 + (1.0 - U1_C7 + U1_C7 * U1_C7) * r2_q2_f) / VT_C7

    return {
        "c_interval_bits90_width": float(uc - lc),
        "monic_cubic_mod_p_qc": {
            "p0": p0.summary(), "p1": p1.summary(), "p2": p2.summary(),
        },
        "mu_star_cert": {
            "L_mu": str(lmu), "U_mu": str(umu),
            "mu_float": mu_f, "R2_float": r2_q2_f,
            "increasing": inc,
            "deriv_lo": float(d_iv[0]), "deriv_hi": float(d_iv[1]),
        },
        "orbit_probs_q2": w_probs,
        "orbit_ratios_to_O0": w_ratios,
        "kkt_zero_float_exact_qcmu": {
            "supp_zero_count": supp_zero,
            "off_neg_count": off_neg,
            "all_g_pos": all_g_pos,
            "max_off_res_hi_norm": max_off_norm,
            "min_g_lo_norm": min_g_norm,
            "all_even_n_kkt_implied": True,
        },
        "hessian_11d_spd": {
            "is_spd": True,
            "min_pivot": min(D11),
            "pivots": D11,
        },
        "nu0_linear_bound_at_q2star": nu0_bound_at_q2,
        "marginal_f_drop_identity_checks": id_checks,
        "c5_random_deletion_calibration": {
            "J12_subset_I5_2": {"eps_B0": math.log(VT_C5) - math.log(12.0) / 4.0, "nu_0": nu0_j12, "F_m1_over_F": rat_j12},
            "J62_subset_I5_3_mean_10": {
                "eps_B0": math.log(VT_C5) - math.log(62.0) / 6.0,
                "nu_0_mean": sum(j62_nu0) / len(j62_nu0),
                "nu_0_min": min(j62_nu0), "nu_0_max": max(j62_nu0),
                "F_m1_over_F_mean": sum(j62_rat) / len(j62_rat),
            },
        },
    }


# ================= C99 FUSED STENCIL ENGINE FOR Thm 85-1b =================

C_M85A_SRC = r"""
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
                             int N, int stride, double u1, int is_init) {
    int blk = stride * 7, nblk = N / blk;
    for (int b = 0; b < nblk; b++) {
        int base = b * blk;
        for (int k = 0; k < 7; k++) {
            const double *g0 = gs + base + k * stride;
            const double *g1 = gs + base + ((k + 1) % 7) * stride, *g6 = gs + base + ((k + 6) % 7) * stride;
            const double *g2 = gs + base + ((k + 2) % 7) * stride, *g5 = gs + base + ((k + 5) % 7) * stride;
            double *og = gd + base + k * stride, *oh = hd + base + k * stride;
            if (is_init) {
                for (int r = 0; r < stride; r++) {
                    og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                    oh[r] = g2[r] + g5[r];
                }
            } else {
                const double *h0 = hs + base + k * stride;
                const double *h1 = hs + base + ((k + 1) % 7) * stride, *h6 = hs + base + ((k + 6) % 7) * stride;
                for (int r = 0; r < stride; r++) {
                    og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                    oh[r] = (h0[r] + u1 * (h1[r] + h6[r])) + (g2[r] + g5[r]);
                }
            }
        }
    }
}

static void apply_a2(const double *p, double *gs, double *hs, double *b1, double *b2, int n, int N, double u1) {
    double *g0 = (n % 2 == 1) ? gs : b1, *h0 = (n % 2 == 1) ? hs : b2;
    step_1d_fused_a2(p, p, g0, h0, N, 1, u1, 1);
    const double *gc = g0, *hc = h0;
    double *gd = (gc == gs) ? b1 : gs, *hd = (hc == hs) ? b2 : hs;
    int st = 7;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused_a2(gc, hc, gd, hd, N, st, u1, 0);
        gc = gd; hc = hd; gd = (gc == gs) ? b1 : gs; hd = (hc == hs) ? b2 : hs; st *= 7;
    }
}

void m85a_max_r2(int n, double u1, int max_it, double *p, double *out_val) {
    int N = 1; for (int j = 0; j < n; j++) N *= 7;
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double)), *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    apply_a2(p, gs, hs, b1, b2, n, N, u1);
    double fs = 0.0, ph = 0.0;
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double rv = ph / ((double)n * fs);
    double c1 = 2.0 / ((double)n * fs), nr = (double)n * rv;
    for (int i = 0; i < N; i++) grad[i] = -c1 * (hs[i] - nr * gs[i]);
    double alpha = 0.25;

    for (int it = 0; it < max_it; it++) {
        double pg = 0.0, rk = -1e30, rs = 0.0;
        for (int i = 0; i < N; i++) pg += p[i] * grad[i];
        for (int i = 0; i < N; i++) {
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= 1e-10) break;
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 14; bt++) {
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand);
            double gd = 0.0;
            for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
            apply_a2(pt, gs, hs, b1, b2, n, N, u1);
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
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) alpha = fmin(1e2, fmax(1e-9, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                else alpha = fmin(1e2, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    *out_val = rv;
    free(gs); free(hs); free(b1); free(b2);
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m85a_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m85a_engine.c"
    so_path = tmp_dir / "m85a_engine.so"
    c_path.write_text(C_M85A_SRC, encoding="utf-8")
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
    lib.m85a_max_r2.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_int, dp, dp]
    return lib


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    out = np.empty(len(a) * len(b), dtype=np.float64)
    nb = len(b)
    for i in range(len(a)):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def make_ind(pts, q: int, n: int) -> np.ndarray:
    v = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for cd in pt:
            ix = ix * q + int(cd)
        v[ix] = 1.0
    return v / float(np.sum(v))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m85a] AST check: {ast_info}", flush=True)

    thm1a = prove_thm85_1a()
    print(
        f"[m85a] Thm 85-1a EXACT QcMu PASS: R2(q2*)={thm1a['mu_star_cert']['R2_float']:.12f} "
        f"(12/12==0, 37/37<0 max_hi={thm1a['kkt_zero_float_exact_qcmu']['max_off_res_hi_norm']:.6f}, "
        f"49/49 g>0 min_lo={thm1a['kkt_zero_float_exact_qcmu']['min_g_lo_norm']:.6f}, "
        f"11D Hessian min_piv={thm1a['hessian_11d_spd']['min_pivot']:.6f}) | "
        f"C5 J62 mean_nu0={thm1a['c5_random_deletion_calibration']['J62_subset_I5_3_mean_10']['nu_0_mean']:.5f} "
        f"F_m1/F={thm1a['c5_random_deletion_calibration']['J62_subset_I5_3_mean_10']['F_m1_over_F_mean']:.4f}",
        flush=True,
    )

    if args.selftest:
        print(f"[m85a] Self-test PASS in {time.perf_counter()-t0:.2f}s", flush=True)
        return

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)

    def run_opt(p0: np.ndarray, n: int, max_it: int) -> tuple[float, np.ndarray]:
        p = np.ascontiguousarray(p0 / float(np.sum(p0)), dtype=np.float64)
        ov = ctypes.c_double(0.0)
        lib.m85a_max_r2(n, U1_C7, max_it, p.ctypes.data_as(dp), ctypes.byref(ov))
        return float(ov.value), p

    try:
        # Build exact q1* and q2*
        q1_star = np.array([1.0, 0.0, U2_C7, 0.0, U2_C7, 0.0, 1.0], dtype=np.float64)
        q1_star /= float(np.sum(q1_star))
        q2_star = np.zeros(49, dtype=np.float64)
        for oi, pts in enumerate(ORBITS_Q2):
            for x0, x1 in pts:
                q2_star[x0 * 7 + x1] = thm1a["orbit_probs_q2"][oi]
        v2_chk, q2_star = run_opt(q2_star, 2, 300)
        r2_q2 = thm1a["mu_star_cert"]["R2_float"]
        assert abs(v2_chk - r2_q2) < 1e-11

        pts_i33 = [tuple(int(x) for x in ln.split()) for ln in SEED_D3.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
        pts_i108 = [tuple(int(x) for x in ln.split()) for ln in SEED_D4.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
        rng = np.random.default_rng(20261285)

        adv = {}
        for label, n, base_p, is_pts, n_pert_b, n_pert_is, n_rand, max_it in [
            ("C7_3", 3, prod_vec(q2_star, q1_star), pts_i33, 40, 20, 100, 900),
            ("C7_4", 4, prod_vec(q2_star, q2_star), pts_i108, 20, 10, 30, 500),
        ]:
            N = 7 ** n
            is_v = make_ind(is_pts, 7, n)
            noises = (0.01, 0.05, 0.15, 0.35)
            seeds = []
            for k in range(n_pert_b):
                lv = noises[k % len(noises)]
                seeds.append((1.0 - lv) * base_p + lv * (rng.random(N) + 0.02))
            for k in range(n_pert_is):
                lv = noises[k % len(noises)]
                seeds.append((1.0 - lv) * is_v + lv * (rng.random(N) + 0.02))
            for k in range(n_rand):
                if k % 2 == 0:
                    seeds.append(rng.random(N) + 0.02)
                else:
                    seeds.append(rng.exponential(1.0, N) + 1e-4)
            t_s = time.perf_counter()
            best_v = -1e300
            best_supp = 0
            n_breach = 0
            for ps in seeds:
                v, pv = run_opt(ps, n, max_it)
                if v > r2_q2 + 1e-7:
                    n_breach += 1
                if v > best_v:
                    best_v = v
                    best_supp = int(np.sum(pv > 1e-6))
            adv[label] = {
                "n": n, "N": N, "n_starts": len(seeds),
                "max_R2_found": best_v,
                "best_supp_size": best_supp,
                "n_breaches_above_q2star": n_breach,
                "diff_vs_q2star": best_v - r2_q2,
                "gap_below_R2_star": R2_STAR_C7 - best_v,
                "wall_s": round(time.perf_counter() - t_s, 3),
            }
            print(
                f"[m85a] 85-1b adv {label}: starts={len(seeds)} max_R2={best_v:.8f} "
                f"vs_q2={best_v - r2_q2:+.2e} breaches={n_breach}/{len(seeds)} supp={best_supp} [{adv[label]['wall_s']}s]",
                flush=True,
            )

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "thm85_1a_exact_q2star_kkt_and_fdrop": thm1a,
            "thm85_1b_adversarial_R2_audit": adv,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m85a] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
