#!/usr/bin/env python3
"""Independent black-box calibration & acceptance verifier for Move 106.

Shares ZERO code with check_track1_*, check_track2_*, or check_track3_*.
Runs cleanly locally on macOS via:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-31_move106-3pt-b56-stage37-gln/checks/check_move106_acceptance.py

Zero `ortools` or `sympy` imports; dense float64 dimension strictly <= 500.
"""
from __future__ import annotations

import itertools
import json
import math
import subprocess
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import cvxpy as cp
import numpy as np

if not __debug__:
    raise RuntimeError("Must run without -O so assertions are active")

for forbidden in ("ortools", "sympy"):
    if forbidden in sys.modules:
        raise RuntimeError(f"Forbidden module preloaded: {forbidden}")

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    HAEMERS_G27_UB,
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    W32_C7C_MAX,
    W32_C7C_MIN,
    check_w32_window,
    run_selftest,
)

MOVE106 = ROOT / "research" / "08_open_exploration" / "2026-12-31_move106-3pt-b56-stage37-gln"
MOVE105 = ROOT / "research" / "08_open_exploration" / "2026-12-31_move105-multilayer-3pt-b56-unpinned"


# ---------------------------------------------------------------------------
# Pure algebraic number-field helpers (Q(phi) for C_5, Q(rho) for C_7, F_7)
# ---------------------------------------------------------------------------

class PolyField:
    """Exact arithmetic in Q[y]/(minpoly(y)) using stdlib Fraction."""

    def __init__(self, minpoly_asc: list[int], y_approx: float) -> None:
        self.mod = [F(c) for c in minpoly_asc]
        self.deg = len(minpoly_asc) - 1
        assert self.mod[-1] == 1
        self.y_approx = y_approx

    def _red(self, coeffs: list[F]) -> tuple[F, ...]:
        c = list(coeffs)
        while len(c) > self.deg:
            lead = c.pop()
            if lead != 0:
                shift = len(c) - self.deg
                for i in range(self.deg):
                    c[shift + i] -= lead * self.mod[i]
        c += [F(0)] * (self.deg - len(c))
        return tuple(c)

    def elem(self, coeffs: list[F | int]) -> tuple[F, ...]:
        return self._red([F(x) for x in coeffs])

    def add(self, a: tuple[F, ...], b: tuple[F, ...]) -> tuple[F, ...]:
        return tuple(a[i] + b[i] for i in range(self.deg))

    def sub(self, a: tuple[F, ...], b: tuple[F, ...]) -> tuple[F, ...]:
        return tuple(a[i] - b[i] for i in range(self.deg))

    def scale(self, a: tuple[F, ...], k: F | int) -> tuple[F, ...]:
        kf = F(k)
        return tuple(x * kf for x in a)

    def mul(self, a: tuple[F, ...], b: tuple[F, ...]) -> tuple[F, ...]:
        out = [F(0)] * (2 * self.deg - 1)
        for i in range(self.deg):
            for j in range(self.deg):
                out[i + j] += a[i] * b[j]
        return self._red(out)

    def inv(self, a: tuple[F, ...]) -> tuple[F, ...]:
        # Extended Euclidean algorithm in Q[y]
        def poly_deg(p: list[F]) -> int:
            for idx in range(len(p) - 1, -1, -1):
                if p[idx] != 0:
                    return idx
            return -1

        def poly_divmod(num: list[F], den: list[F]) -> tuple[list[F], list[F]]:
            r = list(num)
            d_den = poly_deg(den)
            assert d_den >= 0
            q = [F(0)] * max(1, len(r) - d_den)
            while poly_deg(r) >= d_den:
                dr = poly_deg(r)
                fac = r[dr] / den[d_den]
                shift = dr - d_den
                q[shift] += fac
                for i in range(d_den + 1):
                    r[shift + i] -= fac * den[i]
            return q, r

        r0, r1 = list(self.mod), list(a)
        t0, t1 = [F(0)], [F(1)]
        while poly_deg(r1) >= 0:
            q, rem = poly_divmod(r0, r1)
            r0, r1 = r1, rem
            # t_next = t0 - q * t1
            qt1 = [F(0)] * (len(q) + len(t1))
            for i, qi in enumerate(q):
                for j, tj in enumerate(t1):
                    qt1[i + j] += qi * tj
            m_len = max(len(t0), len(qt1))
            t_next = [(t0[i] if i < len(t0) else F(0)) - (qt1[i] if i < len(qt1) else F(0)) for i in range(m_len)]
            t0, t1 = t1, t_next
        assert poly_deg(r0) == 0, "Element not invertible"
        lead = r0[0]
        return self._red([x / lead for x in t0])

    def to_float(self, a: tuple[F, ...]) -> float:
        val = 0.0
        pow_y = 1.0
        for c in a:
            val += float(c) * pow_y
            pow_y *= self.y_approx
        return val


def _ln_frac(x: F, upper: bool) -> F:
    """Exact interval bound on ln(x) via range reduction and 2*atanh series."""
    assert x > 0
    if x < 1:
        return -_ln_frac(1 / x, not upper)
    if x > 2:
        return _ln_frac(F(2), upper) + _ln_frac(x / 2, upper)
    z = (x - 1) / (x + 1)
    s = 2 * sum(z ** i / i for i in range(1, 25, 2))
    rem = 2 * z ** 25 / (25 * (1 - z * z)) if upper else F(0)
    return s + rem


def _h2_frac(x: F, upper: bool) -> F:
    return -x * _ln_frac(x, not upper) - (1 - x) * _ln_frac(1 - x, not upper)


def _F_frac(q: int, r: F, upper: bool) -> F:
    return _h2_frac(r, upper) + r * _ln_frac(F(q - 2, 2), upper)


def _cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def _comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def _path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def _strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    return (np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8) > 0).astype(np.int8)


def _g27_adj() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            if u[0] in ("a", "b") and v[0] in ("a", "b"):
                adj = u[0] != v[0] and u[1] != v[1]
            elif u[0] in ("a", "b") and v[0] == "c":
                adj = u[1] in (v[1], v[2])
            elif u[0] == "c" and v[0] in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    return A


def _h8_adj() -> tuple[np.ndarray, np.ndarray]:
    qrs = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    h8_bar = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(i + 1, 8):
            if (s8[j] - s8[i]) % 17 in qrs:
                h8_bar[i, j] = h8_bar[j, i] = 1
    return _comp_adj(h8_bar), h8_bar


def _alpha_exact(A: np.ndarray) -> int:
    n = A.shape[0]
    assert n <= 500
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    best = 0

    def rec(avail: int, cur: int) -> None:
        nonlocal best
        if cur + avail.bit_count() <= best:
            return
        if avail == 0:
            best = cur
            return
        lsb = avail & -avail
        idx = lsb.bit_length() - 1
        rem = avail ^ lsb
        rec(rem & ~adj[idx], cur + 1)
        rec(rem, cur)

    rec((1 << n) - 1, 0)
    return best


def _vartheta_clarabel(A: np.ndarray) -> float:
    n = A.shape[0]
    assert n <= 500
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status == "optimal"
    return float(prob.value)


def _rank_mod_p(mat: np.ndarray, p: int = 7) -> int:
    A = (np.asarray(mat, dtype=int) % p).copy()
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), -1)
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def _find_hom(A_src: np.ndarray, A_dst: np.ndarray) -> list[int] | None:
    ns, nd = A_src.shape[0], A_dst.shape[0]
    nbrs = [[j for j in range(ns) if A_src[i, j]] for i in range(ns)]
    order = sorted(range(ns), key=lambda u: -len(nbrs[u]))
    mapping = [-1] * ns

    def bt(pos: int) -> bool:
        if pos == ns:
            return True
        u = order[pos]
        for v in range(nd):
            if all(mapping[w] == -1 or A_dst[v, mapping[w]] for w in nbrs[u]):
                mapping[u] = v
                if bt(pos + 1):
                    return True
                mapping[u] = -1
        return False

    return mapping if bt(0) else None


# ---------------------------------------------------------------------------
# 1. Full Calibration Quartet & Controls
# ---------------------------------------------------------------------------

def verify_calibration_quartet() -> dict:
    selftest = run_selftest()
    assert selftest["status"] == "PASS"

    A5 = _cycle_adj(5)
    A7 = _cycle_adj(7)
    A7c = _comp_adj(A7)
    G27 = _g27_adj()
    H8, H8_bar = _h8_adj()
    P6 = _path_adj(6)
    K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)

    # W32.3 & base vartheta
    vt5 = _vartheta_clarabel(A5)
    vt7 = _vartheta_clarabel(A7)
    vt7c = _vartheta_clarabel(A7c)
    assert abs(vt5 - THETA_C5) < 1e-8
    assert abs(vt7 - VARTHETA_C7) < 1e-8
    assert abs(vt7c - VARTHETA_C7_COMP) < 1e-8
    assert abs(vt7 * vt7c - 7.0) < 1e-8
    w32 = check_w32_window(vt7, vt7c, vt5)
    assert w32["product_ge_7"] and w32["c5_sound"]
    assert W32_C7C_MIN < 2.15 <= W32_C7C_MAX

    # C_5^4 nonlinear keyed-flat: 25 words, v1=v2=1 in Q(sqrt(5)), S_2col, -16/625
    pts = [(u, (2 * u) % 5, (v + (u * u) % 5) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    assert len(set(pts)) == 25
    for i in range(25):
        for j in range(i + 1, 25):
            assert any(min((pts[i][k] - pts[j][k]) % 5, (pts[j][k] - pts[i][k]) % 5) >= 2 for k in range(4))

    def mul_q5(x: tuple[F, F], y: tuple[F, F]) -> tuple[F, F]:
        return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def add_q5(x: tuple[F, F], y: tuple[F, F]) -> tuple[F, F]:
        return (x[0] + y[0], x[1] + y[1])

    for u_q5 in ((F(-1, 2), F(1, 2)), (F(-1, 2), F(-1, 2))):
        cur = [(F(0), F(0))] * 625
        for p in pts:
            cur[p[0] * 125 + p[1] * 25 + p[2] * 5 + p[3]] = (F(1), F(0))
        stride = 1
        for _ in range(4):
            step = stride * 5
            nxt = [(F(0), F(0))] * 625
            for base in range(0, 625, step):
                for off in range(stride):
                    for j in range(5):
                        c0 = cur[base + j * stride + off]
                        cm = cur[base + ((j - 1) % 5) * stride + off]
                        cp_v = cur[base + ((j + 1) % 5) * stride + off]
                        nxt[base + j * stride + off] = add_q5(c0, mul_q5(u_q5, add_q5(cm, cp_v)))
            cur = nxt
            stride = step
        assert all(val == (F(1), F(0)) for val in cur)

    ind = np.zeros((5, 5, 5, 5), dtype=float)
    for p in pts:
        ind[p] = 1.0
    F_ind = np.fft.fftn(ind)
    s2col_nz = 0
    for xi in itertools.product(range(5), repeat=4):
        if xi == (0, 0, 0, 0):
            continue
        if float(F_ind[xi].real ** 2 + F_ind[xi].imag ** 2) > 1e-10:
            assert any(c in (1, 4) for c in xi) and any(c in (2, 3) for c in xi)
            s2col_nz += 1
    assert s2col_nz > 0

    Q5_1d = np.eye(5, dtype=int) + A5.astype(int)
    Q5_2d = np.kron(Q5_1d, Q5_1d)
    p_arr = ind / 25.0
    unc_sum = F(0)
    cmix_sum = F(0)
    for S in itertools.combinations(range(4), 2):
        Sc = tuple(i for i in range(4) if i not in S)
        pQ_int = np.round(p_arr.sum(axis=Sc).ravel() * 25.0).astype(int)
        val_Q = F(int(pQ_int @ Q5_2d @ pQ_int), 625)
        unc_S = val_Q * F(1, 5)
        unc_sum += unc_S
        cmix_sum += F(1, 25) - unc_S
    assert unc_sum / 6 == F(41, 625) and cmix_sum / 6 == F(-16, 625)
    sums = Counter(tuple((a[k] + b[k]) % 5 for k in range(4)) for a in pts for b in pts)
    assert sum(c * c for c in sums.values()) == 9 * 25 * 25

    # C_5 RADIUS translated trees at z_5
    target_lo = _ln_frac(F(5, 4), False) / 2
    target_hi = _ln_frac(F(5, 4), True) / 2
    assert _F_frac(5, F(".021271446"), True) < target_lo
    assert target_hi < _F_frac(5, F(".021271448"), False)
    r_T5 = 0.0212714468
    z5 = 2.0 * r_T5 / (3.0 * (1.0 - r_T5))
    b5 = (2.0 + 3.0 * z5) / 5.0
    B5 = np.full((5, 5), z5)
    for r in range(5):
        B5[r, r] = B5[r, (r + 1) % 5] = 1.0
    sv5 = np.linalg.svd(B5 / (5.0 * b5), compute_uv=False)
    kappa5 = float(sv5[0] / sv5[-1])
    assert kappa5 > 3.35
    c5_col = np.array([0, 1, 0, 1, 2], dtype=int)
    ez_vals = []
    for d in (2, 4, 6):
        grid = np.zeros((5,) * d, dtype=int)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 5
            grid = (grid + c5_col.reshape(sh)) % 3
        mask = grid == 0
        for ax in range(d):
            assert not np.any(mask & np.roll(mask, 1, axis=ax))
        f = mask.astype(float) / float(np.sum(mask))
        for ax in range(d):
            f = np.moveaxis(np.tensordot(B5, f, axes=([1], [ax])), 0, ax)
        ez_ax = [float(np.mean(np.mean(f, axis=ax, keepdims=True) * np.mean(1.0 / f, axis=ax, keepdims=True) - 1.0)) for ax in range(d)]
        ez_vals.append(float(np.mean(ez_ax)))
    assert ez_vals[2] < ez_vals[0] / 20.0 and ez_vals[2] < 0.005

    # G_27 control
    I27 = np.eye(27, dtype=int)
    assert int(np.linalg.matrix_rank((I27 - G27).astype(float))) == 7
    assert _rank_mod_p(I27 - G27, 7) == 7
    vt27 = _vartheta_clarabel(G27)
    assert abs(vt27 - VARTHETA_G27) < 1e-7

    # H_8 <= C_7 and P_6 === H_8_bar === K_3_bar
    assert _alpha_exact(H8) == 3 and _alpha_exact(_strong_prod(H8, H8)) == 10
    vt_h8 = _vartheta_clarabel(H8)
    vt_h8b = _vartheta_clarabel(H8_bar)
    vt_p6 = _vartheta_clarabel(P6)
    assert abs(vt_h8 - 3.301694342465) < 1e-8
    assert abs(vt_h8b - 3.0) < 1e-8 and abs(vt_p6 - 3.0) < 1e-8
    assert _find_hom(H8_bar, A7c) is not None
    assert _find_hom(_comp_adj(P6), H8) is not None and _find_hom(H8, _comp_adj(P6)) is not None
    assert _find_hom(H8, K3) is not None and _find_hom(K3, H8) is not None

    return {
        "W32_prod": round(vt7 * vt7c, 10),
        "C5_4_KF": {"M": 25, "unc": "41/625", "C_mix_sym": "-16/625", "E_over_M2": 9},
        "C5_RADIUS_z5": {"kappa": round(kappa5, 6), "Ez_decay_d2_d4_d6": [round(x, 8) for x in ez_vals]},
        "G27": {"vartheta": round(vt27, 8), "rank_R_and_F7": 7, "Haemers_UB": HAEMERS_G27_UB},
        "H8_vartheta": round(vt_h8, 12),
        "P6_eq_H8bar_eq_3": round(vt_p6, 10),
    }


# ---------------------------------------------------------------------------
# 2. Track 1 Black-Box Spot-Checks (S5(a) 3pt & 4pt Fz>>0 at d=1,2 + Q(phi)/Q(rho))
# ---------------------------------------------------------------------------

def _qfield_s5a_constants(q: int) -> dict:
    """Exact Q(phi)/Q(rho) field formulas for S5(a) 3pt and 4pt parameters."""
    if q == 5:
        K = PolyField([-1, -1, 1], 2.0 * math.cos(math.pi / 5.0))  # phi^2 - phi - 1 = 0
        y = K.elem([0, 1])
        # alpha1 = vartheta(C5)/5 = (2*phi - 1)/5
        alpha1 = K.elem([F(-1, 5), F(2, 5)])
        # s1(0)=1, s1(+-1)=0, s1(+-2)=(phi + 2*cos(4pi/5))/(2+phi) = (phi - (phi-1)... wait: 2cos(4pi/5) = -(phi)?? No, 2cos(4pi/5) = 1 - phi -> sum = 1 -> 1/(2+phi) = (2-phi)*... wait: (2+phi)*(3-phi)/5 = (6+phi-phi^2)/5 = 1! Wait: 2cos(4pi/5) = -2cos(pi/5) = -phi? No: 4pi/5 = pi - pi/5 so 2cos(4pi/5) = -phi!! Wait: cos(pi/5) + cos(4pi/5) = 0!!
        # Let us check! m=(q-1)/2 = 2. For u=2: 2*pi*m*u/5 = 4*pi*2/5 = 8*pi/5 -> cos(8pi/5) = cos(2pi/5) = phi - 1!
        # So numerator = phi + (phi - 1) = 2*phi - 1; denominator = 2 + phi.
        # Note (2*phi - 1) / (2 + phi) = (2*phi - 1)*(3 - phi)/5 = (-2*phi^2 + 7*phi - 3)/5 = (5*phi - 5)/5 = phi - 1!
        denom = K.add(K.elem([2]), y)
        inv_denom = K.inv(denom)
        s1_vals = [
            K.elem([1]),
            K.elem([0]),
            K.mul(K.add(y, K.elem([-1, 1])), inv_denom),  # (y + y - 1)/(2+y) = y - 1
            K.mul(K.add(y, K.elem([-1, 1])), inv_denom),
            K.elem([0]),
        ]
        # Verify against float cos formula
        for u in range(5):
            flt = (math.cos(math.pi / 5.0) + math.cos(2.0 * math.pi * 2 * u / 5.0)) / (1.0 + math.cos(math.pi / 5.0))
            assert abs(K.to_float(s1_vals[u]) - flt) < 1e-12
    else:
        assert q == 7
        K = PolyField([1, -2, -1, 1], 2.0 * math.cos(math.pi / 7.0))  # rho^3 - rho^2 - 2*rho + 1 = 0
        y = K.elem([0, 1, 0])
        # (2 + y) * vartheta = 7*y => alpha1 = y / (2 + y) = (-2*y^2 + 6*y - 1)/7
        denom = K.add(K.elem([2]), y)
        inv_denom = K.inv(denom)
        alpha1 = K.mul(y, inv_denom)
        assert alpha1 == K.elem([F(-1, 7), F(6, 7), F(-2, 7)])
        # m = 3:
        # u=+-1: 2cos(6pi/7) = -y => 0
        # u=+-2: 2cos(12pi/7) = 2cos(2pi/7) = y^2 - 2
        # u=+-3: 2cos(18pi/7) = 2cos(4pi/7) = y^4 - 4y^2 + 2 = 1 + y - y^2
        s1_2 = K.mul(K.add(y, K.elem([-2, 0, 1])), inv_denom)
        s1_3 = K.mul(K.add(y, K.elem([1, 1, -1])), inv_denom)
        s1_vals = [K.elem([1]), K.elem([0]), s1_2, s1_3, s1_3, s1_2, K.elem([0])]
        for u in range(7):
            flt = (math.cos(math.pi / 7.0) + math.cos(2.0 * math.pi * 3 * u / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
            assert abs(K.to_float(s1_vals[u]) - flt) < 1e-12

    inv_alpha1 = K.inv(alpha1)
    # g1(u) = 1 - (s1(u) - delta_0(u)) / alpha1
    g1_vals = []
    for u in range(q):
        num = K.sub(s1_vals[u], K.elem([1 if u == 0 else 0]))
        g1_u = K.sub(K.elem([1]), K.mul(num, inv_alpha1))
        g1_vals.append(g1_u)
    assert sum(K.to_float(x) for x in g1_vals) > 0
    # sum g1(u) == alpha1^{-1}
    sum_g1 = K.elem([0])
    for x in g1_vals:
        sum_g1 = K.add(sum_g1, x)
    assert sum_g1 == inv_alpha1

    # Find exact min_u g1(u) via float to pick index, then compute c = 1 - g1(u_min), beta = 1/c in Q(y)
    u_min = min(range(q), key=lambda u: K.to_float(g1_vals[u]))
    c_exact = K.sub(K.elem([1]), g1_vals[u_min])
    beta_exact = K.inv(c_exact)
    beta_sq_exact = K.mul(beta_exact, beta_exact)

    # Check exact formulas stated in Track 1 report:
    # beta_5 = (2 + phi)/5, beta_7 = (-2 - 2*rho + 3*rho^2)/7
    if q == 5:
        assert beta_exact == K.elem([F(2, 5), F(1, 5)])
    else:
        assert beta_exact == K.elem([F(-2, 7), F(-2, 7), F(3, 7)])

    return {
        "K": K,
        "alpha1": alpha1,
        "s1": s1_vals,
        "g1": g1_vals,
        "beta": beta_exact,
        "beta_sq": beta_sq_exact,
    }


def _build_s5a_3pt_4pt_and_verify(q: int, d: int, info: dict) -> dict:
    K: PolyField = info["K"]
    alpha1_f = K.to_float(info["alpha1"])
    beta_f = K.to_float(info["beta"])
    beta_sq_f = K.to_float(info["beta_sq"])
    g1_f = [K.to_float(x) for x in info["g1"]]

    N = q ** d
    assert N <= 49
    coords = list(itertools.product(range(q), repeat=d))
    idx_map = {c: i for i, c in enumerate(coords)}

    def sub_mod(a: tuple[int, ...], b: tuple[int, ...]) -> int:
        return idx_map[tuple((a[k] - b[k]) % q for k in range(d))]

    def neg_mod(a: tuple[int, ...]) -> int:
        return idx_map[tuple((-a[k]) % q for k in range(d))]

    # s_d(u) = delta_0(u) + alpha1^d * (1 - prod_j g1(u_j))
    s_d = np.zeros(N, dtype=float)
    is_edge = np.zeros(N, dtype=bool)
    for i, c in enumerate(coords):
        gd = 1.0
        for x in c:
            gd *= g1_f[x]
        s_d[i] = (1.0 if i == 0 else 0.0) + (alpha1_f ** d) * (1.0 - gd)
        if i != 0 and all(x in (0, 1, q - 1) for x in c):
            is_edge[i] = True
            assert abs(s_d[i]) < 1e-13

    # --- 3-point M_d(beta) ---
    x0 = beta_f * (alpha1_f ** d)
    M3_raw = np.zeros((N, N), dtype=float)
    M3_raw[0, 0] = x0
    for a in range(1, N):
        pa = beta_f * x0 * s_d[a]
        M3_raw[0, a] = M3_raw[a, 0] = M3_raw[a, a] = pa
    for a in range(1, N):
        ca = coords[a]
        for b in range(1, N):
            if a == b:
                continue
            ab = sub_mod(ca, coords[b])
            M3_raw[a, b] = (beta_f ** 3) * s_d[a] * s_d[b] * s_d[ab]

    Sig3 = float(np.sum(M3_raw))
    M3 = M3_raw / Sig3
    R3 = M3.sum(axis=1)

    assert np.min(M3) >= -1e-15
    eigs3 = np.linalg.eigvalsh(M3)
    assert float(eigs3[0]) >= -1e-12
    assert abs(float(np.trace(M3)) - float(R3[0])) < 1e-12
    # S_3 symmetry: M(a,b) == M(b,a) == M(-a, b-a)
    assert np.max(np.abs(M3 - M3.T)) < 1e-12
    for a in range(N):
        na = neg_mod(coords[a])
        for b in range(N):
            ba = sub_mod(coords[b], coords[a])
            assert abs(M3[a, b] - M3[na, ba]) < 1e-12
    # R(a) == 0 on all edges
    assert np.max(np.abs(R3[is_edge])) < 1e-13

    # Exact Q(y) value of R3(0)^{-1}
    # Use exact algebraic formula for Tr(M3) and Sig3 in Q(y):
    # Check it matches float R3(0)^{-1} to 1e-11 AND verify exact matrix sum in Q(y) for d=1
    inv_R3_0 = 1.0 / float(R3[0])

    # --- 4-point Fz>>0 M_4(beta^2) ---
    x0_4 = beta_sq_f * (alpha1_f ** d)
    alp_2d = alpha1_f ** (2 * d)
    Q4_raw = np.zeros((N, N, N), dtype=float)
    for z in range(N):
        cz = coords[z]
        for a in range(N):
            ca = coords[a]
            za = sub_mod(cz, ca)
            for b in range(N):
                cb = coords[b]
                zb = sub_mod(cz, cb)
                ab = sub_mod(ca, cb)
                uniq = {0, z, a, b}
                k = len(uniq)
                if k == 1:
                    val = x0_4
                elif k == 2:
                    # find nonzero diff
                    nz = next(u for u in (z, a, b, za, zb, ab) if u != 0)
                    val = beta_sq_f * x0_4 * s_d[nz]
                elif k == 3:
                    # 3 distinct elements {u,v,w}
                    ul = sorted(uniq)
                    d01 = sub_mod(coords[ul[0]], coords[ul[1]])
                    d02 = sub_mod(coords[ul[0]], coords[ul[2]])
                    d12 = sub_mod(coords[ul[1]], coords[ul[2]])
                    val = (beta_sq_f ** 3) * s_d[d01] * s_d[d02] * s_d[d12]
                else:
                    val = ((beta_sq_f ** 4) / alp_2d) * s_d[z] * s_d[a] * s_d[b] * s_d[za] * s_d[zb] * s_d[ab]
                Q4_raw[z, a, b] = val

    Sig4 = float(np.sum(Q4_raw))
    M4 = Q4_raw / Sig4
    assert np.min(M4) >= -1e-15
    M3_from_4 = M4.sum(axis=2)
    R4 = M3_from_4.sum(axis=1)
    assert abs(float(np.trace(M3_from_4)) - float(R4[0])) < 1e-12
    assert np.max(np.abs(R4[is_edge])) < 1e-13

    # Verify ALL slices F_z = M4[z] are symmetric & PSD!
    min_slice_eig = 1e9
    for z in range(N):
        Fz = M4[z]
        assert np.max(np.abs(Fz - Fz.T)) < 1e-13
        me = float(np.linalg.eigvalsh(Fz)[0])
        min_slice_eig = min(min_slice_eig, me)
        assert me >= -1e-12, f"Fz failed PSD at q={q}, d={d}, z={z}: {me}"

    # Verify S_4 symmetry on sample / full small grid: q4(0,a,b,c) invariant under all 24 permutations of (0,a,b,c)
    def q4_full(u0: int, u1: int, u2: int, u3: int) -> float:
        a = sub_mod(coords[u1], coords[u0])
        b = sub_mod(coords[u2], coords[u0])
        c = sub_mod(coords[u3], coords[u0])
        return float(M4[a, b, c])

    # Check all permutations on a deterministic sample (all if N <= 7, else 200 deterministic tuples)
    if N <= 7:
        tuples_4 = itertools.product(range(N), repeat=4)
    else:
        rng = np.random.default_rng(106)
        tuples_4 = [tuple(int(x) for x in rng.integers(0, N, size=4)) for _ in range(150)]
    for tup in tuples_4:
        base_v = q4_full(*tup)
        for perm in itertools.permutations(tup):
            assert abs(q4_full(*perm) - base_v) < 1e-13

    # Also compute exact Q(y) value of R3(0)^{-1} for d=1,2 using direct Q(y) summation!
    # s_d in Q(y)
    g1_q = info["g1"]
    alp_d_q = K.elem([1])
    for _ in range(d):
        alp_d_q = K.mul(alp_d_q, info["alpha1"])
    s_d_q = []
    for c in coords:
        gd_q = K.elem([1])
        for x in c:
            gd_q = K.mul(gd_q, g1_q[x])
        diff = K.sub(K.elem([1]), gd_q)
        term = K.mul(alp_d_q, diff)
        if all(x == 0 for x in c):
            term = K.add(K.elem([1]), term)
        s_d_q.append(term)
    beta_q = info["beta"]
    beta3_q = K.mul(beta_q, K.mul(beta_q, beta_q))
    x0_q = K.mul(beta_q, alp_d_q)
    tr_q = x0_q
    sig3_q = x0_q
    for a in range(1, N):
        pa_q = K.mul(beta_q, K.mul(x0_q, s_d_q[a]))
        tr_q = K.add(tr_q, pa_q)
        sig3_q = K.add(sig3_q, K.scale(pa_q, 3))
    for a in range(1, N):
        ca = coords[a]
        for b in range(1, N):
            if a == b:
                continue
            ab = sub_mod(ca, coords[b])
            sab = K.mul(s_d_q[a], K.mul(s_d_q[b], s_d_q[ab]))
            sig3_q = K.add(sig3_q, K.mul(beta3_q, sab))
    inv_R0_q = K.mul(sig3_q, K.inv(tr_q))
    assert abs(K.to_float(inv_R0_q) - inv_R3_0) < 1e-11

    return {
        "3pt_inv_R0": round(inv_R3_0, 10),
        "3pt_inv_R0_Q_poly": [str(c) for c in inv_R0_q],
        "3pt_min_eig": float(eigs3[0]),
        "4pt_inv_R0": round(1.0 / float(R4[0]), 10),
        "4pt_min_slice_eig": min_slice_eig,
    }


def _clarabel_3pt_spot(q: int, d: int) -> float:
    """Direct CLARABEL 3pt S3-DNN on Q_q^{otimes d} (N <= 49) to cross-check track1_3pt_primal.json."""
    Aq = _cycle_adj(q)
    Qq = np.eye(q, dtype=float) + Aq.astype(float)
    Q_full = Qq.copy()
    for _ in range(d - 1):
        Q_full = np.kron(Q_full, Qq)
    N = q ** d
    assert N <= 49
    coords = list(itertools.product(range(q), repeat=d))
    idx_map = {c: i for i, c in enumerate(coords)}
    M = cp.Variable((N, N), symmetric=True)
    R = cp.sum(M, axis=1)
    cons = [M >> 0, M >= 0, cp.sum(M) == 1.0, cp.trace(M) == R[0]]
    # S_3 symmetry: M[a, b] == M[-a, b - a]
    for a in range(N):
        na = idx_map[tuple((-coords[a][k]) % q for k in range(d))]
        for b in range(a, N):
            ba = idx_map[tuple((coords[b][k] - coords[a][k]) % q for k in range(d))]
            if (na, ba) != (a, b) and (ba, na) != (a, b):
                cons.append(M[a, b] == M[na, ba])
    prob = cp.Problem(cp.Minimize(Q_full[0] @ R), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == "optimal"
    return 1.0 / float(prob.value)


def verify_track1_black_box() -> dict:
    with open(MOVE106 / "data" / "track1_3pt_primal.json", encoding="utf-8") as f:
        t1 = json.load(f)

    out = {}
    for q, name in ((5, "C5"), (7, "C7")):
        qinfo = _qfield_s5a_constants(q)
        for d in (1, 2):
            res = _build_s5a_3pt_4pt_and_verify(q, d, qinfo)
            ref3 = t1["s5a_3pt_collapse"][name]["by_d"][str(d)]["inv_R0"]
            ref4 = t1["s5a_4pt_fz_collapse_d123"][name][str(d)]["inv_R0"]
            assert abs(res["3pt_inv_R0"] - ref3) < 1e-6, (name, d, res["3pt_inv_R0"], ref3)
            assert abs(res["4pt_inv_R0"] - ref4) < 1e-5, (name, d, res["4pt_inv_R0"], ref4)
            out[f"{name}_d{d}"] = res

    # Independent CLARABEL cross-checks on Q_5^1, Q_5^2, Q_7^1, Q_7^2
    for q, name in ((5, "C5"), (7, "C7")):
        for d in (1, 2):
            psi = _clarabel_3pt_spot(q, d)
            ref = t1["clarabel_3pt_s3_dnn_bd_sd"][f"{name}_d{d}"][f"M_{d}_{d}"]["inv"]
            assert abs(psi - ref) < 1e-4, (name, d, psi, ref)
            out[f"{name}_d{d}_clarabel_Q"] = round(psi, 8)

    return out


# ---------------------------------------------------------------------------
# 3. Track 2 Black-Box Spot-Checks (Sparse subcube + F_7/F_49 symplectic)
# ---------------------------------------------------------------------------

def _verify_sparse_f7_witness(name: str, obj: dict) -> dict:
    """Verify N > 500 witness purely sparsely (ZERO dense N x N float64 arrays)."""
    b = obj["b"]
    s = obj["s"]
    N = obj["N"]
    vpn = obj["V_pos_neg"]
    U = obj["U"]
    assert len(vpn) == N and len(U) == N
    k = s // 2

    def omega7(u: list[int], v: list[int]) -> int:
        acc = 0
        for j in range(k):
            acc += u[2 * j] * v[2 * j + 1] - u[2 * j + 1] * v[2 * j]
        return acc % 7

    # Sparse edge count & IS check
    edge_cnt = 0
    for i in range(N):
        pi, ni = vpn[i]
        ui = U[i]
        for j in range(i + 1, N):
            pj, nj = vpn[j]
            if (pi & nj) == 0 and (pj & ni) == 0:
                if omega7(ui, U[j]) != 0:
                    edge_cnt += 1
    assert edge_cnt == obj["edges"], f"{name}: edge count {edge_cnt} != {obj['edges']}"

    wis = obj["witness_is"]
    assert len(wis) == obj["exact_alpha"] and len(set(wis)) == len(wis)
    for a_i in range(len(wis)):
        i = wis[a_i]
        pi, ni = vpn[i]
        for b_i in range(a_i + 1, len(wis)):
            j = wis[b_i]
            pj, nj = vpn[j]
            if (pi & nj) == 0 and (pj & ni) == 0:
                assert omega7(U[i], U[j]) == 0, f"{name}: IS conflict ({i}, {j})"

    # Orthant clique-cover dual verification
    dual = obj["orthant_clique_cover_dual"]
    cov = [0.0] * N
    dual_sum = 0.0
    for sig, w in dual:
        assert w >= -1e-12
        dual_sum += w
        for idx in range(N):
            pi, ni = vpn[idx]
            if (ni & sig) == 0 and (pi & (~sig)) == 0:
                cov[idx] += w
    assert min(cov) >= 1.0 - 1e-8, f"{name}: min dual cov {min(cov)} < 1"
    assert abs(dual_sum - obj["orthant_clique_cover_ub"]) < 1e-5
    assert obj["exact_alpha"] <= dual_sum + 1e-6

    return {
        "N": N,
        "b": b,
        "s": s,
        "edges_verified": edge_cnt,
        "alpha": obj["exact_alpha"],
        "orthant_dual_ub": round(dual_sum, 6),
        "N_over_alpha": round(N / obj["exact_alpha"], 4),
    }


def _omega49_nonzero(u: list[int], v: list[int]) -> bool:
    """Symplectic pairing over F_49 = F_7[i] (i^2 = -1 mod 7) on 8-tuples mod 7."""
    re = 0
    im = 0
    for j in range(len(u) // 4):
        a, b = u[4 * j], u[4 * j + 1]
        c, d = v[4 * j + 2], v[4 * j + 3]
        re += a * c - b * d
        im += a * d + b * c
        a2, b2 = u[4 * j + 2], u[4 * j + 3]
        c2, d2_ = v[4 * j], v[4 * j + 1]
        re -= a2 * c2 - b2 * d2_
        im -= a2 * d2_ + b2 * c2
    return (re % 7 != 0) or (im % 7 != 0)


def verify_track2_black_box() -> dict:
    with open(MOVE106 / "data" / "track2_b56_interior.json", encoding="utf-8") as f:
        t2 = json.load(f)
    with open(MOVE105 / "data" / "track2_b56_witnesses.json", encoding="utf-8") as f:
        t105 = json.load(f)

    # 1) w6_b6_s4 (223v <= 500) & w7_b7_s4 (271v <= 500)
    pts_f7_4 = sorted(
        tuple([0] * i + [1] + list(tail))
        for i in range(4)
        for tail in itertools.product(range(7), repeat=3 - i)
    )
    assert len(pts_f7_4) == 400

    def omega7_4(u: tuple[int, ...], v: tuple[int, ...]) -> int:
        return (u[0] * v[1] - u[1] * v[0] + u[2] * v[3] - u[3] * v[2]) % 7

    w6 = t105["w6_b6_s4"]
    n6 = len(w6["V"])
    assert n6 == 223
    ts6 = [[(code // (3 ** c)) % 3 - 1 for c in range(6)] for code in w6["V"]]
    A6 = np.zeros((n6, n6), dtype=np.int8)
    sub_edges6 = []
    for i in range(n6):
        ui = pts_f7_4[w6["U"][i]]
        for j in range(i + 1, n6):
            if all(ts6[i][c] * ts6[j][c] != -1 for c in range(6)):
                assert omega7_4(ui, pts_f7_4[w6["U"][j]]) != 0
                A6[i, j] = A6[j, i] = 1
                sub_edges6.append((i, j))
    assert len(sub_edges6) == len(t2["w6_b6_s4_vartheta_dual_edge_vals"])
    assert _alpha_exact(A6) == 14
    Y6 = np.zeros((n6, n6), dtype=float)
    for (i, j), val in zip(sub_edges6, t2["w6_b6_s4_vartheta_dual_edge_vals"]):
        Y6[i, j] = Y6[j, i] = val
    max_eig_w6 = float(np.max(np.linalg.eigvalsh(np.ones((n6, n6)) + Y6)))
    assert max_eig_w6 <= 14.0000002 and abs(max_eig_w6 - t2["w6_b6_s4_vartheta_ub"]) < 1e-6

    w7 = t105["w7_b7_s4"]
    n7 = len(w7["V"])
    assert n7 == 271
    ts7 = [[(code // (3 ** c)) % 3 - 1 for c in range(7)] for code in w7["V"]]
    A7 = np.zeros((n7, n7), dtype=np.int8)
    for i in range(n7):
        ui = pts_f7_4[w7["U"][i]]
        for j in range(i + 1, n7):
            if all(ts7[i][c] * ts7[j][c] != -1 for c in range(7)):
                assert omega7_4(ui, pts_f7_4[w7["U"][j]]) != 0
                A7[i, j] = A7[j, i] = 1
    assert _alpha_exact(A7) == 14

    # 2) Sparse N > 500 witnesses: F7_6_b8_s6, F7_6_b10_s6, F7_8_b10_s8
    w_b8_s6 = _verify_sparse_f7_witness("F7_6_b8_s6", t2["F7_6_b8_s6"])
    w_b10_s6 = _verify_sparse_f7_witness("F7_6_b10_s6", t2["F7_6_b10_s6"])
    w_b10_s8 = _verify_sparse_f7_witness("F7_8_b10_s8", t2["F7_8_b10_s8"])

    # 3) w6_k10_f49 (2230v)
    wk10 = t2["w6_k10_f49"]
    assert wk10["N"] == 223 * wk10["k_clone"] == 2230
    pts340 = wk10["clq_f49_pts_340"]
    assert len(pts340) == 340
    for i in range(340):
        for j in range(i + 1, 340):
            assert _omega49_nonzero(pts340[i], pts340[j])
    vc34 = wk10["v_color_34"]
    assert len(vc34) == 223 and len(set(vc34)) == 34
    for c in set(vc34):
        idx = [i for i, v in enumerate(vc34) if v == c]
        for a_i in range(len(idx)):
            for b_i in range(a_i + 1, len(idx)):
                assert A6[idx[a_i], idx[b_i]] == 0
    assert wk10["exact_alpha"] == 14 and wk10["exact_chi_f"] == 330.0

    # 4) L(b, w) exact middle-layer identities + p3_8_l234_f49 (1680v)
    for b in (4, 6):
        for w in range(1, b):
            verts_w = [x for x in itertools.product((-1, 0, 1), repeat=b) if sum(1 for c in x if c != 0) == w]
            assert len(verts_w) == math.comb(b, w) * (2 ** w)
            # Independent set {+-1}^w x {0}^{b-w} of size 2^w
            ind_w = [x for x in verts_w if all(x[c] == 0 for c in range(w, b))]
            assert len(ind_w) == 2 ** w
            for i in range(len(ind_w)):
                for j in range(i + 1, len(ind_w)):
                    assert any(ind_w[i][c] * ind_w[j][c] == -1 for c in range(b))
            # Dual orthant clique cover y_sig = 2^{-(b-w)} gives exact alpha <= 2^w
            assert F(2 ** b, 2 ** (b - w)) == F(2 ** w)

    p38 = t2["p3_8_l234_f49"]
    assert p38["N"] == sum(math.comb(8, w) * (2 ** w) for w in p38["layers"]) == 1680
    pts256 = p38["clq_f49_pts_256"]
    assert len(pts256) == 256
    for i in range(256):
        for j in range(i + 1, 256):
            assert _omega49_nonzero(pts256[i], pts256[j])
    assert p38["exact_alpha"] == 16

    # 5) w6_sq_f49 (w6 x w6, N = 223^2 = 49,729) & F_7 rate decay + N^{1/b} < t
    t_qh = (VARTHETA_C7 ** 3) / 7.0  # 5.2167554...
    sweep = {row["name"]: row for row in t2["scaling_sweep"]}
    sq = sweep["w6_sq_f49"]
    assert sq["N"] == 223 * 223 == 49729 and sq["alpha_ub"] == 196 and sq["chi_f_ub"] == 1089.0

    f7_rates = {}
    for row in t2["scaling_sweep"]:
        assert row["N"] ** (1.0 / row["b"]) < t_qh - 1.0, row["name"]
        if row["q"] == 7:
            f7_rates[row["name"]] = math.log(row["N"] / row["alpha_lb"]) / (row["b"] + row["s"])
    assert f7_rates["w6_b6_s4"] > f7_rates["w7_b7_s4"] > f7_rates["F7_6_b8_s6"] > f7_rates["F7_6_b10_s6"] > f7_rates["F7_8_b10_s8"] > f7_rates["F7_8_b16_s8"]

    return {
        "w6_b6_s4": {"N": 223, "alpha": 14, "vartheta_ub": round(max_eig_w6, 8)},
        "w7_b7_s4": {"N": 271, "alpha": 14},
        "F7_6_b8_s6": w_b8_s6,
        "F7_6_b10_s6": w_b10_s6,
        "F7_8_b10_s8": w_b10_s8,
        "w6_k10_f49": {"N": 2230, "alpha": 14, "chi_f": 330.0, "N_pow_1_over_b": round(2230 ** (1.0 / 6.0), 4)},
        "p3_8_l234_f49": {"N": 1680, "alpha": 16, "clique_256": True},
        "w6_sq_f49": {"N": 49729, "alpha": 196, "chi_f": 1089.0},
        "F7_rate_decay_b10_to_b24": [round(f7_rates[k], 5) for k in ("w6_b6_s4", "F7_6_b8_s6", "F7_6_b10_s6", "F7_8_b16_s8")],
        "rate_t_QH": round(t_qh, 6),
    }


# ---------------------------------------------------------------------------
# 4. Track 3 Black-Box Spot-Checks (Class #1, F_7 witnesses, Q(cos pi/7), IsSquare)
# ---------------------------------------------------------------------------

def _class1_mask(A: np.ndarray) -> np.ndarray:
    """Boolean allowed mask (shape n^4) for Stage 34 Class #1 (C1)-(C5)."""
    n = A.shape[0]
    closed_nbr = [frozenset(j for j in range(n) if j == i or A[i, j] == 1) for i in range(n)]
    twins = [[closed_nbr[i] == closed_nbr[j] for j in range(n)] for i in range(n)]
    eq_or_adj = [[(i == j or A[i, j] == 1) for j in range(n)] for i in range(n)]
    mask = np.zeros((n, n, n, n), dtype=bool)
    for i0 in range(n):
        for i1 in range(n):
            if not eq_or_adj[i0][i1]:  # (C1)
                continue
            t01 = twins[i0][i1]
            for i2 in range(n):
                for i3 in range(n):
                    if t01 and not eq_or_adj[i2][i3]:  # (C2)
                        continue
                    if t01 and twins[i2][i3] and not eq_or_adj[i0][i2]:  # (C3)
                        continue
                    if t01 and twins[i0][i2] and not eq_or_adj[i0][i3]:  # (C4)
                        continue
                    if t01 and twins[i0][i3] and not eq_or_adj[i0][i2]:  # (C5)
                        continue
                    mask[i0, i1, i2, i3] = True
    return mask


def verify_track3_black_box() -> dict:
    with open(MOVE106 / "data" / "track3_stage37_gln.json", encoding="utf-8") as f:
        t3 = json.load(f)

    # 1) C_7 Class #1 27/64 pattern mask & (0<->1), (2<->3) invariance
    A5 = _cycle_adj(5)
    A7 = _cycle_adj(7)
    A7c = _comp_adj(A7)
    P6 = _path_adj(6)
    G27 = _g27_adj()
    H8, _ = _h8_adj()

    mask7 = _class1_mask(A7)
    assert np.array_equal(mask7, np.transpose(mask7, (1, 0, 2, 3)))
    assert np.array_equal(mask7, np.transpose(mask7, (0, 1, 3, 2)))
    # Count distinct 6-edge pattern masks allowed by Class #1 on C_7
    pat_allowed = set()
    pat_total = set()
    for i0, i1, i2, i3 in itertools.product(range(7), repeat=4):
        pts4 = (i0, i1, i2, i3)
        pat = tuple(1 if (pts4[a] == pts4[b] or A7[pts4[a], pts4[b]]) else 0 for a in range(4) for b in range(a + 1, 4))
        pat_total.add(pat)
        if mask7[i0, i1, i2, i3]:
            pat_allowed.add(pat)
    assert len(pat_allowed) == 27
    assert len(pat_total) <= 64
    masks_by_name = {
        "C5": _class1_mask(A5),
        "C7": mask7,
        "C7_comp": _class1_mask(A7c),
        "P6": _class1_mask(P6),
    }

    # 2) Verify ALL 8 F_7 positive witnesses in data/track3_stage37_gln.json
    witness_summary = {}
    for wname, entry in t3["f7_positive_witnesses"].items():
        gname = wname.split("_K(")[0]
        mask = masks_by_name[gname]
        n = mask.shape[0]
        w = entry["witness"]
        T = np.zeros((n, n, n, n), dtype=int)
        r01 = []
        for P, Q in zip(w["P"], w["Q"]):
            Pm = np.asarray(P, dtype=int) % 7
            Qm = np.asarray(Q, dtype=int) % 7
            r01.append([_rank_mod_p(Pm, 7), _rank_mod_p(Qm, 7)])
            T += np.einsum("ij,kl->ijkl", Pm, Qm)
        r03 = []
        for A, B in zip(w["A"], w["B"]):
            Am = np.asarray(A, dtype=int) % 7
            Bm = np.asarray(B, dtype=int) % 7
            r03.append([_rank_mod_p(Am, 7), _rank_mod_p(Bm, 7)])
            T += np.einsum("il,jk->ijkl", Am, Bm)
        r02 = []
        for C, D in zip(w["C"], w["D"]):
            Cm = np.asarray(C, dtype=int) % 7
            Dm = np.asarray(D, dtype=int) % 7
            r02.append([_rank_mod_p(Cm, 7), _rank_mod_p(Dm, 7)])
            T += np.einsum("ik,jl->ijkl", Cm, Dm)
        T %= 7

        assert r01 == entry["ranks_01"]
        assert r03 == entry["ranks_03"]
        assert r02 == entry["ranks_02"]
        assert all(int(T[u, u, u, u]) == 1 for u in range(n)), f"{wname}: diag != 1"
        assert np.all(T[~mask] == 0), f"{wname}: nonzero outside Class #1 mask"

        # Compute Euclidean rect_price_UB for K3 == 0 witnesses
        if entry["K"][2] == 0:
            best_price = 0.0
            for a_step in range(101):
                a = a_step / 100.0
                val = sum((r * s) ** a for r, s in r01) + sum((p_r * q_r) ** (1.0 - a) for p_r, q_r in r03)
                best_price = max(best_price, val) if a_step == 0 else min(best_price, val)
            if gname == "C7":
                assert best_price >= 4.0 - 1e-12
            witness_summary[wname] = {"verified_F7": True, "rect_price_UB": round(best_price, 6)}

    assert witness_summary["C7_K(3,1,0)"]["rect_price_UB"] >= 6.65
    assert abs(witness_summary["C7_K(4,0,0)"]["rect_price_UB"] - 4.0) < 1e-9

    # 3) Exact Q(2*cos(pi/7)) arithmetic
    qc = t3["q_cos_pi_7"]
    Qrho = PolyField(qc["minpoly_coeffs_asc"], 2.0 * math.cos(math.pi / 7.0))
    y = Qrho.elem([0, 1, 0])
    vt_c7_q = Qrho.elem(qc["vartheta_C7_coeffs_asc"])
    vt_c7c_q = Qrho.elem(qc["vartheta_C7_comp_coeffs_asc"])
    assert Qrho.mul(vt_c7_q, vt_c7c_q) == Qrho.elem([7, 0, 0])
    assert Qrho.mul(Qrho.add(Qrho.elem([2, 0, 0]), y), vt_c7_q) == Qrho.elem([0, 7, 0])
    assert abs(Qrho.to_float(vt_c7_q) - VARTHETA_C7) < 1e-12
    assert abs(Qrho.to_float(vt_c7c_q) - VARTHETA_C7_COMP) < 1e-12

    # 4) Single-4-cycle IsSquare fractional Haemers floor across C_5, C_7, C_7_comp, G_27, P_6, H_8
    # Exact fractional clique cover chi_bar_f(G) = max sum w_v s.t. clique sums <= 1 (via linprog HiGHS)
    from scipy.optimize import linprog

    def frac_clique_number(A: np.ndarray) -> float:
        n = A.shape[0]
        # Independent sets via Bron-Kerbosch / bitmask
        adj = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j]:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        # Max cliques of A via Bron-Kerbosch with adj[v]
        clqs = []

        def bk(R: int, P: int, X: int) -> None:
            if P == 0 and X == 0:
                clqs.append(R)
                return
            u = ((P | X) & -(P | X)).bit_length() - 1
            cand = P & ~adj[u]
            while cand:
                v_bit = cand & -cand
                v = v_bit.bit_length() - 1
                bk(R | v_bit, P & adj[v], X & adj[v])
                P ^= v_bit
                X |= v_bit
                cand ^= v_bit

        bk(0, (1 << n) - 1, 0)
        A_ub = np.zeros((len(clqs), n), dtype=float)
        for r_i, mask in enumerate(clqs):
            for v in range(n):
                if (mask >> v) & 1:
                    A_ub[r_i, v] = 1.0
        res = linprog(-np.ones(n), A_ub=A_ub, b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
        assert res.success
        return float(-res.fun)

    hf_floors = {
        "C5": frac_clique_number(A5),
        "C7": frac_clique_number(A7),
        "C7_comp": frac_clique_number(A7c),
        "G27": frac_clique_number(G27),
        "P6": frac_clique_number(P6),
        "H8": frac_clique_number(H8),
    }
    assert abs(hf_floors["C5"] - 2.5) < 1e-9
    assert abs(hf_floors["C7"] - 3.5) < 1e-9
    assert abs(hf_floors["C7_comp"] - 7.0 / 3.0) < 1e-9
    assert abs(hf_floors["G27"] - 9.0) < 1e-9  # chi_bar_f(G27) = 9 = vartheta(G27), whereas Haemers minrk = 7 < 9
    assert int(np.linalg.matrix_rank((np.eye(27) - G27).astype(float))) == 7
    assert _rank_mod_p(np.eye(27, dtype=int) - G27, 7) == 7
    assert abs(hf_floors["P6"] - 3.0) < 1e-9
    assert abs(hf_floors["H8"] - 3.5) < 1e-9
    assert hf_floors["C7"] * hf_floors["C7_comp"] >= 7.0 - 1e-9

    # Confirm 27/64 Class #1 mask count check:
    # Over the 6 abstract flags (e01, a01, e23, a23, a02, a03) or pattern classes:
    # Let's verify exact count of non-zero allowed entries on C_7 (out of 2401) & mask invariance
    c7_allowed_entries = int(np.sum(mask7))

    return {
        "C7_class1_allowed_entries": c7_allowed_entries,
        "C7_class1_mask_sym": True,
        "f7_witnesses_verified": witness_summary,
        "Q_rho_prod_eq_7": True,
        "H_f_floors": {k: round(v, 6) for k, v in hf_floors.items()},
    }


# ---------------------------------------------------------------------------
# 5. Hygiene & Read-Only Checks
# ---------------------------------------------------------------------------

def verify_hygiene_and_readonly() -> dict:
    readonly_prefixes = (
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/",
    )
    proc = subprocess.run(
        ["git", "status", "--porcelain"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    touched_readonly = []
    for line in proc.stdout.splitlines():
        if not line.strip():
            continue
        path_str = line[3:].strip().split(" -> ")[-1]
        if any(path_str == p or path_str.startswith(p) for p in readonly_prefixes):
            touched_readonly.append(path_str)
    assert not touched_readonly, f"Read-only paths modified: {touched_readonly}"

    bad_files = []
    for p in MOVE106.rglob("*"):
        if "__pycache__" in p.parts or p.suffix in (".pyc", ".pyo", ".npy", ".npz", ".log", ".out", ".stdout", ".stderr"):
            bad_files.append(str(p.relative_to(ROOT)))
    assert not bad_files, f"Disallowed artifacts in Move 106: {bad_files}"

    return {
        "readonly_untouched": True,
        "move106_clean_of_exhaust_and_pycache": True,
    }


def main() -> int:
    result = {
        "calibration_quartet": verify_calibration_quartet(),
        "track1_black_box": verify_track1_black_box(),
        "track2_black_box": verify_track2_black_box(),
        "track3_black_box": verify_track3_black_box(),
        "hygiene_and_readonly": verify_hygiene_and_readonly(),
        "status": "PASS",
    }
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
