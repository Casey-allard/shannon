#!/usr/bin/env python3
"""Move 119 Track 1 verifier:
  Galois Co-PSD Umbrella (sigma_1 <-> sigma_3) Intertwining &
  Disjoint-Mode O_K-Integral Obstruction.

Sections:
  (1) Exact algebraic field O_K = Z[c]/(c^3 - c^2 - 2c + 1), disc=49,
      primal Lovasz umbrella U_7^umbrella = I + d2 A_2 + d3 A_3 across
      sigma_1, sigma_3, sigma_5, disjoint-mode U_1 U_3 = (vt1*vt3/7) J,
      all Schur-Hadamard products U_1^a o U_3^b, and C_5 immunity.
  (2) Exact Gram / Hadamard / wake-operator spectra on verified witnesses
      I_3, I_10, I_33, I_108, I_367, d6_1109, d6_M1120, plus controls
      C5_2, C5_4_KF, I_3^n, P_opt, and M118's B_2 + C_2 / p_mix.
  (3) Exact Banaszczyk-suppressed O_K-trace T_xi = Tr_{K/Q}(xi X_n) in Z^{M x M},
      kernel dimension when M > 3*3^n, and exact minor norm product |N(D)| >= 1
      vs sigma_3 operator norm cap 2.862937^n.
  (4) Co-PSD Galois SDP (CLARABEL + SCS) on C_7^1, C_7^2, C_5^2, C_7^3:
      1-line Schur-product collapse proof + numerical verification,
      non-Schur Boolean-Schur operator bounds, cross-embedding 2x2 blocks,
      free K-valued Co-PSD X = A + B c + E c^2, and Dual-M_3 / sigma_5 tests
      on real witnesses vs P_opt vs B_2 + C_2 vs p_mix.

Hygiene: single-threaded, zero multiprocessing, dense float64 N <= 500,
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error, zero raw exhaust written.
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

if not __debug__:
    raise RuntimeError("Run without -O")

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    run_selftest,
)

M115_DIR = sorted((ROOT / "research" / "08_open_exploration").glob("*_move115-*"))[0]
D6_M1120_PATH = (
    ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
    / "runs/round2/pod1_d6_push/START_d6_M1120.json"
)
DENSE_CAP = 500

# Cubic field K = Q(cos(pi/7)), generator c = 2 cos(pi/7), min poly c^3 - c^2 - 2c + 1 = 0
C_EMB = (
    2.0 * math.cos(math.pi / 7.0),       # sigma_1: +1.8019377358
    2.0 * math.cos(3.0 * math.pi / 7.0), # sigma_3: +0.4450418679
    2.0 * math.cos(5.0 * math.pi / 7.0), # sigma_5: -1.2469796037
)
U_EMB = tuple(1.0 / cj for cj in C_EMB)  # (u_1, u_3, u_5)
U1_C7 = U_EMB[0]
P0_C7 = 1.0 / (1.0 + 2.0 * U1_C7)
C1_C = math.cos(2 * math.pi / 7)
C2_C = math.cos(4 * math.pi / 7)
MU0 = 1.0 + 2.0 * U1_C7
LAM1 = (1.0 + 2.0 * U1_C7 * C1_C) / MU0
LAM2 = (1.0 + 2.0 * U1_C7 * C2_C) / MU0
ETA_T = 0.0978347
LN_VT7 = math.log(VARTHETA_C7)
G_OC = LN_VT7 - math.log(3.258858884021)


def _dc(arr: np.ndarray) -> np.ndarray:
    assert all(s <= DENSE_CAP for s in arr.shape), f"Dense shape exceeds {DENSE_CAP}: {arr.shape}"
    return arr


def _r(x: float, nd: int = 6) -> float:
    v = round(float(x), nd)
    return 0.0 if v == 0.0 else v


# =========================================================================
# Exact arithmetic in O_K = Z[c] / (c^3 - c^2 - 2c + 1)
# Element represented as tuple (a0, a1, a2) meaning a0 + a1*c + a2*c^2.
# c^3 = -1 + 2c + c^2
# =========================================================================
OK = tuple[int, int, int]
OK_ZERO: OK = (0, 0, 0)
OK_ONE: OK = (1, 0, 0)
OK_C: OK = (0, 1, 0)


def ok_add(x: OK, y: OK) -> OK:
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def ok_sub(x: OK, y: OK) -> OK:
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def ok_mul(x: OK, y: OK) -> OK:
    a0, a1, a2 = x
    b0, b1, b2 = y
    p0 = a0 * b0
    p1 = a0 * b1 + a1 * b0
    p2 = a0 * b2 + a1 * b1 + a2 * b0
    p3 = a1 * b2 + a2 * b1
    p4 = a2 * b2
    # c^3 = -1 + 2c + c^2
    # c^4 = c(-1 + 2c + c^2) = -c + 2c^2 + (-1 + 2c + c^2) = -1 + c + 3c^2
    return (p0 - p3 - p4, p1 + 2 * p3 + p4, p2 + p3 + 3 * p4)


def ok_pow(x: OK, k: int) -> OK:
    res = OK_ONE
    base = x
    while k > 0:
        if k & 1:
            res = ok_mul(res, base)
        base = ok_mul(base, base)
        k >>= 1
    return res


def ok_emb(x: OK, idx: int) -> float:
    cj = C_EMB[idx]
    return x[0] + x[1] * cj + x[2] * cj * cj


def ok_trace(x: OK) -> int:
    # Tr(1) = 3, Tr(c) = 1, Tr(c^2) = e1^2 - 2 e2 = 1 - 2(-2) = 5
    return 3 * x[0] + 1 * x[1] + 5 * x[2]


def ok_norm(x: OK) -> int:
    # Exact determinant of multiplication-by-x matrix on basis (1, c, c^2)
    cols = [x, ok_mul(x, OK_C), ok_mul(x, (0, 0, 1))]
    m = [[cols[j][i] for j in range(3)] for i in range(3)]
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def ok_det_bareiss(mat: list[list[OK]]) -> OK:
    """Exact fraction-free determinant over integral domain O_K (small n <= 10)."""
    # Actually use simple cofactor expansion for n <= 4, or rationalized over Q via Fraction/exact?
    # Use direct exact division? Over Q[c], represent elements as Fraction triples for exact Gaussian elim!
    n = len(mat)
    QOK = tuple[Fraction, Fraction, Fraction]

    def q_add(a: QOK, b: QOK) -> QOK:
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

    def q_sub(a: QOK, b: QOK) -> QOK:
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2])

    def q_mul(a: QOK, b: QOK) -> QOK:
        a0, a1, a2 = a
        b0, b1, b2 = b
        p0 = a0 * b0
        p1 = a0 * b1 + a1 * b0
        p2 = a0 * b2 + a1 * b1 + a2 * b0
        p3 = a1 * b2 + a2 * b1
        p4 = a2 * b2
        return (p0 - p3 - p4, p1 + 2 * p3 + p4, p2 + p3 + 3 * p4)

    def q_inv(a: QOK) -> QOK:
        # Solve 3x3 linear system M_a * v = (1,0,0) over Q
        cols = [a, q_mul(a, (Fraction(0), Fraction(1), Fraction(0))), q_mul(a, (Fraction(0), Fraction(0), Fraction(1)))]
        aug = [[cols[j][i] for j in range(3)] + [Fraction(1 if i == 0 else 0)] for i in range(3)]
        for col in range(3):
            piv = next(r for r in range(col, 3) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(3):
                if r != col and aug[r][col] != 0:
                    f = aug[r][col]
                    aug[r] = [aug[r][k] - f * aug[col][k] for k in range(4)]
        return (aug[0][3], aug[1][3], aug[2][3])

    zero = (Fraction(0), Fraction(0), Fraction(0))
    one = (Fraction(1), Fraction(0), Fraction(0))
    M = [[(Fraction(x[0]), Fraction(x[1]), Fraction(x[2])) for x in row] for row in mat]
    det = one
    sign = 1
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != zero), None)
        if piv is None:
            return OK_ZERO
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            sign = -sign
        pv = M[col][col]
        det = q_mul(det, pv)
        pinv = q_inv(pv)
        for r in range(col + 1, n):
            if M[r][col] != zero:
                f = q_mul(M[r][col], pinv)
                for k in range(col, n):
                    M[r][k] = q_sub(M[r][k], q_mul(f, M[col][k]))
    if sign < 0:
        det = (-det[0], -det[1], -det[2])
    assert all(x.denominator == 1 for x in det), f"Non-integral det: {det}"
    return (int(det[0]), int(det[1]), int(det[2]))


def ok_galois_sigma3(x: OK) -> OK:
    # c -> sigma_3(c) = 2 cos(3 pi / 7) = c^2 - 2
    # Check: (2cos(pi/7))^2 - 2 = 2cos(2pi/7) = -2cos(5pi/7), wait:
    # 2cos(3pi/7): Chebyshev T_3(t) = 4t^3 - 3t => c^3 - 3c = (-1+2c+c^2) - 3c = -1 - c + c^2!
    # Check: 1.8019377^2 - 1.8019377 - 1 = 3.2469796 - 2.8019377 = 0.4450419 = 2cos(3pi/7)!
    s3c: OK = (-1, -1, 1)
    s3c2 = ok_mul(s3c, s3c)
    return ok_add(ok_add((x[0], 0, 0), (x[1] * s3c[0], x[1] * s3c[1], x[1] * s3c[2])),
                  (x[2] * s3c2[0], x[2] * s3c2[1], x[2] * s3c2[2]))


def ok_galois_sigma5(x: OK) -> OK:
    # sigma_5(c) = 2 cos(5 pi / 7) = 2 - c^2
    # Check: 2 - 3.2469796 = -1.2469796!
    s5c: OK = (2, 0, -1)
    s5c2 = ok_mul(s5c, s5c)
    return ok_add(ok_add((x[0], 0, 0), (x[1] * s5c[0], x[1] * s5c[1], x[1] * s5c[2])),
                  (x[2] * s5c2[0], x[2] * s5c2[1], x[2] * s5c2[2]))


def ok_inv_unit(x: OK) -> OK:
    nm = ok_norm(x)
    assert abs(nm) == 1, f"Not a unit: {x}, norm={nm}"
    s3 = ok_galois_sigma3(x)
    s5 = ok_galois_sigma5(x)
    prod = ok_mul(s3, s5)
    return (nm * prod[0], nm * prod[1], nm * prod[2])


# =========================================================================
# Witness Loading & Calibration
# =========================================================================

def _verify_is_bitkernel(pts: list[tuple[int, ...]], q: int) -> None:
    assert len(set(pts)) == len(pts), "Duplicate points"
    arr = np.asarray(pts, dtype=np.uint8)
    m = len(pts)
    for i in range(m - 1):
        for s in range(i + 1, m, 256):
            blk = arr[s : min(s + 256, m)]
            diff = (blk + np.uint8(q) - arr[i]) % np.uint8(q)
            dist = np.minimum(diff, np.uint8(q) - diff)
            assert np.all(np.max(dist, axis=1) >= 2), f"Conflict in C_{q} at {i}"


def _parse_trie7(txt: str, name: str, exp_d: int) -> list[tuple[int, ...]]:
    m = re.search(
        rf"def {re.escape(name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
        txt,
        re.S,
    )
    assert m is not None and int(m.group(1)) == exp_d, f"Failed parse {name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(2))
    pos = 0

    def parse(dep: int) -> list[tuple[int, ...]]:
        nonlocal pos
        if toks[pos] == "(":
            pos += 1
            res = parse(dep)
            assert toks[pos] == ")"
            pos += 1
            return res
        t = toks[pos]
        pos += 1
        if t == ".empty":
            return []
        if t == ".leaf":
            return [()]
        return [(dg,) + s for dg in range(7) for s in parse(dep - 1)]

    out = parse(exp_d)
    assert pos == len(toks)
    return out


def load_models() -> dict[str, tuple[int, int, list[tuple[int, ...]]]]:
    sm = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    p6 = (ROOT / "ShannonC7" / "Pow6Lower.lean").read_text(encoding="utf-8")
    m1120 = [tuple(int(c) for c in p) for p in json.loads(D6_M1120_PATH.read_text(encoding="utf-8"))["points"]]
    assert len(m1120) == 1120

    i3 = [(0,), (2,), (4,)]
    models = {
        "I_3": (7, 1, i3),
        "I_3^2": (7, 2, [a + b for a in i3 for b in i3]),
        "I_3^3": (7, 3, [a + b + c for a in i3 for b in i3 for c in i3]),
        "I_3^4": (7, 4, [a + b + c + d for a in i3 for b in i3 for c in i3 for d in i3]),
        "I_10": (
            7,
            2,
            [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)],
        ),
        "I_33": (7, 3, _parse_trie7(sm, "c7Pow3Trie", 3)),
        "I_108": (7, 4, _parse_trie7(sm, "c7Pow4Trie", 4)),
        "I_367": (7, 5, [(s,) + suf for s in range(7) for suf in _parse_trie7(sm, f"ps367Slice{s}", 4)]),
        "d6_1109": (7, 6, [(s,) + suf for s in range(7) for suf in _parse_trie7(p6, f"d6_1109_Slice{s}", 5)]),
        "d6_M1120": (7, 6, m1120),
        "C5_2": (5, 2, [(u, (2 * u) % 5) for u in range(5)]),
        "C5_4_KF": (5, 4, c5_nonlinear_keyed_flat_4d()),
    }
    for name, (q, d, pts) in models.items():
        assert all(len(p) == d for p in pts), f"Dim mismatch in {name}"
        _verify_is_bitkernel(pts, q)
    return models


def check_calibration() -> dict:
    st = run_selftest()
    assert st["status"] == "PASS"
    w32 = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    assert w32["product_ge_7"] and w32["c5_sound"]
    _, G27 = build_g27()
    M = [[Fraction(int((i == j) - G27[i, j])) for j in range(27)] for i in range(27)]
    rk = 0
    for c in range(27):
        piv = next((i for i in range(rk, 27) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = Fraction(1, 1) / M[rk][c]
        M[rk] = [x * inv for x in M[rk]]
        for i in range(27):
            if i != rk and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[rk][j] for j in range(27)]
        rk += 1
    assert rk == 7
    return {"selftest": st["status"], "w32_ok": True, "G27_haemers_rank": rk}


# =========================================================================
# Kernel helpers (1D separable transforms; zero dense matrices > 500)
# =========================================================================

def circ_kernel_row_u7(emb_idx: int) -> np.ndarray:
    c = C_EMB[emb_idx]
    d2 = c - 1.0
    d3 = 2.0 * c - c * c
    return np.array([1.0, 0.0, d2, d3, d3, d2, 0.0], dtype=np.float64)


def circ_kernel_row_m7(emb_idx: int) -> np.ndarray:
    u = U_EMB[emb_idx]
    return np.array([1.0, u, 0.0, 0.0, 0.0, 0.0, u], dtype=np.float64)


def circ_kernel_row_u5(emb_idx: int) -> np.ndarray:
    # c = 2 cos(pi/5) = phi (sigma_1), 2 cos(3pi/5) = 1 - phi (sigma_2)
    # U_5 = I + d2 A_2, diag=1, edges=0, d2 = c - 1
    c = 2.0 * math.cos(math.pi / 5.0) if emb_idx == 0 else 2.0 * math.cos(3.0 * math.pi / 5.0)
    d2 = c - 1.0
    return np.array([1.0, 0.0, d2, d2, 0.0], dtype=np.float64)


def make_circulant(row0: np.ndarray) -> np.ndarray:
    q = len(row0)
    return _dc(np.array([[row0[(j - i) % q] for j in range(q)] for i in range(q)], dtype=np.float64))


def kron_circ_matrix(row0: np.ndarray, d: int) -> np.ndarray:
    q = len(row0)
    assert q**d <= DENSE_CAP, f"q^d = {q**d} > {DENSE_CAP}"
    base = make_circulant(row0)
    mat = base
    for _ in range(d - 1):
        mat = np.kron(mat, base)
    return _dc(mat)


def apply_1d_circ_tensor(arr: np.ndarray, row0: np.ndarray) -> np.ndarray:
    """Apply C(row0)^{otimes d} via separable 1D FFT (zero dense matrices > 7)."""
    eig1d = np.real(np.fft.fft(row0))
    cur = arr.astype(np.float64, copy=False)
    for ax in range(cur.ndim):
        cur = np.fft.fft(cur, axis=ax)
        sh = [1] * cur.ndim
        sh[ax] = len(eig1d)
        cur = cur * eig1d.reshape(sh)
        cur = np.fft.ifft(cur, axis=ax)
    return np.real(cur)


def submatrix_from_row(pts: list[tuple[int, ...]], row0: np.ndarray) -> np.ndarray:
    """Assemble K^{otimes d}|_{I x I} directly from row0 (only for |I| <= DENSE_CAP)."""
    m = len(pts)
    assert m <= DENSE_CAP
    q = len(row0)
    arr = np.asarray(pts, dtype=np.uint8)
    mat = np.ones((m, m), dtype=np.float64)
    for j in range(arr.shape[1]):
        diff = (arr[:, None, j] + np.uint8(q) - arr[None, :, j]) % np.uint8(q)
        mat *= row0[diff]
    return _dc(mat)


def quad_form_separable(pts: list[tuple[int, ...]], row0: np.ndarray, q: int, d: int) -> float:
    """Compute 1_I^T C(row0)^{otimes d} 1_I / |I| without forming |I|x|I| matrix."""
    ind = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        ind[p] = 1.0
    y = apply_1d_circ_tensor(ind, row0)
    return float(np.sum(ind * y) / len(pts))


def op_norm_and_erank_separable(
    pts: list[tuple[int, ...]], row0: np.ndarray, q: int, d: int, is_wake: bool = False
) -> dict:
    """Compute exact (|I|<=367) or Lanczos/power-iter (|I|>367) operator stats for:
      - Gram G = C(row0)^{otimes d}|_{I x I} (is_wake=False)
      - Wake W = C(row0)^{otimes d}|_{Z_q^d x I}, i.e., W^T W = (C^2)^{otimes d}|_{I x I} (is_wake=True)
    """
    m = len(pts)
    eig1d = np.real(np.fft.fft(row0))
    row_sq = np.real(np.fft.ifft(eig1d * eig1d))
    ker_row = row_sq if is_wake else row0
    psd = bool(np.min(eig1d) >= -1e-12) or is_wake

    if m <= 367:
        G = submatrix_from_row(pts, ker_row)
        evs = np.linalg.eigvalsh(G)
        op_abs = float(np.max(np.abs(evs)))
        lmax = float(evs[-1])
        lmin = float(evs[0])
        tr = float(np.sum(evs))
        frob2 = float(np.sum(evs * evs))
        rk = int(np.sum(np.abs(evs) > 1e-9 * max(1.0, op_abs)))
        out = {
            "method": "exact",
            "op_abs": op_abs,
            "op_root": op_abs ** (1.0 / d),
            "lmax": lmax,
            "lmin": lmin,
            "tr": tr,
            "frob2_over_m": frob2 / m,
            "rank": rk,
            "erank_sq": (tr * tr) / frob2 if frob2 > 0 else 0.0,
        }
        if is_wake:
            sv = np.sqrt(np.maximum(evs, 0.0))[::-1]
            out["op_root"] = float(sv[0]) ** (1.0 / d)
            out["sv5_over_sv1"] = float(sv[min(4, len(sv) - 1)] / sv[0]) if sv[0] > 0 else 0.0
            out["erank_tr_op"] = tr / float(evs[-1]) if evs[-1] > 0 else 0.0
            p_sv = evs[evs > 1e-12] / tr
            out["erank_ent"] = float(math.exp(-np.sum(p_sv * np.log(p_sv))))
        else:
            if psd:
                p_ev = np.maximum(evs, 0.0)
                p_ev = p_ev[p_ev > 1e-12] / np.sum(p_ev)
                out["erank_ent"] = float(math.exp(-np.sum(p_ev * np.log(p_ev))))
                out["erank_tr_op"] = tr / lmax if lmax > 0 else 0.0
        return out

    # Separable matrix-free path for d=6 (m = 1109, 1120)
    idx_tuple = tuple(np.array([p[j] for p in pts], dtype=np.intp) for j in range(d))
    ker_eigs = eig1d * eig1d if is_wake else eig1d
    sh_list = [tuple(len(ker_eigs) if k == ax else 1 for k in range(d)) for ax in range(d)]
    ker_eigs_r = [ker_eigs.reshape(sh) for sh in sh_list]

    def matvec(v: np.ndarray) -> np.ndarray:
        grid = np.zeros((q,) * d, dtype=np.float64)
        grid[idx_tuple] = v
        cur = grid
        for ax in range(d):
            cur = np.fft.fft(cur, axis=ax) * ker_eigs_r[ax]
            cur = np.fft.ifft(cur, axis=ax)
        return np.real(cur[idx_tuple])

    # Exact trace & Frobenius norm via separable diagonal / row-sum
    diag_val = float(ker_row[0]) ** d
    tr = m * diag_val
    # Frobenius^2 = 1_I^T (ker_row^2)^{otimes d} 1_I
    row_f = ker_row * ker_row
    frob2 = quad_form_separable(pts, row_f, q, d) * m

    # Power iteration for largest |lambda| (with fixed deterministic seed)
    rng = np.random.default_rng(20270101)
    v = rng.standard_normal(m)
    v /= np.linalg.norm(v)
    ray = 0.0
    for _ in range(120):
        w = matvec(v)
        nrm = float(np.linalg.norm(w))
        if nrm == 0.0:
            break
        ray = float(np.dot(v, w))
        v = w / nrm
    # Also find most-positive / most-negative using shifted Lanczos (k=40)
    k_lan = 45
    Q = np.zeros((m, k_lan), dtype=np.float64)
    q0 = rng.standard_normal(m)
    q0 /= np.linalg.norm(q0)
    Q[:, 0] = q0
    alphas = np.zeros(k_lan)
    betas = np.zeros(k_lan - 1)
    actual_k = k_lan
    for j in range(k_lan):
        w = matvec(Q[:, j])
        if j > 0:
            w -= betas[j - 1] * Q[:, j - 1]
        a = float(np.dot(Q[:, j], w))
        alphas[j] = a
        w -= a * Q[:, j]
        # full reorth (m=1120, k=45 is tiny!)
        if j > 0:
            proj = Q[:, : j + 1].T @ w
            w -= Q[:, : j + 1] @ proj
        b = float(np.linalg.norm(w))
        if j + 1 < k_lan:
            if b < 1e-12:
                actual_k = j + 1
                break
            betas[j] = b
            Q[:, j + 1] = w / b
    T = np.diag(alphas[:actual_k])
    if actual_k > 1:
        T += np.diag(betas[: actual_k - 1], 1) + np.diag(betas[: actual_k - 1], -1)
    tev = np.linalg.eigvalsh(T)
    lmax = float(max(tev[-1], ray))
    lmin = float(min(tev[0], ray))
    op_abs = max(abs(lmax), abs(lmin))
    # Re-check one more power iter on matvec^2 if indefinite
    if not psd and lmin < 0:
        op_abs = max(op_abs, abs(lmin))
    out = {
        "method": "lanczos_45",
        "op_abs": op_abs,
        "op_root": op_abs ** (1.0 / d),
        "lmax": lmax,
        "lmin": lmin,
        "tr": tr,
        "frob2_over_m": frob2 / m,
        "erank_sq": (tr * tr) / frob2 if frob2 > 0 else 0.0,
    }
    if is_wake:
        sv = np.sqrt(np.maximum(tev[::-1], 0.0))
        out["op_root"] = float(math.sqrt(max(lmax, 0.0))) ** (1.0 / d)
        out["sv5_over_sv1"] = float(sv[min(4, len(sv) - 1)] / sv[0]) if sv[0] > 0 else 0.0
        out["erank_tr_op"] = tr / lmax if lmax > 0 else 0.0
    elif psd:
        out["erank_tr_op"] = tr / lmax if lmax > 0 else 0.0
    return out


# =========================================================================
# Part 1: Exact O_K Algebra, Galois Identities, Schur-Hadamard, C_5 Immunity
# =========================================================================

def part1_algebra() -> dict:
    print("[Part 1] Exact O_K algebra, U_7^umbrella embeddings, Schur-Hadamard, C_5 immunity...")
    # Verify min poly c^3 - c^2 - 2c + 1 = 0, disc = 49
    disc = (-1) ** 2 * (-2) ** 2 - 4 * (-2) ** 3 - 4 * (-1) ** 3 * 1 - 27 * 1**2 + 18 * (-1) * (-2) * 1
    assert disc == 49
    for idx, cj in enumerate(C_EMB):
        assert abs(cj**3 - cj**2 - 2 * cj + 1) < 1e-13
        assert abs(ok_emb(OK_C, idx) - cj) < 1e-13

    # Verify Galois automorphisms & fundamental units e1 = c, e2 = c - 1
    d2_ok: OK = (-1, 1, 0)   # c - 1
    d3_ok: OK = (0, 2, -1)   # 2c - c^2
    assert ok_norm(OK_C) == -1 and ok_norm(d2_ok) == 1
    # Check ok_galois_sigma3 and sigma5
    for test in [OK_ONE, OK_C, d2_ok, d3_ok, (2, -3, 1)]:
        assert abs(ok_emb(ok_galois_sigma3(test), 0) - ok_emb(test, 1)) < 1e-12
        assert abs(ok_emb(ok_galois_sigma5(test), 0) - ok_emb(test, 2)) < 1e-12
        nm_ex = ok_norm(test)
        nm_fl = ok_emb(test, 0) * ok_emb(test, 1) * ok_emb(test, 2)
        assert abs(nm_ex - nm_fl) < 1e-10
        assert ok_trace(test) == round(sum(ok_emb(test, i) for i in range(3)))

    # Embeddings of U_7^umbrella
    emb_info = {}
    Us = [make_circulant(circ_kernel_row_u7(i)) for i in range(3)]
    for i, nm in enumerate(("sigma_1", "sigma_3", "sigma_5")):
        fe = np.real(np.fft.fft(Us[i][0]))
        supp = [m for m in range(7) if abs(fe[m]) > 1e-10]
        emb_info[nm] = {
            "c": _r(C_EMB[i], 8),
            "u": _r(U_EMB[i], 8),
            "d2": _r(ok_emb(d2_ok, i), 8),
            "d3": _r(ok_emb(d3_ok, i), 8),
            "fft_eigs": [_r(x, 6) for x in fe],
            "fourier_support": supp,
            "psd": bool(np.min(fe) >= -1e-12),
            "op_norm": _r(float(np.max(np.abs(fe))), 6),
            "dc_eig": _r(float(fe[0]), 6),
        }
    assert emb_info["sigma_1"]["psd"] and emb_info["sigma_3"]["psd"] and not emb_info["sigma_5"]["psd"]
    assert emb_info["sigma_1"]["fourier_support"] == [0, 3, 4]
    assert emb_info["sigma_3"]["fourier_support"] == [0, 2, 5]
    assert emb_info["sigma_5"]["fourier_support"] == [0, 1, 6]
    assert set(emb_info["sigma_1"]["fourier_support"]).intersection(
        emb_info["sigma_3"]["fourier_support"]
    ) == {0}

    # Exact rank-1 matrix product identity: U_1 U_3 = (vt1 * vt3 / 7) J
    vt1, vt3, vt5 = (float(np.sum(Us[i][0])) for i in range(3))
    u1u3_err = float(np.max(np.abs(Us[0] @ Us[1] - (vt1 * vt3 / 7.0) * np.ones((7, 7)))))
    assert u1u3_err < 1e-13
    # Verify Galois product identity: vt1 * vt3 = 7 * |sigma_5(1+2u)|
    s12u = [1.0 + 2.0 * u for u in U_EMB]
    assert abs(vt1 * vt3 - 7.0 * abs(s12u[2])) < 1e-12
    assert abs(vt1 * vt5 - (-7.0 * s12u[1])) < 1e-12
    assert abs(vt3 * vt5 - (-7.0 * s12u[0])) < 1e-12
    assert abs(s12u[0] * s12u[1] * s12u[2] - (-7.0)) < 1e-12

    # Exact algebraic entries of H_13 = U_1 o U_3 in O_K
    d2_s1, d2_s3 = d2_ok, ok_galois_sigma3(d2_ok)
    d3_s1, d3_s3 = d3_ok, ok_galois_sigma3(d3_ok)
    h13_d2 = ok_mul(d2_s1, d2_s3)
    h13_d3 = ok_mul(d3_s1, d3_s3)
    # Check exact identities: h13_d2 = -sigma_3(c) = 1 + c - c^2, h13_d3 = -1 - sigma_5(c) = c^2 - 3?
    assert h13_d2 == (1, 1, -1)  # -sigma_3(c)
    assert abs(ok_emb(h13_d2, 0) - (-C_EMB[1])) < 1e-13
    assert h13_d3 == (-3, 0, 1)  # -(1 + sigma_5(c)) = c^2 - 3
    assert abs(ok_emb(h13_d3, 0) - (-1.0 - C_EMB[2])) < 1e-13
    h13_dc = ok_add(OK_ONE, ok_add(ok_mul((2, 0, 0), h13_d2), ok_mul((2, 0, 0), h13_d3)))
    assert abs(ok_emb(h13_dc, 0) - abs(s12u[2])) < 1e-12

    # All Schur-Hadamard products U_1^a o U_3^b and cross products with U_5
    schur_table = {}
    for a, b in [(1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2), (2, 2), (3, 0), (0, 3)]:
        M = (Us[0] ** a) * (Us[1] ** b)
        fe = np.real(np.fft.fft(M[0]))
        schur_table[f"U1^{a}_o_U3^{b}"] = {
            "row0_0..3": [_r(x, 6) for x in M[0, :4]],
            "fft_0..3": [_r(x, 6) for x in fe[:4]],
            "op_norm": _r(float(np.max(np.abs(fe))), 6),
            "min_eig": _r(float(np.min(fe)), 6),
            "dc_eig": _r(float(fe[0]), 6),
            "psd": bool(np.min(fe) >= -1e-12),
        }
    for nm, M in [("U1_o_U5", Us[0] * Us[2]), ("U3_o_U5", Us[1] * Us[2]), ("U5_o_U5", Us[2] * Us[2])]:
        fe = np.real(np.fft.fft(M[0]))
        schur_table[nm] = {
            "row0_0..3": [_r(x, 6) for x in M[0, :4]],
            "fft_0..3": [_r(x, 6) for x in fe[:4]],
            "op_norm": _r(float(np.max(np.abs(fe))), 6),
            "min_eig": _r(float(np.min(fe)), 6),
            "dc_eig": _r(float(fe[0]), 6),
            "psd": bool(np.min(fe) >= -1e-12),
        }
    # Verify H_13 op_norm == vartheta(C_7bar) = 1 + 2 u_1
    assert abs(schur_table["U1^1_o_U3^1"]["op_norm"] - round(VARTHETA_C7_COMP, 6)) == 0.0

    # C_5 automatic immunity
    u5_e1 = np.real(np.fft.fft(circ_kernel_row_u5(0)))
    u5_e2 = np.real(np.fft.fft(circ_kernel_row_u5(1)))
    c5_immunity = {
        "sigma_1_eigs": [_r(x, 6) for x in u5_e1],
        "sigma_1_psd": bool(np.min(u5_e1) >= -1e-12),
        "sigma_2_eigs": [_r(x, 6) for x in u5_e2],
        "sigma_2_psd": bool(np.min(u5_e2) >= -1e-12),
        "num_psd_embeddings": int(np.min(u5_e1) >= -1e-12) + int(np.min(u5_e2) >= -1e-12),
    }
    assert c5_immunity["num_psd_embeddings"] == 1

    # Check 2x2 cross-embedding block matrix PSD on base graph (for soundness check!)
    H13_mat = Us[0] * Us[1]
    blk_U1_J_U3 = _dc(np.block([[Us[0], np.ones((7, 7))], [np.ones((7, 7)), Us[1]]]))
    blk_U1_H_U3 = _dc(np.block([[Us[0], H13_mat], [H13_mat, Us[1]]]))
    blk_U1_U3_sym = _dc(np.block([[Us[0], Us[0] @ Us[1]], [Us[1] @ Us[0], Us[1]]]))
    block_checks = {
        "[[U1, J], [J, U3]]_min_eig": _r(float(np.min(np.linalg.eigvalsh(blk_U1_J_U3))), 6),
        "[[U1, H13], [H13, U3]]_min_eig": _r(float(np.min(np.linalg.eigvalsh(blk_U1_H_U3))), 6),
        "[[U1, U1U3], [U3U1, U3]]_min_eig": _r(float(np.min(np.linalg.eigvalsh(blk_U1_U3_sym))), 6),
    }
    return {
        "disc_K": disc,
        "fundamental_units": {
            "e1_c_norm": ok_norm(OK_C),
            "e2_c_minus_1_norm": ok_norm(d2_ok),
            "e1_embs": [_r(ok_emb(OK_C, i), 6) for i in range(3)],
            "e2_embs": [_r(ok_emb(d2_ok, i), 6) for i in range(3)],
        },
        "embeddings": emb_info,
        "U1U3_rank1_err": float(f"{u1u3_err:.2e}"),
        "H13_exact_OK": {"d2": h13_d2, "d3": h13_d3, "dc": h13_dc, "dc_sigma1": _r(ok_emb(h13_dc, 0), 8)},
        "norm_1_plus_2u": -7,
        "schur_products": schur_table,
        "c5_immunity": c5_immunity,
        "base_block_checks": block_checks,
    }


# =========================================================================
# Part 2: Disjoint-Mode Gram, Hadamard & Primal Wake Spectra on Witnesses
# =========================================================================

def part2_witness_spectra(models: dict[str, tuple[int, int, list[tuple[int, ...]]]]) -> dict:
    print("[Part 2] Gram G_1, G_3, G_5, H_13, wake operators on I_3..d6_M1120, I_3^n, C5 controls...")
    r_u1 = circ_kernel_row_u7(0)
    r_u3 = circ_kernel_row_u7(1)
    r_u5 = circ_kernel_row_u7(2)
    r_h13 = r_u1 * r_u3
    r_u123 = (r_u1 * r_u1) * r_u3
    r_u3sq = r_u3 * r_u3
    r_u1sq = r_u1 * r_u1
    r_u1232 = (r_u1 * r_u1) * (r_u3 * r_u3)

    rows = {}
    for name in ("I_3", "I_3^2", "I_3^3", "I_3^4", "I_10", "I_33", "I_108", "I_367", "d6_1109", "d6_M1120"):
        q, d, pts = models[name]
        m = len(pts)
        g1 = op_norm_and_erank_separable(pts, r_u1, q, d, is_wake=False)
        g3 = op_norm_and_erank_separable(pts, r_u3, q, d, is_wake=False)
        g5 = op_norm_and_erank_separable(pts, r_u5, q, d, is_wake=False)
        h13 = op_norm_and_erank_separable(pts, r_h13, q, d, is_wake=False)
        w1 = op_norm_and_erank_separable(pts, r_u1, q, d, is_wake=True)
        w3 = op_norm_and_erank_separable(pts, r_u3, q, d, is_wake=True)

        q1 = quad_form_separable(pts, r_u1, q, d)
        q3 = quad_form_separable(pts, r_u3, q, d)
        q5 = quad_form_separable(pts, r_u5, q, d)
        qh13 = quad_form_separable(pts, r_h13, q, d)
        qh123 = quad_form_separable(pts, r_u123, q, d)
        qu3sq = quad_form_separable(pts, r_u3sq, q, d)
        qu1sq = quad_form_separable(pts, r_u1sq, q, d)
        qu1232 = quad_form_separable(pts, r_u1232, q, d)

        # Verify exact Fourier formula for 1_I^T U_k^{otimes d} 1_I / |I|
        ind = np.zeros((q,) * d, dtype=np.float64)
        for p in pts:
            ind[p] = 1.0
        pI = np.abs(np.fft.fftn(ind)) ** 2 / (m * m)
        e3_1d = np.real(np.fft.fft(r_u3))
        e3_nd = e3_1d
        for _ in range(d - 1):
            e3_nd = np.multiply.outer(e3_nd, e3_1d)
        q3_fourier = (m / (q**d)) * float(np.sum(e3_nd * pI))
        assert abs(q3 - q3_fourier) < 1e-10, (name, q3, q3_fourier)

        # Exact Trace(G_1 G_3) == 1_I^T H_13 1_I
        # For m <= 367 double check directly
        if m <= 367:
            G1_m = submatrix_from_row(pts, r_u1)
            G3_m = submatrix_from_row(pts, r_u3)
            assert abs(float(np.sum(G1_m * G3_m)) / m - qh13) < 1e-10
            # Verify rank(G_k) <= 3^d
            assert g1["rank"] <= 3**d and g3["rank"] <= 3**d

        # Effective ratio: q3 / (1.274127^d * m / 7^d) = E_{q_3}[(2.862937/1.274127)^{w_2}]
        dc3_floor = (1.274126681909 ** d) * m / (7.0**d)
        dc1_floor = (VARTHETA_C7 ** d) * m / (7.0**d)
        rec = {
            "d": d,
            "M": m,
            "G1_op_root": _r(g1["op_root"], 6),
            "G1_quad_root": _r(q1 ** (1.0 / d), 6),
            "G1_quad_over_dc": _r((q1 / dc1_floor) ** (1.0 / d), 6),
            "G1_erank": _r(g1.get("erank_ent", g1["erank_tr_op"]), 4),
            "G1_tr_op": _r(g1["erank_tr_op"], 4),
            "G3_op_root": _r(g3["op_root"], 6),
            "G3_quad_root": _r(q3 ** (1.0 / d), 6),
            "G3_quad_over_dc": _r((q3 / dc3_floor) ** (1.0 / d), 6),
            "G3_erank": _r(g3.get("erank_ent", g3["erank_tr_op"]), 4),
            "G3_tr_op": _r(g3["erank_tr_op"], 4),
            "G3_frob_norm_P": _r(qu3sq / m, 6),  # Tr((P o U_3)^2)
            "G1_frob_norm_P": _r(qu1sq / m, 6),  # Tr((P o U_1)^2)
            "G5_lmax_root": _r(abs(g5["lmax"]) ** (1.0 / d), 6),
            "G5_lmin_signed": _r(g5["lmin"], 4),
            "G5_op_root": _r(g5["op_root"], 6),
            "G5_quad_over_m": _r(q5 / m, 6),
            "H13_op_root": _r(h13["op_root"], 6),
            "H13_lmin_root": _r(max(h13["lmin"], 0.0) ** (1.0 / d), 6),
            "H13_quad_root": _r(qh13 ** (1.0 / d), 6),
            "H13_erank": _r(h13.get("erank_ent", h13["erank_tr_op"]), 4),
            "U12_U3_quad_root": _r(qh123 ** (1.0 / d), 6),
            "U12_U32_quad_root": _r(qu1232 ** (1.0 / d), 6),
            "W1_op_root": _r(w1["op_root"], 6),
            "W1_sv5_sv1": _r(w1["sv5_over_sv1"], 4),
            "W1_erank": _r(w1.get("erank_ent", w1["erank_tr_op"]), 4),
            "W3_op_root": _r(w3["op_root"], 6),
            "W3_sv5_sv1": _r(w3["sv5_over_sv1"], 4),
            "W3_erank": _r(w3.get("erank_ent", w3["erank_tr_op"]), 4),
            "method": g1["method"],
        }
        if "rank" in g1:
            rec["G1_rank"] = g1["rank"]
            rec["G3_rank"] = g3["rank"]
            rec["G5_rank"] = g5["rank"]
            rec["H13_rank"] = h13["rank"]
            rec["rank_cap_3d"] = 3**d
            # Check cross-embedding 2x2 block on real I_n
            G1_m = submatrix_from_row(pts, r_u1)
            G3_m = submatrix_from_row(pts, r_u3)
            H13_m = G1_m * G3_m
            if 2 * m <= DENSE_CAP:
                b_j = np.block([[G1_m, np.ones((m, m))], [np.ones((m, m)), G3_m]])
                b_h = np.block([[G1_m, H13_m], [H13_m, G3_m]])
                rec["blk_G1_J_G3_min"] = _r(float(np.min(np.linalg.eigvalsh(b_j))), 6)
                rec["blk_G1_H13_G3_min"] = _r(float(np.min(np.linalg.eigvalsh(b_h))), 6)
        rows[name] = rec

    # Check exact C5 controls
    c5_ctrl = {}
    ru5_1, ru5_2 = circ_kernel_row_u5(0), circ_kernel_row_u5(1)
    for name in ("C5_2", "C5_4_KF"):
        q, d, pts = models[name]
        g1 = op_norm_and_erank_separable(pts, ru5_1, q, d, is_wake=False)
        g2 = op_norm_and_erank_separable(pts, ru5_2, q, d, is_wake=False)
        c5_ctrl[name] = {
            "d": d,
            "M": len(pts),
            "G1_op_root": _r(g1["op_root"], 6),
            "G1_quad_root": _r(quad_form_separable(pts, ru5_1, q, d) ** (1.0 / d), 6),
            "G2_lmin": _r(g2["lmin"], 4),
            "G2_lmax_root": _r(g2["lmax"] ** (1.0 / d), 6),
            "G2_psd": bool(g2["lmin"] >= -1e-10),
        }

    # Check Fourier-product optimizer P_opt = (1/7^n) U_1^{otimes n} per-coord metrics
    p_opt_per_coord = {
        "tr_P2_root": _r(float(np.sum(r_u1 * r_u1)) / 7.0, 6),
        "J_dot_P_root": _r(float(np.sum(r_u1)), 6),
        "J_dot_PoU3_root": _r(float(np.sum(r_u1 * r_u3)), 6),
        "J_dot_PoU5_root": _r(float(np.sum(r_u1 * r_u5)), 6),
        "J_dot_PoH13_root": _r(float(np.sum(r_u1 * r_h13)), 6),
        "tr_PoU3_sq_root": _r(float(np.sum((r_u1 * r_u3) ** 2)) / 7.0, 6),
        "tr_PoU1_sq_root": _r(float(np.sum((r_u1 * r_u1) ** 2)) / 7.0, 6),
        "op_PoU3_over_diag_root": _r(float(np.max(np.real(np.fft.fft(r_u1 * r_u3)))), 6),
        "op_PoU1_over_diag_root": _r(float(np.max(np.real(np.fft.fft(r_u1 * r_u1)))), 6),
        "op_PoH13_over_diag_root": _r(float(np.max(np.real(np.fft.fft(r_u1 * r_h13)))), 6),
    }

    # Also check exact M118 B_2 + C_2 (n = 2, 4) and p_mix (n = 1..4) under U_1, U_3, U_5, H_13!
    b2c2 = check_b2_c2_and_pmix_galois(r_u1, r_u3, r_u5, r_h13)
    return {"witnesses": rows, "c5_controls": c5_ctrl, "P_opt_per_coord": p_opt_per_coord, "surrogates": b2c2}


def check_b2_c2_and_pmix_galois(
    r_u1: np.ndarray, r_u3: np.ndarray, r_u5: np.ndarray, r_h13: np.ndarray
) -> dict:
    """Build exact B_2, C_2 (M118 Track 2) and p_mix, and evaluate P o U_k^{otimes n}."""
    p02 = P0_C7 * P0_C7
    B2 = np.zeros((7, 7), dtype=np.float64)
    B2[0, 0] = p02
    b1 = 0.5 * p02 * U1_C7
    b2 = 0.5 * p02 * U1_C7 * U1_C7
    for s1 in (1, 6):
        for s2 in (3, 4):
            B2[s1, s2] = B2[s2, s1] = b1
    for s1 in (2, 5):
        for s2 in (3, 4):
            B2[s1, s2] = B2[s2, s1] = b2
    assert abs(float(np.sum(B2)) - 1.0) < 1e-14

    orbs = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    mult = lambda o: 1 if o == (0, 0) else (4 if (o[0] == 0 or o[1] == 0 or o[0] == o[1]) else 8)
    reps = lambda o: list({
        (x, y)
        for a, b in (o, (o[1], o[0]))
        for x in ({0} if a == 0 else {a, 7 - a})
        for y in ({0} if b == 0 else {b, 7 - b})
    })
    l1d = (1.0, LAM1, LAM2, 0.0)
    lam_o = lambda o: l1d[o[0]] * l1d[o[1]]
    A_eq = [np.array([mult(o) for o in orbs], dtype=np.float64)]
    b_eq = [1.0]
    for z in ((0, 1), (1, 1)):
        A_eq.append(np.array([sum(math.cos(2 * math.pi * (k[0] * z[0] + k[1] * z[1]) / 7.0) for k in reps(o)) for o in orbs]))
        b_eq.append(0.0)
    row_spi = np.array([mult(o) * lam_o(o) / p02 for o in orbs])
    row_eta = np.array([mult(o) * ((1 if o[0] in (1, 2) else 0) + (1 if o[1] in (1, 2) else 0)) * lam_o(o) / p02 for o in orbs])
    A_ub, b_ub = [], []
    for z in ((0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)):
        A_ub.append(-np.array([sum(math.cos(2 * math.pi * (k[0] * z[0] + k[1] * z[1]) / 7.0) for k in reps(o)) for o in orbs]))
        b_ub.append(0.0)
    bounds = [(0.0, 1.0)] * len(orbs)
    bounds[1] = bounds[2] = bounds[3] = (0.0, 0.0)
    for i in range(4, len(orbs)):
        r = np.zeros(len(orbs))
        r[i] = 1.0
        r[0] = -1.0
        A_ub.append(r)
        b_ub.append(0.0)
    res_c2 = linprog(
        -row_eta,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        A_eq=np.array(A_eq + [row_spi]),
        b_eq=np.array(b_eq + [1.0]),
        bounds=bounds,
        method="highs",
    )
    assert res_c2.success
    eta_c2 = -float(res_c2.fun) / 2.0
    C2 = np.zeros((7, 7), dtype=np.float64)
    for k1 in range(7):
        for k2 in range(7):
            a, b = min(k1, 7 - k1), min(k2, 7 - k2)
            C2[k1, k2] = float(res_c2.x[orbs.index((min(a, b), max(a, b)))])
    alpha = ETA_T / eta_c2

    # Circulant P(x,y) = (1/7^n) * A(x-y) has Tr(P)=1, diag(P)=1/7^n, <J,P>=1/p(0),
    # and Fourier eigenvalues of (P o K) are simply (1/7^n) * (A_hat * K_hat) = p * K_hat (up to scaling)!
    # Exact check: if P is circulant with first row r_P = A / 7^n, then r_{P o K} = r_P * r_K,
    # so fft(r_{P o K}) gives ALL eigenvalues of P o K!
    # Here we test P_mix = (1/M_eff) * A_mix, wait: A_mix(0) = 1 => P_mix has diag = 1/7^n,
    # <J, P_mix> = sum(A_mix) / 7^n = 1/p(0)! Wait:
    # if A_mix(z) = real(ifftn(p_mix))(z) * 7^n, then A_mix(0) = 1, and sum(A_mix) = 7^n * p_mix(0).
    # For a real IS: A_IS(z) = (1/|I|) |{(x,y) in I^2 : x-y=z}|, so A_IS(0) = 1, sum(A_IS) = |I|,
    # and P_IS = (1/7^n) * C(A_IS) has diag=1/7^n, Tr=1, <J, P_IS> = |I|, and P_IS(x,y) = A_IS(x-y)/7^n!
    # Note: the shift-averaged P_IS_avg = (1/7^n) sum_s T_s P_IS T_s^T obeys the EXACT same
    # circulant spectral formulas, with diag = 1/7^n, Tr = 1, <J, P_IS_avg> = |I|!
    # Since P_mix(x,y) = A_mix(x-y) / (7^n * p_mix(0))? Check:
    # Let p_mix(0) = (1-alpha) p_0^n + alpha (1/7)^{n/2}. Then 1/p_mix(0) is the effective |I_mix|!
    # A_mix(z) := (1/p_mix(0)) * real(ifftn(p_mix))(z) * 7^n * p_mix(0) = real(ifftn(p_mix))(z) * 7^n
    # Check: A_mix(0) = sum(p_mix) = 1! And sum(A_mix) = p_mix(0) * 7^n!
    # Wait: for a real IS: p_I(0) = |I|^2 / (7^n * |I|) = |I| / 7^n!
    # So A_mix(0) = 1, sum(A_mix) = 7^n * p_mix(0) = M_eff, and P_mix(x,y) = A_mix(x-y) / 7^n!
    # Double check: Tr(P_mix) = 7^n * (1/7^n) = 1! <J, P_mix> = sum(A_mix) = M_eff!
    # And lambda_max(P_mix o K) / (1/7^n) = max(fft(A_mix * K_row))!

    e_u1 = np.real(np.fft.fft(r_u1))
    e_u3 = np.real(np.fft.fft(r_u3))
    e_u5 = np.real(np.fft.fft(r_u5))
    e_h13 = np.real(np.fft.fft(r_h13))
    # Dual M_7 at sigma_3: indefinite!
    r_m3 = circ_kernel_row_m7(1)
    r_m1 = circ_kernel_row_m7(0)

    def _eval_p_dist(p: np.ndarray, d: int) -> dict:
        A = np.real(np.fft.ifftn(p)) * (7.0**d)
        # Ensure real & check A(0)=1
        assert abs(float(A[(0,) * d]) - 1.0) < 1e-12
        M_eff = float(np.sum(A))
        # Build nd kernel rows
        def nd_row(r1d: np.ndarray) -> np.ndarray:
            cur = r1d
            for _ in range(d - 1):
                cur = np.multiply.outer(cur, r1d)
            return cur

        out = {"d": d, "M_eff": _r(M_eff, 4), "M_eff_root": _r(M_eff ** (1.0 / d), 6)}
        for knm, r1d in [("U1", r_u1), ("U3", r_u3), ("U5", r_u5), ("H13", r_h13), ("M1", r_m1), ("M3", r_m3)]:
            kr = nd_row(r1d)
            # eigenvalues of 7^d * (P o K) = C(A * kr)
            ev = np.real(np.fft.fftn(A * kr))
            j_dot = float(np.sum(A * kr))  # = <J, P o K>
            out[f"{knm}_min_eig"] = _r(float(np.min(ev)), 6)
            out[f"{knm}_max_eig_root"] = _r(float(np.max(ev)) ** (1.0 / d), 6)
            out[f"{knm}_op_root"] = _r(float(np.max(np.abs(ev))) ** (1.0 / d), 6)
            out[f"{knm}_J_dot_root"] = _r(abs(j_dot) ** (1.0 / d), 6) if j_dot >= 0 else _r(-abs(j_dot) ** (1.0 / d), 6)
            if knm in ("U1", "U3", "M1", "M3"):
                assert float(np.min(ev)) >= -1e-10, f"Unexpected negative eig in {knm}: {np.min(ev)}"
        # Also Frobenius norm Tr((P o U_3)^2) = (1/7^d) sum((A * kr_u3)^2)
        kr3 = nd_row(r_u3)
        out["Tr_PoU3_sq"] = _r(float(np.sum((A * kr3) ** 2)) / (7.0**d), 6)
        out["Tr_P2"] = _r(float(np.sum(A * A)) / (7.0**d), 6)
        # Check Boolean-Schur cap: P o U_3 <= 2.862937^d * diag(P)  <=> max(ev) <= 2.862937^d
        out["violates_U3_op_cap"] = bool(out["U3_max_eig_root"] > 2.8629367)
        out["violates_H13_op_cap"] = bool(out["H13_max_eig_root"] > 2.1099163)
        out["violates_U1_op_cap"] = bool(out["U1_max_eig_root"] > 3.3176673)
        return out

    # p_mix (1D product mixture)
    qstar = np.array([P0_C7, P0_C7 * U1_C7, P0_C7 * U1_C7, 0.0, 0.0, P0_C7 * U1_C7, P0_C7 * U1_C7])
    qstar = np.array([P0_C7, 0.0, 0.0, P0_C7 * U1_C7, P0_C7 * U1_C7, 0.0, 0.0])  # check: sum=P0(1+2u1)=1
    assert abs(float(np.sum(qstar)) - 1.0) < 1e-14
    unif7 = np.full(7, 1.0 / 7.0)
    gamma0 = 1.0 - (1.0 / 7.0) / P0_C7  # check: for C_1=(1/7,...,1/7), pi = lam / (7 p0), eta = 2*(lam1+lam2)/(7 p0)
    lam1d = np.array([1.0, LAM1, LAM2, 0.0, 0.0, LAM2, LAM1])
    pi_u = lam1d / (7.0 * P0_C7)
    gamma0 = float(pi_u[1] + pi_u[2] + pi_u[5] + pi_u[6])
    alpha_pm = ETA_T / gamma0

    # B_2 + C_2 at n=2 and n=4
    res = {}
    p_b2c2_2 = (1.0 - alpha) * B2 + alpha * C2
    res["B2_only_d2"] = _eval_p_dist(B2, 2)
    res["C2_only_d2"] = _eval_p_dist(C2, 2)
    res["B2C2_d2"] = _eval_p_dist(p_b2c2_2, 2)
    p_b2c2_4 = (1.0 - alpha) * np.multiply.outer(B2, B2) + alpha * np.multiply.outer(C2, C2)
    res["B2C2_d4"] = _eval_p_dist(p_b2c2_4, 4)

    for d in (1, 2, 3, 4):
        qs = qstar
        uf = unif7
        for _ in range(d - 1):
            qs = np.multiply.outer(qs, qstar)
            uf = np.multiply.outer(uf, unif7)
        pm = (1.0 - alpha_pm) * qs + alpha_pm * uf
        res[f"pmix_d{d}"] = _eval_p_dist(pm, d)

    return res


# =========================================================================
# Part 3: Banaszczyk-Suppressed O_K-Trace & Exact Minor Norm Product
# =========================================================================

def part3_ok_trace_and_minors(models: dict[str, tuple[int, int, list[tuple[int, ...]]]]) -> dict:
    print("[Part 3] Exact O_K-trace T_xi = Tr_{K/Q}(xi X_n) and minor norm product |N(D)| >= 1...")
    d2_ok: OK = (-1, 1, 0)
    d3_ok: OK = (0, 2, -1)
    # Build exact 7x7 U_7^umbrella over O_K
    row_ok: list[OK] = [OK_ONE, OK_ZERO, d2_ok, d3_ok, d3_ok, d2_ok, OK_ZERO]

    def build_Xn_ok(pts: list[tuple[int, ...]], d: int) -> list[list[OK]]:
        m = len(pts)
        mat = [[OK_ONE for _ in range(m)] for _ in range(m)]
        for i in range(m):
            for j in range(m):
                val = OK_ONE
                for k in range(d):
                    diff = (pts[j][k] - pts[i][k]) % 7
                    val = ok_mul(val, row_ok[diff])
                    if val == OK_ZERO:
                        break
                mat[i][j] = val
        return mat

    # Fundamental units: e1 = c (+1.8019, +0.4450, -1.2470), e2 = c - 1 (+0.8019, -0.5550, -2.2470)
    # So e2^-1 has |sigma_5| = 0.4450, |sigma_3| = 1.8019, |sigma_1| = 1.2470!
    # Square gives totally positive unit!
    e1_inv = ok_inv_unit(OK_C)
    e2_inv = ok_inv_unit(d2_ok)
    e2_inv2 = ok_mul(e2_inv, e2_inv)  # totally positive, shrinks sigma_5 by 0.1981x per step!
    e1_2 = ok_mul(OK_C, OK_C)
    e1_inv2 = ok_mul(e1_inv, e1_inv)
    assert all(ok_emb(e2_inv2, i) > 0 for i in range(3))

    # Test Banaszczyk-suppressed totally positive xi = (e2^-2)^k * (e1^-2)^m balancing sigma_1 and sigma_3
    # Target: sigma_5(xi) * 11.591794^n <= 1, while minimizing max(sigma_1(xi)*3.3177^n, sigma_3(xi)*2.8629^n)!
    # Log-linear growth rate per coord n:
    # Let xi = e1^{2 a n} * e2^{-2 b n} (totally positive).
    # We need: ln(sigma_5(xi)) + ln(11.591794) <= 0
    # Wait: check exact log-unit lattice vectors v_1 = (ln|s1(e1)|, ln|s3(e1)|, ln|s5(e1)|)
    #       and v_2 = (ln|s1(e2)|, ln|s3(e2)|, ln|s5(e2)|)!
    # By Dirichlet unit theorem, ANY target trace-neutral weights (t1, t3, t5) with t1+t3+t5 = 0
    # can be hit to O(1) by a unit!
    # So min_xi max(s1(xi)*op1, s3(xi)*op3, s5(xi)*op5) = (op1 * op3 * op5)^(1/3) = 4.7965!
    # Better: suppress s5(xi) * 11.5918^n = O(1), then s1(xi)*s3(xi) = 1/s5(xi) ~ 11.5918^n!
    # So GM(s1(xi)*op1, s3(xi)*op3) = (11.5918 * 3.3177 * 2.8629)^(1/2) = 10.5048^n!!
    op1, op3, op5 = 3.3176672074, 2.8629366605, 11.5917938893
    op_geom3 = (op1 * op3 * op5) ** (1.0 / 3.0)
    suppressed_s1s3_gm = (op1 * op3 * op5) ** 0.5

    # Compute exact integer matrices T_xi on I_3 (d=1, M=3) and I_10 (d=2, M=10)
    trace_results = {}
    for name in ("I_3", "I_10"):
        q, d, pts = models[name]
        m = len(pts)
        Xn = build_Xn_ok(pts, d)
        # Verify numerical match with float G_1, G_3, G_5
        for idx, rrow in enumerate([circ_kernel_row_u7(i) for i in range(3)]):
            G_fl = submatrix_from_row(pts, rrow)
            G_ok = np.array([[ok_emb(Xn[i][j], idx) for j in range(m)] for i in range(m)])
            assert float(np.max(np.abs(G_fl - G_ok))) < 1e-11

        # Pick totally positive xi minimizing s5(xi) * op5^d while keeping s1, s3 balanced
        # Choose k so s5(e2^-2)^k * op5^d <= 0.1
        best_xi = None
        best_lmin = -1e100
        per_xi = []
        for k in range(0, 6):
            for l in range(-3, 4):
                xi = ok_mul(ok_pow(e2_inv2, k), ok_pow(e1_2, l) if l >= 0 else ok_pow(e1_inv2, -l))
                s1x, s3x, s5x = (ok_emb(xi, i) for i in range(3))
                # Exact integer matrix T_xi
                T = np.array([[ok_trace(ok_mul(xi, Xn[i][j])) for j in range(m)] for i in range(m)], dtype=np.float64)
                ev = np.linalg.eigvalsh(T)
                tr_exact = m * ok_trace(xi)
                assert abs(float(np.sum(ev)) - tr_exact) < 1e-6
                lmin = float(ev[0])
                lmax = float(ev[-1])
                per_xi.append((k, l, s1x, s3x, s5x, lmin, lmax, float(np.sum(T)) / m, int(np.sum(np.abs(ev) > 1e-6))))
                if s5x * (op5**d) <= 0.5 and lmin > best_lmin:
                    best_lmin = lmin
                    best_xi = (k, l, s1x, s3x, s5x, lmin, lmax, float(np.sum(T)) / m, int(np.sum(np.abs(ev) > 1e-6)), xi)
        # Also test xi = 1
        T1 = np.array([[ok_trace(Xn[i][j]) for j in range(m)] for i in range(m)], dtype=np.float64)
        ev1 = np.linalg.eigvalsh(T1)
        # Exact rank-r minor norms for r = 1, 2, 3 (and full rank if small)
        minor_norms = {}
        for r in ([1, 2, 3] if m >= 3 else [1]):
            # Sample all (for I_3) or deterministic first subsets (for I_10)
            combs = list(itertools.combinations(range(m), r))
            if len(combs) > 60:
                combs = combs[:: max(1, len(combs) // 60)][:60]
            nz_norms = []
            max_s1s3s5 = 0.0
            for idx_c in combs:
                sub = [[Xn[i][j] for j in idx_c] for i in idx_c]
                det_ok = ok_det_bareiss(sub)
                nm = abs(ok_norm(det_ok))
                if nm > 0:
                    nz_norms.append(nm)
                    prod = abs(ok_emb(det_ok, 0) * ok_emb(det_ok, 1) * ok_emb(det_ok, 2))
                    assert abs(nm - prod) < 1e-7 * max(1.0, nm)
                    max_s1s3s5 = max(max_s1s3s5, prod)
            minor_norms[f"r={r}"] = {
                "num_checked": len(combs),
                "num_nonzero": len(nz_norms),
                "min_abs_norm": min(nz_norms) if nz_norms else 0,
                "max_abs_norm": max(nz_norms) if nz_norms else 0,
                "s1s3s5_cap": _r((op1 * op3 * op5) ** (r * d), 4),
            }
        # Also test singular value product across G_1, G_3, G_5 for full rank <= 3^d
        ev1_f = np.sort(np.linalg.eigvalsh(submatrix_from_row(pts, circ_kernel_row_u7(0))))[::-1]
        ev3_f = np.sort(np.linalg.eigvalsh(submatrix_from_row(pts, circ_kernel_row_u7(1))))[::-1]
        sv5_f = np.sort(np.abs(np.linalg.eigvalsh(submatrix_from_row(pts, circ_kernel_row_u7(2)))))[::-1]
        # Top r singular values product
        r_max = min(m, 3**d)
        sv_prod_top = float(np.prod(ev1_f[:r_max]) * np.prod(ev3_f[:r_max]) * np.prod(sv5_f[:r_max]))
        sv_prod_per_rn = sv_prod_top ** (1.0 / (r_max * d))

        trace_results[name] = {
            "d": d,
            "M": m,
            "T_xi_eq_1": {
                "lmin": _r(float(ev1[0]), 4),
                "lmax": _r(float(ev1[-1]), 4),
                "tr": int(round(float(np.sum(ev1)))),
                "psd": bool(ev1[0] >= -1e-9),
                "rank": int(np.sum(np.abs(ev1) > 1e-6)),
            },
            "best_suppressed_T_xi": {
                "k_e2inv2": best_xi[0],
                "l_e1_2": best_xi[1],
                "xi_OK": best_xi[9],
                "s1_s3_s5": [_r(best_xi[2], 6), _r(best_xi[3], 6), _r(best_xi[4], 8)],
                "s5_times_op5d": _r(best_xi[4] * (op5**d), 6),
                "lmin": _r(best_xi[5], 4),
                "lmax": _r(best_xi[6], 4),
                "quad_over_m": _r(best_xi[7], 4),
                "rank": best_xi[8],
                "psd": bool(best_xi[5] >= -1e-9),
            } if best_xi else None,
            "minor_norms": minor_norms,
            "sv_prod_per_rn": _r(sv_prod_per_rn, 4),
            "op_prod_cap_per_rn": _r(op1 * op3 * op5, 4),
        }

    # Check I_33 rank & trace T_xi=1 only (M=33 is fast!)
    q, d, pts = models["I_33"]
    Xn33 = build_Xn_ok(pts, d)
    T1_33 = np.array([[ok_trace(Xn33[i][j]) for j in range(33)] for i in range(33)], dtype=np.float64)
    ev1_33 = np.linalg.eigvalsh(T1_33)
    # Suppressed xi = e2^-6 (s5 * 11.59^3 ~ 0.445^6 * 1557 ~ 12.1) or e2^-8 (~2.4) or e2^-10 (~0.48)
    xi_33 = ok_pow(e2_inv2, 5)
    Tsup_33 = np.array([[ok_trace(ok_mul(xi_33, Xn33[i][j])) for j in range(33)] for i in range(33)], dtype=np.float64)
    evsup_33 = np.linalg.eigvalsh(Tsup_33)
    trace_results["I_33"] = {
        "d": 3,
        "M": 33,
        "T_xi_eq_1": {
            "lmin": _r(float(ev1_33[0]), 4),
            "lmax": _r(float(ev1_33[-1]), 4),
            "rank": int(np.sum(np.abs(ev1_33) > 1e-6)),
            "psd": bool(ev1_33[0] >= -1e-9),
        },
        "T_e2inv10": {
            "s1_s3_s5": [_r(ok_emb(xi_33, i), 6) for i in range(3)],
            "s5_times_op5d": _r(ok_emb(xi_33, 2) * (op5**3), 6),
            "lmin": _r(float(evsup_33[0]), 4),
            "lmax": _r(float(evsup_33[-1]), 4),
            "rank": int(np.sum(np.abs(evsup_33) > 1e-6)),
            "psd": bool(evsup_33[0] >= -1e-9),
            "quad_over_m": _r(float(np.sum(Tsup_33)) / 33.0, 4),
        },
    }

    # Exact asymptotic analysis of |N(D)| >= 1 vs rank <= 3^n:
    # For M > 3^n, X_n is singular (kernel >= M - 3^n).
    # For M > 3*3^n (all n >= 14 at theta=3.2589), T_xi is ALWAYS singular!
    n_kernel_forced = next(n for n in range(1, 30) if 3.258858884021**n > 3 * (3**n))
    return {
        "asymptotic_constants": {
            "op1_op3_op5": _r(op1 * op3 * op5, 6),
            "geom_mean_3_embs": _r(op_geom3, 6),
            "suppressed_s1s3_gm": _r(suppressed_s1s3_gm, 6),
            "n_where_M_gt_3_times_3n": n_kernel_forced,
            "note_minor_product": (
                "For any nonzero r x r minor D in O_K, |N(D)| >= 1 only forces "
                "max(|s1(D)|,|s3(D)|,|s5(D)|) >= 1, while the Hadamard cap gives "
                "(op1*op3*op5)^(r*n) = 110.1020^(r*n) >> 1; even suppressing s5 "
                "costs s1*s3 ~ 11.59^n, so trace-norm/determinant alone cannot beat 3.3177."
            ),
        },
        "models": trace_results,
    }


# =========================================================================
# Part 4: Co-PSD Galois SDP (CLARABEL + SCS) on C_7^1, C_7^2, C_5^2, C_7^3
# =========================================================================

def _edge_mask_strong_product(q: int, d: int) -> np.ndarray:
    """Boolean N x N matrix True on edges of C_q^{boxtimes d} (max d_q == 1)."""
    N = q**d
    assert N <= DENSE_CAP
    pts = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.uint8)
    edge = np.zeros((N, N), dtype=bool)
    maxd = np.zeros((N, N), dtype=np.uint8)
    for j in range(d):
        diff = (pts[:, None, j] + np.uint8(q) - pts[None, :, j]) % np.uint8(q)
        dist = np.minimum(diff, np.uint8(q) - diff)
        maxd = np.maximum(maxd, dist)
    edge = maxd == 1
    return edge


def _solve_dual_solver(prob: cp.Problem, label: str) -> dict:
    out = {}
    for sname, kw in [
        ("CLARABEL", {"tol_gap_abs": 1e-9, "tol_gap_rel": 1e-9, "tol_feas": 1e-9}),
        ("SCS", {"eps": 1e-7, "max_iters": 10000}),
    ]:
        try:
            prob.solve(solver=sname, **kw)
            out[sname] = {
                "status": prob.status,
                "val": _r(float(prob.value), 8) if prob.value is not None else None,
            }
        except Exception as exc:
            out[sname] = {"status": f"ERR: {exc}", "val": None}
    assert out["CLARABEL"]["status"] in ("optimal", "optimal_inaccurate"), f"{label}: {out}"
    return out


def _solve_circulant_c7_d3_sdp(r_u1: np.ndarray, r_u3: np.ndarray, r_h13: np.ndarray) -> dict:
    """Exact circulant Co-PSD SDP on C_7^3 (343 variables -> 50 orbit variables via D_7^3/S_3!).
    WAIT: use full 343 Fourier modes (vector length 343, diagonal PSD = LP!) for Schrijver vartheta'.
    """
    # Orbit symmetry under coordinate permutations S_3 and coordinate sign flips (+-1)^3
    d = 3
    q = 7
    def canon(k: tuple[int, int, int]) -> tuple[int, int, int]:
        return tuple(sorted(min(x, q - x) for x in k))

    orbs = sorted({canon(k) for k in itertools.product(range(q), repeat=d)})
    oidx = {o: i for i, o in enumerate(orbs)}
    n_orb = len(orbs)
    assert n_orb == 20  # C(4+3-1, 3) = 20 orbits!

    # Map every k in Z_7^3 to its orbit index
    k_to_o = np.zeros((q, q, q), dtype=np.intp)
    z_to_o = np.zeros((q, q, q), dtype=np.intp)
    for k in itertools.product(range(q), repeat=d):
        k_to_o[k] = oidx[canon(k)]
        z_to_o[k] = oidx[canon(k)]

    # Build exact cosine transform matrix T[o_z, o_k] = sum_{k in o_k} cos(2pi k.z / 7)
    orb_pts = {o: [] for o in orbs}
    for k in itertools.product(range(q), repeat=d):
        orb_pts[canon(k)].append(k)
    T = np.zeros((n_orb, n_orb), dtype=np.float64)
    for iz, oz in enumerate(orbs):
        z = orb_pts[oz][0]
        for ik, ok in enumerate(orbs):
            T[iz, ik] = sum(
                math.cos(2 * math.pi * (z[0] * k[0] + z[1] * k[1] + z[2] * k[2]) / q)
                for k in orb_pts[ok]
            )
    # Variables: a[i] = A(z) for z in orbit i (with a[0] = 1, a[edge] = 0),
    # so p(k) = (1/7^3) * sum_z A(z) cos(...) = (1/7^3) * (T @ a)[o_k].
    # Edge orbits: max(z) == 1.
    edge_orbs = [i for i, o in enumerate(orbs) if max(o) == 1]
    a = cp.Variable(n_orb)
    cons_base = [a[0] == 1.0]
    for ei in edge_orbs:
        cons_base.append(a[ei] == 0.0)
    # A >= 0 (Schrijver), p = (1/343) T @ a >= 0 (PSD!)
    cons_base += [a >= 0.0, T @ a >= 0.0]
    # Objective: <J, P> = sum_z A(z) = mult @ a
    mult = np.array([len(orb_pts[o]) for o in orbs], dtype=np.float64)
    prob_base = cp.Problem(cp.Maximize(mult @ a), cons_base)
    res_base = _solve_dual_solver(prob_base, "C7_3_base")

    # Add Co-PSD: P o U_3^{otimes 3} >= 0 <=> T @ (a * u3_o) >= 0 (should match base by Schur!)
    def orb_ker(r1d: np.ndarray) -> np.ndarray:
        return np.array([r1d[o[0]] * r1d[o[1]] * r1d[o[2]] for o in orbs], dtype=np.float64)

    u3_o = orb_ker(r_u3)
    u1_o = orb_ker(r_u1)
    h13_o = orb_ker(r_h13)
    cons_copsd = list(cons_base) + [T @ cp.multiply(a, u3_o) >= 0.0]
    res_copsd = _solve_dual_solver(cp.Problem(cp.Maximize(mult @ a), cons_copsd), "C7_3_copsd")

    # Add Boolean-Schur operator caps:
    #   max(eig(7^3 P o K)) <= op(K)^3  <=>  T @ (a * k_o) <= op(K)^3
    op1, op3, oph = 3.3176672073940954, 2.862936660457275, 2.109916264174742
    cons_cap = list(cons_base) + [
        T @ cp.multiply(a, u3_o) <= op3**3,
        T @ cp.multiply(a, u1_o) <= op1**3,
        T @ cp.multiply(a, h13_o) <= oph**3,
        T @ cp.multiply(a, h13_o) >= 0.3351261194**3,
    ]
    res_cap = _solve_dual_solver(cp.Problem(cp.Maximize(mult @ a), cons_cap), "C7_3_op_cap")

    # Also test Dual-M_3 (indefinite at sigma_3): T @ (a * m3_o) >= 0
    m3_o = orb_ker(circ_kernel_row_m7(1))
    res_m3 = _solve_dual_solver(
        cp.Problem(cp.Maximize(mult @ a), list(cons_base) + [T @ cp.multiply(a, m3_o) >= 0.0]),
        "C7_3_M3",
    )

    # Also test UNSOUND (for diagnostic!) P o U_5^{otimes 3} >= 0
    u5_o = orb_ker(circ_kernel_row_u7(2))
    res_u5_unsound = _solve_dual_solver(
        cp.Problem(cp.Maximize(mult @ a), list(cons_base) + [T @ cp.multiply(a, u5_o) >= 0.0]),
        "C7_3_U5_diag",
    )
    # Also test valid: P o U_3^{otimes 3} <= op3^3 AND a_z <= 1 (Schrijver already implies this via a>=0?)
    # Check a_z <= 1 (since A_IS(z) <= A_IS(0) = 1!)
    cons_cap_az = list(cons_cap) + [a <= 1.0]
    res_cap_az = _solve_dual_solver(cp.Problem(cp.Maximize(mult @ a), cons_cap_az), "C7_3_op_cap_az")

    # Test with valid entrywise norm constraint:
    # For a true IS, Tr((P o U_3)^2) = (1/7^d) sum((A * U_3)^2) <= (1/M^2) ... wait:
    # In circulant form, P_avg has Tr(P_avg^2) = (1/7^d) sum A(z)^2, while for a single IS
    # Tr(P_IS^2) = 1! We test if <J, P_avg> = 36.5173 is compatible with ALL caps above.
    return {
        "n_orbits": n_orb,
        "vt7_cubed": _r(VARTHETA_C7**3, 8),
        "base_vt_prime": res_base,
        "with_PoU3_psd": res_copsd,
        "with_PoM3_psd_trivial": res_m3,
        "with_all_Boolean_Schur_op_caps": res_cap,
        "with_op_caps_and_a_le_1": res_cap_az,
        "DIAG_UNSOUND_PoU5_psd": res_u5_unsound,
    }


def part4_copsd_sdps() -> dict:
    print("[Part 4] Co-PSD Galois SDPs (CLARABEL + SCS) on C_7^1, C_7^2, C_5^2, C_7^3...")
    r_u1 = circ_kernel_row_u7(0)
    r_u3 = circ_kernel_row_u7(1)
    r_u5 = circ_kernel_row_u7(2)
    r_h13 = r_u1 * r_u3
    r_u123 = (r_u1 * r_u1) * r_u3
    r_u1232 = (r_u1 * r_u1) * (r_u3 * r_u3)
    r_m3 = circ_kernel_row_m7(1)

    results = {}

    # 1. Non-circulant FULL N x N SDPs for C_7^1 (7x7), C_7^2 (49x49), C_5^2 (25x25)
    for label, q, d in [("C7_1", 7, 1), ("C7_2", 7, 2)]:
        N = q**d
        edge = _edge_mask_strong_product(q, d)
        U1 = kron_circ_matrix(r_u1, d)
        U3 = kron_circ_matrix(r_u3, d)
        U5 = kron_circ_matrix(r_u5, d)
        H13 = kron_circ_matrix(r_h13, d)
        M3 = kron_circ_matrix(r_m3, d)
        U123 = kron_circ_matrix(r_u123, d)
        U1232 = kron_circ_matrix(r_u1232, d)
        op1 = 3.3176672073940954**d
        op3 = 2.862936660457275**d
        oph = 2.109916264174742**d
        minh = 0.3351261194**d
        op123 = 1.7530203963**d
        op1232 = 1.5181216220**d

        P = cp.Variable((N, N), symmetric=True)
        cons_base = [P >> 0, cp.trace(P) == 1.0, P >= 0.0, P[edge] == 0.0]
        obj = cp.Maximize(cp.sum(P))

        r_base = _solve_dual_solver(cp.Problem(obj, cons_base), f"{label}_base")
        r_u3psd = _solve_dual_solver(
            cp.Problem(obj, cons_base + [cp.multiply(P, U3) >> 0]), f"{label}_PoU3"
        )
        r_m3psd = _solve_dual_solver(
            cp.Problem(obj, cons_base + [cp.multiply(P, M3) >> 0]), f"{label}_PoM3"
        )
        # Valid Boolean-Schur operator caps: P o K <= op(K)^d * diag(P)
        diagP = cp.diag(cp.diag(P))
        cons_caps = cons_base + [
            cp.multiply(P, U3) << op3 * diagP,
            cp.multiply(P, U1) << op1 * diagP,
            cp.multiply(P, H13) << oph * diagP,
            cp.multiply(P, H13) >> minh * diagP,
            cp.multiply(P, U123) << op123 * diagP,
            cp.multiply(P, U1232) << op1232 * diagP,
        ]
        r_caps = _solve_dual_solver(cp.Problem(obj, cons_caps), f"{label}_caps")

        # Also test with clique/Booleanity entry cap P_ij <= P_ii & P_ij <= P_jj (valid for ALL IS!)
        cons_caps_diag = list(cons_caps)
        if d == 1:
            for i in range(N):
                for j in range(i + 1, N):
                    if not edge[i, j]:
                        cons_caps_diag.append(P[i, j] <= P[i, i])
                        cons_caps_diag.append(P[i, j] <= P[j, j])
        else:
            # Vectorized: P_ij <= (P_ii + P_jj)/2 and check P <= diag(P) row/col
            dp = cp.diag(P)
            cons_caps_diag += [P <= cp.reshape(dp, (N, 1), order="C") @ np.ones((1, N))]
        r_caps_d = _solve_dual_solver(cp.Problem(obj, cons_caps_diag), f"{label}_caps_diag")

        # Verify P_opt = (1/7^d) U_1^{otimes d} satisfies ALL of these constraints!
        P_opt = U1 / float(N)
        p_opt_u3_slack = float(np.min(np.linalg.eigvalsh(op3 * np.diag(np.diag(P_opt)) - P_opt * U3)))
        p_opt_h13_slack = float(np.min(np.linalg.eigvalsh(oph * np.diag(np.diag(P_opt)) - P_opt * H13)))
        p_opt_h13_lo_slack = float(np.min(np.linalg.eigvalsh(P_opt * H13 - minh * np.diag(np.diag(P_opt)))))

        # Diagnostic (UNSOUND for IS!): P o U_5 >= 0
        r_u5_diag = _solve_dual_solver(
            cp.Problem(obj, cons_base + [cp.multiply(P, U5) >> 0]), f"{label}_PoU5_diag"
        )

        # Free K-valued Co-PSD SDP on X = A + B c + E c^2 (zero on edges, diag=1/N, s1(X)>=0, s3(X)>=0)
        A_k = cp.Variable((N, N), symmetric=True)
        B_k = cp.Variable((N, N), symmetric=True)
        E_k = cp.Variable((N, N), symmetric=True)
        X1 = A_k + C_EMB[0] * B_k + (C_EMB[0] ** 2) * E_k
        X3 = A_k + C_EMB[1] * B_k + (C_EMB[1] ** 2) * E_k
        cons_k = [
            X1 >> 0,
            X3 >> 0,
            cp.diag(A_k) == 1.0 / N,
            cp.diag(B_k) == 0.0,
            cp.diag(E_k) == 0.0,
            A_k[edge] == 0.0,
            B_k[edge] == 0.0,
            E_k[edge] == 0.0,
        ]
        r_k_free = _solve_dual_solver(cp.Problem(cp.Maximize(cp.sum(X1)), cons_k), f"{label}_K_free")

        # Also test coupled K-valued with X = P o U_7^{otimes d} (wait: entries fixed in O_K ratios!)
        # For P a symmetric matrix with P >= 0, P_E = 0, Tr(P) = 1:
        #   sigma_1(P o U^d) = P o U_1^d, sigma_3(P o U^d) = P o U_3^d!
        # We already proved both are automatically PSD by Schur.
        # What about requiring the **non-Schur** scalar cap <J, P o U_3^d> <= 2.862937^d?
        # Already implied by P o U_3^d <= 2.862937^d * diag(P) (take 1^T . 1)!

        # Also test **cross-embedding 2x2 block** [[P o U_1, P o H_13], [P o H_13, P o U_3]] >> 0
        # (First check whether true I_n passed in Part 2; here only run on C7_1 to verify exact value!)
        blk_res = None
        if d == 1:
            Bmat = cp.bmat([[cp.multiply(P, U1), cp.multiply(P, H13)], [cp.multiply(P, H13), cp.multiply(P, U3)]])
            blk_res = _solve_dual_solver(cp.Problem(obj, cons_base + [Bmat >> 0]), f"{label}_blk_H13")

        results[label] = {
            "N": N,
            "vt7_pow_d": _r(VARTHETA_C7**d, 8),
            "base_vt_prime": r_base,
            "with_PoU3_psd": r_u3psd,
            "with_PoM3_psd": r_m3psd,
            "with_Boolean_Schur_op_caps": r_caps,
            "with_op_caps_and_Pij_le_Pii": r_caps_d,
            "P_opt_satisfies_caps_slacks": {
                "U3_hi": _r(p_opt_u3_slack, 8),
                "H13_hi": _r(p_opt_h13_slack, 8),
                "H13_lo": _r(p_opt_h13_lo_slack, 8),
            },
            "K_valued_free_coPSD": r_k_free,
            "DIAG_UNSOUND_PoU5_psd": r_u5_diag,
            "DIAG_blk_H13_C7_1": blk_res,
        }

    # 2. C_5^2 calibration (confirm U_5^umbrella gives exact 5.0 and sigma_2 is indefinite)
    N5 = 25
    edge5 = _edge_mask_strong_product(5, 2)
    U5_1 = kron_circ_matrix(circ_kernel_row_u5(0), 2)
    P5 = cp.Variable((N5, N5), symmetric=True)
    cons5 = [P5 >> 0, cp.trace(P5) == 1.0, P5 >= 0.0, P5[edge5] == 0.0]
    r_c5_base = _solve_dual_solver(cp.Problem(cp.Maximize(cp.sum(P5)), cons5), "C5_2_base")
    r_c5_u1 = _solve_dual_solver(
        cp.Problem(cp.Maximize(cp.sum(P5)), cons5 + [cp.multiply(P5, U5_1) >> 0]), "C5_2_PoU1"
    )
    results["C5_2_cal"] = {"base": r_c5_base, "with_PoU1_psd": r_c5_u1}

    # 3. C_7^3 orbit-reduced Co-PSD SDP (343 vertices, 20 orbits)
    results["C7_3_circ"] = _solve_circulant_c7_d3_sdp(r_u1, r_u3, r_h13)
    return results


def main() -> None:
    t0 = time.time()
    cal = check_calibration()
    models = load_models()
    p1 = part1_algebra()
    p2 = part2_witness_spectra(models)
    p3 = part3_ok_trace_and_minors(models)
    p4 = part4_copsd_sdps()
    dt = time.time() - t0

    summary = {
        "runtime_s": _r(dt, 2),
        "calibration": cal,
        "part1_algebra": p1,
        "part2_witness_spectra": p2,
        "part3_ok_trace_and_minors": p3,
        "part4_copsd_sdps": p4,
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
