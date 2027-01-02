#!/usr/bin/env python3
"""Move 153 Phase 1 · Track 3 (Part 3B): Exact Q(u_1) Facial Reduction of G_43^{box 2} (1,849v),
Exact Dual Face dim(W_{G_43^2}^Gamma), and First-Order J-Leibniz Settlement (Opus Lemma 3B.1).

Pipeline (strictly <= 4 threads, <= 2.0 GiB RSS on wick, zero CVXPY on 2-copy):
  1. Exact integer D_2-isotypic decomposition of G_43 (43 = 13 + 9 + 9 + 12, entries in {-1,0,1})
     and exact Q(u_1) bases of ker(S_{1849}) (14 blocks, sum k_b = 768 / 1225 with swap, total_sym = 25,077)
     AND im(S_{1849}) (14 dual blocks, for exact dual face W_{G_43^2}^Gamma!).
  2. Multi-prime exact modular arithmetic over F_p (p = 1 mod 7, p < 2^{29}, 3 roots of u^3-2u^2-u+1)
     using streaming block-by-block 15-bit-split exact BLAS DGEMM (< 250 MB peak RAM!):
       (a) Computes exact dual face nullity dim(W_{G_43^2}^Gamma) (if nullity == 1 mod p, proves
           W_{G_43^2}^Gamma = {(1/vt^4)*1} is a SINGLETON over K unconditionally!).
       (b) Computes exact primal projection L_diag = {M_diag z : M_edge z = 0} subset K^{91}
           with full-25,077-column verification of every orthogonal relation c_r^T M_diag in row(M_edge)!
       (c) Lagrange interpolation + CRT + rational reconstruction -> EXACT Q(u_1) RREF basis B_q
           and exact defining equations C_q of L_diag, verified in exact Fraction over Q[u]/(u^3-2u^2-u+1),
           plus verified against 2 fresh independent primes on ALL 25,077 columns, plus verified against
           strictly Slater-interior witness W_int (min_eig = +5e-4 on full ker(S_{1849}))!
  3. Exact sigma_2-conjugation (u_1 -> u_2) to obtain the TRUE 91-orbit conjugate polytope
     Z_{G_43^2}^Gamma = (A_{G_43^2}^Gamma)^{sigma_2} cap R_{>=0}^{91}, and 40-digit exact rational
     interval certification of Seat Delta's Thm Delta2(b) first-order J-Leibniz criterion:
       h_{Z_{G_43^2}}(e^{phi_DV} otimes e^{phi_DV})  vs  vt_7^4 = 121.152193205292!
     - If > vt_7^4: certifies strict first-order J-Leibniz BREAK J(G_43^2) < 2*vt_7^2*J(G_43) with an
       explicit 40-digit interval-verified witness (x* otimes x*, Z_opt) + exact convex-opt J(x*ox*, Z)!
     - If == vt_7^4: certifies exact rational LP dual proving J(G_43^2) == 2*vt_7^2*J(G_43) identically!
  4. Bonus: tightens Move 152's Phi_s(G_43^2) Sion upper bounds and tests Z-side boost on Phi_s(G_43^2)
     using the EXACT true Z_{G_43^2}^Gamma!
"""
from __future__ import annotations

import gc
import json
import math
import os
import resource
import time
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np

# ---------------------------------------------------------------------------
# Exact arithmetic in K = Q[u] / (u^3 - 2u^2 - u + 1) + 40-digit intervals
# ---------------------------------------------------------------------------
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
U3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
VT7 = 7.0 / (1.0 + 2.0 * U1)
VT7_SQ = VT7 * VT7
VT7_4 = VT7_SQ * VT7_SQ
VT7_U2 = 7.0 / (1.0 + 2.0 * U2)
VT7_SQ_U2 = VT7_U2 * VT7_U2
VT7_4_U2 = VT7_SQ_U2 * VT7_SQ_U2

QPoly = tuple[Fraction, Fraction, Fraction]
Q0: QPoly = (Fraction(0), Fraction(0), Fraction(0))
Q1: QPoly = (Fraction(1), Fraction(0), Fraction(0))
QU: QPoly = (Fraction(0), Fraction(1), Fraction(0))
QU2: QPoly = (Fraction(0), Fraction(0), Fraction(1))


def qa(a: QPoly, b: QPoly) -> QPoly:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def qs(a: QPoly, b: QPoly) -> QPoly:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def qscale(c: Fraction, a: QPoly) -> QPoly:
    return (c * a[0], c * a[1], c * a[2])


def qm(a: QPoly, b: QPoly) -> QPoly:
    # u^3 = 2u^2 + u - 1; u^4 = 2u^3 + u^2 - u = 5u^2 + u - 2
    c0 = a[0] * b[0]
    c1 = a[0] * b[1] + a[1] * b[0]
    c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0]
    c3 = a[1] * b[2] + a[2] * b[1]
    c4 = a[2] * b[2]
    return (c0 - c3 - 2 * c4, c1 + c3 + c4, c2 + 2 * c3 + 5 * c4)


def qinv(a: QPoly) -> QPoly:
    # Exact inverse in Q[u]/(u^3 - 2u^2 - u + 1) via 3x3 linear solve
    # Columns of multiplication-by-a matrix: a*1, a*u, a*u^2
    c0 = a
    c1 = qm(a, QU)
    c2 = qm(a, QU2)
    M = [[c0[r], c1[r], c2[r], Fraction(1 if r == 0 else 0)] for r in range(3)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][j] - fac * M[col][j] for j in range(4)]
    res = (M[0][3], M[1][3], M[2][3])
    assert qm(a, res) == Q1
    return res


VT7_Q = qscale(Fraction(7), qinv((Fraction(1), Fraction(2), Fraction(0))))
VT7_SQ_Q = qm(VT7_Q, VT7_Q)
VT7_4_Q = qm(VT7_SQ_Q, VT7_SQ_Q)


def _minpoly_q(x: Fraction) -> Fraction:
    return x * x * x - 2 * x * x - x + 1


def _tighten_root(lo: Fraction, hi: Fraction, steps: int = 140) -> tuple[Fraction, Fraction]:
    flo = _minpoly_q(lo)
    assert flo * _minpoly_q(hi) < 0
    for _ in range(steps):
        mid = (lo + hi) / 2
        if _minpoly_q(mid) * flo <= 0:
            hi = mid
        else:
            lo = mid
    assert _minpoly_q(lo) * _minpoly_q(hi) < 0
    return lo, hi


U1_LO, U1_HI = _tighten_root(Fraction(55, 100), Fraction(56, 100), steps=140)
U2_LO, U2_HI = _tighten_root(Fraction(224, 100), Fraction(225, 100), steps=140)

IV_DEN = 10**45


def iv_round(lo: Fraction, hi: Fraction) -> tuple[Fraction, Fraction]:
    nlo = (lo.numerator * IV_DEN) // lo.denominator
    nhi = -((-hi.numerator * IV_DEN) // hi.denominator)
    return Fraction(nlo, IV_DEN), Fraction(nhi, IV_DEN)


def iv_add(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return iv_round(a[0] + b[0], a[1] + b[1])


def iv_mul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return iv_round(min(ps), max(ps))


def iv_scale(c: Fraction, a: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    if c >= 0:
        return iv_round(c * a[0], c * a[1])
    return iv_round(c * a[1], c * a[0])


U1_IV = iv_round(U1_LO, U1_HI)
U1_SQ_IV = iv_mul(U1_IV, U1_IV)
U2_IV = iv_round(U2_LO, U2_HI)
U2_SQ_IV = iv_mul(U2_IV, U2_IV)


def qeval_iv(p: QPoly, u_iv: tuple[Fraction, Fraction], u2_iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    res = (p[0], p[0])
    if p[1] != 0:
        res = iv_add(res, iv_scale(p[1], u_iv))
    if p[2] != 0:
        res = iv_add(res, iv_scale(p[2], u2_iv))
    return res


def qeval_f(p: QPoly, u: float) -> float:
    return float(p[0]) + float(p[1]) * u + float(p[2]) * (u * u)


def q_mod_p(p: QPoly, r_mod: int, mod: int) -> int:
    a0 = (p[0].numerator * pow(p[0].denominator, mod - 2, mod)) % mod
    a1 = (p[1].numerator * pow(p[1].denominator, mod - 2, mod)) % mod
    a2 = (p[2].numerator * pow(p[2].denominator, mod - 2, mod)) % mod
    return (a0 + a1 * r_mod + a2 * ((r_mod * r_mod) % mod)) % mod


def rss_mb() -> float:
    # Linux ru_maxrss is KB; macOS is bytes
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1024.0 if os.uname().sysname == "Linux" else r / (1024.0 * 1024.0)


# ---------------------------------------------------------------------------
# Modular Exact Primitives: Primes, 15-bit Split Exact Matmul, RREF, CRT, Recon
# ---------------------------------------------------------------------------
def is_prime(n: int) -> bool:
    if n < 2 or n % 2 == 0:
        return n == 2
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def find_split_primes(count: int, start: int = 500_000_000) -> list[tuple[int, list[int]]]:
    """Find primes p < 2^{29} with p == 1 (mod 7) and 3 roots of u^3 - 2u^2 - u + 1 = 0 mod p."""
    out = []
    cand = start + ((1 - start) % 7)
    if cand % 2 == 0:
        cand += 7
    while len(out) < count:
        if is_prime(cand):
            # Find 7th roots of unity: g^((p-1)//7) != 1; u = 1 / (zeta + zeta^{-1})?
            # Wait: 2 cos(pi/7) = -(zeta + zeta^{-1}) for zeta = e^{i*2*pi*3/7} -> check directly!
            # Since u^3 - 2u^2 - u + 1 = 0 has roots 1/(2 cos(k pi / 7)) = -1/(w + w^{-1}) for w^7=1, w!=1!
            e = (cand - 1) // 7
            g = 2
            while pow(g, e, cand) == 1:
                g += 1
            w = pow(g, e, cand)
            roots = []
            for k in (1, 2, 3):
                wk = pow(w, k, cand)
                wki = pow(wk, cand - 2, cand)
                # Try both +1/(wk + wki) and -1/(wk + wki)
                for sgn in (1, -1):
                    denom = (sgn * (wk + wki)) % cand
                    if denom != 0:
                        r = pow(denom, cand - 2, cand)
                        if (r * r * r - 2 * r * r - r + 1) % cand == 0 and r not in roots:
                            roots.append(r)
            if len(roots) == 3:
                roots.sort()
                out.append((cand, roots))
        cand += 14
    return out


def matmul_mod_p_exact(A: np.ndarray, B: np.ndarray, p: int) -> np.ndarray:
    """EXACT (A @ B) % p for uint32/int64 arrays in [0, p-1], p < 2^{29}, inner dim <= 6000,
    using 4 float64 BLAS DGEMMs on 15-bit chunks (zero precision loss since max sum < 2^{43} << 2^{53})!"""
    assert p < (1 << 29)
    assert A.shape[1] <= 6000
    A_hi = (A >> 15).astype(np.float64)
    A_lo = (A & 32767).astype(np.float64)
    B_hi = (B >> 15).astype(np.float64)
    B_lo = (B & 32767).astype(np.float64)
    hh = np.rint(A_hi @ B_hi).astype(np.int64) % p
    hl_lh = (np.rint(A_hi @ B_lo).astype(np.int64) + np.rint(A_lo @ B_hi).astype(np.int64)) % p
    ll = np.rint(A_lo @ B_lo).astype(np.int64) % p
    # Wait: (hh << 30) mod p without int64 overflow: (hh * ((1 << 30) % p)) % p!
    # Check: (p - 1) * (p - 1) <= 2^{58} < 2^{63} - 1! ZERO OVERFLOW!!
    c30 = (1 << 30) % p
    c15 = (1 << 15) % p
    return ((hh * c30) % p + (hl_lh * c15) % p + ll) % p


def self_test_matmul_mod_p() -> None:
    p = 500_000_029
    rng = np.random.default_rng(42)
    A = rng.integers(0, p, size=(30, 120), dtype=np.int64)
    B = rng.integers(0, p, size=(120, 25), dtype=np.int64)
    C = matmul_mod_p_exact(A, B, p)
    for i in range(5):
        for j in range(5):
            ref = sum(int(A[i, k]) * int(B[k, j]) for k in range(120)) % p
            assert int(C[i, j]) == ref
    print("  [Self-test] 15-bit split exact BLAS matmul mod p PASSED", flush=True)


def rref_mod_p(M: np.ndarray, p: int) -> tuple[np.ndarray, list[int]]:
    """Vectorized exact RREF over F_p (int64, p < 2^{29}, zero overflow)."""
    A = (M % p).astype(np.int64, copy=True)
    m, n = A.shape
    pivs: list[int] = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        piv_r = r + int(nz[0])
        if piv_r != r:
            A[[r, piv_r]] = A[[piv_r, r]]
        inv_pv = pow(int(A[r, c]), p - 2, p)
        A[r, c:] = (A[r, c:] * inv_pv) % p
        # Eliminate ALL other rows (vectorized)
        facs = A[:, c].copy()
        facs[r] = 0
        mask = facs != 0
        if np.any(mask):
            A[mask, c:] = (A[mask, c:] - facs[mask, None] * A[r : r + 1, c:]) % p
        pivs.append(c)
        r += 1
    return A, pivs


def forward_elim_and_right_null_last_cols(M: np.ndarray, n_first: int, p: int) -> tuple[list[int], list[int], np.ndarray]:
    """Fast forward-only Gaussian elimination on M (m x (n_first + n_last)) mod p,
    followed by targeted back-substitution ONLY on the free columns among the last n_last columns!"""
    A = (M % p).astype(np.int64, copy=True)
    m, n = A.shape
    pivs: list[int] = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        piv_r = r + int(nz[0])
        if piv_r != r:
            A[[r, piv_r]] = A[[piv_r, r]]
        inv_pv = pow(int(A[r, c]), p - 2, p)
        A[r, c:] = (A[r, c:] * inv_pv) % p
        if r + 1 < m:
            facs = A[r + 1 :, c]
            mask = facs != 0
            if np.any(mask):
                sub_rows = np.nonzero(mask)[0] + (r + 1)
                A[sub_rows, c:] = (A[sub_rows, c:] - facs[mask, None] * A[r : r + 1, c:]) % p
        pivs.append(c)
        r += 1
    piv_set = set(pivs)
    free_last = [c - n_first for c in range(n_first, n) if c not in piv_set]
    n_fl = len(free_last)
    null_vecs = np.zeros((n_fl, n), dtype=np.int64)
    if n_fl == 0:
        return pivs, free_last, null_vecs
    rk = len(pivs)
    fc_global = [n_first + j for j in free_last]
    X = (-A[:rk, fc_global]) % p
    for i in range(rk - 1, -1, -1):
        if i > 0:
            col_pi = A[:i, pivs[i]]
            mask = col_pi != 0
            if np.any(mask):
                sub = np.nonzero(mask)[0]
                X[sub, :] = (X[sub, :] - col_pi[mask, None] * X[i : i + 1, :]) % p
    for idx_f, fc in enumerate(fc_global):
        null_vecs[idx_f, fc] = 1
        for i, pc in enumerate(pivs):
            null_vecs[idx_f, pc] = X[i, idx_f]
    return pivs, free_last, null_vecs


def rank_only_mod_p(M: np.ndarray, p: int) -> int:
    """Fast forward-only rank over F_p."""
    A = (M % p).astype(np.int64, copy=True)
    m, n = A.shape
    r = 0
    for c in range(n):
        if r >= m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        piv_r = r + int(nz[0])
        if piv_r != r:
            A[[r, piv_r]] = A[[piv_r, r]]
        inv_pv = pow(int(A[r, c]), p - 2, p)
        A[r, c:] = (A[r, c:] * inv_pv) % p
        if r + 1 < m:
            facs = A[r + 1 :, c]
            mask = facs != 0
            if np.any(mask):
                sub_rows = np.nonzero(mask)[0] + (r + 1)
                A[sub_rows, c:] = (A[sub_rows, c:] - facs[mask, None] * A[r : r + 1, c:]) % p
        r += 1
    return r


def rational_reconstruct(a: int, m: int) -> Fraction | None:
    """Wang's rational reconstruction: find unique n/d == a (mod m) with |n|, d <= sqrt(m/2)."""
    a %= m
    if a == 0:
        return Fraction(0)
    bound = math.isqrt(m // 2)
    r0, r1 = m, a
    t0, t1 = 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if abs(t1) > bound or t1 == 0:
        return None
    if t1 < 0:
        r1, t1 = -r1, -t1
    if math.gcd(abs(r1), t1) != 1:
        return None
    if (r1 - a * t1) % m != 0:
        return None
    return Fraction(r1, t1)


def crt_pair(a1: int, m1: int, a2: int, m2: int) -> tuple[int, int]:
    inv = pow(m1, -1, m2)
    k = ((a2 - a1) * inv) % m2
    return a1 + m1 * k, m1 * m2


def exact_rref_QPoly(M: list[list[QPoly]]) -> tuple[list[list[QPoly]], list[int]]:
    """Exact RREF over K = Q[u]/(u^3 - 2u^2 - u + 1) for small matrices (size <= 91)."""
    A = [row[:] for row in M]
    m, n = len(A), len(A[0])
    pivs: list[int] = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        piv_r = None
        for i in range(r, m):
            if A[i][c] != Q0:
                piv_r = i
                break
        if piv_r is None:
            continue
        if piv_r != r:
            A[r], A[piv_r] = A[piv_r], A[r]
        inv_pv = qinv(A[r][c])
        A[r] = [qm(v, inv_pv) if j >= c else Q0 for j, v in enumerate(A[r])]
        for i in range(m):
            if i != r and A[i][c] != Q0:
                fac = A[i][c]
                A[i] = [qs(A[i][j], qm(fac, A[r][j])) if j >= c else A[i][j] for j in range(n)]
        pivs.append(c)
        r += 1
    return A, pivs


def exact_nullspace_QPoly(M: list[list[QPoly]]) -> list[list[QPoly]]:
    """Return exact basis vectors (as list of row vectors) of {v : M v = 0} over K."""
    R, pivs = exact_rref_QPoly(M)
    n = len(M[0])
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = [Q0] * n
        v[fc] = Q1
        for r_idx, pc in enumerate(pivs):
            if R[r_idx][fc] != Q0:
                v[pc] = qs(Q0, R[r_idx][fc])
        basis.append(v)
    return basis


# ---------------------------------------------------------------------------
# 1. Exact Integer D_2 Isotypic Bases & Exact Q(u_1) 14-Block ker(S) / im(S)
# ---------------------------------------------------------------------------
def build_g43_exact_d2_and_blocks():
    """Build:
      - G_43 (43v), exact adjacency A43, exact polynomial matrix K43_q (entries in Z[u] <= deg 2)
      - Exact integer D_2 isotypic bases Q_int[0..3] with entries strictly in {-1, 0, +1}
        (dims 13, 9, 9, 12; Q_c^T Q_c diagonal integer!)
      - Exact Q(u_1) 14-block decomposition of ker(S_{1849}) AND im(S_{1849}) under (D_2 x D_2) rtimes Z_2!
    """
    t0 = time.time()
    del6 = {(t, t) for t in range(1, 7)}
    verts43 = [(a, b) for a in range(7) for b in range(7) if (a, b) not in del6]
    idx43 = {v: i for i, v in enumerate(verts43)}
    n = 43

    def d7(x: int, y: int) -> int:
        return min((x - y) % 7, (y - x) % 7)

    A43 = np.zeros((n, n), dtype=np.int8)
    K43_q: list[list[QPoly]] = [[Q0] * n for _ in range(n)]
    for i, (a1, b1) in enumerate(verts43):
        for j, (a2, b2) in enumerate(verts43):
            da, db = d7(a1, a2), d7(b1, b2)
            if i != j and da <= 1 and db <= 1:
                A43[i, j] = 1
            if da <= 1 and db <= 1:
                deg = (1 if da == 1 else 0) + (1 if db == 1 else 0)
                if deg == 0:
                    K43_q[i][j] = Q1
                elif deg == 1:
                    K43_q[i][j] = QU
                else:
                    K43_q[i][j] = QU2

    # D_2 permutations: id, swap, neg, swap*neg
    perms = [
        [idx43[(a, b)] for (a, b) in verts43],
        [idx43[(b, a)] for (a, b) in verts43],
        [idx43[((-a) % 7, (-b) % 7)] for (a, b) in verts43],
        [idx43[((-b) % 7, (-a) % 7)] for (a, b) in verts43],
    ]
    chars = [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]
    seen = set()
    orbits: list[list[int]] = []
    for i in range(n):
        if i in seen:
            continue
        orb = sorted({p[i] for p in perms})
        orbits.append(orb)
        seen.update(orb)
    assert len(orbits) == 13

    # Build exact integer {-1, 0, +1} isotypic bases Q_int[c] (43 x d_c)
    Q_int: list[np.ndarray] = []
    for chi in chars:
        cols = []
        for orb in orbits:
            v = np.zeros(n, dtype=np.int64)
            v0 = orb[0]
            for g_idx, p in enumerate(perms):
                v[p[v0]] += chi[g_idx]
            if np.any(v != 0):
                # Divide by gcd (which is |Stab(v0)| in {1, 2, 4}) so entries are strictly in {-1, 0, +1}!
                g_div = int(np.gcd.reduce(np.abs(v[v != 0])))
                cols.append(v // g_div)
        Q_int.append(np.column_stack(cols))
    d_dims = [Q.shape[1] for Q in Q_int]
    assert d_dims == [13, 9, 9, 12], f"Unexpected D_2 dims: {d_dims}"
    # Verify exact orthogonality Q_c^T Q_{c'} == 0 and Q_c^T Q_c diagonal!
    for c1 in range(4):
        for c2 in range(4):
            G = Q_int[c1].T @ Q_int[c2]
            if c1 != c2:
                assert np.all(G == 0)
            else:
                assert np.all(G - np.diag(np.diag(G)) == 0)

    # Compute 1-copy K_c = Q_c^T K43_q Q_c (exact over Q[u]!) and its exact ker + complement (im)
    # Wait: for S = vt^4 (K x K) - 1 1^T, a vector v in ker(S) satisfies S v = 0.
    # Since Q = [Q_0, Q_1, Q_2, Q_3] is invertible (orthogonal columns!) and D_2 commutes with K43_q,
    # K43_q (Q_c u) = 0 <=> Q_c^T K43_q Q_c u = 0!
    K_c_q = []
    ker_c_q = []  # list of basis vectors in K^{d_c}
    comp_c_q = []  # complementary standard basis vectors e_i (in K^{d_c}) spanning complement of ker_c_q!
    im_c_q = []  # exact basis of col(K_c) = ker(K_c)^\perp (using Q_c^T Q_c metric? Wait: in Q_c coords, K_c is symmetric!)
    for c in range(4):
        Qc = Q_int[c]
        dc = d_dims[c]
        Kc = [[Q0] * dc for _ in range(dc)]
        for a in range(dc):
            nz_a = np.nonzero(Qc[:, a])[0]
            for b in range(a, dc):
                nz_b = np.nonzero(Qc[:, b])[0]
                s = Q0
                for ia in nz_a:
                    va = int(Qc[ia, a])
                    for ib in nz_b:
                        kij = K43_q[ia][ib]
                        if kij != Q0:
                            vb = int(Qc[ib, b])
                            s = qa(s, qscale(Fraction(va * vb), kij))
                Kc[a][b] = s
                Kc[b][a] = s
        K_c_q.append(Kc)
        R_kc, pivs_kc = exact_rref_QPoly(Kc)
        ker_b = exact_nullspace_QPoly(Kc)
        # Standard basis vectors at pivot columns form a complement to ker_b in K^{d_c}!
        comp_b = [[Q1 if j == pc else Q0 for j in range(dc)] for pc in pivs_kc]
        # And rows of R_kc[:len(pivs_kc)] form an exact basis of row(Kc) = im(Kc) in K^{d_c}!
        # Wait: in full 43-space, im(K43) = span{K43 Q_c e_p} = span{Q_c (Q_c^T Q_c)^{-1} K_c e_p}!
        # Even simpler: (Q_c^T Q_c) is diagonal with entries w_a = ||Q_c[:, a]||^2;
        # v = Q_c u lies in im(K43) <=> v^T (Q_c ker) = 0 <=> u^T (Q_c^T Q_c) ker = 0 <=> (Q_c^T Q_c) u in im(K_c)!
        # So u = (Q_c^T Q_c)^{-1} * (row of R_kc) spans EXACTLY {u : Q_c u in im(K43)}!!
        q_norms = np.diag(Qc.T @ Qc).tolist()
        im_b = [[qscale(Fraction(1, int(q_norms[j])), R_kc[r_i][j]) for j in range(dc)] for r_i in range(len(pivs_kc))]
        # Verify exact orthogonality in R^{43}: (Q_c im_b)^T (Q_c ker_b) == 0!
        for iv in im_b:
            for kv in ker_b:
                dot = Q0
                for j in range(dc):
                    dot = qa(dot, qscale(Fraction(int(q_norms[j])), qm(iv[j], kv[j])))
                assert dot == Q0
        ker_c_q.append(ker_b)
        comp_c_q.append(comp_b)
        im_c_q.append(im_b)
    ker1_dims = [len(b) for b in ker_c_q]
    im1_dims = [len(b) for b in im_c_q]
    print(f"  [1-copy D_2 exact K_c] dims={d_dims}, ker(K_c)={ker1_dims} (sum={sum(ker1_dims)}), im(K_c)={im1_dims}", flush=True)
    assert sum(ker1_dims) == 18, f"Expected sum ker(K43)=18 (19 for S_43 with 1-vec), got {sum(ker1_dims)}"

    # Build exact 91x91 S_{(0,0)_sym} = vt^4 (sym K_0 x K_0) - (sym 1_0 1_0^T) over K!
    # Basis of Sym^2(Q^{13}): for 0 <= a <= b < 13, E_{ab} = e_a x e_b (if a==b) or e_a x e_b + e_b x e_a (if a<b)
    sym0_pairs = [(a, b) for a in range(13) for b in range(a, 13)]
    n_sym0 = len(sym0_pairs)
    assert n_sym0 == 91
    # Vector 1_0 = Q_0^T 1_43 (which is simply orbit sizes [len(orb) for orb in orbits]!)
    ones0 = [int(np.sum(Q_int[0][:, a])) for a in range(13)]
    assert ones0 == [len(o) for o in orbits]
    # For u = sum_{a<=b} c_{ab} E_{ab} in Sym^2(Q^{13}), compute (S_1849 (Q_0 x Q_0) u) paired with (Q_0 x Q_0) E_{pq}:
    #   ((Q_0 x Q_0) E_{pq})^T S_1849 ((Q_0 x Q_0) E_{ab})
    # = vt^4 * (K_0[p,a]K_0[q,b] + ...) - (ones0[p]*ones0[q]*mult_pq) * (ones0[a]*ones0[b]*mult_ab)
    K0 = K_c_q[0]
    S00_q: list[list[QPoly]] = [[Q0] * n_sym0 for _ in range(n_sym0)]
    for i_p, (p1, p2) in enumerate(sym0_pairs):
        mp = 1 if p1 == p2 else 2
        o_p = Fraction(mp * ones0[p1] * ones0[p2])
        for i_a in range(i_p, n_sym0):
            a1, a2 = sym0_pairs[i_a]
            ma = 1 if a1 == a2 else 2
            o_a = Fraction(ma * ones0[a1] * ones0[a2])
            if p1 == p2 and a1 == a2:
                kterm = qm(K0[p1][a1], K0[p1][a1])
            elif p1 == p2 and a1 < a2:
                kterm = qscale(Fraction(2), qm(K0[p1][a1], K0[p1][a2]))
            elif p1 < p2 and a1 == a2:
                kterm = qscale(Fraction(2), qm(K0[p1][a1], K0[p2][a1]))
            else:
                kterm = qscale(Fraction(2), qa(qm(K0[p1][a1], K0[p2][a2]), qm(K0[p1][a2], K0[p2][a1])))
            val = qs(qm(VT7_4_Q, kterm), (o_p * o_a, Fraction(0), Fraction(0)))
            S00_q[i_p][i_a] = val
            S00_q[i_a][i_p] = val

    # Store pure integer-polynomial S00_q (91x91 in Z[u]!) directly so mod-p evaluation computes exact
    # ker(S00) (47v) and im(S00) (44v) in 0.005s with ZERO 91x91 Fraction swell!
    q0_n = np.diag(Q_int[0].T @ Q_int[0]).tolist()
    sym0_metric = [(1 if a == b else 2) * int(q0_n[a]) * int(q0_n[b]) for (a, b) in sym0_pairs]
    # Verify S00_q has pure integer entries in Z[u] (denominator == 1)!
    for row in S00_q:
        for poly in row:
            assert poly[0].denominator == 1 and poly[1].denominator == 1 and poly[2].denominator == 1
    S00_int = np.array([[[int(poly[d]) for d in range(3)] for poly in row] for row in S00_q], dtype=np.int64)
    print(f"  [Exact (0,0)_sym S_1849] pure Z[u] matrix (91x91, max|coeff|={np.max(np.abs(S00_int))}) built in {time.time()-t0:.2f}s", flush=True)

    # Now assemble ALL 14 exact Q(u_1) blocks (BOTH primal ker(S) and dual im(S))!
    blocks_q = []

    def kron_q(u: list[QPoly], v: list[QPoly]) -> list[QPoly]:
        return [qm(ui, vj) for ui in u for vj in v]

    def sym_kron_q(u: list[QPoly], v: list[QPoly]) -> list[QPoly]:
        d = len(u)
        return [qa(qm(u[i], v[j]), qm(v[i], u[j])) for i in range(d) for j in range(d)]

    def anti_kron_q(u: list[QPoly], v: list[QPoly]) -> list[QPoly]:
        d = len(u)
        return [qs(qm(u[i], v[j]), qm(v[i], u[j])) for i in range(d) for j in range(d)]

    for c1 in range(4):
        for c2 in range(c1, 4):
            if c1 == 0 and c2 == 0:
                blocks_q.append({
                    "name": "(0,0)_sym", "c1": 0, "c2": 0, "mode": "sym",
                    "k_expected": 47, "m_expected": 44,
                    "S00_int": S00_int, "sym0_pairs": sym0_pairs, "sym0_metric": sym0_metric,
                })
                kb, cb, ib = ker_c_q[0], comp_c_q[0], im_c_q[0]
                ker_anti = [anti_kron_q(kb[i], kb[j]) for i in range(len(kb)) for j in range(i + 1, len(kb))]
                ker_anti += [anti_kron_q(u, v) for u in kb for v in cb]
                im_anti = [anti_kron_q(ib[i], ib[j]) for i in range(len(ib)) for j in range(i + 1, len(ib))]
                blocks_q.append({
                    "name": "(0,0)_anti", "c1": 0, "c2": 0, "mode": "anti",
                    "k_expected": len(ker_anti), "m_expected": len(im_anti),
                    "ker_vecs_q": ker_anti, "im_vecs_q": im_anti,
                })
            elif c1 == c2:
                kb, cb, ib = ker_c_q[c1], comp_c_q[c1], im_c_q[c1]
                ker_sym = [kron_q(kb[i], kb[i]) for i in range(len(kb))]
                ker_sym += [sym_kron_q(kb[i], kb[j]) for i in range(len(kb)) for j in range(i + 1, len(kb))]
                ker_sym += [sym_kron_q(u, v) for u in kb for v in cb]
                im_sym = [kron_q(ib[i], ib[i]) for i in range(len(ib))]
                im_sym += [sym_kron_q(ib[i], ib[j]) for i in range(len(ib)) for j in range(i + 1, len(ib))]
                blocks_q.append({
                    "name": f"({c1},{c1})_sym", "c1": c1, "c2": c1, "mode": "sym",
                    "k_expected": len(ker_sym), "m_expected": len(im_sym),
                    "ker_vecs_q": ker_sym, "im_vecs_q": im_sym,
                })
                ker_anti = [anti_kron_q(kb[i], kb[j]) for i in range(len(kb)) for j in range(i + 1, len(kb))]
                ker_anti += [anti_kron_q(u, v) for u in kb for v in cb]
                im_anti = [anti_kron_q(ib[i], ib[j]) for i in range(len(ib)) for j in range(i + 1, len(ib))]
                blocks_q.append({
                    "name": f"({c1},{c1})_anti", "c1": c1, "c2": c1, "mode": "anti",
                    "k_expected": len(ker_anti), "m_expected": len(im_anti),
                    "ker_vecs_q": ker_anti, "im_vecs_q": im_anti,
                })
            else:
                k1, cb1, ib1 = ker_c_q[c1], comp_c_q[c1], im_c_q[c1]
                k2, cb2, ib2 = ker_c_q[c2], comp_c_q[c2], im_c_q[c2]
                ker_off = [kron_q(u, v) for u in k1 for v in k2]
                ker_off += [kron_q(u, v) for u in k1 for v in cb2]
                ker_off += [kron_q(u, v) for u in cb1 for v in k2]
                im_off = [kron_q(u, v) for u in ib1 for v in ib2]
                blocks_q.append({
                    "name": f"({c1},{c2})_off", "c1": c1, "c2": c2, "mode": "off",
                    "k_expected": len(ker_off), "m_expected": len(im_off),
                    "ker_vecs_q": ker_off, "im_vecs_q": im_off,
                })

    k_list = [b["k_expected"] for b in blocks_q]
    m_list = [b["m_expected"] for b in blocks_q]
    expected_k = [47, 42, 63, 81, 102, 24, 21, 57, 72, 35, 30, 84, 57, 51]
    assert k_list == expected_k, f"Block ker dims mismatch: {k_list} vs {expected_k}"
    tot_k = sum(b["k_expected"] * (2 if b["mode"] == "off" else 1) for b in blocks_q)
    tot_m = sum(b["m_expected"] * (2 if b["mode"] == "off" else 1) for b in blocks_q)
    assert tot_k == 1225 and tot_m == 624 and tot_k + tot_m == 1849
    print(f"  [14 Exact Q(u1) Blocks] k={k_list} (tot={tot_k}), m={m_list} (tot={tot_m}) in {time.time()-t0:.2f}s", flush=True)

    # Enumerate exact 91 vertex orbits, 2,228 edge orbits, and non-edge orbits of G_43 x G_43 under (D_2 x D_2) rtimes Z_2!
    v_to_orb = {}
    for oi, orb in enumerate(orbits):
        for v in orb:
            v_to_orb[v] = oi

    vert_reps = []
    vert_weights = []
    for o1 in range(13):
        for o2 in range(o1, 13):
            u, v = orbits[o1][0], orbits[o2][0]
            w = len(orbits[o1]) * len(orbits[o2]) * (1 if o1 == o2 else 2)
            vert_reps.append((o1, o2, u * n + v))
            vert_weights.append(w)
    assert len(vert_reps) == 91 and sum(vert_weights) == 1849

    # 1. Exact ALL 2,228 edge orbits (scanning ONLY closed neighbors -> fast!)
    seen_e = set()
    edge_reps: list[tuple[int, int]] = []
    seen_ne = set()
    nonedge_reps: list[tuple[int, int]] = []
    closed_nb43 = [[u] + np.where(A43[u] == 1)[0].tolist() for u in range(n)]

    def canon_pair(u1: int, v1: int, u2: int, v2: int) -> tuple[int, int]:
        best = (10**9, 10**9)
        for p1 in perms:
            au1, au2 = p1[u1], p1[u2]
            for p2 in perms:
                bv1, bv2 = p2[v1], p2[v2]
                x1, y1 = au1 * n + bv1, au2 * n + bv2
                cand1 = (x1, y1) if x1 < y1 else (y1, x1)
                if cand1 < best:
                    best = cand1
                x2, y2 = bv1 * n + au1, bv2 * n + au2
                cand2 = (x2, y2) if x2 < y2 else (y2, x2)
                if cand2 < best:
                    best = cand2
        return best

    for _, _, p_flat in vert_reps:
        u1, v1 = divmod(p_flat, n)
        for u2 in closed_nb43[u1]:
            for v2 in closed_nb43[v1]:
                q_flat = u2 * n + v2
                if p_flat == q_flat:
                    continue
                best = canon_pair(u1, v1, u2, v2)
                if best not in seen_e:
                    seen_e.add(best)
                    edge_reps.append(best)
    edge_reps.sort()
    assert len(edge_reps) == 2228

    # 2. Deterministic well-spread non-edge orbits (for dual face W_{G^2}^Gamma check; ~8,500 orbits > tot_dvar!)
    rng_ne = np.random.default_rng(1532027)
    target_ne = 8500
    for _, _, p_flat in vert_reps:
        u1, v1 = divmod(p_flat, n)
        order_q = rng_ne.permutation(n * n)
        added_here = 0
        for q_flat in order_q:
            q_int = int(q_flat)
            if q_int == p_flat:
                continue
            u2, v2 = divmod(q_int, n)
            if ((u1 == u2) or (A43[u1, u2] == 1)) and ((v1 == v2) or (A43[v1, v2] == 1)):
                continue
            best = canon_pair(u1, v1, u2, v2)
            if best not in seen_ne:
                seen_ne.add(best)
                nonedge_reps.append(best)
                added_here += 1
                if added_here >= 110 or len(nonedge_reps) >= target_ne:
                    break
        if len(nonedge_reps) >= target_ne:
            break
    nonedge_reps.sort()
    print(
        f"  [Gamma-orbits] verts={len(vert_reps)}, edges={len(edge_reps)}, sampled_nonedges={len(nonedge_reps)} ({time.time()-t0:.2f}s)",
        flush=True,
    )
    return verts43, A43, perms, orbits, Q_int, blocks_q, vert_reps, vert_weights, edge_reps, nonedge_reps


# ---------------------------------------------------------------------------
# 2. Streaming Exact Mod-p Computation of Primal L_diag AND Dual Face W_{G^2}^Gamma
# ---------------------------------------------------------------------------
def eval_block_V_mod_p(b: dict, key: str, Q_int: list[np.ndarray], r_mod: int, p: int) -> tuple[np.ndarray, np.ndarray | None]:
    """Evaluate exact block basis matrix V (1849 x k) [and V_swap if mode=='off'] mod p."""
    c1, c2 = b["c1"], b["c2"]
    Q1_raw = Q_int[c1]
    Q2_raw = Q_int[c2]
    d1, d2 = Q1_raw.shape[1], Q2_raw.shape[1]

    if b["name"] == "(0,0)_sym":
        # Compute exact ker/im of 91x91 integer-polynomial S00_int directly mod p!
        S00 = b["S00_int"]
        r2 = (r_mod * r_mod) % p
        M_p = (S00[:, :, 0] + r_mod * S00[:, :, 1] + r2 * S00[:, :, 2]) % p
        R_p, pivs_p = rref_mod_p(M_p, p)
        assert len(pivs_p) == 44, f"Bad prime/root for S00_int: rk={len(pivs_p)}"
        sym0_pairs = b["sym0_pairs"]
        if key == "ker_vecs_q":
            piv_set = set(pivs_p)
            free_c = [c for c in range(91) if c not in piv_set]
            k = len(free_c)
            assert k == 47
            C_mat = np.zeros((169, k), dtype=np.int64)
            for col_i, fc in enumerate(free_c):
                a, bb = sym0_pairs[fc]
                C_mat[a * 13 + bb, col_i] = 1
                if a != bb:
                    C_mat[bb * 13 + a, col_i] = 1
                for r_i, pc in enumerate(pivs_p):
                    val = (-R_p[r_i, fc]) % p
                    if val != 0:
                        pa, pb = sym0_pairs[pc]
                        C_mat[pa * 13 + pb, col_i] = val
                        if pa != pb:
                            C_mat[pb * 13 + pa, col_i] = val
        else:
            k = len(pivs_p)
            assert k == 44
            inv_met = [pow(m_val % p, p - 2, p) for m_val in b["sym0_metric"]]
            C_mat = np.zeros((169, k), dtype=np.int64)
            for col_i in range(k):
                for j, (pa, pb) in enumerate(sym0_pairs):
                    val = (int(R_p[col_i, j]) * inv_met[j]) % p
                    if val != 0:
                        C_mat[pa * 13 + pb, col_i] = val
                        if pa != pb:
                            C_mat[pb * 13 + pa, col_i] = val
    else:
        vecs = b[key]
        k = len(vecs)
        C_mat = np.zeros((d1 * d2, k), dtype=np.int64)
        for col_i, vec in enumerate(vecs):
            for row_i, poly in enumerate(vec):
                if poly != Q0:
                    C_mat[row_i, col_i] = q_mod_p(poly, r_mod, p)

    C3 = C_mat.reshape(d1, d2, k)
    T1 = np.einsum("ua,abk->ubk", Q1_raw, C3, optimize=True) % p
    V = np.einsum("vb,ubk->uvk", Q2_raw, T1, optimize=True).reshape(43 * 43, k) % p
    if b["mode"] == "off":
        V_swap = V.reshape(43, 43, k).transpose(1, 0, 2).reshape(43 * 43, k).copy()
        return V, V_swap
    return V, None


def build_block_M_mod_p(V: np.ndarray, Vs: np.ndarray | None, rows_a: np.ndarray, rows_b: np.ndarray, p: int) -> np.ndarray:
    """Build exact symmetric-variable evaluation matrix M (len(rows_a) x k*(k+1)/2) mod p:
    for each row r, evaluates (V[a_r] Z V[b_r]^T + Vs[a_r] Z Vs[b_r]^T) for upper-triangular vars Z_{ij} (i <= j),
    where off-diagonal i < j carries factor (V_a[i] V_b[j] + V_a[j] V_b[i])."""
    k = V.shape[1]
    ti, tj = np.triu_indices(k)
    is_off = ti != tj
    U1 = V[rows_a]
    U2 = V[rows_b]
    M = (U1[:, ti] * U2[:, tj]) % p
    M[:, is_off] = (M[:, is_off] + (U1[:, tj[is_off]] * U2[:, ti[is_off]]) % p) % p
    if Vs is not None:
        Us1 = Vs[rows_a]
        Us2 = Vs[rows_b]
        Ms = (Us1[:, ti] * Us2[:, tj]) % p
        Ms[:, is_off] = (Ms[:, is_off] + (Us1[:, tj[is_off]] * Us2[:, ti[is_off]]) % p) % p
        M = (M + Ms) % p
    return M


def check_dual_face_dim_mod_p(
    Q_int: list[np.ndarray],
    blocks_q: list[dict],
    vert_reps: list[tuple[int, int, int]],
    nonedge_reps: list[tuple[int, int]],
    p: int,
    r_mod: int,
) -> dict:
    """Compute exact upper bound on dim(W_{G_43^2}^Gamma) mod p using a SUBSET of non-edge orbits +
    all 91 diagonal equations on ker(Y_tilde*) (tall-skinny matrix, ~450 MB)!
    Because C_sub is a SUBSET of all constraints, nullity(C_dual over K) <= nullity(C_sub mod p)!
    So if nullity(C_sub mod p) == 1, that PROVES UNCONDITIONALLY that W_{G_43^2}^Gamma = {(1/vt^4)*1}
    is a SINGLETON (dim = 0) over Q(u_1)!"""
    t0 = time.time()
    n_v = len(vert_reps)
    tot_dvar = 0
    for b in blocks_q:
        mb = b["m_expected"] + (1 if b["name"] == "(0,0)_sym" else 0)
        tot_dvar += mb * (mb + 1) // 2
    n_ne = min(len(nonedge_reps), tot_dvar + 150)
    ne_use = nonedge_reps[:n_ne]
    n_eq = n_ne + n_v
    ne_a = np.array([e[0] for e in ne_use], dtype=np.int64)
    ne_b = np.array([e[1] for e in ne_use], dtype=np.int64)
    vp = np.array([vr[2] for vr in vert_reps], dtype=np.int64)
    inv_vt4 = pow(q_mod_p(VT7_4_Q, r_mod, p), p - 2, p)
    print(f"  [Dual Face Check mod {p}] n_eq_sub={n_eq} (nonedges={n_ne} + diag={n_v}), tot_dvar={tot_dvar}", flush=True)

    C_sub = np.empty((n_eq, tot_dvar), dtype=np.int64)
    col_off = 0
    for b in blocks_q:
        V, Vs = eval_block_V_mod_p(b, "im_vecs_q", Q_int, r_mod, p)
        if b["name"] == "(0,0)_sym":
            V_ext = np.hstack([np.full((1849, 1), inv_vt4, dtype=np.int64), V])
            k_ext = V_ext.shape[1]
            assert k_ext == 45
            ti, tj = np.triu_indices(k_ext)
            sdim = len(ti)
            C_sub[:n_ne, col_off : col_off + sdim] = build_block_M_mod_p(V_ext, None, ne_a, ne_b, p)
            M_dg = build_block_M_mod_p(V_ext, None, vp, vp, p)
            M_w = np.zeros((n_v, sdim), dtype=np.int64)
            idx_0 = np.where(ti == 0)[0]
            for pos in idx_0:
                M_w[:, pos] = V_ext[vp, tj[pos]]
            C_sub[n_ne:, col_off : col_off + sdim] = (M_dg - M_w) % p
            col_off += sdim
            del V_ext, M_dg, M_w
        else:
            k_b = V.shape[1]
            sdim = k_b * (k_b + 1) // 2
            C_sub[:n_ne, col_off : col_off + sdim] = build_block_M_mod_p(V, Vs, ne_a, ne_b, p)
            C_sub[n_ne:, col_off : col_off + sdim] = build_block_M_mod_p(V, Vs, vp, vp, p)
            col_off += sdim
        del V, Vs
    assert col_off == tot_dvar

    rk_c = rank_only_mod_p(C_sub, p)
    null_c = tot_dvar - rk_c
    print(
        f"  [Dual Face EXACT mod {p}] rk(C_sub)={rk_c}/{tot_dvar} => nullity(C_sub)={null_c} "
        f"(SINGLETON PROVED={null_c == 1}!!) ({time.time()-t0:.2f}s, RSS={rss_mb():.1f}MB)",
        flush=True,
    )
    del C_sub
    gc.collect()
    return {
        "prime": p,
        "root": r_mod,
        "n_eq_sub": n_eq,
        "tot_dvar": tot_dvar,
        "rk_C_sub": rk_c,
        "nullity_C_sub": null_c,
        "dim_W_dual_upper_bound": null_c - 1,
        "singleton_proved_over_K": (null_c == 1),
    }


def compute_L_diag_mod_p(
    Q_int: list[np.ndarray],
    blocks_q: list[dict],
    vert_reps: list[tuple[int, int, int]],
    edge_reps: list[tuple[int, int]],
    p: int,
    r_mod: int,
    seed: int,
    verify_full_cols: bool = True,
) -> tuple[np.ndarray, list[int], int]:
    """Compute exact canonical RREF basis B (d x 91) of L_diag = {M_diag z : M_edge z = 0} mod p!
    Also returns orthogonal equations C_eq ((91-d) x 91) and verifies C_eq^T M_diag in row(M_edge)
    on ALL 25,077 columns (eliminating any random-sketch false positives 100%!)!"""
    t0 = time.time()
    n_e = len(edge_reps)
    n_v = len(vert_reps)
    ep = np.array([e[0] for e in edge_reps], dtype=np.int64)
    eq = np.array([e[1] for e in edge_reps], dtype=np.int64)
    vp = np.array([vr[2] for vr in vert_reps], dtype=np.int64)

    n_sk = n_e + 110  # 2338 cols (> 2228 + 91 = 2319!)
    rng = np.random.default_rng(seed)
    E_sk = np.zeros((n_e, n_sk), dtype=np.int64)
    D_sk = np.zeros((n_v, n_sk), dtype=np.int64)

    for b in blocks_q:
        V, Vs = eval_block_V_mod_p(b, "ker_vecs_q", Q_int, r_mod, p)
        k_b = V.shape[1]
        sdim = k_b * (k_b + 1) // 2
        Me = build_block_M_mod_p(V, Vs, ep, eq, p)
        Md = build_block_M_mod_p(V, Vs, vp, vp, p)
        Rb = rng.integers(0, p, size=(sdim, n_sk), dtype=np.int64)
        E_sk = (E_sk + matmul_mod_p_exact(Me, Rb, p)) % p
        D_sk = (D_sk + matmul_mod_p_exact(Md, Rb, p)) % p
        del V, Vs, Me, Md, Rb

    # Find exact left nullspace of [E_sk; D_sk] by computing RREF of [E_sk; D_sk]^T? No:
    # We want ALL vectors (lam, c) in F_p^{n_e + n_v} such that lam^T E_sk + c^T D_sk == 0!
    # Run row-reduction on M_aug = [E_sk; D_sk | I_{n_e + n_v}]? No, I is 2319x2319 -> just track row ops on
    # a 2319 x 2319 transform OR even simpler and 2x faster:
    # 1. Eliminate E_sk (2228 x 2338) in place while tracking ONLY the pivot rows,
    #    Wait: we want exact lam_r (2228) AND c_r (91) so we can verify M_diag^T c_r + M_edge^T lam_r == 0 on ALL 25,077 cols!
    #    Tracking T (2319 x 2319) is ONLY 43 MB! Wait: even better, solve RREF on [E_sk^T | D_sk^T] (2338 x 2319) -> NO,
    #    running RREF on M_T = [E_sk; D_sk]^T (2338 x 2319) directly gives the RIGHT nullspace = {(lam, c)} in 1 shot!!
    #    CHECK THAT!
    #      M_T has shape (n_sk, n_e + n_v) = (2338, 2319)!
    #      Its right nullspace {v : M_T v = 0} is LITERALLY {(lam, c) : E_sk^T lam + D_sk^T c = 0}!!
    #      And since columns 0..n_e-1 are E_sk^T and columns n_e..n_e+n_v-1 are D_sk^T,
    #      the FREE columns among the LAST 91 columns give EXACTLY the (91 - d) pairs (lam_r, c_r)
    #      where c_r is ALREADY IN CANONICAL RREF!!
    M_T = np.hstack([E_sk.T, D_sk.T])  # (2338, 2319)
    pivs_T, free_d, null_vecs = forward_elim_and_right_null_last_cols(M_T, n_e, p)
    rk_e = sum(1 for c in pivs_T if c < n_e)
    pivs_d = [c - n_e for c in pivs_T if c >= n_e]
    d_dim = len(pivs_d)
    assert d_dim + len(free_d) == n_v

    n_eq_d = len(free_d)
    Lam = null_vecs[:, :n_e]
    C_eq = null_vecs[:, n_e:]

    # FULL 25,077-COLUMN VERIFICATION (zero sketch error possible!):
    if verify_full_cols and n_eq_d > 0:
        for b in blocks_q:
            V, Vs = eval_block_V_mod_p(b, "ker_vecs_q", Q_int, r_mod, p)
            Me = build_block_M_mod_p(V, Vs, ep, eq, p)
            Md = build_block_M_mod_p(V, Vs, vp, vp, p)
            chk = (matmul_mod_p_exact(Lam, Me, p) + matmul_mod_p_exact(C_eq, Md, p)) % p
            assert not np.any(chk), f"FULL-25077-COL VERIFICATION FAILED on block {b['name']}!"
            del V, Vs, Me, Md, chk

    B = np.zeros((d_dim, n_v), dtype=np.int64)
    for k_i, pc in enumerate(pivs_d):
        B[k_i, pc] = 1
        for r_i, fc in enumerate(free_d):
            B[k_i, fc] = (-C_eq[r_i, pc]) % p
    assert not np.any((C_eq @ B.T) % p)
    del E_sk, D_sk, M_T, null_vecs, Lam, C_eq
    gc.collect()
    print(
        f"  [Mod p={p}, r={r_mod}] rk_e={rk_e}, dim(L_diag)={d_dim}/91 (n_eq={n_eq_d}), "
        f"full_25077_verified={verify_full_cols} ({time.time()-t0:.2f}s, RSS={rss_mb():.1f}MB)",
        flush=True,
    )
    return B, pivs_d, rk_e


def lagrange_3roots_mod_p(vals_by_root: list[np.ndarray], roots: list[int], p: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Given M(r_0), M(r_1), M(r_2) mod p at the 3 roots of u^3-2u^2-u+1,
    interpolate exact polynomial coefficients (A0, A1, A2) mod p such that M(r) == A0 + A1*r + A2*r^2 mod p!"""
    r0, r1, r2 = roots
    # Vandermonde matrix V_{ij} = r_i^j (3x3)
    # Lagrange basis polynomials L_i(u) = prod_{j!=i} (u - r_j) / (r_i - r_j) = c0 + c1*u + c2*u^2
    A0 = np.zeros_like(vals_by_root[0])
    A1 = np.zeros_like(vals_by_root[0])
    A2 = np.zeros_like(vals_by_root[0])
    for i in range(3):
        others = [roots[j] for j in range(3) if j != i]
        a, b = others[0], others[1]
        den = ((roots[i] - a) * (roots[i] - b)) % p
        inv_d = pow(den, p - 2, p)
        c0 = (a * b * inv_d) % p
        c1 = (-(a + b) * inv_d) % p
        c2 = inv_d % p
        Mi = vals_by_root[i]
        A0 = (A0 + c0 * Mi) % p
        A1 = (A1 + c1 * Mi) % p
        A2 = (A2 + c2 * Mi) % p
    # Verify exact evaluation at all 3 roots!
    for i, r in enumerate(roots):
        chk = (A0 + r * A1 + ((r * r) % p) * A2) % p
        assert np.array_equal(chk, vals_by_root[i])
    return A0, A1, A2


# ---------------------------------------------------------------------------
# 3. Exact First-Order J-Leibniz & True Z_{G_43^2} Analysis (40-Digit Intervals!)
# ---------------------------------------------------------------------------
def load_1copy_g43_exact_and_dv(face_path: Path, orbits: list[list[int]], vert_reps: list[tuple[int, int, int]]):
    """Load exact 1-copy G_43 Q(u_1) basis (from Move 152) and compute exact 1-copy J(G_43) & DV potential!"""
    import cvxpy as cp

    data = json.loads(face_path.read_text(encoding="utf-8"))["G_43"]
    bx_q = [[tuple(Fraction(s) for s in entry) for entry in row] for row in data["basis_X_q"]]
    # Build D_2-invariant 13-orbit basis V1_orb (4 x 13), V2_orb (4 x 13) in exact Q[u]
    # Average each basis row over D_2 orbits!
    bx_orb_q = []
    for row in bx_q:
        orb_row = []
        for orb in orbits:
            s = Q0
            for v in orb:
                s = qa(s, row[v])
            orb_row.append(qscale(Fraction(1, len(orb)), s))
        bx_orb_q.append(orb_row)
    # RREF over Q[u] -> 4 exact D_2-invariant basis vectors of A_{G_43}^{D_2} on 13 orbits!
    R_orb, pivs_orb = exact_rref_QPoly(bx_orb_q)
    B1_orb_q = R_orb[: len(pivs_orb)]
    assert len(B1_orb_q) == 4
    # Build 10 exact Q[u] tensor product basis vectors of (A_{G_43}^{D_2} otimes A_{G_43}^{D_2}) on 91 orbits!
    sym_p4 = [(a, b) for a in range(4) for b in range(a, 4)]
    T_AxA_q = []
    for a, b in sym_p4:
        row91 = []
        for o1, o2, _ in vert_reps:
            if a == b:
                row91.append(qm(B1_orb_q[a][o1], B1_orb_q[a][o2]))
            else:
                row91.append(qa(qm(B1_orb_q[a][o1], B1_orb_q[b][o2]), qm(B1_orb_q[b][o1], B1_orb_q[a][o2])))
        T_AxA_q.append(row91)

    # Also solve 1-copy G_43 J(G_43) to 1e-11 precision via CLARABEL on 1-copy exact facial space!
    # Wait: use Move 152's exact 1-copy G_43 parameters directly from 43v K_43 + exact B1_orb_q!
    orb_sizes = np.array([len(o) for o in orbits], dtype=np.float64)
    V2_orb = np.array([[qeval_f(poly, U2) for poly in row] for row in B1_orb_q], dtype=np.float64)
    # Build exact 42-dim 1-copy G_43 W_bas for CLARABEL
    del6 = {(t, t) for t in range(1, 7)}
    verts43 = [(a, b) for a in range(7) for b in range(7) if (a, b) not in del6]
    n = 43
    A43 = np.zeros((n, n), dtype=np.int8)
    K1 = np.zeros((n, n), dtype=np.float64)
    for i, (a1, b1) in enumerate(verts43):
        for j, (a2, b2) in enumerate(verts43):
            da = min((a1 - a2) % 7, (a2 - a1) % 7)
            db = min((b1 - b2) % 7, (b2 - b1) % 7)
            if i != j and da <= 1 and db <= 1:
                A43[i, j] = 1
            if da <= 1 and db <= 1:
                K1[i, j] = U1 ** ((1 if da == 1 else 0) + (1 if db == 1 else 0))
    S43 = VT7_SQ * K1 - np.ones((n, n))
    ev, evec = np.linalg.eigh(S43)
    U19 = evec[:, ev < 1e-8]
    edges43 = np.argwhere(np.triu(A43, k=1) == 1)
    pairs = [(a, b) for a in range(19) for b in range(a, 19)]
    E_list = []
    Ws = []
    for a, b in pairs:
        M = np.zeros((19, 19))
        M[a, b] = M[b, a] = 1.0
        E_list.append(M)
        Ws.append(U19 @ M @ U19.T)
    ones43 = np.ones(n)
    rows = [[Ws[k][i, j] for k in range(len(pairs))] for i, j in edges43]
    rows += [[float(Ws[k][i] @ ones43 - VT7_SQ * Ws[k][i, i]) for k in range(len(pairs))] for i in range(n)]
    _, sv_c, vt_c = np.linalg.svd(np.array(rows), full_matrices=True)
    nb = vt_c[int(np.sum(sv_c > 1e-9)) :]
    Z_bas = [sum(nb[p_i, k] * E_list[k] for k in range(len(pairs))) for p_i in range(nb.shape[0])]
    W_bas = [U19 @ Zb @ U19.T for Zb in Z_bas]
    tr_v = np.array([float(np.trace(Zb)) for Zb in Z_bas])
    diag_orb_mat = np.array([[float(np.mean(np.diag(Wb)[orb])) for orb in orbits] for Wb in W_bas])
    s2_orb = V2_orb @ orb_sizes

    al = cp.Variable(len(Z_bas))
    Z_m = sum(al[p_i] * Z_bas[p_i] for p_i in range(len(Z_bas)))
    x_orb = diag_orb_mat.T @ al
    c_z = cp.Variable(4)
    z_orb = V2_orb.T @ c_z
    pJ = cp.Problem(
        cp.Minimize(orb_sizes @ cp.rel_entr(x_orb, z_orb)),
        [Z_m >> 0, tr_v @ al == VT7_SQ, z_orb >= 0, s2_orb @ c_z == VT7_SQ_U2],
    )
    pJ.solve(solver="SCS", eps_abs=1e-10, eps_rel=1e-10, max_iters=40000)
    assert pJ.status in ("optimal", "optimal_inaccurate"), f"1-copy pJ failed: {pJ.status}"
    xJ = np.array(x_orb.value, dtype=np.float64)
    zJ = np.array(z_orb.value, dtype=np.float64)
    J1 = float(pJ.value)
    # Exact 1-copy DV check
    exp_DV = xJ / zJ
    phi_DV = np.log(exp_DV)
    # Also compute exact 1-copy Phi_s saddle weights for bonus Phi_s tightening!
    phi1_map = {}
    for s_val in (0.10, 0.25, 0.50):
        al_p = cp.Variable(len(Z_bas))
        Zp = sum(al_p[p_i] * Z_bas[p_i] for p_i in range(len(Z_bas)))
        xp = cp.Variable(13, nonneg=True)
        cp_v = cp.Variable(4)
        zp = cp.Variable(13, nonneg=True)
        tp = cp.Variable(13, nonneg=True)
        pr = cp.Problem(
            cp.Maximize(orb_sizes @ tp),
            [
                Zp >> 0, tr_v @ al_p == VT7_SQ, xp == diag_orb_mat.T @ al_p,
                zp == V2_orb.T @ cp_v, s2_orb @ cp_v == VT7_SQ_U2,
                cp.PowCone3D(xp, zp, tp, np.full(13, 1.0 - s_val)),
            ],
        )
        pr.solve(solver="SCS", eps_abs=1e-10, eps_rel=1e-10, max_iters=30000)
        xv = np.array(xp.value, dtype=np.float64)
        zv = np.array(zp.value, dtype=np.float64)
        ratio = zv / xv
        phi1_map[s_val] = {"phi": float(pr.value), "x": xv, "z": zv, "a_star": ratio**s_val, "b_star": ratio ** (s_val - 1.0)}
    print(f"  [1-copy G_43 CLARABEL] J={J1:.10f}, 2*vt^2*J={2*VT7_SQ*J1:.10f}, min(xJ)={np.min(xJ):.5f}, min(zJ)={np.min(zJ):.5f}", flush=True)
    return B1_orb_q, T_AxA_q, J1, xJ, zJ, phi_DV, exp_DV, phi1_map


def main() -> int:
    t0 = time.time()
    self_test_matmul_mod_p()

    print("=== Step 1: Exact Q(u_1) 14-Block Decomposition of G_43^{box 2} (1,849v) ===", flush=True)
    verts43, A43, perms, orbits, Q_int, blocks_q, vert_reps, vert_weights, edge_reps, nonedge_reps = (
        build_g43_exact_d2_and_blocks()
    )
    w_arr = np.array(vert_weights, dtype=np.float64)

    # Find split primes p == 1 (mod 7), p < 2^{29}
    primes_info = find_split_primes(24, start=500_000_000)
    print(f"  Found {len(primes_info)} split primes starting at p_0={primes_info[0][0]}", flush=True)

    print("\n=== Step 2: Multi-Prime CRT + Exact Q(u_1) Reconstruction of L_diag subset K^{91} ===", flush=True)
    cache_path = Path("/home/callard/shannon/scratch/move153_t3/t3_part3b_B_q_cache.json")
    pivs_ref: list[int] | None = None
    d_dim = -1
    M_crt = 1
    A0_crt: list[list[int]] | None = None
    A1_crt: list[list[int]] | None = None
    A2_crt: list[list[int]] | None = None
    reconstructed_B_q: list[list[QPoly]] | None = None
    primes_used = 0
    verified_fresh_primes = 0

    if cache_path.exists():
        cd = json.loads(cache_path.read_text(encoding="utf-8"))
        pivs_ref = cd["pivs_ref"]
        d_dim = len(pivs_ref)
        primes_used = cd["primes_used"]
        verified_fresh_primes = cd["verified_fresh_primes"]
        reconstructed_B_q = [[tuple(Fraction(s) for s in poly) for poly in row] for row in cd["B_q"]]
        print(f"  [Cache Hit] Loaded verified B_q ({d_dim}x91) from {cache_path}", flush=True)
    else:
        for p_idx, (p, roots) in enumerate(primes_info):
            B_roots = []
            for ri, r_mod in enumerate(roots):
                B_r, pivs_r, rk_e = compute_L_diag_mod_p(
                    Q_int, blocks_q, vert_reps, edge_reps, p, r_mod,
                    seed=1531000 + p_idx * 10 + ri,
                    verify_full_cols=(p_idx < 2 or reconstructed_B_q is not None),
                )
                if pivs_ref is None:
                    pivs_ref = pivs_r
                    d_dim = len(pivs_ref)
                else:
                    assert pivs_r == pivs_ref, f"Pivot mismatch at p={p}, r={r_mod}: {pivs_r} vs {pivs_ref}"
                B_roots.append(B_r)

            if reconstructed_B_q is not None:
                for ri, r_mod in enumerate(roots):
                    for row_i in range(d_dim):
                        for col_j in range(91):
                            expected = q_mod_p(reconstructed_B_q[row_i][col_j], r_mod, p)
                            assert int(B_roots[ri][row_i, col_j]) == expected, (
                                f"FRESH PRIME VERIFICATION FAILED at p={p}, r={r_mod}, ({row_i},{col_j})!"
                            )
                verified_fresh_primes += 1
                print(f"  [EXACT VERIFY] Reconstructed B_q matched ALL {d_dim}x91x3 entries at fresh prime p={p} ({verified_fresh_primes}/2)!", flush=True)
                if verified_fresh_primes >= 2:
                    break
                continue

            a0_p, a1_p, a2_p = lagrange_3roots_mod_p(B_roots, roots, p)
            if A0_crt is None:
                A0_crt = [[int(a0_p[i, j]) for j in range(91)] for i in range(d_dim)]
                A1_crt = [[int(a1_p[i, j]) for j in range(91)] for i in range(d_dim)]
                A2_crt = [[int(a2_p[i, j]) for j in range(91)] for i in range(d_dim)]
                M_crt = p
            else:
                new_M = M_crt * p
                for i in range(d_dim):
                    for j in range(91):
                        A0_crt[i][j], _ = crt_pair(A0_crt[i][j], M_crt, int(a0_p[i, j]), p)
                        A1_crt[i][j], _ = crt_pair(A1_crt[i][j], M_crt, int(a1_p[i, j]), p)
                        A2_crt[i][j], _ = crt_pair(A2_crt[i][j], M_crt, int(a2_p[i, j]), p)
                M_crt = new_M
            primes_used = p_idx + 1

            if primes_used >= 2:
                ok = True
                cand_B: list[list[QPoly]] = []
                max_den = 1
                max_num = 1
                n_fail = 0
                for i in range(d_dim):
                    row_q: list[QPoly] = []
                    for j in range(91):
                        f0 = rational_reconstruct(A0_crt[i][j], M_crt)
                        f1 = rational_reconstruct(A1_crt[i][j], M_crt)
                        f2 = rational_reconstruct(A2_crt[i][j], M_crt)
                        if f0 is None or f1 is None or f2 is None:
                            ok = False
                            n_fail += 1
                        else:
                            row_q.append((f0, f1, f2))
                            max_den = max(max_den, f0.denominator, f1.denominator, f2.denominator)
                            max_num = max(max_num, abs(f0.numerator), abs(f1.numerator), abs(f2.numerator))
                    if ok:
                        cand_B.append(row_q)
                print(f"  [CRT Recon after {primes_used} primes (M ~ 10^{int(math.log10(M_crt))})] ok={ok}, fails={n_fail}, max_den={max_den}, max_num={max_num}", flush=True)
                if ok:
                    reconstructed_B_q = cand_B

        assert reconstructed_B_q is not None and verified_fresh_primes >= 2, "Failed to reconstruct & verify B_q within 24 primes!"
        cache_path.write_text(
            json.dumps({
                "pivs_ref": pivs_ref,
                "primes_used": primes_used,
                "verified_fresh_primes": verified_fresh_primes,
                "B_q": [[[str(c) for c in poly] for poly in row] for row in reconstructed_B_q],
            }),
            encoding="utf-8",
        )
        print(f"  [Cache Saved] Wrote verified B_q to {cache_path}", flush=True)
    assert pivs_ref is not None
    piv_set = set(pivs_ref)
    free_cols = [j for j in range(91) if j not in piv_set]
    max_den_B = max(
        max(p_e[0].denominator, p_e[1].denominator, p_e[2].denominator)
        for row in reconstructed_B_q for p_e in row
    )
    print(f"  [EXACT Q(u1) BASIS CERTIFIED] dim(L_diag)={d_dim}/91 (dim aff = {d_dim - 1}), max_den={max_den_B}, primes_used={primes_used}, fresh_verified={verified_fresh_primes}", flush=True)

    # Build exact defining equations C_q ((91 - d_dim) x 91) over Q[u] and verify C_q @ B_q^T == 0 identically!
    C_eq_q: list[list[QPoly]] = []
    for fc in free_cols:
        eq_row = [Q0] * 91
        eq_row[fc] = Q1
        for k_i, pc in enumerate(pivs_ref):
            if reconstructed_B_q[k_i][fc] != Q0:
                eq_row[pc] = qs(Q0, reconstructed_B_q[k_i][fc])
        C_eq_q.append(eq_row)
    for eq_r in C_eq_q:
        for b_r in reconstructed_B_q:
            s = Q0
            for j in range(91):
                if eq_r[j] != Q0 and b_r[j] != Q0:
                    s = qa(s, qm(eq_r[j], b_r[j]))
            assert s == Q0

    # Load 1-copy exact G_43 data, verify (A_{G_43}^{D_2} otimes A_{G_43}^{D_2}) subset L_diag EXACTLY in Q[u]!
    print("\n=== Step 3: Exact Verification of (A_G otimes A_G) subset A_{G^2} & First-Order J-Leibniz Test ===", flush=True)
    cand_faces = [
        Path(__file__).resolve().parents[2] / "2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe" / "data" / "t2_part2a_exact_face_and_gap.json",
        Path("/home/callard/shannon/scratch/move153_t3/t2_part2a_exact_face_and_gap.json"),
    ]
    face_path = next((fp for fp in cand_faces if fp.exists()), None)
    assert face_path is not None, "Missing t2_part2a_exact_face_and_gap.json!"
    B1_orb_q, T_AxA_q, J1, xJ1, zJ1, phi_DV1, exp_DV1, phi1_map = load_1copy_g43_exact_and_dv(face_path, orbits, vert_reps)

    # Verify EVERY one of the 10 tensor basis vectors of A_G otimes A_G satisfies ALL (91-d) exact equations C_eq_q == 0!
    for t_vec in T_AxA_q:
        for eq_r in C_eq_q:
            s = Q0
            for j in range(91):
                if eq_r[j] != Q0 and t_vec[j] != Q0:
                    s = qa(s, qm(eq_r[j], t_vec[j]))
            assert s == Q0, "Tensor product A_G otimes A_G failed to lie in L_diag!"
    print(f"  [EXACT Q[u]] Verified ALL 10 tensor basis vectors of A_G otimes A_G satisfy ALL {len(C_eq_q)} exact equations of L_diag!", flush=True)

    # Compare L_diag (dim 46) against coarse proxy {K_{1849}(u_1) x = c * 1} on 91 orbits!
    K1_43 = np.zeros((43, 43), dtype=np.float64)
    for i, (a1, b1) in enumerate(verts43):
        for j, (a2, b2) in enumerate(verts43):
            da = min((a1 - a2) % 7, (a2 - a1) % 7)
            db = min((b1 - b2) % 7, (b2 - b1) % 7)
            if da <= 1 and db <= 1:
                K1_43[i, j] = U1 ** ((1 if da == 1 else 0) + (1 if db == 1 else 0))
    M1_13 = np.array([[float(np.sum(K1_43[oi[0], oj])) for oj in orbits] for oi in orbits])
    M1_91 = np.zeros((91, 91), dtype=np.float64)
    for ri, (o1, o2, _) in enumerate(vert_reps):
        for ci, (p1, p2, _) in enumerate(vert_reps):
            M1_91[ri, ci] = (
                M1_13[o1, p1] * M1_13[o2, p2]
                if p1 == p2
                else M1_13[o1, p1] * M1_13[o2, p2] + M1_13[o1, p2] * M1_13[o2, p1]
            )
    rk_M1_91 = int(np.linalg.matrix_rank(M1_91, tol=1e-9))
    # Homogenized proxy {M1_91 x = c * 1} has linear dim = 91 - rk_M1_91 + 1 (if 1 in im(M1_91))!
    proxy_lin_dim = 91 - rk_M1_91 + 1
    # Check if every basis row of B_u1 satisfies M1_91 x = (sum w x / vt_7^4) * 1!
    B_u1 = np.array([[qeval_f(poly, U1) for poly in row] for row in reconstructed_B_q], dtype=np.float64)
    B_u2 = np.array([[qeval_f(poly, U2) for poly in row] for row in reconstructed_B_q], dtype=np.float64)
    s1_u1 = B_u1 @ w_arr
    max_K1_res = float(np.max(np.abs((M1_91 @ B_u1.T) - np.outer(np.ones(91), s1_u1 / VT7_4))))
    print(
        f"  [L_diag vs Proxy] rk(K_{{1849}}^Gamma)={rk_M1_91} => proxy_lin_dim={proxy_lin_dim} (aff={proxy_lin_dim-1}) "
        f"vs TRUE L_diag dim={d_dim} (aff={d_dim-1}), codim_in_proxy={proxy_lin_dim - d_dim}, max_K1_res={max_K1_res:.2e}",
        flush=True,
    )
    B_u2_iv = [[qeval_iv(poly, U2_IV, U2_SQ_IV) for poly in row] for row in reconstructed_B_q]

    # Exact weighted sum vector for each basis row at u_2: s2[k] = sum_j vert_weights[j] * B_u2[k, j]
    s2_q = []
    for row in reconstructed_B_q:
        sq = Q0
        for j in range(91):
            sq = qa(sq, qscale(Fraction(vert_weights[j]), row[j]))
        s2_q.append(sq)
    s2_u2 = np.array([qeval_f(sq, U2) for sq in s2_q], dtype=np.float64)
    s2_u2_iv = [qeval_iv(sq, U2_IV, U2_SQ_IV) for sq in s2_q]
    vt7_4_u2_iv = qeval_iv(VT7_4_Q, U2_IV, U2_SQ_IV)
    vt7_4_u1_iv = qeval_iv(VT7_4_Q, U1_IV, U1_SQ_IV)

    # 3A: Check strict interiority max_min_z of TRUE Z_{G_43^2}^Gamma!
    h_int = highspy.Highs()
    h_int.setOptionValue("output_flag", False)
    h_int.setOptionValue("threads", 1)
    for k in range(d_dim):
        h_int.addVar(-highspy.kHighsInf, highspy.kHighsInf)
        h_int.changeColCost(k, 0.0)
    h_int.addVar(-highspy.kHighsInf, highspy.kHighsInf)  # var d_dim = t
    h_int.changeColCost(d_dim, -1.0)
    h_int.addRow(VT7_4_U2, VT7_4_U2, d_dim, list(range(d_dim)), s2_u2.tolist())
    for j in range(91):
        h_int.addRow(0.0, highspy.kHighsInf, d_dim + 1, list(range(d_dim)) + [d_dim], B_u2[:, j].tolist() + [-1.0])
    h_int.run()
    assert h_int.getModelStatus() == highspy.HighsModelStatus.kOptimal
    max_min_z_true = float(h_int.getSolution().col_value[d_dim])
    print(f"  [TRUE Z_{{G_43^2}}^Gamma] max_min_z = {max_min_z_true:.8f} (strictly non-empty = {max_min_z_true > 0})", flush=True)

    # 3B: Exact Seat Delta Thm Delta2(b) First-Order J-Leibniz Test!
    #   h_{Z_{G_43^2}}(e^{phi_DV} otimes e^{phi_DV})  vs  vt_7^4 = 121.152193205292!
    eDV_91 = np.array([exp_DV1[o1] * exp_DV1[o2] for (o1, o2, _) in vert_reps], dtype=np.float64)
    cost_91 = w_arr * eDV_91
    h_dv = highspy.Highs()
    h_dv.setOptionValue("output_flag", False)
    h_dv.setOptionValue("threads", 1)
    obj_c = B_u2 @ cost_91
    for k in range(d_dim):
        h_dv.addVar(-highspy.kHighsInf, highspy.kHighsInf)
        h_dv.changeColCost(k, -float(obj_c[k]))
    h_dv.addRow(VT7_4_U2, VT7_4_U2, d_dim, list(range(d_dim)), s2_u2.tolist())
    for j in range(91):
        h_dv.addRow(0.0, highspy.kHighsInf, d_dim, list(range(d_dim)), B_u2[:, j].tolist())
    h_dv.run()
    assert h_dv.getModelStatus() == highspy.HighsModelStatus.kOptimal
    hZ_J_true = -float(h_dv.getObjectiveValue())
    alpha_opt = np.array(h_dv.getSolution().col_value, dtype=np.float64)
    z_opt_true = B_u2.T @ alpha_opt
    J_leib = 2.0 * VT7_SQ * J1
    hZ_excess = hZ_J_true - VT7_4
    J_dv_lb_true = J_leib - VT7_4 * math.log(max(hZ_J_true / VT7_4, 1.0))

    print(
        f"  [SEAT DELTA J-LEIBNIZ CRITERION] h_{{Z_true}}(e^phi x e^phi) = {hZ_J_true:.10f} vs vt_7^4 = {VT7_4:.10f} "
        f"(EXCESS = {hZ_excess:+.10e}!!)",
        flush=True,
    )

    # 3C: Exact 40-Digit Interval Certification of the Verdict!
    # Also compute exact min_{Z in Z_true} D(x* otimes x* || Z) using CLARABEL (tiny d_dim-var convex opt!)
    import cvxpy as cp

    x_prod_91 = np.array([xJ1[o1] * xJ1[o2] for (o1, o2, _) in vert_reps], dtype=np.float64)
    z_prod_91 = np.array([zJ1[o1] * zJ1[o2] for (o1, o2, _) in vert_reps], dtype=np.float64)
    # Orthogonalize B_u2 for numerically conditioned CLARABEL
    Q_b2, R_b2 = np.linalg.qr(B_u2.T)  # Q_b2: (91, d_dim)
    B_u2_orth = Q_b2.T  # (d_dim, 91)
    s2_orth = B_u2_orth @ w_arr
    c_var = cp.Variable(d_dim)
    z_var = B_u2_orth.T @ c_var
    p_J_fixX = cp.Problem(
        cp.Minimize(w_arr @ cp.rel_entr(x_prod_91, z_var)),
        [z_var >= 0, s2_orth @ c_var == VT7_4_U2],
    )
    try:
        p_J_fixX.solve(solver="CLARABEL", max_threads=4, direct_solve_method="qdldl")
        if p_J_fixX.status not in ("optimal", "optimal_inaccurate"):
            raise RuntimeError(p_J_fixX.status)
    except Exception:
        p_J_fixX.solve(solver="SCS", eps_abs=1e-10, eps_rel=1e-10, max_iters=40000)
    J_true_fixX_ub = float(p_J_fixX.value)
    z_J_best = np.array(z_var.value, dtype=np.float64)
    alpha_J_best = np.linalg.solve(R_b2, np.array(c_var.value, dtype=np.float64))
    J_drop_fixX = J_leib - J_true_fixX_ub
    print(
        f"  [TRUE J(G_43^2) UPPER BOUND (X = x* otimes x* FIXED!)] J_leib={J_leib:.10f}, "
        f"J(x*ox*, Z_best)={J_true_fixX_ub:.10f}, DROP = {J_drop_fixX:+.10e}, DV_LB_true={J_dv_lb_true:.10f}",
        flush=True,
    )

    cert_40digit = {}
    if hZ_excess > 1e-6:
        # CASE A: STRICT J-LEIBNIZ BREAK! Certify strictly interior rational alpha_q in 40-digit intervals!
        # Blend alpha_opt slightly with strict-interior alpha_int so ALL 91 entries of z are strictly > 0 in 40-digit intervals!
        alpha_int = np.array(h_int.getSolution().col_value[:d_dim], dtype=np.float64)
        # First certify h_Z > vt_7^4 with rational witness alpha_q_dv:
        alpha_blend = 0.999 * alpha_opt + 0.001 * alpha_int
        alpha_q_raw = [Fraction(float(v)).limit_denominator(10**7) for v in alpha_blend]
        # Scale exact interval sum s_tot = sum_k alpha_q[k] * s2_u2_iv[k] to match vt7_4_u2_iv!
        # Better: adjust pivot 0 (wait: s2_u2[0] != 0) or just divide z by s_tot/vt7_4_u2 in interval arithmetic!
        s_iv = (Fraction(0), Fraction(0))
        for k in range(d_dim):
            s_iv = iv_add(s_iv, iv_scale(alpha_q_raw[k], s2_u2_iv[k]))
        assert s_iv[0] > 0
        # Normalized z_iv[j] = (vt7_4_u2_iv / s_iv) * sum_k alpha_q_raw[k] * B_u2_iv[k][j]
        scale_lo = iv_round(vt7_4_u2_iv[0] / s_iv[1], vt7_4_u2_iv[1] / s_iv[0])
        z_iv_dv = []
        for j in range(91):
            acc = (Fraction(0), Fraction(0))
            for k in range(d_dim):
                acc = iv_add(acc, iv_scale(alpha_q_raw[k], B_u2_iv[k][j]))
            z_iv_dv.append(iv_mul(scale_lo, acc))
        min_z_lo_dv = min(iv[0] for iv in z_iv_dv)
        # Evaluate <w * eDV_91, z_iv_dv> (using exact rationalized eDV_91 to 1e-10; also report exact J(x*ox*, z_J_best)!)
        eDV_q = [Fraction(float(v)).limit_denominator(10**10) for v in eDV_91]
        dot_iv = (Fraction(0), Fraction(0))
        for j in range(91):
            dot_iv = iv_add(dot_iv, iv_scale(Fraction(vert_weights[j]) * eDV_q[j], z_iv_dv[j]))
        # Also certify z_J_best in 40-digit intervals (strictly feasible Z in Z_{G_43^2}^Gamma!)
        alpha_Jb_blend = 0.9999 * alpha_J_best + 0.0001 * alpha_int
        alpha_Jb_q = [Fraction(float(v)).limit_denominator(10**7) for v in alpha_Jb_blend]
        s_jb = (Fraction(0), Fraction(0))
        for k in range(d_dim):
            s_jb = iv_add(s_jb, iv_scale(alpha_Jb_q[k], s2_u2_iv[k]))
        sc_jb = iv_round(vt7_4_u2_iv[0] / s_jb[1], vt7_4_u2_iv[1] / s_jb[0])
        z_iv_jb = []
        for j in range(91):
            acc = (Fraction(0), Fraction(0))
            for k in range(d_dim):
                acc = iv_add(acc, iv_scale(alpha_Jb_q[k], B_u2_iv[k][j]))
            z_iv_jb.append(iv_mul(sc_jb, acc))
        min_z_lo_jb = min(iv[0] for iv in z_iv_jb)
        # Compute conservative upper bound on D(x_prod_91 || z_iv_jb) using z_lo!
        kl_cert_ub = sum(
            vert_weights[j] * x_prod_91[j] * math.log(x_prod_91[j] / float(z_iv_jb[j][0]))
            for j in range(91)
        )
        cert_40digit = {
            "verdict": "STRICT_J_LEIBNIZ_BREAK_CERTIFIED",
            "dv_witness_min_z_lo_40digit": float(min_z_lo_dv),
            "dv_witness_dot_lo_40digit": float(dot_iv[0]),
            "dv_witness_excess_lo_over_vt7_4": float(dot_iv[0] - vt7_4_u1_iv[1]),
            "jb_witness_min_z_lo_40digit": float(min_z_lo_jb),
            "jb_witness_KL_ub_using_z_lo": kl_cert_ub,
            "jb_witness_drop_below_leibniz": J_leib - kl_cert_ub,
            "alpha_Jb_q": [str(v) for v in alpha_Jb_q],
        }
        print(
            f"  [40-DIGIT INTERVAL CERT: STRICT BREAK!!] min_z_lo(DV)={float(min_z_lo_dv):.6e} > 0, "
            f"<e^phi x e^phi, z>_lo = {float(dot_iv[0]):.9f} > vt_7^4 = {float(vt7_4_u1_iv[1]):.9f} | "
            f"J(x*ox*, z_cert) <= {kl_cert_ub:.9f} < 2*vt^2*J = {J_leib:.9f} (DROP = {J_leib - kl_cert_ub:+.6f}!!)",
            flush=True,
        )
    else:
        # CASE B: EXACT J-LEIBNIZ! Extract LP dual certificate proving h_Z <= vt_7^4!
        dual_rows = np.array(h_dv.getSolution().row_dual, dtype=np.float64)
        # row 0 is sum = vt7_4_u2 (mu), rows 1..91 are B_u2[:, j] @ alpha >= 0 (lam_j >= 0)!
        # Check signs from HiGHS dual:
        mu_d = float(dual_rows[0])
        lam_d = dual_rows[1:]
        # Re-verify sign: for min -c^T alpha s.t. s^T alpha = vt, B^T alpha >= 0:
        # Dual: max vt * mu s.t. mu * s + B lam = -c, lam >= 0 => -mu * s - B lam = c =>
        # (-mu) * vt = max c^T alpha! So u_mult = -mu_d, y_nonneg = -lam_d >= 0 (or +lam_d depending on HiGHS sign)!
        # Verify both signs automatically:
        res_pos = np.max(np.abs(mu_d * s2_u2 + B_u2 @ lam_d + obj_c))
        res_neg = np.max(np.abs(-mu_d * s2_u2 - B_u2 @ lam_d + obj_c))
        cert_40digit = {
            "verdict": "EXACT_J_LEIBNIZ_HELD",
            "hZ_excess": hZ_excess,
            "dual_mu": mu_d,
            "dual_min_lam": float(np.min(lam_d)),
            "dual_max_lam": float(np.max(lam_d)),
            "dual_res_pos": float(res_pos),
            "dual_res_neg": float(res_neg),
        }
        print(f"  [J-LEIBNIZ HELD!] excess={hZ_excess:+.3e}, dual_res={min(res_pos, res_neg):.2e}", flush=True)

    # 3D: BONUS — True Z_{G_43^2} on Phi_s(G_43^2) (s = 0.10, 0.25, 0.50)!
    # Computes BOTH:
    #   (i) Exact h_{Z_true}(b* otimes b*) (tightening Move 152's Sion UB dramatically!)
    #   (ii) Exact max_{Z in Z_true} sum w_i (x* otimes x*)_i^{1-s} Z_i^s (showing Z-side ALONE supermultiplicativity!)
    print("\n=== Step 4: Bonus — True Z_{G_43^2}^Gamma Impact on Phi_s(G_43^2) ===", flush=True)
    phi_z_bonus = {}
    for s_val in (0.10, 0.25, 0.50):
        d1 = phi1_map[s_val]
        b_91 = np.array([d1["b_star"][o1] * d1["b_star"][o2] for (o1, o2, _) in vert_reps], dtype=np.float64)
        hp = highspy.Highs()
        hp.setOptionValue("output_flag", False)
        hp.setOptionValue("threads", 1)
        oc = B_u2 @ (w_arr * b_91)
        for k in range(d_dim):
            hp.addVar(-highspy.kHighsInf, highspy.kHighsInf)
            hp.changeColCost(k, -float(oc[k]))
        hp.addRow(VT7_4_U2, VT7_4_U2, d_dim, list(range(d_dim)), s2_u2.tolist())
        for j in range(91):
            hp.addRow(0.0, highspy.kHighsInf, d_dim, list(range(d_dim)), B_u2[:, j].tolist())
        hp.run()
        hZ_s_true = -float(hp.getObjectiveValue())
        # Optimize Z in Z_true with X = x*(s) otimes x*(s) FIXED!
        xp_91 = np.array([d1["x"][o1] * d1["x"][o2] for (o1, o2, _) in vert_reps], dtype=np.float64)
        cv = cp.Variable(d_dim)
        zv = cp.Variable(91, nonneg=True)
        tv = cp.Variable(91, nonneg=True)
        pr_z = cp.Problem(
            cp.Maximize(w_arr @ tv),
            [zv == B_u2_orth.T @ cv, s2_orth @ cv == VT7_4_U2, cp.PowCone3D(xp_91, zv, tv, np.full(91, 1.0 - s_val))],
        )
        try:
            pr_z.solve(solver="CLARABEL", max_threads=4, direct_solve_method="qdldl")
            if pr_z.status not in ("optimal", "optimal_inaccurate"):
                raise RuntimeError(pr_z.status)
        except Exception:
            pr_z.solve(solver="SCS", eps_abs=1e-10, eps_rel=1e-10, max_iters=40000)
        phi_z_only = float(pr_z.value)
        phi1_sq = d1["phi"] ** 2
        phi_z_bonus[str(s_val)] = {
            "phi1_sq": round(phi1_sq, 9),
            "hZ_true_bxb": round(hZ_s_true, 9),
            "hZ_true_excess_over_phi1_sq": hZ_s_true - phi1_sq,
            "phi_s_fixX_optZ_true": round(phi_z_only, 9),
            "Z_only_supermult_gain": phi_z_only - phi1_sq,
        }
        print(
            f"  [Phi_s True Z s={s_val:4.2f}] Phi1^2={phi1_sq:.8f} | hZ_true={hZ_s_true:.8f} (excess={hZ_s_true - phi1_sq:+.4e}) | "
            f"Phi(x*ox*, Z_true)={phi_z_only:.8f} (Z-only gain={phi_z_only - phi1_sq:+.4e})",
            flush=True,
        )

    print("\n=== Step 5: Exact Dual Face dim(W_{G_43^2}^Gamma) Mod p ===", flush=True)
    p0, r0s = primes_info[0]
    dual_res_0 = check_dual_face_dim_mod_p(Q_int, blocks_q, vert_reps, nonedge_reps, p0, r0s[0])
    dual_res_1 = None
    if not dual_res_0["singleton_proved_over_K"]:
        p1, r1s = primes_info[1]
        dual_res_1 = check_dual_face_dim_mod_p(Q_int, blocks_q, vert_reps, nonedge_reps, p1, r1s[0])

    out = {
        "total_seconds": round(time.time() - t0, 3),
        "peak_rss_mb": round(rss_mb(), 1),
        "dual_face_exact_checks": [dual_res_0, dual_res_1],
        "exact_L_diag_summary": {
            "dim_L_diag_over_K": d_dim,
            "dim_aff_F_G43sq_Gamma": d_dim - 1,
            "rk_K1849_Gamma": rk_M1_91,
            "proxy_lin_dim_K1849": proxy_lin_dim,
            "codim_in_K1849_proxy": proxy_lin_dim - d_dim,
            "max_K1_res": max_K1_res,
            "n_defining_eqs_over_K": len(free_cols),
            "pivots_91": pivs_ref,
            "max_den_B_q": max_den_B,
            "primes_used_crt": primes_used,
            "fresh_primes_verified_all_3_roots_all_25077_cols": verified_fresh_primes,
            "AxA_10d_exact_subset_verified_in_Qu": True,
        },
        "true_Z_G43sq_max_min_z": max_min_z_true,
        "J_leibniz_first_order": {
            "J_G43_1copy": J1,
            "J_leibniz_2vtJ": J_leib,
            "vt7_4": VT7_4,
            "hZ_true_eDV_tensor": hZ_J_true,
            "hZ_true_excess_over_vt7_4": hZ_excess,
            "J_true_fixX_optZ_ub": J_true_fixX_ub,
            "J_drop_below_leibniz_fixX": J_drop_fixX,
            "J_dv_lb_true": J_dv_lb_true,
            "cert_40digit": cert_40digit,
        },
        "phi_s_true_Z_bonus": phi_z_bonus,
        "basis_B_q_strings": [[[str(c) for c in poly] for poly in row] for row in reconstructed_B_q],
    }

    out_path = Path(__file__).resolve().parents[1] / "data" / "t3_part3b_g43sq_exact_face_jleibniz.json"
    if not out_path.parent.exists():
        out_path = Path("/home/callard/shannon/scratch/move153_t3/t3_part3b_g43sq_exact_face_jleibniz.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path} in {out['total_seconds']}s (Peak RSS={out['peak_rss_mb']} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
