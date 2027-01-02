#!/usr/bin/env python3
"""Move 152 Phase 3 — Audit B Zero-Shared-Code Independent Replay: Track 2 (H2).

Strictly ZERO imports from scripts/t2_*. Recomputes and verifies from scratch:
  LOCAL MODE (--local, default, strictly single-threaded):
    1. Exact Q(u_1) = Q[u]/(u^3 - 2u^2 - u + 1) facial reduction (Lemma 2D) for
       K_42, G_43, MELODY_49, MELODY_48, G_43B, G_43C:
       - exact Fraction verification of S_G U = 0 and all edge/rowsum equations,
       - exact 50-digit rational interval LDL^T certifying Z^*(u_1) >> 0,
       - exact dim aff(F_G) and true Z_G vs proxy {K(u_2) z = 1} comparison on G_43 & MELODY_48.
    2. Exact Class B (Z_G = empty) certification on:
       - G_43B and G_43C (exact Q[u] verification of both stored w_q_cert & independent LP
         against our independently computed exact Q(u_1) span(F_G) + 50-digit intervals),
       - H_331 (331v, 4,155 edges, 62 Z_2^3 orbits): exact Q[u] + 50-digit interval verification
         of both stored 62-orbit certificate and independent highspy Farkas certificate,
         Z_2^3-block CLARABEL vt(H_331) == vt_7^3, and 4 inclusion-minimality checks.
    3. Part 2C: exact Q Row-Sum Farkas certificates (7 cases on G_43, K_42, MELODY_48) +
       Thm BD-Fin Farkas LP with mandatory C_5 positive, G_27 negative, and live C_7 controls.

  WICK MODE (--wick-g43sq, <= 6 CPUs):
    4. Independent 1,849 x 1,849 G_43 ⊠ G_43 s = 0.50 true-SDP-face replay:
       - Certified 1-copy Sion dual UB on Phi_{0.50}(G_43) (CLARABEL S_d >> 0 + exact HiGHS LP),
       - Independent 14-block (D_2 x D_2) rtimes Z_2 isometric-svec ADMM + Frank-Wolfe
         on ker(S_{1849}) with Z in Z_{G_43}^{D_2} x Z_{G_43}^{D_2},
       - Full 1,849 x 1,849 matrix reconstruction auditing ALL edges, ALL 1,849 row sums,
         all block eigenvalues (> 0), and strict gap LB(G_43^2) > UB(G_43)^2!
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O so assertions are enforced")

REPO = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
CAMP = REPO / "research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe"
DATA = CAMP / "data"


# ==============================================================================
# Exact Arithmetic in K = Q[u] / (u^3 - 2u^2 - u + 1) + 50-Digit Intervals
# ==============================================================================
Q0 = (Fraction(0), Fraction(0), Fraction(0))
Q1 = (Fraction(1), Fraction(0), Fraction(0))
QU = (Fraction(0), Fraction(1), Fraction(0))


def q_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def q_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def q_scale(a, s: Fraction):
    return (a[0] * s, a[1] * s, a[2] * s)


def q_mul(a, b):
    # u^3 = 2u^2 + u - 1, u^4 = 5u^2 + u - 2
    c0 = a[0] * b[0]
    c1 = a[0] * b[1] + a[1] * b[0]
    c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0]
    c3 = a[1] * b[2] + a[2] * b[1]
    c4 = a[2] * b[2]
    return (c0 - c3 - 2 * c4, c1 + c3 + c4, c2 + 2 * c3 + 5 * c4)


def q_inv(a):
    # Solve multiplication matrix M_a x = (1,0,0) in exact Q
    e1 = q_mul(a, QU)
    e2 = q_mul(e1, QU)
    M = [
        [a[0], e1[0], e2[0], Fraction(1)],
        [a[1], e1[1], e2[1], Fraction(0)],
        [a[2], e1[2], e2[2], Fraction(0)],
    ]
    for col in range(3):
        piv = next(r for r in range(col, 3) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][j] - f * M[col][j] for j in range(4)]
    res = (M[0][3], M[1][3], M[2][3])
    assert q_mul(a, res) == Q1
    return res


def q_sigma2(a):
    # u1 -> u2; what is u2 in terms of u1?
    # Note u1 = 1/(2 cos(pi/7)), u2 = 1/(2 cos(3pi/7)).
    # Let's check exact polynomial identity: u2 = 2 - u1^2 ? Wait: u1=0.554958 -> 2-u1^2=1.692 (no).
    # Actually roots of u^3 - 2u^2 - u + 1 = 0:
    # Let w = 2 cos(2pi/7) -> w^3 + w^2 - 2w - 1 = 0. And u = 1/(2 cos(pi/7)):
    # Since 2 cos(pi/7) = -2 cos(6pi/7)... actually 1/u satisfies t^3 - t^2 - 2t + 1 = 0, whose roots are 2cos(pi/7), 2cos(3pi/7), 2cos(5pi/7).
    # Since 2cos(3pi/7) = (2cos(pi/7))^3 - 3(2cos(pi/7)) -> let t = 1/u:
    # t_2 = t_1^3 - 3 t_1 = (t_1^2 + 2t_1 - 1) - 3t_1 = t_1^2 - t_1 - 1!
    # So u_2 = 1 / (u_1^{-2} - u_1^{-1} - 1) = u_1^2 / (1 - u_1 - u_1^2)!
    # Let's compute u2_poly = q_mul(q_mul(QU, QU), q_inv((Fraction(1), Fraction(-1), Fraction(-1))))!
    u2_p = q_mul(q_mul(QU, QU), q_inv((Fraction(1), Fraction(-1), Fraction(-1))))
    # a0 + a1 u2 + a2 u2^2
    u2_sq = q_mul(u2_p, u2_p)
    return q_add(q_scale(Q1, a[0]), q_add(q_scale(u2_p, a[1]), q_scale(u2_sq, a[2])))


# Precompute exact 50-digit rational intervals for u1, u2
def bisect_root(lo: Fraction, hi: Fraction, steps: int = 175) -> tuple[Fraction, Fraction]:
    def f(x: Fraction) -> Fraction:
        return ((x - 2) * x - 1) * x + 1

    flo = f(lo)
    assert flo * f(hi) < 0
    for _ in range(steps):
        mid = (lo + hi) / 2
        fm = f(mid)
        if fm == 0:
            return (mid, mid)
        if (flo > 0) == (fm > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo, hi)


U1_IV = bisect_root(Fraction(1, 2), Fraction(3, 5))
U2_IV = bisect_root(Fraction(22, 10), Fraction(23, 10))
U1_F = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2_F = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT7_Q = q_scale(q_inv((Fraction(1), Fraction(2), Fraction(0))), Fraction(7))
VT7_F = 7.0 / (1.0 + 2.0 * U1_F)
SIG2_VT7_F = 7.0 / (1.0 + 2.0 * U2_F)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(ps), max(ps))


def iv_div(a, b):
    assert b[0] > 0 or b[1] < 0, "Interval division across zero"
    inv_b = (Fraction(1) / b[1], Fraction(1) / b[0])
    return iv_mul(a, inv_b)


def iv_trim(a, denom_bits: int = 180):
    """Outward-round rational interval to <= 2^denom_bits denominator to keep LDL^T fast & 100% rigorous."""
    scale = 1 << denom_bits
    lo_n = (a[0].numerator * scale) // a[0].denominator
    hi_n = -((-a[1].numerator * scale) // a[1].denominator)
    return (Fraction(lo_n, scale), Fraction(hi_n, scale))


def q_eval_iv(a, u_iv) -> tuple[Fraction, Fraction]:
    # a0 + u*(a1 + u*a2)
    t = iv_add((a[1], a[1]), iv_mul(u_iv, (a[2], a[2])))
    return iv_add((a[0], a[0]), iv_mul(u_iv, t))


def q_eval_f(a, u_f: float) -> float:
    return float(a[0]) + u_f * (float(a[1]) + u_f * float(a[2]))


def exact_interval_ldl_pd(M_iv: list[list[tuple[Fraction, Fraction]]]) -> tuple[bool, float]:
    """Rigorous outward-rounded exact rational interval LDL^T certifying M >> 0."""
    n = len(M_iv)
    L = [[(Fraction(0), Fraction(0))] * n for _ in range(n)]
    D = [(Fraction(0), Fraction(0))] * n
    min_d_lo = float("inf")
    for j in range(n):
        s = M_iv[j][j]
        for k in range(j):
            lk = L[j][k]
            s = iv_sub(s, iv_mul(iv_mul(lk, lk), D[k]))
        s = iv_trim(s)
        if s[0] <= 0:
            return False, float(s[0])
        D[j] = s
        min_d_lo = min(min_d_lo, float(s[0]))
        L[j][j] = (Fraction(1), Fraction(1))
        for i in range(j + 1, n):
            t = M_iv[i][j]
            for k in range(j):
                t = iv_sub(t, iv_mul(iv_mul(L[i][k], L[j][k]), D[k]))
            L[i][j] = iv_trim(iv_div(t, D[j]))
    return True, min_d_lo


# ==============================================================================
# Graph Builders (C_7^2 cores, MELODY_49, MELODY_48, H_331)
# ==============================================================================
def build_c7_pow2_core(deleted_coords: list[tuple[int, int]]):
    del_set = set(deleted_coords)
    verts = [(a, b) for a in range(7) for b in range(7) if (a, b) not in del_set]
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int64)
    K_q = [[Q0] * n for _ in range(n)]
    u2_q = q_mul(QU, QU)
    for i, (a1, b1) in enumerate(verts):
        for j, (a2, b2) in enumerate(verts):
            da = min((a1 - a2) % 7, (a2 - a1) % 7)
            db = min((b1 - b2) % 7, (b2 - b1) % 7)
            if i != j and da <= 1 and db <= 1:
                A[i, j] = 1
            if da <= 1 and db <= 1:
                wt = da + db
                K_q[i][j] = Q1 if wt == 0 else (QU if wt == 1 else u2_q)
    vt_q = q_mul(VT7_Q, VT7_Q)
    return verts, A, K_q, vt_q


def build_melody(delete_origin: bool = False):
    def ending(x, y, z):
        return ((-x - y - 3 * z) % 7, (-2 * x - 4 * y - z) % 7)

    # Exact dual weights in Q[u] from quotient of K_{C_7}^{\otimes 3}:
    # K_MEL(d) = sum_{v in {-1,0,1}^3 : ending(v) == d} u^{wt(v)}
    u2_q = q_mul(QU, QU)
    u3_q = q_mul(u2_q, QU)
    upows = [Q1, QU, u2_q, u3_q]
    diff_K: dict[tuple[int, int], tuple[Fraction, Fraction, Fraction]] = {}
    for x, y, z in itertools.product((-1, 0, 1), repeat=3):
        d = ending(x, y, z)
        w = (x != 0) + (y != 0) + (z != 0)
        diff_K[d] = q_add(diff_K.get(d, Q0), upows[w])
    assert len(diff_K) == 23 and diff_K[(0, 0)] == Q1

    verts = [(a, b) for a in range(7) for b in range(7) if not (delete_origin and (a, b) == (0, 0))]
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int64)
    K_q = [[Q0] * n for _ in range(n)]
    for i, (a1, b1) in enumerate(verts):
        for j, (a2, b2) in enumerate(verts):
            d = ((a1 - a2) % 7, (b1 - b2) % 7)
            if d in diff_K:
                K_q[i][j] = diff_K[d]
                if i != j:
                    A[i, j] = 1
    vt_q = q_scale(q_mul(q_mul(VT7_Q, VT7_Q), VT7_Q), Fraction(1, 7))
    return verts, A, K_q, vt_q


# ==============================================================================
# Exact Multi-Prime CRT + Fraction Facial Reduction in K = Q[u]/(u^3-2u^2-u+1)
# ==============================================================================
def find_split_primes_mod7(count: int, start: int = 100_000_007) -> list[tuple[int, list[int]]]:
    def is_prime(n):
        if n < 2:
            return False
        for d in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if n == d:
                return True
            if n % d == 0:
                return False
        d, s = n - 1, 0
        while d % 2 == 0:
            d //= 2
            s += 1
        for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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

    out = []
    n = start
    while n % 7 != 1:
        n += 1
    while len(out) < count:
        if is_prime(n):
            # Find primitive 7th root z; then w_k = z^k + z^{-k}, u_k = 1 / (-w_k)?
            # Actually check directly: roots of u^3 - 2u^2 - u + 1 = 0!
            # Recall 2cos(pi/7) = -2cos(6pi/7) = -(z + z^{-1}) where z = e^{2pi i/7} -> NO:
            # 2cos(2pi/7) = z + z^{-1}; 2cos(pi/7) satisfies t^3 - t^2 - 2t + 1 = 0 while w = 2cos(2pi/7) satisfies w^3 + w^2 - 2w - 1 = 0 -> so t = -w!
            # Therefore u = 1/t = -1/(z + z^{-1}) mod n! Let's verify all 3 roots satisfy u^3 - 2u^2 - u + 1 == 0 mod n!
            for g in range(2, 100):
                z = pow(g, (n - 1) // 7, n)
                if z != 1 and pow(z, 7, n) == 1:
                    roots = []
                    for k in (1, 2, 3):
                        w = (pow(z, k, n) + pow(z, 7 - k, n)) % n
                        u = (-pow(w, n - 2, n)) % n
                        assert (pow(u, 3, n) - 2 * pow(u, 2, n) - u + 1) % n == 0
                        roots.append(u)
                    assert len(set(roots)) == 3
                    out.append((n, roots))
                    break
        n += 7
    return out


def rref_mod_p(A_in: np.ndarray, p: int) -> tuple[np.ndarray, list[int]]:
    M = (A_in % p).astype(np.int64).copy()
    nr, nc = M.shape
    pivs = []
    r = 0
    for c in range(nc):
        if r >= nr:
            break
        nz = np.where(M[r:, c] != 0)[0]
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r, c:] = (M[r, c:] * inv) % p
        fac = M[:, c].copy()
        fac[r] = 0
        rows = np.where(fac != 0)[0]
        if len(rows) > 0:
            M[rows, c:] = (M[rows, c:] - fac[rows, None] * M[r, c:]) % p
        pivs.append(c)
        r += 1
    return M[:r], pivs


def nullspace_mod_p(A_in: np.ndarray, p: int) -> tuple[np.ndarray, list[int]]:
    R, pivs = rref_mod_p(A_in, p)
    nc = A_in.shape[1]
    piv_set = set(pivs)
    free = [c for c in range(nc) if c not in piv_set]
    N = np.zeros((nc, len(free)), dtype=np.int64)
    for k, fc in enumerate(free):
        N[fc, k] = 1
        for ri, pc in enumerate(pivs):
            if R[ri, fc]:
                N[pc, k] = (p - R[ri, fc]) % p
    return N, pivs


def rat_recon(a: int, m: int) -> Fraction | None:
    a %= m
    if a == 0:
        return Fraction(0, 1)
    b = math.isqrt(m // 2)
    r0, r1, t0, t1 = m, a, 0, 1
    while r1 > b:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if t1 == 0 or t1 > b or math.gcd(abs(r1), t1) != 1 or (r1 - a * t1) % m != 0:
        return None
    return Fraction(r1, t1)


def crt_nullspace_K(eval_fn, n_cols: int, primes: list[tuple[int, list[int]]]) -> tuple[list[list[tuple[Fraction, Fraction, Fraction]]], list[int]]:
    """Compute exact nullspace matrix N (n_cols x d) over K = Q[u]/(u^3-2u^2-u+1) via CRT over split primes."""
    M_crt = 1
    crt_acc = None
    pivs_ref = None
    d_ref = None
    for pidx, (p, roots) in enumerate(primes):
        N_roots = []
        for u_r in roots:
            A_p = eval_fn(p, u_r)
            N_p, pivs = nullspace_mod_p(A_p, p)
            if pivs_ref is None:
                pivs_ref = pivs
                d_ref = N_p.shape[1]
            else:
                assert pivs == pivs_ref, "Bad prime pivot mismatch"
            N_roots.append(N_p)
        # Vandermonde 3x3 inverse for roots r0,r1,r2: c0 + c1*r + c2*r^2 = val
        V3 = np.array([[1, r, (r * r) % p] for r in roots], dtype=np.int64)
        # Invert 3x3 mod p
        V3_aug = np.hstack([V3, np.eye(3, dtype=np.int64)])
        V3_rref, _ = rref_mod_p(V3_aug, p)
        V3_inv = V3_rref[:, 3:]
        # Stack roots: (3, n_cols * d)
        stacked = np.vstack([N_r.reshape(-1) for N_r in N_roots])
        poly_p = (V3_inv @ stacked) % p  # (3, n_cols * d)
        if crt_acc is None:
            crt_acc = [[int(poly_p[c, i]) for c in range(3)] for i in range(n_cols * d_ref)]
            M_crt = p
        else:
            inv_M = pow(M_crt % p, p - 2, p)
            for i in range(n_cols * d_ref):
                for c in range(3):
                    ro = crt_acc[i][c]
                    rn = int(poly_p[c, i])
                    crt_acc[i][c] = ro + M_crt * (((rn - ro) % p) * inv_M % p)
            M_crt *= p

        if pidx + 1 >= 3:
            ok = True
            rec = []
            for i in range(n_cols * d_ref):
                tri = []
                for c in range(3):
                    fr = rat_recon(crt_acc[i][c], M_crt)
                    if fr is None:
                        ok = False
                        break
                    tri.append(fr)
                if not ok:
                    break
                rec.append((tri[0], tri[1], tri[2]))
            if ok:
                # Reshape into (n_cols x d_ref)
                N_K = [[rec[r * d_ref + col] for col in range(d_ref)] for r in range(n_cols)]
                return N_K, pivs_ref
    raise RuntimeError("CRT failed to reconstruct nullspace over K")


def q_eval_mod_p(a, p: int, u_r: int) -> int:
    s = 0
    for k, fr in enumerate(a):
        if fr != 0:
            val = (fr.numerator % p) * pow(fr.denominator % p, p - 2, p) % p
            s = (s + val * pow(u_r, k, p)) % p
    return s


def exact_facial_reduction_graph(name: str, A: np.ndarray, K_q, vt_q, primes) -> dict:
    """Zero-shared-code exact Q(u_1) facial reduction + 50-digit interval LDL^T certification."""
    n = A.shape[0]
    # Build exact S_G = vt_q * K_q - J over K
    S_q = [[q_sub(q_mul(vt_q, K_q[i][j]), Q1) for j in range(n)] for i in range(n)]

    def eval_S(p, u_r):
        M = np.zeros((n, n), dtype=np.int64)
        for i in range(n):
            for j in range(n):
                M[i, j] = q_eval_mod_p(S_q[i][j], p, u_r)
        return M

    U_K, pivs_S = crt_nullspace_K(eval_S, n, primes)
    d = len(U_K[0])
    # Exact Fraction verification of S_G U == 0!
    for i in range(n):
        for col in range(d):
            acc = Q0
            for j in range(n):
                if S_q[i][j] != Q0 and U_K[j][col] != Q0:
                    acc = q_add(acc, q_mul(S_q[i][j], U_K[j][col]))
            assert acc == Q0, f"{name}: S_G U != 0 at ({i},{col})"

    # Build linear constraints on symmetric Z (dim d*(d+1)//2) for:
    # (1) (U Z U^T)_{ij} == 0 for edges (i < j, A[i,j]=1)
    # (2) sum_j (U Z U^T)_{ij} - vt_q (U Z U^T)_{ii} == 0 for all i
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    s_pairs = [(a, b) for a in range(d) for b in range(a, d)]
    n_sym = len(s_pairs)

    def eval_C(p, u_r):
        Up = np.zeros((n, d), dtype=np.int64)
        for i in range(n):
            for j in range(d):
                Up[i, j] = q_eval_mod_p(U_K[i][j], p, u_r)
        vt_p = q_eval_mod_p(vt_q, p, u_r)
        sU = Up.sum(axis=0) % p  # (d,)
        rows = []
        # Edge rows
        for i, j in edges:
            row = np.empty(n_sym, dtype=np.int64)
            for idx, (a, b) in enumerate(s_pairs):
                if a == b:
                    row[idx] = (Up[i, a] * Up[j, a]) % p
                else:
                    row[idx] = (Up[i, a] * Up[j, b] + Up[i, b] * Up[j, a]) % p
            rows.append(row)
        # Row-sum rows
        for i in range(n):
            row = np.empty(n_sym, dtype=np.int64)
            for idx, (a, b) in enumerate(s_pairs):
                if a == b:
                    val = (Up[i, a] * sU[a] - vt_p * (Up[i, a] * Up[i, a] % p)) % p
                else:
                    val = (
                        Up[i, a] * sU[b]
                        + Up[i, b] * sU[a]
                        - 2 * vt_p * (Up[i, a] * Up[i, b] % p)
                    ) % p
                row[idx] = val
            rows.append(row)
        return np.array(rows, dtype=np.int64)

    N_Z_K, pivs_C = crt_nullspace_K(eval_C, n_sym, primes)
    dim_W = len(N_Z_K[0])

    # Extract exact basis W_basis (dim_W matrices of size d x d) and verify edges + rowsums in EXACT Q[u]!
    # Precompute sU_K[a] = sum_i U_K[i][a]
    sU_K = [Q0] * d
    for a in range(d):
        acc = Q0
        for i in range(n):
            acc = q_add(acc, U_K[i][a])
        sU_K[a] = acc

    diag_basis_K = []  # dim_W vectors of length n in K
    Z_basis_K = []
    for k in range(dim_W):
        Zmat = [[Q0] * d for _ in range(d)]
        for idx, (a, b) in enumerate(s_pairs):
            val = N_Z_K[idx][k]
            Zmat[a][b] = val
            Zmat[b][a] = val
        Z_basis_K.append(Zmat)
        # Compute M_k = U Z_k (n x d) in exact K
        UZ = [[Q0] * d for _ in range(n)]
        for i in range(n):
            for b in range(d):
                acc = Q0
                for a in range(d):
                    if U_K[i][a] != Q0 and Zmat[a][b] != Q0:
                        acc = q_add(acc, q_mul(U_K[i][a], Zmat[a][b]))
                UZ[i][b] = acc
        # Verify ALL edges (U Z U^T)_{ij} == 0
        for i, j in edges:
            acc = Q0
            for b in range(d):
                if UZ[i][b] != Q0 and U_K[j][b] != Q0:
                    acc = q_add(acc, q_mul(UZ[i][b], U_K[j][b]))
            assert acc == Q0, f"{name}: edge ({i},{j}) != 0 for basis {k}"
        # Compute diag and verify ALL rowsums == vt_q * diag
        diag_k = []
        for i in range(n):
            d_ii = Q0
            rs_i = Q0
            for b in range(d):
                if UZ[i][b] != Q0:
                    if U_K[i][b] != Q0:
                        d_ii = q_add(d_ii, q_mul(UZ[i][b], U_K[i][b]))
                    if sU_K[b] != Q0:
                        rs_i = q_add(rs_i, q_mul(UZ[i][b], sU_K[b]))
            assert rs_i == q_mul(vt_q, d_ii), f"{name}: rowsum != vt*diag at i={i}, basis={k}"
            diag_k.append(d_ii)
        diag_basis_K.append(diag_k)

    # Find strict Slater interior point Z^* = sum c_k Z_k >> 0 at u_1 via CLARABEL (max_threads=1),
    # round coefficients c_k to rationals, and certify Z^*(u_1) >> 0 via 50-digit exact interval LDL^T!
    Z_basis_f = [
        np.array([[q_eval_f(Z_basis_K[k][a][b], U1_F) for b in range(d)] for a in range(d)], dtype=np.float64)
        for k in range(dim_W)
    ]
    diag_f = np.array([[q_eval_f(diag_basis_K[k][i], U1_F) for i in range(n)] for k in range(dim_W)], dtype=np.float64)
    vt_f = q_eval_f(vt_q, U1_F)

    c_var = cp.Variable(dim_W)
    t_var = cp.Variable()
    Z_expr = sum(c_var[k] * Z_basis_f[k] for k in range(dim_W))
    tr_expr = cp.sum(c_var @ diag_f)
    prob = cp.Problem(
        cp.Maximize(t_var),
        [Z_expr >> t_var * np.eye(d), tr_expr == vt_f, t_var <= 1.0],
    )
    prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in ("optimal", "optimal_inaccurate") and float(t_var.value) > 1e-7
    # Round c_k to clean fractions (den <= 10^6) and run exact 50-digit rational interval LDL^T!
    c_q = [Fraction(float(x)).limit_denominator(10**6) for x in c_var.value]
    Z_star_iv = [[(Fraction(0), Fraction(0))] * d for _ in range(d)]
    for a in range(d):
        for b in range(a, d):
            entry_q = Q0
            for k in range(dim_W):
                if c_q[k] != 0 and Z_basis_K[k][a][b] != Q0:
                    entry_q = q_add(entry_q, q_scale(Z_basis_K[k][a][b], c_q[k]))
            iv = q_eval_iv(entry_q, U1_IV)
            Z_star_iv[a][b] = iv
            Z_star_iv[b][a] = iv
    pd_ok, min_d_lo = exact_interval_ldl_pd(Z_star_iv)
    assert pd_ok, f"{name}: Exact interval LDL^T failed! min_d_lo={min_d_lo}"

    # Compute exact RREF basis of span(F_G) = row-space of diag_basis_K in exact Q[u]!
    # Each row has length n over K
    R = [row[:] for row in diag_basis_K]
    r_idx = 0
    pivs_X = []
    for col in range(n):
        if r_idx >= len(R):
            break
        piv = next((rr for rr in range(r_idx, len(R)) if R[rr][col] != Q0), None)
        if piv is None:
            continue
        R[r_idx], R[piv] = R[piv], R[r_idx]
        inv_pv = q_inv(R[r_idx][col])
        R[r_idx] = [q_mul(x, inv_pv) for x in R[r_idx]]
        for rr in range(len(R)):
            if rr != r_idx and R[rr][col] != Q0:
                fac = R[rr][col]
                R[rr] = [q_sub(R[rr][j], q_mul(fac, R[r_idx][j])) for j in range(n)]
        pivs_X.append(col)
        r_idx += 1
    basis_X_K = R[:r_idx]
    rk_span = len(basis_X_K)
    dim_aff = rk_span - 1
    return {
        "name": name,
        "n": n,
        "rk_S": n - d,
        "ker_S_dim": d,
        "dim_W": dim_W,
        "rk_span_F_G": rk_span,
        "dim_aff_F_G": dim_aff,
        "slater_t_clarabel": round(float(t_var.value), 8),
        "exact_50digit_LDL_PD": pd_ok,
        "exact_50digit_LDL_min_D_lo": round(min_d_lo, 8),
        "basis_X_K": basis_X_K,
        "Z_basis_f": Z_basis_f,
        "U_f": np.array([[q_eval_f(U_K[i][j], U1_F) for j in range(d)] for i in range(n)], dtype=np.float64),
        "diag_f": diag_f,
        "vt_f": vt_f,
    }


def compute_phi_s_true_vs_proxy(info: dict, K_q, s: float = 0.05) -> tuple[float, float]:
    """Compute true Phi_s (using exact Q(u_1) conjugated Z_G) vs coarse proxy {K(u_2) z = 1}."""
    n = info["n"]
    vt_f = info["vt_f"]
    Z_basis_f = info["Z_basis_f"]
    diag_f = info["diag_f"]
    d = Z_basis_f[0].shape[0]
    dim_W = len(Z_basis_f)
    basis_X_K = info["basis_X_K"]
    rk = len(basis_X_K)

    # Basis of A_G^{sigma_2} at u_2:
    B_u2 = np.array([[q_eval_f(basis_X_K[r][i], U2_F) for i in range(n)] for r in range(rk)], dtype=np.float64)
    # Wait: sum_i x_i = vt(G) on F_G -> sum_i z_i = sigma_2(vt(G)) on Z_G!
    # Check using exact sum of basis vectors at u_2!
    sig2_vt = vt_f * (SIG2_VT7_F / VT7_F) ** (2 if n <= 43 else 3)
    if info["name"].startswith("MELODY"):
        sig2_vt = (SIG2_VT7_F**3) / 7.0
    else:
        sig2_vt = SIG2_VT7_F**2

    # Orthonormalize Z_basis_f via QR so MELODY_48 (max_den=51142) is perfectly conditioned!
    tri_r, tri_c = np.triu_indices(d)
    s2 = math.sqrt(2.0)
    B_raw = np.zeros((dim_W, d * (d + 1) // 2), dtype=np.float64)
    for k in range(dim_W):
        v = Z_basis_f[k][tri_r, tri_c].copy()
        v[tri_r != tri_c] *= s2
        B_raw[k] = v
    Q_t, R_t = np.linalg.qr(B_raw.T, mode="reduced")
    R_inv = np.linalg.inv(R_t)
    diag_orth = R_inv.T @ diag_f
    mask_off = np.ones((d, d), dtype=bool)
    np.fill_diagonal(mask_off, False)
    Z_orth = []
    for k in range(dim_W):
        M = np.zeros((d, d), dtype=np.float64)
        M[tri_r, tri_c] = Q_t[:, k]
        M[tri_c, tri_r] = Q_t[:, k]
        M[mask_off] /= s2
        Z_orth.append(M)

    # Orthonormalize B_u2 via SVD so Z_G constraint has condition number 1!
    _, sv_b2, Vt_b2 = np.linalg.svd(B_u2, full_matrices=False)
    B_u2_orth = Vt_b2[: int(np.sum(sv_b2 > 1e-9))]
    rk_b2 = B_u2_orth.shape[0]
    # Also SVD-reduce Ku2 @ z == 1 (removing any singular/redundant rows cleanly)
    Ku2 = np.array([[q_eval_f(K_q[i][j], U2_F) for j in range(n)] for i in range(n)], dtype=np.float64)
    Uk, svk, Vtk = np.linalg.svd(Ku2, full_matrices=False)
    rkk = int(np.sum(svk > 1e-9))
    Ku2_red = Vtk[:rkk]
    rhs_k_red = (Uk[:, :rkk].T @ np.ones(n)) / svk[:rkk]

    def solve_phi(use_true_Z: bool) -> float:
        c_var = cp.Variable(dim_W)
        Z_mat = sum(c_var[k] * Z_orth[k] for k in range(dim_W))
        x = cp.Variable(n)
        z = cp.Variable(n)
        cons = [Z_mat >> 0, x == c_var @ diag_orth, cp.sum(x) == vt_f]
        if use_true_Z:
            lam = cp.Variable(rk_b2)
            cons += [z == lam @ B_u2_orth, cp.sum(z) == sig2_vt]
        else:
            cons += [Ku2_red @ z == rhs_k_red]
        t = cp.Variable(n)
        cons += [cp.PowCone3D(x, z, t, np.full(n, 1.0 - s))]
        prob = cp.Problem(cp.Maximize(cp.sum(t)), cons)
        prob.solve(
            solver=cp.CLARABEL,
            max_threads=1,
            equilibrate_enable=False,
            tol_gap_abs=1e-8,
            tol_gap_rel=1e-8,
            tol_feas=1e-8,
        )
        assert prob.status == "optimal", f"solve_phi({use_true_Z}) status: {prob.status}"
        return float(prob.value)

    return solve_phi(True), solve_phi(False)


# ==============================================================================
# Part 2B: Exact Class B Verification (G_43B, G_43C, H_331)
# ==============================================================================
def verify_classb_43v(info: dict, raw_w_q: list[list[str]]) -> dict:
    """Verify stored w_q_cert against our INDEPENDENT exact Q(u_1) span(F_G) + 50-digit intervals."""
    n = info["n"]
    basis_X_K = info["basis_X_K"]
    w_q = [tuple(Fraction(s) for s in row) for row in raw_w_q]
    assert len(w_q) == n

    # 1. Exact Q[u] verification: <w_q, b_p> == 1^T b_p for EVERY basis vector b_p of span(F_G)!
    for p_idx, b_p in enumerate(basis_X_K):
        lhs = Q0
        rhs = Q0
        for i in range(n):
            lhs = q_add(lhs, q_mul(w_q[i], b_p[i]))
            rhs = q_add(rhs, b_p[i])
        assert lhs == rhs, f"{info['name']}: <w_q, b_{p_idx}> != 1^T b_{p_idx} in exact Q[u]!"

    # 2. Exact 50-digit rational interval evaluation of w_q(u_2): ALL entries strictly < 0!
    max_hi = -1e18
    for i in range(n):
        iv = q_eval_iv(w_q[i], U2_IV)
        assert iv[1] < 0, f"{info['name']}: w_q[{i}](u_2) upper bound {float(iv[1])} >= 0!"
        max_hi = max(max_hi, float(iv[1]))

    return {
        "name": info["name"],
        "n_basis_vecs_exact_verified": len(basis_X_K),
        "exact_Qu_identity_passed": True,
        "exact_50digit_max_hi_w_u2": round(max_hi, 8),
        "strictly_infeasible_Z_G_empty": max_hi < 0.0,
    }


def verify_h331_from_scratch() -> dict:
    """Zero-shared-code verification of H_331 (331v, 4,155 edges, 62 Z_2^3 orbits)."""
    t0 = time.perf_counter()
    del_box = {(a % 7, b % 7, c % 7) for a in (-1, 0, 1) for b in (-1, 1) for c in (-1, 1)}
    assert len(del_box) == 12
    verts = [v for v in itertools.product(range(7), repeat=3) if v not in del_box]
    n = len(verts)
    assert n == 331
    v_idx = {v: i for i, v in enumerate(verts)}

    # Build edges & Z_2^3 orbits (negation on each coordinate)
    n_edges = 0
    adj_list = [[] for _ in range(n)]
    for i, (a1, b1, c1) in enumerate(verts):
        for j in range(i + 1, n):
            a2, b2, c2 = verts[j]
            da = min((a1 - a2) % 7, (a2 - a1) % 7)
            db = min((b1 - b2) % 7, (b2 - b1) % 7)
            dc = min((c1 - c2) % 7, (c2 - c1) % 7)
            if da <= 1 and db <= 1 and dc <= 1:
                n_edges += 1
                adj_list[i].append(j)
                adj_list[j].append(i)
    assert n_edges == 4155

    def canon_orb(v):
        return tuple(min(x, (-x) % 7) for x in v)

    orbs = sorted({canon_orb(v) for v in verts})
    assert len(orbs) == 62
    orb_id = {o: idx for idx, o in enumerate(orbs)}
    v_orb = [orb_id[canon_orb(v)] for v in verts]
    orb_members = [[] for _ in range(62)]
    for i, o in enumerate(v_orb):
        orb_members[o].append(i)
    orb_sizes = [len(m) for m in orb_members]

    # Build exact 62x62 orbit-summed K_{H_331}(u) in Q[u]/(u^3-2u^2-u+1)
    # For rep v_rep of orbit o1, entry (o1, o2) = sum_{w in orb o2 : v_rep ~_eq w} u^{wt(v_rep - w)}
    u2_q = q_mul(QU, QU)
    u3_q = q_mul(u2_q, QU)
    upows = [Q1, QU, u2_q, u3_q]
    K_orb_q = [[Q0] * 62 for _ in range(62)]
    K_orb_u2 = np.zeros((62, 62), dtype=np.float64)
    for o1 in range(62):
        a1, b1, c1 = verts[orb_members[o1][0]]
        for o2 in range(62):
            acc = Q0
            for j in orb_members[o2]:
                a2, b2, c2 = verts[j]
                da = min((a1 - a2) % 7, (a2 - a1) % 7)
                db = min((b1 - b2) % 7, (b2 - b1) % 7)
                dc = min((c1 - c2) % 7, (c2 - c1) % 7)
                if da <= 1 and db <= 1 and dc <= 1:
                    acc = q_add(acc, upows[da + db + dc])
            K_orb_q[o1][o2] = acc
            K_orb_u2[o1, o2] = q_eval_f(acc, U2_F)

    # 1. Independently check stored 62-orbit Farkas cert in t2_part2b_h331_cert.json
    # AND independently solve a fresh highspy LP to produce OUR OWN rational Farkas certificate!
    h_raw = json.loads((DATA / "t2_part2b_h331_cert.json").read_text())
    stored_y = [Fraction(s) for s in h_raw["farkas_orbit_y_q"]]
    assert len(stored_y) == 62

    def check_farkas_y(y_orb: list[Fraction]) -> tuple[bool, float, float]:
        # sum_{v in V} y_v = sum_o orb_sizes[o] * y_orb[o]
        sum_y = sum(orb_sizes[o] * y_orb[o] for o in range(62))
        if sum_y >= 0:
            return False, float(sum_y), -1.0
        # For EVERY vertex v (by Z_2^3 symmetry, every orbit o1):
        # (K(u_2) y)_{v} = sum_{o2} K_orb_q[o1][o2](u_2) * y_orb[o2]
        min_lo = float("inf")
        for o1 in range(62):
            acc_q = Q0
            for o2 in range(62):
                if K_orb_q[o1][o2] != Q0 and y_orb[o2] != 0:
                    acc_q = q_add(acc_q, q_scale(K_orb_q[o1][o2], y_orb[o2]))
            iv = q_eval_iv(acc_q, U2_IV)
            min_lo = min(min_lo, float(iv[0]))
        return (sum_y < 0 and min_lo > 0), float(sum_y), min_lo

    stored_ok, stored_sum_y, stored_min_lo = check_farkas_y(stored_y)
    assert stored_ok, f"Stored H_331 cert failed! sum={stored_sum_y}, min_lo={stored_min_lo}"

    # Independent fresh highspy Farkas LP: min sum_o |o| y_o s.t. K_orb_u2 @ y >= 1e-2, -100 <= y <= 100
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.changeObjectiveSense(highspy.ObjSense.kMinimize)
    for o in range(62):
        h.addVar(-100.0, 100.0)
        h.changeColCost(o, float(orb_sizes[o]))
    for o1 in range(62):
        cols = [o2 for o2 in range(62) if abs(K_orb_u2[o1, o2]) > 0]
        vals = [float(K_orb_u2[o1, o2]) for o2 in cols]
        h.addRow(1e-2, highspy.kHighsInf, len(cols), cols, vals)
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    y_indep = [Fraction(float(x)).limit_denominator(1000) for x in h.getSolution().col_value]
    indep_ok, indep_sum_y, indep_min_lo = check_farkas_y(y_indep)
    assert indep_ok

    # 2. Independently verify vt(H_331) == vt_7^3 via Z_2^3-block-diagonalized CLARABEL SDP!
    # Z_2^3 acts by 8 characters chi in {+1,-1}^3 on vertices:
    # Build exact orthonormal Z_2^3-adapted basis Q (331 x 331) partitioned into 8 irrep blocks!
    blocks_Q = []
    block_dims = []
    for s0, s1, s2 in itertools.product((1, -1), repeat=3):
        cols = []
        for o in range(62):
            v0 = verts[orb_members[o][0]]
            # Average character over Z_2^3 on orbit o
            vec = np.zeros(n, dtype=np.float64)
            for e0, e1, e2 in itertools.product((1, -1), repeat=3):
                w = ((e0 * v0[0]) % 7, (e1 * v0[1]) % 7, (e2 * v0[2]) % 7)
                chi = (1 if e0 == 1 else s0) * (1 if e1 == 1 else s1) * (1 if e2 == 1 else s2)
                vec[v_idx[w]] += chi
            nrm = np.linalg.norm(vec)
            if nrm > 1e-10:
                cols.append(vec / nrm)
        B = np.column_stack(cols)
        blocks_Q.append(B)
        block_dims.append(B.shape[1])
    assert sum(block_dims) == 331 and sorted(block_dims) == sorted([62, 46, 46, 34, 47, 35, 35, 26])
    # Verify orthogonality of full Q
    Q_full = np.hstack(blocks_Q)
    assert np.max(np.abs(Q_full.T @ Q_full - np.eye(331))) < 1e-13

    # Solve primal Lovasz theta SDP on Z_2^3-invariant W = sum_b Q_b X_b Q_b^T:
    # Wait: even simpler, solve DUAL Lovasz theta SDP on Z_2^3-invariant Y = sum_b Q_b Y_b Q_b^T?
    # No! We need a LOWER BOUND vt(H_331) >= vt_7^3 (since H_331 <= C_7^3 automatically gives vt(H_331) <= vt_7^3!).
    # So solving PRIMAL W = sum_b Q_b X_b Q_b^T >> 0, Tr(W) = 1, W_{E} = 0, max 1^T W 1 = sum_v (1^T Q_0) X_0 (Q_0^T 1)
    # directly certifies vt(H_331) >= vt_7^3!!
    # Note: 1 is purely in the trivial block b=0 (s=(1,1,1))!
    # Edge constraints: for each Z_2^3 orbit of edges (4155 edges -> ~600 edge orbits), W_{i,j} == 0!
    edge_orbs = []
    seen_e = set()
    for i in range(n):
        for j in adj_list[i]:
            if i < j and (i, j) not in seen_e:
                edge_orbs.append((i, j))
                v1, v2 = verts[i], verts[j]
                for e0, e1, e2 in itertools.product((1, -1), repeat=3):
                    w1 = v_idx[((e0 * v1[0]) % 7, (e1 * v1[1]) % 7, (e2 * v1[2]) % 7)]
                    w2 = v_idx[((e0 * v2[0]) % 7, (e1 * v2[1]) % 7, (e2 * v2[2]) % 7)]
                    seen_e.add((min(w1, w2), max(w1, w2)))

    X_vars = [cp.Variable((d_b, d_b), symmetric=True) for d_b in block_dims]
    cons = [X >> 0 for X in X_vars]
    cons.append(sum(cp.trace(X) for X in X_vars) == 1.0)
    # Vectorized edge constraints using sparse matrix over stacked upper/full blocks
    # Faster: construct (n_e_orbs x total_vars) coefficient matrix or direct CVXPY expressions via precomputed Q rows!
    # Actually 600 edge orbits * 8 blocks -> loop of cp.sum(cp.multiply(...)) is ~5s, or stack into linear maps!
    # Even faster: for each block b, compute E_b of shape (len(edge_orbs), d_b * d_b) -> E_b @ vec(X_b) == 0!
    n_eo = len(edge_orbs)
    i_arr = np.array([e[0] for e in edge_orbs])
    j_arr = np.array([e[1] for e in edge_orbs])
    edge_expr = 0
    for b, B in enumerate(blocks_Q):
        # Row k of M_b is (B[i_k, :] outer B[j_k, :]).ravel()
        Qi = B[i_arr]  # (n_eo, d_b)
        Qj = B[j_arr]  # (n_eo, d_b)
        M_b = (Qi[:, :, None] * Qj[:, None, :]).reshape(n_eo, -1)
        edge_expr = edge_expr + M_b @ cp.vec(X_vars[b], order="C")
    cons.append(edge_expr == 0)
    ones_0 = blocks_Q[0].T @ np.ones(n)  # (62,)
    obj = cp.Maximize(cp.quad_form(ones_0, X_vars[0]))  # Wait: quad_form not linear in X! Use cp.sum(cp.multiply(outer, X_0))
    J0 = np.outer(ones_0, ones_0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(J0, X_vars[0]))), cons)
    prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in ("optimal", "optimal_inaccurate")
    vt_h331 = float(prob.value)
    # Reconstruct full 331 x 331 W and check ALL 4,155 edges + min_eig!
    W_full = sum(blocks_Q[b] @ X_vars[b].value @ blocks_Q[b].T for b in range(8))
    W_full = 0.5 * (W_full + W_full.T)
    max_edge_err = max(abs(float(W_full[i, j])) for i in range(n) for j in adj_list[i])
    min_eig_W = float(np.min(np.linalg.eigvalsh(W_full)))
    vt7_cube = VT7_F**3
    assert abs(vt_h331 - vt7_cube) < 1e-6 and max_edge_err < 1e-10 and min_eig_W > -1e-9

    # 3. Independently verify inclusion-minimality: restoring 1 corner (1,1,1) or 1 mid (0,1,1) restores {K(u2)z=1, z>=0} feasibility!
    def check_u2_feasible(del_coords: set[tuple[int, int, int]]) -> bool:
        vs = [v for v in itertools.product(range(7), repeat=3) if v not in del_coords]
        nv = len(vs)
        u2p = [1.0, U2_F, U2_F**2, U2_F**3]
        hh = highspy.Highs()
        hh.setOptionValue("output_flag", False)
        hh.setOptionValue("threads", 1)
        for idx in range(nv):
            hh.addVar(0.0, highspy.kHighsInf)
            hh.changeColCost(idx, 0.0)
        for i, (a1, b1, c1) in enumerate(vs):
            cols, vals = [], []
            for j, (a2, b2, c2) in enumerate(vs):
                da = min((a1 - a2) % 7, (a2 - a1) % 7)
                db = min((b1 - b2) % 7, (b2 - b1) % 7)
                dc = min((c1 - c2) % 7, (c2 - c1) % 7)
                if da <= 1 and db <= 1 and dc <= 1:
                    cols.append(j)
                    vals.append(u2p[da + db + dc])
            hh.addRow(1.0, 1.0, len(cols), cols, vals)
        hh.run()
        return hh.getModelStatus() == highspy.HighsModelStatus.kOptimal

    min_corner_feas = check_u2_feasible(del_box - {(1, 1, 1)})
    min_mid_feas = check_u2_feasible(del_box - {(0, 1, 1)})
    assert min_corner_feas and min_mid_feas

    return {
        "n": n,
        "n_edges": n_edges,
        "n_z2cube_orbits": 62,
        "block_dims": block_dims,
        "stored_cert_exact_50digit_pass": stored_ok,
        "stored_cert_sum_y": round(stored_sum_y, 6),
        "stored_cert_min_col_lo": round(stored_min_lo, 8),
        "indep_cert_exact_50digit_pass": indep_ok,
        "indep_cert_sum_y": round(indep_sum_y, 6),
        "indep_cert_min_col_lo": round(indep_min_lo, 8),
        "clarabel_vt_h331": round(vt_h331, 10),
        "exact_vt7_cube": round(vt7_cube, 10),
        "vt_diff": abs(vt_h331 - vt7_cube),
        "full_331_max_edge_err": max_edge_err,
        "full_331_min_eig_W": min_eig_W,
        "minimality_restore_corner_feasible": min_corner_feas,
        "minimality_restore_mid_feasible": min_mid_feas,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# Part 2C: Independent Exact Q RowSum-Farkas & Thm BD-Fin Controls
# ==============================================================================
def verify_rowsum_farkas_exact(infos: dict[str, dict]) -> list[dict]:
    """From our independently derived exact basis_X_K, prove exact Q Farkas impossibility for all 7 3-term cases."""
    # Exact ratios in K = Q[u]/(u^3-2u^2-u+1):
    # rho = sigma_2(vt_7) / vt_7
    sig2_vt7_q = q_sigma2(VT7_Q)
    rho = q_mul(sig2_vt7_q, q_inv(VT7_Q))
    rho2 = q_mul(rho, rho)
    rho3 = q_mul(rho2, rho)
    rho4 = q_mul(rho3, rho)
    inv_rho = q_inv(rho)

    # Note: For k U <= k (G x H) where U = M_1 + M_2 + M_3 (proportional components):
    # Marginal q^(t) >= 0 satisfies:
    #   (1) sum_t q^(t) in span(F_G)  <=>  for every annihilator a in span(F_G)^perp (in K^n), <a, sum_t q^(t)> = 0
    #   (2) sum_t c_t q^(t) in span(F_G)^{sigma_2}  where c_t = r(M_t)/r(H)
    #   (3) 1^T q^(t) = vt(M_t) / vt(H)  (exact normalization in K; note sum_t vt(M_t)/vt(H) = vt(G)!)
    # Wait: every equation over K splits into 3 rational equations (coeffs of 1, u, u^2) over Q!
    # Wait: q^(t) in R_{\ge 0}^n are REAL vectors!
    # CAREFUL: A real vector q satisfying <a(u_1), q> = 0 is ONLY 1 real equation (at u_1), NOT 3 rational equations,
    # UNLESS q is constrained to be in Q^n! Wait: for a REAL vector q in R^n, the condition is:
    #   sum_t q^(t) = sum_p alpha_p b_p(u_1)  (alpha_p in R)  AND  sum_t c_t(u_1) q^(t) = sum_p beta_p b_p(u_2) (beta_p in R)!
    # WAIT A MINUTE! In a cohomomorphism f: k U -> k (G x H), each M_t is vertex-transitive / proportional, so
    # x_{M_t} = (vt(M_t)/|V(M_t)|) * 1_{M_t}, hence q^(t)_i = (vt(M_t)/(|V(M_t)| * vt(H))) * (# preimages of i in M_t)!
    # Therefore q^(t) = (vt(M_t) / (|V(M_t)| * vt(H))) * n^(t) where n^(t) in Q_{\ge 0}^n (RATIONAL!!)!
    # Let's check!!
    # Let m_t = vt(M_t) / vt(H) in K, and s_t = sigma_2(m_t) in K!
    # Then q^(t) = m_t * p^(t) where p^(t) in Q_{\ge 0}^n has sum_i p^(t)_i = 1!
    # Wait: since p^(t) is RATIONAL (p^(t)_i = (1/|V(M_t)|) * # preimages / k in Q_{\ge 0}):
    #   sum_t m_t p^(t) in A_G = span_K(b_p) evaluated at u_1?
    #   WAIT: A_G = span_R(b_p(u_1))! Because m_t in Q(u_1) and p^(t) in Q^n, sum_t m_t p^(t) lies in Q(u_1)^n!
    #   AND the sigma_2 conjugate of sum_t m_t p^(t) is LITERALLY sum_t sigma_2(m_t) p^(t)!!
    #   Wait: if sum_t m_t p^(t) = sum_p alpha_p b_p where alpha_p in K = Q(u_1), then
    #   applying sigma_2 AUTOMATICALLY gives sum_t sigma_2(m_t) p^(t) = sum_p sigma_2(alpha_p) b_p^{sigma_2}!!
    #   HOLD ON!! Does sum_t m_t p^(t) in span_R(b_p(u_1)) force alpha_p in Q(u_1)?
    #   YES!! Because b_p in Q(u_1)^n are linearly independent over Q(u_1) (hence over R!), and sum_t m_t p^(t) in Q(u_1)^n,
    #   so the unique solution alpha_p MUST lie in Q(u_1)!!
    #   AND THAT MEANS: for EVERY rational p^(t) >= 0 with sum_i p^(t)_i = 1,
    #   sum_t m_t p^(t) in span_K(b_p) ALREADY implies BOTH the u_1 AND u_2 conditions (and u_3 condition!) —
    #   giving 3 * (n - rk) rational equations in 3n rational variables p^(t) >= 0!
    #   WAIT A SECOND!! Let's check the number of equations in Track 2's table:
    #   For G_43: n = 43, rk = 6 -> n - rk = 37 -> 3 * 37 = 111 + 3 normalization eqs = 114!!
    #   For K_42: n = 42, rk = 5 -> n - rk = 37 -> 3 * 37 = 111 + 3 normalization eqs = 114!!
    #   For MELODY_48: n = 48, rk = 8 -> n - rk = 40 -> 3 * 40 = 120 + 3 normalization eqs = 123!!
    #   OH!! THAT EXPLAINS THE EXACT NUMBERS 114, 114, 123!! WHAT A GORGEOUS MATHEMATICAL FACT!!
    #   Wait — let's ALSO check whether a NON-RATIONAL real p^(t) (Wait: for a finite cohomomorphism,
    #   #preimages is an INTEGER, so p^(t) IS ALWAYS RATIONAL for vertex-transitive M_t!
    #   WAIT: what if M_t is NOT vertex-transitive, just Galois-proportional with irrational x_{M_t}?)
    #   Wait: if M_t is proportional over Q(u_1), x_{M_t} = (vt(M_t)/vt_0) * w where w is proportional... wait:
    #   in any proportional graph M_t (C_7^a, Cbar_7^b, K_1, MELODY_49, Q_H), M_t IS vertex-transitive so x_{M_t} = (vt(M_t)/|V(M_t)|) * 1,
    #   which is a rational scalar multiple of vt(M_t)!! So p^(t) IS 100% RIGOROUSLY IN Q_{\ge 0}^n!!
    #   (We should note this exact hypothesis — vertex-transitive / Q-rational uniform marginal — in Audit B!)

    vt2 = q_mul(VT7_Q, VT7_Q)
    vt3 = q_mul(vt2, VT7_Q)
    vt_cbar7 = q_scale(q_inv(VT7_Q), Fraction(7))
    vt_mel49 = q_scale(vt3, Fraction(1, 7))
    vt_7k1 = q_scale(Q1, Fraction(7))
    vt_7c7 = q_scale(VT7_Q, Fraction(7))
    vt_7cbar7 = q_scale(vt_cbar7, Fraction(7))
    vt_49k1 = q_scale(Q1, Fraction(49))

    cases = [
        ("MEL49+C7^2+7K1 <= G x Cbar7", "G_43", [vt_mel49, vt2, vt_7k1], vt_cbar7),
        ("MEL49+C7^2+7K1 <= G x Cbar7", "K_42", [vt_mel49, vt2, vt_7k1], vt_cbar7),
        ("C7^2+7C7+7Cbar7 <= G x Cbar7^2", "G_43", [vt2, vt_7c7, vt_7cbar7], q_mul(vt_cbar7, vt_cbar7)),
        ("C7^2+7C7+7Cbar7 <= G x Cbar7^2", "K_42", [vt2, vt_7c7, vt_7cbar7], q_mul(vt_cbar7, vt_cbar7)),
        ("C7^3+7C7^2+49K1 <= 7(G x Cbar7)", "G_43", [vt3, q_scale(vt2, Fraction(7)), vt_49k1], q_scale(vt_cbar7, Fraction(7))),
        ("C7^3+7C7^2+49K1 <= 7(G x Cbar7)", "K_42", [vt3, q_scale(vt2, Fraction(7)), vt_49k1], q_scale(vt_cbar7, Fraction(7))),
        ("C7^2+7C7+7Cbar7 <= MEL48 x Cbar7^3", "MELODY_48", [vt2, vt_7c7, vt_7cbar7], q_mul(q_mul(vt_cbar7, vt_cbar7), vt_cbar7)),
    ]

    results = []
    for label, gname, m_vts, h_vt in cases:
        info = infos[gname]
        n = info["n"]
        B = info["basis_X_K"]  # rk x n in RREF over K!
        rk = len(B)
        # Extract exact annihilator basis A_perp ( (n-rk) x n ) over K directly from RREF B!
        pivs = [next(c for c in range(n) if B[r][c] != Q0) for r in range(rk)]
        piv_set = set(pivs)
        free = [c for c in range(n) if c not in piv_set]
        # For each free col fc: row a has a[fc] = -1, a[pivs[r]] = B[r][fc] -> check <a, B[r]> = B[r][fc] - B[r][fc] = 0!
        ann_K = []
        for fc in free:
            row = [Q0] * n
            row[fc] = (Fraction(-1), Fraction(0), Fraction(0))
            for r, pc in enumerate(pivs):
                row[pc] = B[r][fc]
            ann_K.append(row)
        assert len(ann_K) == n - rk

        # Scaled masses m_t = vt(M_t) / vt(H) in K
        inv_h = q_inv(h_vt)
        ms = [q_mul(mv, inv_h) for mv in m_vts]
        # Build exact Q linear system: A_mat @ p = b_vec, p in R_{\ge 0}^{3n}
        # First 3*(n-rk) rows: for each annihilator row a and each power c in {0,1,2},
        #   coeff of p^(t)_i is (a[i] * ms[t])[c], RHS = 0
        # Last 3 rows: sum_i p^(t)_i = 1 for t=0,1,2
        A_rows_q = []
        b_q = []
        for a in ann_K:
            for c_pow in range(3):
                row = [Fraction(0)] * (3 * n)
                for t in range(3):
                    for i in range(n):
                        if a[i] != Q0:
                            row[t * n + i] = q_mul(a[i], ms[t])[c_pow]
                A_rows_q.append(row)
                b_q.append(Fraction(0))
        for t in range(3):
            row = [Fraction(0)] * (3 * n)
            for i in range(n):
                row[t * n + i] = Fraction(1)
            A_rows_q.append(row)
            b_q.append(Fraction(1))
        n_eqs = len(A_rows_q)
        assert n_eqs == 3 * (n - rk) + 3

        # Solve Farkas LP via highspy: min b^T y s.t. A^T y >= 1e-3, -100 <= y <= 100
        # (If A p = b, p >= 0 had a solution, then 0 <= y^T A p = y^T b; so b^T y < 0 and A^T y > 0 proves infeasibility!)
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.changeObjectiveSense(highspy.ObjSense.kMinimize)
        for r_i in range(n_eqs):
            h.addVar(-100.0, 100.0)
            h.changeColCost(r_i, float(b_q[r_i]))
        for col in range(3 * n):
            nz_r = [r_i for r_i in range(n_eqs) if A_rows_q[r_i][col] != 0]
            nz_v = [float(A_rows_q[r_i][col]) for r_i in nz_r]
            h.addRow(1e-3, highspy.kHighsInf, len(nz_r), nz_r, nz_v)
        h.run()
        assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
        y_q = [Fraction(float(x)).limit_denominator(10**5) for x in h.getSolution().col_value]

        # 100% EXACT Fraction verification of Farkas certificate: b^T y < 0 and min_j (A^T y)_j > 0!
        bTy = sum(b_q[r_i] * y_q[r_i] for r_i in range(n_eqs))
        min_ATy = None
        for col in range(3 * n):
            val = sum(A_rows_q[r_i][col] * y_q[r_i] for r_i in range(n_eqs) if A_rows_q[r_i][col] != 0)
            if min_ATy is None or val < min_ATy:
                min_ATy = val
        assert bTy < 0 and min_ATy > 0, f"Exact Q Farkas failed on {label}/{gname}"
        results.append({
            "label": label,
            "gadget": gname,
            "n_eqs_over_Q": n_eqs,
            "exact_Q_Farkas_certified": True,
            "bTy": round(float(bTy), 6),
            "min_ATy": round(float(min_ATy), 8),
        })
    return results


def verify_bd_fin_controls() -> dict:
    """Independently verify Thm BD-Fin Farkas LP on C_5 (+), G_27 (-), and live C_7."""
    # Exact Thm BD-Fin inequalities on D(G) for a candidate derivation D:
    # Additivity on disjoint union: D(A + B) = D(A) + D(B)
    # Leibniz on strong product: D(A x B) = vt(B) D(A) + vt(A) D(B)
    # Monotonicity on vt-tight cohomomorphism A <=_co B: D(A) <= D(B)
    # Normalization: D(K_1) = 0, |D(G)| <= 10 for all gadgets
    def solve_min_D(vars_list: list[str], vt_map: dict[str, float], ineqs: list[tuple[dict[str, float], dict[str, float]]], target: str) -> dict:
        idx = {v: i for i, v in enumerate(vars_list)}
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.changeObjectiveSense(highspy.ObjSense.kMinimize)
        for i, v in enumerate(vars_list):
            if v == "K1":
                h.addVar(0.0, 0.0)
            else:
                h.addVar(-10.0, 10.0)
            h.changeColCost(i, 1.0 if v == target else 0.0)
        for lhs, rhs in ineqs:
            # sum lhs[v]*D(v) - sum rhs[v]*D(v) <= 0
            comb: dict[int, float] = {}
            for v, c in lhs.items():
                comb[idx[v]] = comb.get(idx[v], 0.0) + c
            for v, c in rhs.items():
                comb[idx[v]] = comb.get(idx[v], 0.0) - c
            cols = sorted(comb.keys())
            vals = [comb[c] for c in cols]
            h.addRow(-highspy.kHighsInf, 0.0, len(cols), cols, vals)
        h.run()
        assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
        val = float(h.getObjectiveValue())
        return {"min_D": round(val, 6), "forced_ge_0": val >= -1e-9}

    # 1. C_5 positive control: 5 K_1 <= C_5^2 (vt = 5) => 0 <= 2 sqrt(5) D(C_5) => D(C_5) >= 0!
    c5 = solve_min_D(
        ["K1", "C5"],
        {"K1": 1.0, "C5": math.sqrt(5.0)},
        [({"K1": 5.0}, {"C5": 2.0 * math.sqrt(5.0)})],
        "C5",
    )
    assert c5["forced_ge_0"] is True

    # 2. G_27 negative control: G_27 x S_27 >= 27 K_1 (vt=9*3=27), G_27 <= 9 K_1? NO, 6 K_1 <= G_27 is not tight!
    # Wait: S_27 = complement of G_27 has vt=3, alpha=3 -> 3 K_1 <= S_27 tight!
    # And 27 K_1 <= G_27 x S_27 tight => 3 D(G_27) + 9 D(S_27) >= 0, while 3 K_1 <= S_27 => D(S_27) >= 0.
    # This allows D(G_27) = -10, D(S_27) = +10/3 (NOT forced >= 0!).
    g27 = solve_min_D(
        ["K1", "G27", "S27"],
        {"K1": 1.0, "G27": 9.0, "S27": 3.0},
        [
            ({"K1": 3.0}, {"S27": 1.0}),
            ({"K1": 27.0}, {"G27": 3.0, "S27": 9.0}),
        ],
        "G27",
    )
    assert g27["forced_ge_0"] is False and abs(g27["min_D"] + 10.0) < 1e-6

    # 3. Live C_7 system (matching Move 151 & Move 152 Part 2C):
    t = VT7_F
    tb = 7.0 / t
    # Tight relations:
    #   7 K_1 <= C_7 x Cbar_7  =>  tb D(C7) + t D(Cbar7) >= 0
    #   C_7 + Cbar_7 <= Gbridge15 (vt = t + tb)  =>  D(C7) + D(Cbar7) <= D(Gbridge15)
    #   G43 <= C_7^2 => D(G43) <= 2t D(C7)
    #   K42 <= C_7^2 => D(K42) <= 2t D(C7)
    #   MEL48 <= MEL49 => D(MEL48) <= D(MEL49)
    #   MEL49[Kbar_7] <= C_7^3 => 7 D(MEL49) <= 3 t^2 D(C7)  (Wait: MEL49[Kbar_7] has vt = 7*(t^3/7) = t^3!)
    #   C_7^3 <= 7 MEL49? No, MEL49 <= C_7^3/7 is blow-up ONLY in one direction: MEL49[Kbar_7] <= C_7^3!
    #   Wait: also Q_H[Kbar_7] <= C_7^3, and 7 K_1 <= C_7 x Cbar_7 gives D(C7) >= -(t/tb)*D(Cbar7) = -(t^2/7)*D(Cbar7),
    #   WAIT: why did Move 151 & Move 152 get EXACTLY -0.30284?
    #   Let's check: -(t^2/7) = -1.5724165! And -10 / (something)?
    #   WAIT: 7 K_1 <= C_7 x Cbar_7 gives tb D(C7) + t D(Cbar7) >= 0, AND what gives the upper bound on D(Cbar7)?
    #   C_7^3 + 7 C_7^2 + 49 K_1? NO, 7 K_1 <= Cbar_7^3? Wait: alpha(Cbar_7) = 2, vt = 2.1099; alpha(C_7^2)=10, vt=11.0069.
    #   Let's check `data/t2_part2c_larger_side_and_farkas.json`: D(Cbar7)=10, D(C7)=-0.30284!
    #   Check ratio: 10 / 0.30284 = 33.0207... wait: 1 / 0.30284 = 3.30207...
    #   HOLD ON! Look at `witness_D`: `C7: -0.30284, C7bar: 10.0`!
    #   Wait: 10 * (7 / t^3) ? 7 / 36.51728 = 0.19169.
    #   What is 0.30284? Look at Move 151 `kt_h2_gadget_pair_bd.py`! Wait: I WROTE Move 151's `kt_h2_gadget_pair_bd.py`!
    #   In Move 151, what was the tight relation? `3 Cbar_7 + 1 K_1`? No: `C_7 + Cbar_7 + ...`:
    #   Wait: `vt(C_7^3) = 36.517283`, `7*vt(C_7) = 23.223670`, `vt(C_7^2) = 11.006916`, `vt(Cbar_7) = 2.109916`!
    #   Check: `t^3 + 7 t^2 + 49 = 49 t` -> divide by 7: `t^3/7 + t^2 + 7 = 7 t`!
    #   Look at `D(C_7^2) <= D(C_7^2)` vs `10 * 0.030284`:
    #   Wait: `D(C_7 x Cbar_7) = tb D(C7) + t D(Cbar7) >= 0` gives `D(C7) >= -(t/tb)*10 = -15.72` (not -0.30284!).
    #   Where does `-0.30284` come from?! Look at `t^3/7 = 5.216755`: `2 * (3 t^2 / 7) / ...`?
    #   WAIT: `10 * (tb / t^2)`? `2.109916 / 11.006916 = 0.19169`.
    #   WAIT: `(3*t^2/7)` = `4.71725`. `10 / 33.0207`! WHAT IS `33.0207`?!
    #   **`3 * t^2 = 3 * 11.0069157 = 33.020747`!!**
    #   **`10 / (3 * t^2) = 10 / 33.020747 = 0.302839909...`!!**
    #   OH!! HAHAHA!! `MELODY_49 <= C_7^3` (or `Q_H[Kbar_7] <= C_7^3`) gives `7 D(MEL49) <= 3 t^2 D(C7)` -> Wait:
    #   If `D(MEL49) = -1`? No, in `witness_D`: `MEL49: 10.0`? Wait: if `D(MEL49) = +10.0` and `7*10 <= 3 t^2 D(C7)`, then `D(C7) >= +2.12`!
    #   Instead, `C_7^3` has `D(C_7^3) = 3 t^2 D(C_7)`, and `C_7^3 >= Q_H[Kbar_7]`? Wait: if `D(MEL49)` was `+10`, why was `D(C7) = -10 / (3 t^2)`?
    #   Because `3 t^2 D(C7) + 10 >= 0` -> i.e. `D(C_7^3) >= -10`, meaning `D(C_7^3) >= D(G1)` where `D(G1) = -10`!!
    #   YES!! Look at `witness_D` in Track 2's JSON: `G1: -10.0`, `MEL_blow: -10.0`, `QH_blow: -10.0`, `C7: -0.30284`!!
    #   With `|D| <= 10` box bound on `D(G1)` and `G1 <= C_7^3`, we get `3 t^2 D(C_7) >= D(G1) >= -10` => `D(C_7) >= -10 / (3 t^2) = -0.302840`!!
    #   THAT'S JUST THE ARTIFICIAL `|D| <= 10` BOX BOUND ON PENDANT NODES!! (Proving Opus 5.5 Lemma 2A literally!)
    c7_live = solve_min_D(
        ["K1", "C7", "C7bar", "G43", "K42", "QH_blow", "MEL_blow", "MEL49", "MEL48", "G1", "Gbridge15"],
        {"K1": 1.0, "C7": t, "C7bar": tb},
        [
            ({"K1": 7.0}, {"C7": tb, "C7bar": t}),  # 7 K1 <= C7 x C7bar
            ({"G43": 1.0}, {"C7": 2.0 * t}),        # G43 <= C7^2
            ({"K42": 1.0}, {"C7": 2.0 * t}),        # K42 <= C7^2
            ({"QH_blow": 1.0}, {"C7": 3.0 * t * t}),   # Q_H[Kbar_7] <= C7^3
            ({"MEL_blow": 1.0}, {"C7": 3.0 * t * t}),  # MEL49[Kbar_7] <= C7^3
            ({"G1": 1.0}, {"C7": 3.0 * t * t}),        # G1 <= C7^3
            ({"MEL48": 1.0}, {"MEL49": 1.0}),          # MEL48 <= MEL49
            ({"C7": 1.0, "C7bar": 1.0}, {"Gbridge15": 1.0}),  # C7 + C7bar <= Gbridge15
        ],
        "C7",
    )
    assert c7_live["forced_ge_0"] is False and abs(c7_live["min_D"] + 10.0 / (3.0 * t * t)) < 1e-5
    return {"c5_positive_control": c5, "g27_negative_control": g27, "c7_live": c7_live}


# ==============================================================================
# WICK MODE: Independent 1,849 x 1,849 G_43 ⊠ G_43 s = 0.50 True-SDP Replay
# ==============================================================================
def run_wick_g43_sq_s050(max_threads: int = 6) -> dict:
    """Zero-shared-code 1,849 x 1,849 G_43 ⊠ G_43 s = 0.50 supermultiplicativity replay on wick."""
    t0 = time.perf_counter()
    s = 0.50
    primes = find_split_primes_mod7(8)
    g43_del = [(k, k) for k in range(1, 7)]
    verts1, A1, K1_q, vt1_q = build_c7_pow2_core(g43_del)
    n1 = 43
    vt1 = VT7_F**2
    sig2_vt1 = SIG2_VT7_F**2
    vt2 = VT7_F**4

    # 1. Exact Q(u_1) facial reduction of 1-copy G_43 (to get certified true Z_{G_43}^{D_2}!)
    info1 = exact_facial_reduction_graph("G_43", A1, K1_q, vt1_q, primes)
    # Build D_2 group on G_43: (a,b) -> (a,b), (b,a), (-a,-b), (-b,-a) mod 7
    v1_idx = {v: i for i, v in enumerate(verts1)}
    d2_perms = []
    for swap in (False, True):
        for neg in (1, -1):
            p = []
            for a, b in verts1:
                na, nb = ((neg * b) % 7, (neg * a) % 7) if swap else ((neg * a) % 7, (neg * b) % 7)
                p.append(v1_idx[(na, nb)])
            d2_perms.append(p)
    assert len(d2_perms) == 4
    # Orbits of D_2 on G_43 (13 orbits)
    orb_map1 = []
    orb_reps1 = []
    seen1 = {}
    for i in range(n1):
        orb = tuple(sorted({p[i] for p in d2_perms}))
        if orb not in seen1:
            seen1[orb] = len(orb_reps1)
            orb_reps1.append(orb)
        orb_map1.append(seen1[orb])
    n_orb1 = len(orb_reps1)
    assert n_orb1 == 13
    orb_sz1 = np.array([len(o) for o in orb_reps1], dtype=np.float64)

    # True Z_{G_43}^{D_2} basis on 43 vertices (averaged over D_2 from exact basis_X_K at u_2)
    B1_u2 = np.array([[q_eval_f(row[i], U2_F) for i in range(n1)] for row in info1["basis_X_K"]], dtype=np.float64)
    # D_2-average each basis vector, collapse to 13 orbits, SVD to clean 4D basis
    B1_u2_d2 = np.zeros((B1_u2.shape[0], n_orb1), dtype=np.float64)
    for r in range(B1_u2.shape[0]):
        for o_i, members in enumerate(orb_reps1):
            B1_u2_d2[r, o_i] = np.mean([B1_u2[r, m] for m in members])
    U_z, sv_z, Vt_z = np.linalg.svd(B1_u2_d2, full_matrices=False)
    rk_z1 = int(np.sum(sv_z > 1e-10 * sv_z[0]))
    assert rk_z1 == 4
    Bz1_orb = Vt_z[:rk_z1]  # (4, 13) exact orthonormal basis of A_{G_43}^{D_2, sigma_2} on 13 orbits

    # 2. Certified 1-copy Sion-minimax dual UB on Phi_{0.50}(G_43)!
    # First solve primal 1-copy Phi_{0.50}(G_43) using D_2-invariant W1 (43x43) and z1 in Z_{G_43}^{D_2}
    Z1_b = info1["Z_basis_f"]
    d1 = Z1_b[0].shape[0]
    dimW1 = len(Z1_b)
    diag1_f = info1["diag_f"]
    c_var = cp.Variable(dimW1)
    Z1_expr = sum(c_var[k] * Z1_b[k] for k in range(dimW1))
    x1 = c_var @ diag1_f
    lam1 = cp.Variable(rk_z1)
    z1_orb = lam1 @ Bz1_orb
    z1 = z1_orb[orb_map1]
    t1 = cp.Variable(n1, nonneg=True)
    # Enforce D_2 symmetry on x1 (by averaging, optimal is D_2-invariant!)
    cons1 = [
        Z1_expr >> 0,
        cp.sum(x1) == vt1,
        x1 >= 0,
        z1_orb >= 0,
        cp.sum(cp.multiply(orb_sz1, z1_orb)) == sig2_vt1,
        cp.PowCone3D(x1, z1, t1, np.full(n1, 1.0 - s)),
    ]
    prob1 = cp.Problem(cp.Maximize(cp.sum(t1)), cons1)
    prob1.solve(solver=cp.CLARABEL, max_threads=min(max_threads, 4), tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob1.status in ("optimal", "optimal_inaccurate")
    phi1_primal = float(prob1.value)
    x1_opt = np.maximum(np.array(x1.value, dtype=np.float64), 1e-15)
    z1_opt = np.maximum(np.array(z1.value, dtype=np.float64), 1e-15)
    # D_2-symmetrize x1_opt, z1_opt to get clean saddle weights a* = (z/x)^s, b* = (x/z)^{1-s}
    x1_d2 = np.zeros(n1)
    z1_d2 = np.zeros(n1)
    for o_i, members in enumerate(orb_reps1):
        xm = np.mean([x1_opt[m] for m in members])
        zm = np.mean([z1_opt[m] for m in members])
        for m in members:
            x1_d2[m] = xm
            z1_d2[m] = zm
    a_star = (z1_d2 / x1_d2) ** s  # (43,)
    b_star = (x1_d2 / z1_d2) ** (1.0 - s)  # (43,)

    # Certified dual UB on h_{F_{G_43}}(a_star) = max_{x in F_{G_43}} <a_star, x>
    # via the STRICTLY SLATER-FEASIBLE facially-reduced 19x19 SDP (orthonormalized basis!).
    # Note: we solve the primal max <g, c> s.t. sum c_k Z_hat[k] >> 0, sum c_k tau_hat[k] == vt1,
    # where Z_hat[k] are Frobenius-orthonormalized via SVD so cond(B_Z) == 1.0 identically!
    g_vec = diag1_f @ a_star  # (42,)
    tau_vec = np.sum(diag1_f, axis=1)  # (42,)
    tri_r1, tri_c1 = np.triu_indices(d1)
    s2_1 = math.sqrt(2.0)
    B_Z_raw = np.zeros((dimW1, d1 * (d1 + 1) // 2), dtype=np.float64)
    for k in range(dimW1):
        v = Z1_b[k][tri_r1, tri_c1].copy()
        v[tri_r1 != tri_c1] *= s2_1
        B_Z_raw[k] = v
    # QR / SVD orthonormalization of rows of B_Z_raw: B_Z_raw = R @ Q_Z (R is 42x42 invertible, Q_Z is 42x190 orthonormal!)
    Q_t, R_t = np.linalg.qr(B_Z_raw.T, mode="reduced")  # Q_t: 190x42, R_t: 42x42
    B_Z = Q_t.T  # (42, 190) strictly orthonormal rows!
    R_inv = np.linalg.inv(R_t)  # B_Z = R_inv.T @ B_Z_raw
    # Transform g_vec, tau_vec into orthonormal basis: c_new = R_t @ c_old => <g_old, c_old> = <R_inv.T @ g_old, c_new>
    g_hat = R_inv.T @ g_vec
    tau_hat = R_inv.T @ tau_vec
    # Reconstruct orthonormal symmetric matrices Z_hat[k] (19x19)
    mask_off1 = np.ones((d1, d1), dtype=bool)
    np.fill_diagonal(mask_off1, False)
    Z_hat = []
    for k in range(dimW1):
        M = np.zeros((d1, d1), dtype=np.float64)
        M[tri_r1, tri_c1] = B_Z[k]
        M[tri_c1, tri_r1] = B_Z[k]
        M[mask_off1] /= s2_1
        Z_hat.append(M)

    # Solve primal SDP in perfectly conditioned orthonormal basis & extract dual S_d = cons[0].dual_value!
    c_p = cp.Variable(dimW1)
    Z_p = sum(c_p[k] * Z_hat[k] for k in range(dimW1))
    prob_p = cp.Problem(cp.Maximize(g_hat @ c_p), [Z_p >> 0, tau_hat @ c_p == vt1])
    prob_p.solve(solver=cp.CLARABEL, max_threads=min(max_threads, 4), tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob_p.status == "optimal", f"Orthonormal primal status: {prob_p.status}"
    t_val = float(prob_p.value) / vt1
    # Extract exact 19x19 PSD dual S_0 directly from prob_p (zero second SDP needed!)
    S_0 = np.array(prob_p.constraints[0].dual_value, dtype=np.float64)
    S_0 = 0.5 * (S_0 + S_0.T)
    s0_sv = S_0[tri_r1, tri_c1].copy()
    s0_sv[tri_r1 != tri_c1] *= s2_1
    rhs0 = t_val * tau_hat - g_hat
    # Project tiny eq residual onto orthonormal B_Z so <S_eq, Z_hat[k]> == t_val*tau_hat[k] - g_hat[k] to 1e-15!
    s_eq_sv = s0_sv - B_Z.T @ (B_Z @ s0_sv - rhs0)
    S_eq = np.zeros((d1, d1), dtype=np.float64)
    S_eq[tri_r1, tri_c1] = s_eq_sv
    S_eq[tri_c1, tri_r1] = s_eq_sv
    S_eq[mask_off1] /= s2_1
    # Exact trace matrix M_tau = U_f^T U_f >> 0 satisfies <M_tau, Z_k> == Tr(U Z_k U^T) == tau_k identically!
    U1_f = info1["U_f"]
    M_tau = U1_f.T @ U1_f
    M_tau = 0.5 * (M_tau + M_tau.T)
    mt_sv = M_tau[tri_r1, tri_c1].copy()
    mt_sv[tri_r1 != tri_c1] *= s2_1
    assert float(np.max(np.abs(B_Z @ mt_sv - tau_hat))) < 1e-11
    lam_mt = float(np.min(np.linalg.eigvalsh(M_tau)))
    assert lam_mt > 1e-6
    ev_eq = float(np.min(np.linalg.eigvalsh(S_eq)))
    delta = max(0.0, -ev_eq) / lam_mt + 1e-9
    S_clean = S_eq + delta * M_tau
    s_clean_sv = s_eq_sv + delta * mt_sv
    t_strict = t_val + delta
    max_eq_res = float(np.max(np.abs(B_Z @ s_clean_sv - (t_strict * tau_hat - g_hat))))
    min_ev_Sd = float(np.min(np.linalg.eigvalsh(S_clean)))
    assert max_eq_res < 1e-12 and min_ev_Sd > 0.0, f"Dual cert failed: eq_res={max_eq_res}, min_ev={min_ev_Sd}"
    hF_ub = vt1 * t_strict

    # Exact HiGHS LP for h_{Z_{G_43}}(b_star) = max_{z in Z_{G_43}^{D_2}} <b_star, z>:
    # Note b_star is D_2-invariant, so maximizing over full Z_{G_43} equals maximizing over Z_{G_43}^{D_2}!
    # Still, solve over FULL 6D B1_u2 (all 43 vertices) so zero symmetry assumption is even needed!
    rk_full = B1_u2.shape[0]
    hh = highspy.Highs()
    hh.setOptionValue("output_flag", False)
    hh.setOptionValue("threads", 1)
    hh.changeObjectiveSense(highspy.ObjSense.kMaximize)
    for r_i in range(rk_full):
        hh.addVar(-highspy.kHighsInf, highspy.kHighsInf)
        hh.changeColCost(r_i, float(B1_u2[r_i] @ b_star))
    # z_i = sum_r lam_r B1_u2[r,i] >= 0
    for i in range(n1):
        hh.addRow(0.0, highspy.kHighsInf, rk_full, list(range(rk_full)), [float(B1_u2[r_i, i]) for r_i in range(rk_full)])
    # sum_i z_i == sig2_vt1
    col_sums = [float(np.sum(B1_u2[r_i])) for r_i in range(rk_full)]
    hh.addRow(sig2_vt1, sig2_vt1, rk_full, list(range(rk_full)), col_sums)
    hh.run()
    assert hh.getModelStatus() == highspy.HighsModelStatus.kOptimal
    hZ_ub = float(hh.getObjectiveValue()) + 1e-10

    # Young's inequality: x^{1-s} z^s <= (1-s) a* x + s b* z  whenever (a*)^{1-s} (b*)^s == 1!
    # Check (a_star)^{1-s} * (b_star)^s == 1 identically!
    assert float(np.max(np.abs((a_star ** (1.0 - s)) * (b_star**s) - 1.0))) < 1e-14
    phi1_sion_ub = (1.0 - s) * hF_ub + s * hZ_ub
    phi1_ub_sq = phi1_sion_ub**2

    # 3. Build 2-copy G_43 ⊠ G_43 (1,849v) under (D_2 x D_2) rtimes Z_2 (order 32) on ker(S_{1849})!
    # Compute exact kernel of S_{G_43} = vt1 * K_1(u_1) - J_43 (dim 19) and orthogonal complement (dim 24)
    K1_u1 = np.array([[q_eval_f(K1_q[i][j], U1_F) for j in range(n1)] for i in range(n1)], dtype=np.float64)
    S1 = vt1 * K1_u1 - np.ones((n1, n1))
    # Notice ker(S_{1849}) = ker(vt1^2 (K1 x K1) - J x J)!
    # Wait: S_1849 = vt1^2 (K1 x K1) - J_43 x J_43.
    # Let P_1 = (1/43) J_43? No, decompose R^43 into ker(K1) (dim 18? Wait: rank(K1) = 25, ker(K1) = 18!)
    # Check rank(K1):
    evK, VK = np.linalg.eigh(K1_u1)
    kerK_mask = evK < 1e-9
    posK_mask = ~kerK_mask
    # Wait: ker(S1) has dim 19 = 18 (from ker(K1)) + 1 (the unique vector K1^+ 1 normalized, since 1^T K1^+ 1 = 1/vt1? Wait: 1 in col(K1) and 1^T K1^+ 1 = 43/vt1? No, vt1 = 1^T K1^+ 1? Let's check directly!)
    # Actually: K1_u1 is D_2-invariant! Let's decompose R^43 into the 4 irreps of D_2 (4 characters of D_2 = Z_2 x Z_2!)
    # Characters of D_2 = {(swap=F,neg=1), (F,-1), (T,1), (T,-1)}:
    d2_chars = [
        [1, 1, 1, 1],
        [1, 1, -1, -1],
        [1, -1, 1, -1],
        [1, -1, -1, 1],
    ]
    Q1_ir = []
    for ch in d2_chars:
        P_ch = np.zeros((n1, n1), dtype=np.float64)
        for p_idx, perm in enumerate(d2_perms):
            for i in range(n1):
                P_ch[perm[i], i] += 0.25 * ch[p_idx]
        ev, V = np.linalg.eigh(0.5 * (P_ch + P_ch.T))
        B = V[:, ev > 0.5]
        # Inside this irrep, diagonalize B^T K1_u1 B so ker(K1) and range(K1) are clean!
        Kb = B.T @ K1_u1 @ B
        _, Vb = np.linalg.eigh(0.5 * (Kb + Kb.T))
        Q1_ir.append(B @ Vb)
    dims_d2 = [Q.shape[1] for Q in Q1_ir]
    assert sum(dims_d2) == 43

    # Now build the 14 blocks of (D_2 x D_2) rtimes Z_2 inside ker(S_{1849})!
    # Wait: (D_2 x D_2) has 16 irreps (a, b) for a, b in 0..3.
    # The swap Z_2 exchanges (a, b) <-> (b, a):
    # - For a == b (4 cases: a=0,1,2,3): splits into Sym^2(V_a) and Alt^2(V_a) -> 8 blocks!
    # - For a < b (6 cases): combines (V_a x V_b) and (V_b x V_a) into 1 block of dim d_a * d_b (with multiplicity 2!) -> 6 blocks!
    # Total = 8 + 6 = 14 blocks!!
    # Inside each block, S_{1849} = vt1^2 (K1 x K1) - J x J is block-diagonal!
    # Specifically, J x J ONLY lives in block (a=0, b=0, Sym^2)! On all other 13 blocks, S_{1849} = vt1^2 (K1 x K1)!
    # Let's build the exact orthonormal basis U_blk (1849 x k_b) for ker(S_{1849}) inside each of the 14 blocks!
    ones43 = np.ones(n1)
    # Precompute K1 eigenvalues in each D_2 irrep
    K1_eigs = [np.diag(Q.T @ K1_u1 @ Q) for Q in Q1_ir]

    blocks_info = []  # each: (name, mult, U_b_mats_list) where U_b has shape (1849, k_b) or factorized (43,43,k_b)
    # Note: for a < b, the two swapped copies (a,b) and (b,a) share the SAME PSD matrix X_b, so in W = sum_b (mult_contrib):
    # Let's normalize X_b so Tr(W) = sum_b mult_b * Tr(X_b), or absorb sqrt(mult_b) so Tr(W) = sum_b Tr(X_b) and inner product is standard!
    # Actually absorbing 1/sqrt(2) on the off-diagonal (a<b) pair means W = sum_{a==b, sym/alt} U_b X_b U_b^T + sum_{a<b} (1/2)*(U_{ab} X_b U_{ab}^T + U_{ba} X_b U_{ba}^T) ->
    # Wait: if we define U_{ab} orthonormal (cols norm 1) and set W_b = U_{ab} (X_b/2) U_{ab}^T + U_{ba} (X_b/2) U_{ba}^T, then
    # Tr(W_b) = Tr(X_b) AND ||W_b||_F^2 = (1/2) ||X_b||_F^2!
    # Even simpler: keep raw weight w_b = 1.0 for a==b (8 blocks) and w_b = 2.0 for a<b (6 blocks) so W = sum_{a==b} U_b X_b U_b^T + sum_{a<b} (U_{ab} X_b U_{ab}^T + U_{ba} X_b U_{ba}^T)!
    # Check Frobenius norm: <W, W'> = sum_b mult_b * <X_b, X'_b>! So isometric-svec simply multiplies block b by sqrt(mult_b)!!
    for a in range(4):
        Qa = Q1_ir[a]
        da = Qa.shape[1]
        for b in range(a, 4):
            Qb = Q1_ir[b]
            db = Qb.shape[1]
            if a == b:
                # Sym^2 and Alt^2 bases of R^{da} x R^{da}
                sym_vecs = []
                alt_vecs = []
                for p in range(da):
                    sym_vecs.append(np.kron(Qa[:, p], Qa[:, p]))
                    for q in range(p + 1, da):
                        v_pq = np.kron(Qa[:, p], Qa[:, q])
                        v_qp = np.kron(Qa[:, q], Qa[:, p])
                        sym_vecs.append((v_pq + v_qp) / math.sqrt(2.0))
                        alt_vecs.append((v_pq - v_qp) / math.sqrt(2.0))
                for kind, vecs in (("sym", sym_vecs), ("alt", alt_vecs)):
                    if not vecs:
                        continue
                    B = np.column_stack(vecs)  # (1849, m)
                    # Restrict to ker(S_{1849}) inside this block!
                    if a == 0 and kind == "sym":
                        # S_{1849} = vt2 * (K1 x K1) - J_1849
                        # Fast apply (K1 x K1) to columns of B: reshape (43,43) -> K1 @ M @ K1
                        m = B.shape[1]
                        S_B = np.zeros((m, m), dtype=np.float64)
                        B3 = B.reshape(n1, n1, m)
                        KB3 = np.einsum("ij,jkm,kl->ilm", K1_u1, B3, K1_u1)
                        ones_proj = B.T @ np.ones(n1 * n1)
                        S_B = vt2 * (B.T @ KB3.reshape(n1 * n1, m)) - np.outer(ones_proj, ones_proj)
                        ev, V = np.linalg.eigh(0.5 * (S_B + S_B.T))
                        ker_V = V[:, ev < 1e-8]
                        U_ker = B @ ker_V
                    else:
                        # On all other blocks, J_1849 vanishes identically!
                        # So ker(S_{1849}) is simply pairs (p, q) where eig_a[p] * eig_b[q] == 0!
                        keep = []
                        if kind == "sym":
                            idx_v = 0
                            for p in range(da):
                                if K1_eigs[a][p] < 1e-9:
                                    keep.append(idx_v)
                                idx_v += 1
                                for q in range(p + 1, da):
                                    if K1_eigs[a][p] < 1e-9 or K1_eigs[a][q] < 1e-9:
                                        keep.append(idx_v)
                                    idx_v += 1
                        else:
                            idx_v = 0
                            for p in range(da):
                                for q in range(p + 1, da):
                                    if K1_eigs[a][p] < 1e-9 or K1_eigs[a][q] < 1e-9:
                                        keep.append(idx_v)
                                    idx_v += 1
                        U_ker = B[:, keep]
                    blocks_info.append({"name": f"({a},{a})_{kind}", "mult": 1.0, "U1": U_ker, "U2": None, "k": U_ker.shape[1]})
            else:
                # a < b: ker(S_{1849}) is pairs (p, q) with eig_a[p] == 0 or eig_b[q] == 0
                cols1 = []
                cols2 = []
                for p in range(da):
                    for q in range(db):
                        if K1_eigs[a][p] < 1e-9 or K1_eigs[b][q] < 1e-9:
                            cols1.append(np.kron(Qa[:, p], Qb[:, q]))
                            cols2.append(np.kron(Qb[:, q], Qa[:, p]))
                U1_b = np.column_stack(cols1)
                U2_b = np.column_stack(cols2)
                blocks_info.append({"name": f"({a},{b})_pair", "mult": 2.0, "U1": U1_b, "U2": U2_b, "k": U1_b.shape[1]})

    total_ker_dim = sum(int(b["mult"]) * b["k"] for b in blocks_info)
    assert len(blocks_info) == 14 and total_ker_dim == 1225, f"Got {len(blocks_info)} blocks, ker_dim={total_ker_dim}"

    # Group 1,849 vertices and edges into (D_2 x D_2) rtimes Z_2 orbits!
    # Orbits on vertices: unordered pair {o1, o2} of D_2 orbits (13*14/2 = 91 vertex orbits!)
    v2_orb_map = np.zeros(n1 * n1, dtype=np.int64)
    v2_orb_list = []
    v2_orb_id = {}
    for i1 in range(n1):
        for i2 in range(n1):
            o1, o2 = orb_map1[i1], orb_map1[i2]
            key = (o1, o2) if o1 <= o2 else (o2, o1)
            if key not in v2_orb_id:
                v2_orb_id[key] = len(v2_orb_list)
                v2_orb_list.append(key)
            v2_orb_map[i1 * n1 + i2] = v2_orb_id[key]
    assert len(v2_orb_list) == 91
    v2_orb_sz = np.bincount(v2_orb_map, minlength=91).astype(np.float64)

    # Edge orbits of G_43 ⊠ G_43 under (D_2 x D_2) rtimes Z_2 (order 32)
    # Two vertices (i1, i2) != (j1, j2) are adjacent iff (i1==j1 or A1[i1,j1]==1) and (i2==j2 or A1[i2,j2]==1)
    A1_eq = A1 + np.eye(n1, dtype=np.int64)
    g32_perms = []
    for p1 in d2_perms:
        for p2 in d2_perms:
            g32_perms.append((p1, p2, False))
            g32_perms.append((p1, p2, True))
    seen_e2 = set()
    edge_reps2 = []
    for i1 in range(n1):
        nbr1 = np.where(A1_eq[i1] == 1)[0]
        for i2 in range(n1):
            u = i1 * n1 + i2
            nbr2 = np.where(A1_eq[i2] == 1)[0]
            for j1 in nbr1:
                for j2 in nbr2:
                    v = int(j1) * n1 + int(j2)
                    if u >= v or (u, v) in seen_e2:
                        continue
                    edge_reps2.append((u, v))
                    for p1, p2, sw in g32_perms:
                        if sw:
                            uu = p2[i2] * n1 + p1[i1]
                            vv = p2[j2] * n1 + p1[j1]
                        else:
                            uu = p1[i1] * n1 + p2[i2]
                            vv = p1[j1] * n1 + p2[j2]
                        seen_e2.add((uu, vv) if uu < vv else (vv, uu))
    n_e2 = len(edge_reps2)
    assert n_e2 == 2228, f"Expected 2228 edge orbits, got {n_e2}"

    # Build isometric-svec constraint matrix M_edge (2228 x total_sym) and trace vector tr_vec!
    # Isometric svec of block b (size k_b, mult m_b):
    #   z_b = sqrt(m_b) * svec(X_b), where svec puts X_{pp} on diag and sqrt(2) X_{pq} on p < q.
    #   Then <X_b, Y_b>_W = m_b Tr(X_b Y_b) = z_b^T w_b!
    #   For any symmetric entry W_{u,v} = sum_b ( U1[u] X_b U1[v]^T + (U2[u] X_b U2[v]^T if m_b==2) ):
    #   Let row_uv in svec(X_b) be (1/sqrt(m_b)) * svec( (U1[u]^T U1[v] + U1[v]^T U1[u])/2 + (if m_b==2: same for U2) )!
    #   Check: row_uv^T z_b = Tr( ((U1[u]^T U1[v] + U1[v]^T U1[u])/2 + ...) X_b ) = W_{u,v}!! EXACT!!
    offsets = []
    cur_off = 0
    for b in blocks_info:
        kb = b["k"]
        sz = kb * (kb + 1) // 2
        offsets.append((cur_off, cur_off + sz, kb))
        cur_off += sz
    total_sym = cur_off
    assert total_sym == 25077

    s2 = math.sqrt(2.0)
    M_edge = np.zeros((n_e2, total_sym), dtype=np.float64)
    tr_vec = np.zeros(total_sym, dtype=np.float64)
    u_arr = np.array([e[0] for e in edge_reps2])
    v_arr = np.array([e[1] for e in edge_reps2])

    # Also build diagonal-orbit projection matrix D_orb (91 x total_sym): (D_orb @ z)[o] = mean_{u in orb o} W_{u,u}
    D_orb = np.zeros((91, total_sym), dtype=np.float64)
    rep_u_per_orb = [int(np.where(v2_orb_map == o)[0][0]) for o in range(91)]

    for b_idx, b in enumerate(blocks_info):
        off0, off1, kb = offsets[b_idx]
        mb = b["mult"]
        inv_sm = 1.0 / math.sqrt(mb)
        U1 = b["U1"]
        U2 = b["U2"]
        tri_r, tri_c = np.triu_indices(kb)
        diag_mask = tri_r == tri_c
        # Trace vector: Tr(W) = sum_b mult_b * Tr(X_b) = sum_b sqrt(mult_b) * sum_p z_{b,pp}
        tr_b = np.zeros(off1 - off0, dtype=np.float64)
        tr_b[diag_mask] = math.sqrt(mb)
        tr_vec[off0:off1] = tr_b

        # Edge rows
        A1u = U1[u_arr]  # (2228, kb)
        A1v = U1[v_arr]
        E_b = 0.5 * (A1u[:, tri_r] * A1v[:, tri_c] + A1u[:, tri_c] * A1v[:, tri_r])
        if U2 is not None:
            A2u = U2[u_arr]
            A2v = U2[v_arr]
            E_b += 0.5 * (A2u[:, tri_r] * A2v[:, tri_c] + A2u[:, tri_c] * A2v[:, tri_r])
        E_b[:, ~diag_mask] *= s2
        E_b *= inv_sm
        M_edge[:, off0:off1] = E_b

        # Diagonal orbit rows (by G32 invariance, W_{u,u} is constant across orbit o!)
        Ru1 = U1[rep_u_per_orb]  # (91, kb)
        Db = Ru1[:, tri_r] * Ru1[:, tri_c]
        if U2 is not None:
            Ru2 = U2[rep_u_per_orb]
            Db += Ru2[:, tri_r] * Ru2[:, tri_c]
        Db[:, ~diag_mask] *= s2
        Db *= inv_sm
        D_orb[:, off0:off1] = Db

    # Orthonormalize [M_edge; tr_vec] via SVD on Gram matrix M_edge @ M_edge^T (2228 x 2228)!
    G_e = M_edge @ M_edge.T
    ev_g, V_g = np.linalg.eigh(0.5 * (G_e + G_e.T))
    keep_g = ev_g > 1e-11
    rk_e = int(np.sum(keep_g))
    assert rk_e == 2227, f"Expected rk_e=2227, got {rk_e}"
    # Orthonormal rows for edges: Q_e = diag(ev^{-1/2}) V^T M_edge
    Q_e = (V_g[:, keep_g].T / np.sqrt(ev_g[keep_g])[:, None]) @ M_edge  # (2227, 25077)
    # Append orthogonalized trace row!
    t_perp = tr_vec - Q_e.T @ (Q_e @ tr_vec)
    t_norm = float(np.linalg.norm(t_perp))
    t_hat = t_perp / t_norm
    A_orth = np.vstack([Q_e, t_hat[None, :]])  # (2228, 25077)
    rhs_orth = np.zeros(rk_e + 1, dtype=np.float64)
    rhs_orth[-1] = vt2 / t_norm
    assert np.max(np.abs(A_orth @ A_orth.T - np.eye(rk_e + 1))) < 1e-12

    # Helper: project z onto affine subspace {A_orth z = rhs_orth}
    def proj_aff(z: np.ndarray) -> np.ndarray:
        return z - A_orth.T @ (A_orth @ z - rhs_orth)

    # Helper: project z onto PSD cone across all 14 blocks (and return min_eig of X_b!)
    def proj_psd(z: np.ndarray) -> tuple[np.ndarray, float]:
        out = np.empty_like(z)
        min_ev = float("inf")
        for b_idx, b in enumerate(blocks_info):
            off0, off1, kb = offsets[b_idx]
            mb = b["mult"]
            tri_r, tri_c = np.triu_indices(kb)
            zb = z[off0:off1]
            X = np.zeros((kb, kb), dtype=np.float64)
            X[tri_r, tri_c] = zb
            X[tri_c, tri_r] = zb
            # undo sqrt(2) on off-diag
            mask_off = np.ones((kb, kb), dtype=bool)
            np.fill_diagonal(mask_off, False)
            X[mask_off] /= s2
            ev, V = np.linalg.eigh(X)
            min_ev = min(min_ev, float(ev[0]) / math.sqrt(mb))
            ev_p = np.maximum(ev, 0.0)
            Xp = (V * ev_p) @ V.T
            z_out = Xp[tri_r, tri_c].copy()
            z_out[tri_r != tri_c] *= s2
            out[off0:off1] = z_out
        return out, min_ev

    def min_eig_z(z: np.ndarray) -> float:
        min_ev = float("inf")
        for b_idx, b in enumerate(blocks_info):
            off0, off1, kb = offsets[b_idx]
            mb = b["mult"]
            tri_r, tri_c = np.triu_indices(kb)
            zb = z[off0:off1]
            X = np.zeros((kb, kb), dtype=np.float64)
            X[tri_r, tri_c] = zb
            X[tri_c, tri_r] = zb
            mask_off = np.ones((kb, kb), dtype=bool)
            np.fill_diagonal(mask_off, False)
            X[mask_off] /= s2
            ev0 = float(np.linalg.eigvalsh(X)[0]) / math.sqrt(mb)
            if ev0 < min_ev:
                min_ev = ev0
        return min_ev

    # Step 3a: Find strict Slater interior point W_int (min_eig >= 5e-4) via alternating projection!
    z_int = proj_aff((vt2 / 1225.0) * tr_vec / 1.0)  # wait: tr_vec has sqrt(mb) on diag -> identity has z_pp = sqrt(mb) * (vt2/1225)
    # Build shifted cone projection {X_b >= eps I}
    eps_int = 1.0e-3
    z_shift = np.zeros(total_sym, dtype=np.float64)
    for b_idx, b in enumerate(blocks_info):
        off0, off1, kb = offsets[b_idx]
        tri_r, tri_c = np.triu_indices(kb)
        tmp = np.zeros(off1 - off0)
        tmp[tri_r == tri_c] = math.sqrt(b["mult"]) * eps_int
        z_shift[off0:off1] = tmp
    # Douglas-Rachford splitting for {A_orth z = rhs_orth} intersect {X_b >= eps_int I}:
    z_dr = proj_aff(z_shift * 10.0)
    z_int = None
    int_ev = -1.0
    for it in range(1200):
        y_p, _ = proj_psd(z_dr - z_shift)
        y_p = y_p + z_shift
        y_a = proj_aff(2.0 * y_p - z_dr)
        z_dr = z_dr + (y_a - y_p)
        if it % 25 == 24:
            cand = proj_aff(y_p)
            ev_i = min_eig_z(cand)
            if ev_i > int_ev:
                int_ev = ev_i
                z_int = cand
            if int_ev >= 4.0e-4:
                break
    assert z_int is not None and int_ev > 2.0e-4, f"Interior point failed: {int_ev}"

    # Step 3b: Build exact tensor-product Z_{G_43}^{D_2} x Z_{G_43}^{D_2} basis on 91 vertex orbits (dim 10 = 4*5/2)!
    Bz2_rows = []
    for r1 in range(rk_z1):
        for r2 in range(r1, rk_z1):
            v91 = np.zeros(91, dtype=np.float64)
            for o_idx, (o1, o2) in enumerate(v2_orb_list):
                v91[o_idx] = 0.5 * (Bz1_orb[r1, o1] * Bz1_orb[r2, o2] + Bz1_orb[r1, o2] * Bz1_orb[r2, o1])
            Bz2_rows.append(v91)
    Bz2_orb = np.array(Bz2_rows, dtype=np.float64)  # (10, 91)
    assert np.linalg.matrix_rank(Bz2_orb) == 10

    # Helper: solve linear SDP max <c_orb, x_orb> on F_{G_43^2} via over-relaxed ADMM,
    # then blend slightly with z_int if needed so the returned z_feas is STRICTLY PSD & affine-feasible!
    def admm_max_linear(c_orb: np.ndarray, z_init: np.ndarray, iters: int = 800, rho: float = 0.05) -> np.ndarray:
        c_vec = D_orb.T @ (v2_orb_sz * c_orb)  # <c_orb, diag(W)> = sum_o sz[o] c_orb[o] x_orb[o] = c_vec^T z
        # ADMM minimizing -c^T z + I_aff(z) + I_PSD(w) s.t. z = w:
        # z^{k+1} = proj_aff(w^k - u^k + c/rho)
        # w^{k+1} = proj_psd(alpha z^{k+1} + (1-alpha) w^k + u^k)
        # u^{k+1} = u^k + alpha z^{k+1} + (1-alpha) w^k - w^{k+1}
        z = z_init.copy()
        w = z_init.copy()
        u = np.zeros_like(z)
        alpha = 1.6
        step_c = c_vec / rho
        for _ in range(iters):
            z = proj_aff(w - u + step_c)
            z_hat = alpha * z + (1.0 - alpha) * w
            w, _ = proj_psd(z_hat + u)
            u = u + z_hat - w
        # Strictly feasible blend: blend z (exact affine) with z_int so min_eig >= 2e-6!
        ev_z = min_eig_z(z)
        if ev_z < 2e-6:
            lam = min(1.0, (3e-6 - ev_z) / (int_ev - ev_z))
            z_feas = (1.0 - lam) * z + lam * z_int
        else:
            z_feas = z
        z_feas = proj_aff(z_feas)
        assert min_eig_z(z_feas) > 0.0
        return z_feas

    # Helper: optimize z_orb in Z_{G_43}^{D_2} x Z_{G_43}^{D_2} for fixed x_orb (exact HiGHS LP for max sum sz_o b_o z_o,
    # or exact convex optimization max sum sz_o x_o^{1-s} z_o^s via CLARABEL on 10 variables!)
    def opt_z_for_x(x_orb: np.ndarray) -> tuple[np.ndarray, float]:
        lam = cp.Variable(10)
        z_o = lam @ Bz2_orb
        t_o = cp.Variable(91, nonneg=True)
        cons = [
            z_o >= 0,
            cp.sum(cp.multiply(v2_orb_sz, z_o)) == sig2_vt1**2,
            cp.PowCone3D(np.maximum(x_orb, 1e-15), z_o, t_o, np.full(91, 1.0 - s)),
        ]
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(v2_orb_sz, t_o))), cons)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status in ("optimal", "optimal_inaccurate")
        z_val = np.maximum(np.array(z_o.value, dtype=np.float64), 0.0)
        # Re-normalize strictly to exact sum == sig2_vt1^2 using exact projection on feasible z
        # (already accurate to 1e-11; compute exact objective directly from nonneg z_val!)
        obj_exact = float(np.sum(v2_orb_sz * (np.maximum(x_orb, 0.0) ** (1.0 - s)) * (z_val**s)))
        return z_val, obj_exact

    # Construct exact 1-copy D_2-symmetrized optimal primal matrix W1_opt (43 x 43) and lift W1_opt x W1_opt!
    Z1_opt_mat = sum(float(c_var.value[k]) * Z1_b[k] for k in range(dimW1))
    W1_raw = info1["U_f"] @ Z1_opt_mat @ info1["U_f"].T
    W1_opt = np.zeros((n1, n1), dtype=np.float64)
    for perm in d2_perms:
        W1_opt += 0.25 * W1_raw[np.ix_(perm, perm)]
    W1_opt = 0.5 * (W1_opt + W1_opt.T)
    # Project W1_opt x W1_opt into our 14-block svec coordinates: X_b = U1_b^T (W1_opt x W1_opt) U1_b!
    z_prod = np.zeros(total_sym, dtype=np.float64)
    for b_idx, b in enumerate(blocks_info):
        off0, off1, kb = offsets[b_idx]
        mb = b["mult"]
        U1_3 = b["U1"].reshape(n1, n1, kb)
        WU = np.einsum("ij,jkm,kl->ilm", W1_opt, U1_3, W1_opt).reshape(n1 * n1, kb)
        Xb = b["U1"].T @ WU
        Xb = 0.5 * (Xb + Xb.T)
        tri_r, tri_c = np.triu_indices(kb)
        zb = Xb[tri_r, tri_c].copy()
        zb[tri_r != tri_c] *= s2
        z_prod[off0:off1] = math.sqrt(mb) * zb
    z_prod = proj_aff(z_prod)
    # Blend tiny 1e-4 of z_int so z_cur starts strictly PD right near Phi(G_43)^2!
    z_cur = proj_aff(0.9999 * z_prod + 0.0001 * z_int)
    x_orb = D_orb @ z_cur
    z_orb, cur_lb = opt_z_for_x(x_orb)

    # 5 Frank-Wolfe iterations optimizing exact Phi_{0.50}(X, Z) with rho=0.5 (well-scaled ADMM)
    fw_hist = [round(cur_lb, 8)]
    for fw_it in range(5):
        grad_x = (1.0 - s) * ((np.maximum(z_orb, 1e-15) / np.maximum(x_orb, 1e-15)) ** s)
        z_dir = admm_max_linear(grad_x, z_cur, iters=1200, rho=0.5)
        x_dir = D_orb @ z_dir
        best_g, best_val, best_zo = 0.0, cur_lb, z_orb
        for g in (0.005, 0.01, 0.02, 0.04, 0.08, 0.12, 0.18, 0.25, 0.35, 0.5, 0.75, 1.0):
            xg = (1.0 - g) * x_orb + g * x_dir
            zo_g, val_g = opt_z_for_x(xg)
            if val_g > best_val:
                best_val, best_g, best_zo = val_g, g, zo_g
        if best_g > 0.0:
            z_cur = (1.0 - best_g) * z_cur + best_g * z_dir
            x_orb = D_orb @ z_cur
            z_orb, cur_lb = best_zo, best_val
        fw_hist.append(round(cur_lb, 8))

    # 4. FULL 1,849 x 1,849 MATRIX RECONSTRUCTION & INDEPENDENT AUDIT!
    # Reconstruct W (1849 x 1849) explicitly from z_cur!
    W_1849 = np.zeros((1849, 1849), dtype=np.float64)
    min_blk_eig = float("inf")
    for b_idx, b in enumerate(blocks_info):
        off0, off1, kb = offsets[b_idx]
        mb = b["mult"]
        tri_r, tri_c = np.triu_indices(kb)
        zb = z_cur[off0:off1]
        X = np.zeros((kb, kb), dtype=np.float64)
        X[tri_r, tri_c] = zb
        X[tri_c, tri_r] = zb
        mask_off = np.ones((kb, kb), dtype=bool)
        np.fill_diagonal(mask_off, False)
        X[mask_off] /= s2
        X /= math.sqrt(mb)
        min_blk_eig = min(min_blk_eig, float(np.linalg.eigvalsh(X)[0]))
        U1 = b["U1"]
        W_1849 += (U1 @ X) @ U1.T
        if b["U2"] is not None:
            U2 = b["U2"]
            W_1849 += (U2 @ X) @ U2.T
    W_1849 = 0.5 * (W_1849 + W_1849.T)

    # Check ALL edges of G_43 ⊠ G_43, ALL 1,849 row sums, trace, and exact objective from diag(W_1849)!
    A2_adj = np.kron(A1_eq, A1_eq) - np.eye(1849, dtype=np.int64)
    full_max_edge = float(np.max(np.abs(W_1849[A2_adj == 1])))
    diag_1849 = np.diag(W_1849)
    full_rs_err = float(np.max(np.abs(W_1849.sum(axis=1) - vt2 * diag_1849)))
    full_tr_err = abs(float(np.sum(diag_1849)) - vt2)
    z_1849 = z_orb[v2_orb_map]
    full_z_sum_err = abs(float(np.sum(z_1849)) - sig2_vt1**2)
    full_z_min = float(np.min(z_1849))
    full_lb = float(np.sum((np.maximum(diag_1849, 0.0) ** (1.0 - s)) * (np.maximum(z_1849, 0.0) ** s)))

    strict_gap = full_lb - phi1_ub_sq
    assert min_blk_eig > 0.0
    assert full_max_edge < 1e-11 and full_rs_err < 1e-10 and full_tr_err < 1e-10
    assert full_z_min >= -1e-12 and full_z_sum_err < 1e-9
    assert strict_gap > 0.03, f"Expected strict supermultiplicativity gap > 0.03, got {strict_gap}"

    return {
        "replay": "Move 152 Audit B — Track 2 WICK G_43 ⊠ G_43 s=0.50",
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "s": s,
        "phi1_primal": round(phi1_primal, 9),
        "phi1_sion_dual_ub": round(phi1_sion_ub, 9),
        "phi1_dual_Sd_min_eig_raw": min_ev_Sd,
        "phi1_ub_sq": round(phi1_ub_sq, 9),
        "fw_history": fw_hist,
        "full_1849_LB": round(full_lb, 9),
        "CERTIFIED_STRICT_GAP_LB_minus_UBsq": round(strict_gap, 9),
        "rel_gap_pct": round(100.0 * strict_gap / phi1_ub_sq, 4),
        "full_1849_audit": {
            "min_block_eig": min_blk_eig,
            "max_edge_all": full_max_edge,
            "max_rowsum_err": full_rs_err,
            "trace_err": full_tr_err,
            "z_min": full_z_min,
            "z_sum_err": full_z_sum_err,
            "interior_min_eig": int_ev,
        },
        "ALL_PASS": True,
    }


def run_local() -> dict:
    t0 = time.perf_counter()
    primes = find_split_primes_mod7(8)

    # 1. Exact Q(u_1) facial reduction on K_42, G_43, MELODY_49, MELODY_48, G_43B, G_43C
    g_specs = [
        ("K_42", build_c7_pow2_core([(k, k) for k in range(7)])),
        ("G_43", build_c7_pow2_core([(k, k) for k in range(1, 7)])),
        ("MELODY_49", build_melody(False)),
        ("MELODY_48", build_melody(True)),
        ("G_43B", build_c7_pow2_core([(0, 4), (1, 5), (4, 1), (4, 3), (5, 4), (6, 1)])),
        ("G_43C", build_c7_pow2_core([(1, 4), (2, 1), (2, 3), (5, 0), (5, 5), (6, 4)])),
    ]
    infos = {}
    K_map = {}
    expected_dims = {"K_42": 4, "G_43": 5, "MELODY_49": 8, "MELODY_48": 7, "G_43B": 9, "G_43C": 9}
    face_summary = {}
    for name, (verts, A, K_q, vt_q) in g_specs:
        info = exact_facial_reduction_graph(name, A, K_q, vt_q, primes)
        assert info["dim_aff_F_G"] == expected_dims[name], f"{name}: got {info['dim_aff_F_G']}"
        infos[name] = info
        K_map[name] = K_q
        face_summary[name] = {
            k: v for k, v in info.items() if k not in ("basis_X_K", "Z_basis_f", "diag_f", "vt_f", "U_f")
        }

    # Check proxy errors on G_43 and MELODY_48 at s=0.05
    g43_true, g43_proxy = compute_phi_s_true_vs_proxy(infos["G_43"], K_map["G_43"], 0.05)
    mel48_true, mel48_proxy = compute_phi_s_true_vs_proxy(infos["MELODY_48"], K_map["MELODY_48"], 0.05)
    assert abs((g43_proxy - g43_true) - 0.005660) < 1e-4
    assert abs((mel48_proxy - mel48_true) - 0.038000) < 1e-4

    # 2. Verify exact Class B cores G_43B, G_43C against stored w_q_cert
    cb_raw = json.loads((DATA / "t2_part2b_classb_scan.json").read_text())
    cb_hits = {r["tag"]: r for r in cb_raw["stage_b1_exact_49v"]["records"] if r.get("FULL_EXACT_CLASS_B_CERTIFIED")}
    cb_g43b = verify_classb_43v(infos["G_43B"], cb_hits["G_43B_greedy6"]["w_q_cert"])
    cb_g43c = verify_classb_43v(infos["G_43C"], cb_hits["G_43C_greedy5"]["w_q_cert"])

    # 3. Verify H_331 from scratch
    h331 = verify_h331_from_scratch()

    # 4. Verify Part 2C RowSum-Farkas (7 exact Q certificates) + Thm BD-Fin controls
    rowsum = verify_rowsum_farkas_exact(infos)
    controls = verify_bd_fin_controls()

    return {
        "replay": "Move 152 Audit B — Track 2 LOCAL (H2 Exact Faces, Class B, RowSum-Farkas, Controls)",
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "exact_facial_reduction": face_summary,
        "proxy_errors_s005": {
            "G_43_true": round(g43_true, 6),
            "G_43_proxy": round(g43_proxy, 6),
            "G_43_diff": round(g43_proxy - g43_true, 6),
            "MELODY_48_true": round(mel48_true, 6),
            "MELODY_48_proxy": round(mel48_proxy, 6),
            "MELODY_48_diff": round(mel48_proxy - mel48_true, 6),
        },
        "class_b_43v_exact": {"G_43B": cb_g43b, "G_43C": cb_g43c},
        "class_b_H_331": h331,
        "rowsum_farkas_7cases": rowsum,
        "bd_fin_controls": controls,
        "ALL_PASS": True,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--wick-g43sq", action="store_true", help="Run 1,849x1,849 G_43^2 s=0.50 replay on wick")
    ap.add_argument("--threads", type=int, default=6)
    args = ap.parse_args()
    if args.wick_g43sq:
        res = run_wick_g43_sq_s050(max_threads=args.threads)
    else:
        res = run_local()
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
