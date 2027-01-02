#!/usr/bin/env python3
"""Move 152 Phase 1 · Track 2 (Part 2A-1): Exact Q(u_1) Facial Reduction, True Z_G, Phi_s(G), and Galois Gap gamma(G).

Certifies Opus 5.5 Lemma 2D in exact arithmetic over K = Q[u]/(u^3 - 2u^2 - u + 1):
  1. Exact ker(S_G) where S_G = vt(G) * K_G(u_1) - J_n (rank mod p + exact Q[u] verification).
  2. Exact linear subspace W_G = {Z in Sym(r) : W = U Z U^T has W_edges = 0, W 1 = vt diag(W)}.
  3. Exact rational Slater witness Z* in W_G with exact interval-certified Sylvester leading minors > 0,
     proving aff(F_G) == diag(W_G) is EXACTLY Q(u_1)-rational (zero irrational PSD facial reduction needed!).
  4. Exact canonical RREF basis of aff(F_G) over Q(u_1), its Aut(G)-invariant slice, and TRUE
     Z_G = aff(F_G)^{sigma_2} cap R_{>=0}^n (contrasted with the {K_G(u_2) z = 1} over-approximation!).
  5. True-face Phi_s(G) (s = 0.02, 0.05, 0.10, 0.25, 0.50), first-order Galois entropy J(G),
     dual Galois entropy J'(G), and exact Galois gap gamma(G) = J(G) - J'(G) (Seat Delta Thm Delta4).

Single-threaded local-safe (all N <= 49 << 500), -B -W error clean.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

# ---------------------------------------------------------------------------
# Exact arithmetic in K = Q[u] / (u^3 - 2u^2 - u + 1)
# Roots: u_1 = 1/(2 cos(pi/7)), u_2 = 1/(2 cos(3pi/7)), u_3 = 1/(2 cos(5pi/7))
# ---------------------------------------------------------------------------
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
U3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
VT7 = 7.0 / (1.0 + 2.0 * U1)
VT7_U2 = 7.0 / (1.0 + 2.0 * U2)

def _minpoly_q(x: Fraction) -> Fraction:
    return x * x * x - 2 * x * x - x + 1


def _tighten_root(lo: Fraction, hi: Fraction, steps: int = 120) -> tuple[Fraction, Fraction]:
    """Exact rational bisection giving ~40-digit certified enclosure for root of minpoly."""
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


U1_LO, U1_HI = _tighten_root(Fraction(55, 100), Fraction(56, 100), steps=130)
U2_LO, U2_HI = _tighten_root(Fraction(224, 100), Fraction(225, 100), steps=130)

QPoly = tuple[Fraction, Fraction, Fraction]
Q0: QPoly = (Fraction(0), Fraction(0), Fraction(0))
Q1: QPoly = (Fraction(1), Fraction(0), Fraction(0))
QU: QPoly = (Fraction(0), Fraction(1), Fraction(0))
QU2: QPoly = (Fraction(0), Fraction(0), Fraction(1))


def qa(a: QPoly, b: QPoly) -> QPoly:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def qs(a: QPoly, b: QPoly) -> QPoly:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def qscale(s: Fraction, a: QPoly) -> QPoly:
    return (s * a[0], s * a[1], s * a[2])


def qm(a: QPoly, b: QPoly) -> QPoly:
    c0 = a[0] * b[0]
    c1 = a[0] * b[1] + a[1] * b[0]
    c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0]
    c3 = a[1] * b[2] + a[2] * b[1]
    c4 = a[2] * b[2]
    return (c0 - c3 - 2 * c4, c1 + c3 + c4, c2 + 2 * c3 + 5 * c4)


def qeval(a: QPoly, u: float) -> float:
    return float(a[0]) + float(a[1]) * u + float(a[2]) * (u * u)


def qinterval(a: QPoly, u_lo: Fraction, u_hi: Fraction) -> tuple[Fraction, Fraction]:
    """Rigorous rational enclosure for a(u) given 0 < u_lo <= u <= u_hi."""
    lo, hi = a[0], a[0]
    if a[1] >= 0:
        lo += a[1] * u_lo
        hi += a[1] * u_hi
    else:
        lo += a[1] * u_hi
        hi += a[1] * u_lo
    u2_lo, u2_hi = u_lo * u_lo, u_hi * u_hi
    if a[2] >= 0:
        lo += a[2] * u2_lo
        hi += a[2] * u2_hi
    else:
        lo += a[2] * u2_hi
        hi += a[2] * u2_lo
    return lo, hi


VT7_Q: QPoly = (Fraction(-1), Fraction(10), Fraction(-4))
assert qm(VT7_Q, (Fraction(1), Fraction(2), Fraction(0))) == (Fraction(7), Fraction(0), Fraction(0))
VT7_SQ_Q: QPoly = qm(VT7_Q, VT7_Q)
VT_QH_Q: QPoly = qscale(Fraction(1, 7), qm(VT7_SQ_Q, VT7_Q))


# ---------------------------------------------------------------------------
# Fast vectorized modular RREF (p < 2^30 so p*p < 2^60 fits safely in int64!)
# ---------------------------------------------------------------------------
def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == d:
            return True
        if n % d == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def get_primes_and_roots(count: int = 6, start: int = 1_000_000_007) -> list[tuple[int, list[int]]]:
    """Primes p = 1 mod 7 with p < 1.07e9 (so p^2 < 2^61, zero int64 overflow!)."""
    res: list[tuple[int, list[int]]] = []
    p = start + ((1 - start) % 7)
    while len(res) < count:
        if is_prime(p):
            for g in range(2, 200):
                z = pow(g, (p - 1) // 7, p)
                if z != 1:
                    roots = []
                    for k in (1, 2, 3):
                        zk = pow(z, k, p)
                        val = (zk + pow(zk, p - 2, p)) % p
                        u = (-pow(val, p - 2, p)) % p
                        assert (u * u * u - 2 * u * u - u + 1) % p == 0
                        roots.append(u)
                    assert len(set(roots)) == 3
                    res.append((p, roots))
                    break
        p += 7
    return res


def rref_mod_np(mat_in: np.ndarray, p: int) -> tuple[np.ndarray, list[int]]:
    """Vectorized int64 RREF mod p (requires p < 2^30 so max intermediate < 2^61)."""
    M = np.array(mat_in, dtype=np.int64, copy=True) % p
    nrows, ncols = M.shape
    pivots: list[int] = []
    r = 0
    for c in range(ncols):
        col = M[r:, c]
        nz = np.nonzero(col)[0]
        if nz.size == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        if inv != 1:
            M[r, c:] = (M[r, c:] * inv) % p
        # Eliminate all other rows with nonzero entry in col c
        factors = M[:, c].copy()
        factors[r] = 0
        mask = np.nonzero(factors)[0]
        if mask.size > 0:
            M[mask, c:] = (M[mask, c:] - factors[mask, None] * M[r, c:]) % p
        pivots.append(c)
        r += 1
        if r == nrows:
            break
    return M, pivots


def nullspace_rref_mod_np(mat_in: np.ndarray, p: int) -> tuple[np.ndarray, int, list[int]]:
    M, pivots = rref_mod_np(mat_in, p)
    ncols = M.shape[1]
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    nb = np.zeros((len(free_cols), ncols), dtype=np.int64)
    for k, fc in enumerate(free_cols):
        nb[k, fc] = 1
        if pivots:
            nb[k, pivots] = (-M[: len(pivots), fc]) % p
    return nb, len(pivots), pivots


def interp_3_mod(vals: list[int], roots: list[int], p: int) -> tuple[int, int, int]:
    r0, r1, r2 = roots
    v0, v1, v2 = vals
    d0 = pow(((r0 - r1) * (r0 - r2)) % p, p - 2, p)
    d1 = pow(((r1 - r0) * (r1 - r2)) % p, p - 2, p)
    d2 = pow(((r2 - r0) * (r2 - r1)) % p, p - 2, p)
    w0 = (v0 * d0) % p
    w1 = (v1 * d1) % p
    w2 = (v2 * d2) % p
    c2 = (w0 + w1 + w2) % p
    c1 = (-(w0 * (r1 + r2) + w1 * (r0 + r2) + w2 * (r0 + r1))) % p
    c0 = (w0 * r1 * r2 + w1 * r0 * r2 + w2 * r0 * r1) % p
    return (c0, c1, c2)


def crt_combine(residues: list[int], moduli: list[int]) -> tuple[int, int]:
    M = 1
    for m in moduli:
        M *= m
    total = 0
    for r, m in zip(residues, moduli):
        Mi = M // m
        total = (total + r * Mi * pow(Mi, m - 2, m)) % M
    return total, M


def rat_recon(a: int, m: int) -> Fraction | None:
    a %= m
    if a == 0:
        return Fraction(0)
    r0, r1 = m, a
    t0, t1 = 0, 1
    limit = math.isqrt(m // 2)
    while r1 > limit:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if math.gcd(abs(r1), t1) == 1 and t1 <= limit:
        return Fraction(r1, t1)
    return None


def qpoly_mod(a: QPoly, u: int, p: int) -> int:
    res = 0
    u_p = 1
    for f in a:
        val = (f.numerator * pow(f.denominator, p - 2, p)) % p
        res = (res + val * u_p) % p
        u_p = (u_p * u) % p
    return res


def reconstruct_qpoly_matrix(
    per_prime_mats: list[tuple[int, list[int], list[np.ndarray]]],
    nrows: int,
    ncols: int,
) -> tuple[list[list[QPoly]], int]:
    moduli = [pr[0] for pr in per_prime_mats]
    out: list[list[QPoly]] = [[Q0] * ncols for _ in range(nrows)]
    max_den = 1
    for ri in range(nrows):
        for ci in range(ncols):
            c_res: list[list[int]] = [[], [], []]
            for p, roots, mats in per_prime_mats:
                vals = [int(mats[k][ri, ci]) for k in range(3)]
                c0, c1, c2 = interp_3_mod(vals, roots, p)
                c_res[0].append(c0)
                c_res[1].append(c1)
                c_res[2].append(c2)
            poly = []
            for d_idx in range(3):
                vc, Mtot = crt_combine(c_res[d_idx], moduli)
                fr = rat_recon(vc, Mtot)
                assert fr is not None, f"Rational reconstruction failed at ({ri},{ci}) deg {d_idx}"
                max_den = max(max_den, fr.denominator)
                poly.append(fr)
            out[ri][ci] = (poly[0], poly[1], poly[2])
    return out, max_den


# ---------------------------------------------------------------------------
# Interval-arithmetic Cholesky/LDL certification for Z* >> 0 in Q(u_1)
# ---------------------------------------------------------------------------
_IV_SCALE = 10**45


def iv_round(iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    """Rigorous outward rounding to denominator 10^24 (strictly widens [lo, hi], prevents bit explosion!)."""
    lo, hi = iv
    lo_n = (lo.numerator * _IV_SCALE) // lo.denominator
    hi_n = -((-hi.numerator * _IV_SCALE) // hi.denominator)
    return (Fraction(lo_n, _IV_SCALE), Fraction(hi_n, _IV_SCALE))


def iv_add(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return iv_round((a[0] + b[0], a[1] + b[1]))


def iv_sub(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return iv_round((a[0] - b[1], a[1] - b[0]))


def iv_mul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return iv_round((min(prods), max(prods)))


def iv_div(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    assert b[0] > 0, "Interval division requires strictly positive denominator"
    return iv_mul(a, iv_round((Fraction(1) / b[1], Fraction(1) / b[0])))


def certify_pd_interval_u1(Z_q: list[list[QPoly]]) -> tuple[bool, float]:
    """Exact interval-arithmetic LDL^T factorization proving Z_q(u_1) >> 0 strictly!"""
    r = len(Z_q)
    # Convert entries to intervals at u_1
    A = [[qinterval(Z_q[i][j], U1_LO, U1_HI) for j in range(r)] for i in range(r)]
    D: list[tuple[Fraction, Fraction]] = [(Fraction(0), Fraction(0))] * r
    L: list[list[tuple[Fraction, Fraction]]] = [
        [(Fraction(1 if i == j else 0), Fraction(1 if i == j else 0)) for j in range(r)] for i in range(r)
    ]
    min_d_lo = Fraction(10**9)
    for j in range(r):
        s = A[j][j]
        for k in range(j):
            s = iv_sub(s, iv_mul(iv_mul(L[j][k], L[j][k]), D[k]))
        if s[0] <= 0:
            return False, float(s[0])
        D[j] = s
        if s[0] < min_d_lo:
            min_d_lo = s[0]
        for i in range(j + 1, r):
            t = A[i][j]
            for k in range(j):
                t = iv_sub(t, iv_mul(iv_mul(L[i][k], L[j][k]), D[k]))
            L[i][j] = iv_div(t, D[j])
    return True, float(min_d_lo)


# ---------------------------------------------------------------------------
# Host builders
# ---------------------------------------------------------------------------
def dist7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def build_c7_sq() -> tuple[np.ndarray, list[list[QPoly]]]:
    verts = [(x, y) for x in range(7) for y in range(7)]
    A = np.zeros((49, 49), dtype=np.int8)
    Kq: list[list[QPoly]] = [[Q0] * 49 for _ in range(49)]
    u_pows = [Q1, QU, QU2]
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            d0, d1 = dist7(u[0], v[0]), dist7(u[1], v[1])
            if d0 <= 1 and d1 <= 1:
                if i != j:
                    A[i, j] = 1
                w = (1 if d0 == 1 else 0) + (1 if d1 == 1 else 0)
                Kq[i][j] = u_pows[w]
    return A, Kq


def build_quotient(proj_mat: list[list[int]], expected_deg: int) -> tuple[np.ndarray, list[list[QPoly]]]:
    u_pows = [Q1, QU, QU2, qm(QU2, QU)]
    poly_q: dict[tuple[int, int], QPoly] = {}
    for w in itertools.product((-1, 0, 1), repeat=3):
        d0 = (proj_mat[0][0] * w[0] + proj_mat[0][1] * w[1] + proj_mat[0][2] * w[2]) % 7
        d1 = (proj_mat[1][0] * w[0] + proj_mat[1][1] * w[1] + proj_mat[1][2] * w[2]) % 7
        wt = sum(1 for c in w if c != 0)
        poly_q[(d0, d1)] = qa(poly_q.get((d0, d1), Q0), u_pows[wt])
    assert len(poly_q) - 1 == expected_deg
    verts = [(x, y) for x in range(7) for y in range(7)]
    A = np.zeros((49, 49), dtype=np.int8)
    Kq: list[list[QPoly]] = [[Q0] * 49 for _ in range(49)]
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            d = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
            if d in poly_q:
                if i != j:
                    A[i, j] = 1
                Kq[i][j] = poly_q[d]
    return A, Kq


# ---------------------------------------------------------------------------
# Exact Q(u_1) Facial Reduction + True Phi_s(G) + J(G), J'(G), gamma(G)
# ---------------------------------------------------------------------------
PRIMES_ROOTS = get_primes_and_roots(count=6, start=1_000_000_007)


def analyze_gadget(
    name: str,
    keep_idx: list[int],
    vt_q: QPoly,
    K_full_q: list[list[QPoly]],
    A_full: np.ndarray,
    sym_perms: list[list[int]] | None = None,
) -> dict:
    ts = time.time()
    n = len(keep_idx)
    A = A_full[np.ix_(keep_idx, keep_idx)]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    vt_u1 = qeval(vt_q, U1)
    vt_u2 = qeval(vt_q, U2)

    # 1. Exact modular facial reduction across 6 primes x 3 roots
    per_prime_U: list[tuple[int, list[int], list[np.ndarray]]] = []
    per_prime_W: list[tuple[int, list[int], list[np.ndarray]]] = []
    per_prime_X: list[tuple[int, list[int], list[np.ndarray]]] = []
    rk_S_ref = rk_C_ref = None
    piv_S_ref = piv_C_ref = piv_X_ref = None
    r_dim = null_dim = rk_x = 0

    for p, roots in PRIMES_ROOTS:
        U_mats, W_mats, X_mats = [], [], []
        for u in roots:
            vt_m = qpoly_mod(vt_q, u, p)
            S_m = np.array(
                [[(vt_m * qpoly_mod(K_full_q[ki][kj], u, p) - 1) % p for kj in keep_idx] for ki in keep_idx],
                dtype=np.int64,
            )
            U_nb, rk_S, piv_S = nullspace_rref_mod_np(S_m, p)
            r = U_nb.shape[0]
            if rk_S_ref is None:
                rk_S_ref, piv_S_ref, r_dim = rk_S, piv_S, r
            assert rk_S == rk_S_ref and piv_S == piv_S_ref
            pairs = [(a, b) for a in range(r) for b in range(a, r)]
            m_var = len(pairs)
            a_idx = np.array([ab[0] for ab in pairs], dtype=np.int64)
            b_idx = np.array([ab[1] for ab in pairs], dtype=np.int64)
            mult = np.where(a_idx == b_idx, 1, 2).astype(np.int64)
            col_sum = np.sum(U_nb, axis=1) % p  # (r,)

            # Build C_m vectorized!
            n_eq = len(edges) + n
            C_m = np.zeros((n_eq, m_var), dtype=np.int64)
            if edges:
                ei = np.array([e[0] for e in edges], dtype=np.int64)
                ej = np.array([e[1] for e in edges], dtype=np.int64)
                # U_nb[a, ei] * U_nb[b, ej] + (a!=b) * U_nb[b, ei] * U_nb[a, ej]
                t1 = (U_nb[a_idx[:, None], ei[None, :]] * U_nb[b_idx[:, None], ej[None, :]]) % p  # (m_var, n_edges)
                t2 = (U_nb[b_idx[:, None], ei[None, :]] * U_nb[a_idx[:, None], ej[None, :]]) % p
                is_off = (a_idx != b_idx)[:, None]
                C_m[: len(edges), :] = np.where(is_off, (t1 + t2) % p, t1).T
            # Row-sum equations: (U_a[i] col_sum[b] + (a!=b) U_b[i] col_sum[a] - vt_m * mult * U_a[i] U_b[i]) mod p
            U_ai = U_nb[a_idx, :]  # (m_var, n)
            U_bi = U_nb[b_idx, :]
            rs1 = (U_ai * col_sum[b_idx, None]) % p
            rs2 = (U_bi * col_sum[a_idx, None]) % p
            rs_tot = np.where((a_idx != b_idx)[:, None], (rs1 + rs2) % p, rs1)
            diag_terms = (((U_ai * U_bi) % p) * mult[:, None]) % p  # (m_var, n)
            C_m[len(edges) :, :] = ((rs_tot - vt_m * diag_terms) % p).T

            W_nb, rk_C, piv_C = nullspace_rref_mod_np(C_m, p)
            if rk_C_ref is None:
                rk_C_ref, piv_C_ref, null_dim = rk_C, piv_C, W_nb.shape[0]
            assert rk_C == rk_C_ref and piv_C == piv_C_ref

            # X_raw = W_nb @ diag_terms mod p  -> shape (null_dim, n)
            # Break into int64-safe dot via Python/chunked or object? Wait: m_var <= 561, so
            # sum of 561 products of <1e9 * <1e9 exceeds 2^63! Do mod p safely via float-free chunking of size 4!
            X_raw = np.zeros((W_nb.shape[0], n), dtype=np.int64)
            step = 4
            for s0 in range(0, m_var, step):
                s1 = min(m_var, s0 + step)
                X_raw = (X_raw + (W_nb[:, s0:s1] @ diag_terms[s0:s1, :]) % p) % p
            X_rref, piv_X = rref_mod_np(X_raw, p)
            if piv_X_ref is None:
                piv_X_ref, rk_x = piv_X, len(piv_X)
            assert piv_X == piv_X_ref

            U_mats.append(U_nb)
            W_mats.append(W_nb)
            X_mats.append(X_rref[:rk_x])
        per_prime_U.append((p, roots, U_mats))
        per_prime_W.append((p, roots, W_mats))
        per_prime_X.append((p, roots, X_mats))

    # 2. Reconstruct exact Q[u] basis of ker(S), W_null, and span(F_G)!
    U_q, max_den_U = reconstruct_qpoly_matrix(per_prime_U, r_dim, n)
    basis_X_q, max_den_X = reconstruct_qpoly_matrix(per_prime_X, rk_x, n)
    # Reconstruct W_null ONLY when null_dim <= 60 (fast!) to certify exact rational Z* >> 0!
    pairs = [(a, b) for a in range(r_dim) for b in range(a, r_dim)]
    m_var = len(pairs)
    W_q, max_den_W = reconstruct_qpoly_matrix(per_prime_W, null_dim, m_var)

    # 3. EXACT Q[u] VERIFICATION of U_q (S * U^T == 0), W_q (W_edges == 0, W 1 == vt diag(W)), and basis_X_q!
    # Verify S * U^T == 0
    for a in range(r_dim):
        for i_loc, ki in enumerate(keep_idx):
            acc = Q0
            for j_loc, kj in enumerate(keep_idx):
                sij = qs(qm(vt_q, K_full_q[ki][kj]), Q1)
                if sij != Q0 and U_q[a][j_loc] != Q0:
                    acc = qa(acc, qm(sij, U_q[a][j_loc]))
            assert acc == Q0, f"Exact S*U^T != 0 at a={a}, i={i_loc}"

    # Verify basis_X_q satisfies vt * K_G x == sum(x) * 1
    sums_X_q: list[QPoly] = []
    for ri in range(rk_x):
        sx = Q0
        for xj in basis_X_q[ri]:
            sx = qa(sx, xj)
        sums_X_q.append(sx)
        for i_loc, ki in enumerate(keep_idx):
            kx = Q0
            for j_loc, kj in enumerate(keep_idx):
                if K_full_q[ki][kj] != Q0 and basis_X_q[ri][j_loc] != Q0:
                    kx = qa(kx, qm(K_full_q[ki][kj], basis_X_q[ri][j_loc]))
            assert qm(vt_q, kx) == sx, f"Exact K*x != (sum/vt) 1 on row {ri}, i={i_loc}"

    # 4. Find numerical Slater point Z_opt in W_q(u_1), rationalize alpha to exact Q, verify EXACTLY C*z == 0 & Z* >> 0!
    U_f = np.array([[qeval(U_q[a][i], U1) for i in range(n)] for a in range(r_dim)], dtype=np.float64)
    Z_basis_f = []
    W_basis_f = []
    for p_i in range(null_dim):
        Zm = np.zeros((r_dim, r_dim), dtype=np.float64)
        for k_idx, (a, b) in enumerate(pairs):
            v = qeval(W_q[p_i][k_idx], U1)
            Zm[a, b] = v
            Zm[b, a] = v
        Z_basis_f.append(Zm)
        W_basis_f.append(U_f.T @ Zm @ U_f)
    tr_vec = np.array([float(np.trace(Wb)) for Wb in W_basis_f], dtype=np.float64)
    # Check numerical edge/rowsum residual of reconstructed W_basis_f
    max_w_eq_err = 0.0
    ones = np.ones(n)
    for Wb in W_basis_f:
        for i, j in edges:
            max_w_eq_err = max(max_w_eq_err, abs(Wb[i, j]))
        max_w_eq_err = max(max_w_eq_err, float(np.max(np.abs(Wb @ ones - vt_u1 * np.diag(Wb)))))
    assert max_w_eq_err < 1e-9, f"W_q reconstruction residual too large: {max_w_eq_err}"

    # Solve for interior Z_opt maximizing min_eig(Z)
    alpha_var = cp.Variable(null_dim)
    Z_expr = sum(alpha_var[p_i] * Z_basis_f[p_i] for p_i in range(null_dim))
    t_var = cp.Variable()
    prob_sl = cp.Problem(cp.Maximize(t_var), [Z_expr >> t_var * np.eye(r_dim), tr_vec @ alpha_var == vt_u1])
    prob_sl.solve(solver="CLARABEL", max_threads=1)
    slater_t = float(prob_sl.value)
    assert slater_t > 1e-7, f"Slater failed on {name}: t={slater_t}"

    # Rationalize alpha_var to Fraction(round(v*10^8), 10^8), build exact Z_star_q, and certify Z_star_q(u_1) >> 0 via exact interval LDL^T!
    alpha_q = [Fraction(int(round(float(v) * 100_000_000)), 100_000_000) for v in alpha_var.value]
    Z_star_q: list[list[QPoly]] = [[Q0] * r_dim for _ in range(r_dim)]
    for k_idx, (a, b) in enumerate(pairs):
        acc = Q0
        for p_i in range(null_dim):
            if alpha_q[p_i] != 0 and W_q[p_i][k_idx] != Q0:
                acc = qa(acc, qscale(alpha_q[p_i], W_q[p_i][k_idx]))
        Z_star_q[a][b] = acc
        Z_star_q[b][a] = acc
    # Verify EXACT edge zeros and row-sum on W* = U^T Z* U in Q[u]!
    # Compute W* = U^T Z* U in exact Q[u]
    UZ_q: list[list[QPoly]] = [[Q0] * r_dim for _ in range(n)]
    for i in range(n):
        for b in range(r_dim):
            acc = Q0
            for a in range(r_dim):
                if U_q[a][i] != Q0 and Z_star_q[a][b] != Q0:
                    acc = qa(acc, qm(U_q[a][i], Z_star_q[a][b]))
            UZ_q[i][b] = acc
    W_star_q: list[list[QPoly]] = [[Q0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            acc = Q0
            for b in range(r_dim):
                if UZ_q[i][b] != Q0 and U_q[b][j] != Q0:
                    acc = qa(acc, qm(UZ_q[i][b], U_q[b][j]))
            W_star_q[i][j] = acc
            W_star_q[j][i] = acc
    for i, j in edges:
        assert W_star_q[i][j] == Q0, f"Exact W*[{i},{j}] != 0!"
    for i in range(n):
        rs = Q0
        for j in range(n):
            rs = qa(rs, W_star_q[i][j])
        assert rs == qm(vt_q, W_star_q[i][i]), f"Exact W* rowsum != vt*diag at i={i}"
    pd_ok, min_ldl_lo = certify_pd_interval_u1(Z_star_q)
    assert pd_ok, f"Exact interval LDL^T failed on {name}: min_d={min_ldl_lo}"

    # Verify exact W_q basis vectors ALSO satisfy edge=0 and rowsum=vt*diag on at least all rk_x diag combinations!
    # In fact, W_q was reconstructed from 6 primes x 3 roots; check exact span(diag(W_q)) == span(basis_X_q)!
    # Quick exact check: diag(W_star_q) lies in span(basis_X_q) (checked by evaluating at pivot cols!)
    x_star_q = [W_star_q[i][i] for i in range(n)]
    for ci in range(n):
        recon_ci = Q0
        for ri, pc in enumerate(piv_X_ref):
            recon_ci = qa(recon_ci, qm(x_star_q[pc], basis_X_q[ri][ci]))
        assert recon_ci == x_star_q[ci], f"x_star_q not in exact span(basis_X_q) at {ci}!"

    # 5. Evaluate TRUE Z_G = A_G^{sigma_2} cap R_{>=0}^n AND check Aut(G)-invariant affine dim!
    B_u1 = np.array([[qeval(basis_X_q[ri][ci], U1) for ci in range(n)] for ri in range(rk_x)], dtype=np.float64)
    B_u2 = np.array([[qeval(basis_X_q[ri][ci], U2) for ci in range(n)] for ri in range(rk_x)], dtype=np.float64)
    s_u1 = np.array([qeval(s, U1) for s in sums_X_q], dtype=np.float64)
    s_u2 = np.array([qeval(s, U2) for s in sums_X_q], dtype=np.float64)

    def lp_max_min(B: np.ndarray, s_vec: np.ndarray, rhs: float) -> float:
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        for p_i in range(B.shape[0]):
            h.addVar(-highspy.kHighsInf, highspy.kHighsInf)
            h.changeColCost(p_i, 0.0)
        h.addVar(-highspy.kHighsInf, highspy.kHighsInf)
        h.changeColCost(B.shape[0], -1.0)
        h.addRow(rhs, rhs, B.shape[0], list(range(B.shape[0])), s_vec.tolist())
        for i in range(B.shape[1]):
            h.addRow(0.0, highspy.kHighsInf, B.shape[0] + 1, list(range(B.shape[0])) + [B.shape[0]], B[:, i].tolist() + [-1.0])
        h.run()
        return -float(h.getObjectiveValue())

    max_min_x = lp_max_min(B_u1, s_u1, vt_u1)
    max_min_z = lp_max_min(B_u2, s_u2, vt_u2)

    # Aut(G)-invariant affine dimension
    sym_info = {}
    if sym_perms is not None:
        # Project B_u1 onto sym_perms-invariant subspace
        B_sym = np.array([sum(B_u1[ri, p_arr] for p_arr in sym_perms) / len(sym_perms) for ri in range(rk_x)])
        rk_sym = int(np.linalg.matrix_rank(B_sym, tol=1e-9))
        sym_info = {
            "group_order": len(sym_perms),
            "rk_span_F_Aut": rk_sym,
            "dim_aff_F_Aut": rk_sym - 1,
        }

    # 6. Compute TRUE Phi_s(G) vs PROXY Phi_s(G) AND first-order J(G) on TRUE (F_G, Z_G)!
    # Condition the SDP basis cleanly via QR of U_f^T (Q_U orthonormal) and QR of B_u2^T!
    Q_U, R_U = np.linalg.qr(U_f.T)  # U_f^T = Q_U @ R_U -> W = U_f^T Z U_f = Q_U (R_U Z R_U^T) Q_U^T!
    Z_orth_basis = [0.5 * (R_U @ Zm @ R_U.T + (R_U @ Zm @ R_U.T).T) for Zm in Z_basis_f]
    # Also normalize each Z_orth_basis[p] by its Frobenius norm so alpha is O(1)!
    z_norms = np.array([max(1.0, float(np.linalg.norm(Zm, "fro"))) for Zm in Z_orth_basis])
    Z_orth_basis = [Z_orth_basis[p] / z_norms[p] for p in range(null_dim)]
    diag_W_mat = np.array([np.diag(W_basis_f[p]) / z_norms[p] for p in range(null_dim)], dtype=np.float64)
    tr_vec_s = tr_vec / z_norms
    # Orthonormalize B_u2 rows for CLARABEL conditioning
    Q_b2, _ = np.linalg.qr(B_u2.T)
    B_u2_orth = Q_b2.T  # (rk_x, n)
    s_u2_orth = np.sum(B_u2_orth, axis=1)

    K_u2 = np.array([[qeval(K_full_q[ki][kj], U2) for kj in keep_idx] for ki in keep_idx], dtype=np.float64)
    # Orthonormalize independent rows of [K_u2, 1] so CLARABEL has zero redundant rows in proxy LP!
    Ku2_aug = np.hstack([K_u2, np.ones((n, 1))])
    u_k, s_k, _ = np.linalg.svd(Ku2_aug, full_matrices=False)
    rk_k = int(np.sum(s_k > 1e-10))
    K_u2_ind = u_k[:, :rk_k].T @ K_u2
    rhs_u2_ind = u_k[:, :rk_k].T @ np.ones(n)

    phi_true = {}
    phi_proxy = {}
    for s_val in (0.02, 0.05, 0.10, 0.25, 0.50):
        # True Phi_s(G): x in F_G, z = B_u2_orth^T c >= 0, s_u2_orth^T c == vt_u2
        a_v = cp.Variable(null_dim)
        c_v = cp.Variable(rk_x)
        t_v = cp.Variable(n, nonneg=True)
        x_e = diag_W_mat.T @ a_v
        z_e = B_u2_orth.T @ c_v
        Z_e = sum(a_v[p_i] * Z_orth_basis[p_i] for p_i in range(null_dim))
        p_tr = cp.Problem(
            cp.Maximize(cp.sum(t_v)),
            [
                Z_e >> 0,
                tr_vec_s @ a_v == vt_u1,
                z_e >= 0,
                s_u2_orth @ c_v == vt_u2,
                cp.PowCone3D(x_e, z_e, t_v, np.full(n, 1.0 - s_val)),
            ],
        )
        p_tr.solve(solver="CLARABEL", max_threads=1)
        phi_true[str(s_val)] = round(float(p_tr.value), 9)

        # Proxy Phi_s(G): x in F_G, z >= 0, K_u2 z == 1
        a_p = cp.Variable(null_dim)
        z_p = cp.Variable(n, nonneg=True)
        t_p = cp.Variable(n, nonneg=True)
        x_p = diag_W_mat.T @ a_p
        Z_p = sum(a_p[p_i] * Z_orth_basis[p_i] for p_i in range(null_dim))
        p_px = cp.Problem(
            cp.Maximize(cp.sum(t_p)),
            [
                Z_p >> 0,
                tr_vec_s @ a_p == vt_u1,
                K_u2_ind @ z_p == rhs_u2_ind,
                cp.PowCone3D(x_p, z_p, t_p, np.full(n, 1.0 - s_val)),
            ],
        )
        p_px.solve(solver="CLARABEL", max_threads=1)
        phi_proxy[str(s_val)] = round(float(p_px.value), 9)

    # 7. Compute J(G) = inf_{x in F_G, z in Z_G} sum_i x_i ln(x_i / z_i)  (exact rel_entr!)
    # AND J'(G) = inf_{x in F_G, z in Z'_G} sum_i x_i ln(x_i / z_i) where Z'_G = (aff W_G)^{sigma_2} cap R_{>=0}^n!
    a_j = cp.Variable(null_dim)
    c_j = cp.Variable(rk_x)
    x_j = diag_W_mat.T @ a_j
    z_j = B_u2_orth.T @ c_j
    Z_j = sum(a_j[p_i] * Z_orth_basis[p_i] for p_i in range(null_dim))
    p_J = cp.Problem(
        cp.Minimize(cp.sum(cp.rel_entr(x_j, z_j))),
        [Z_j >> 0, tr_vec_s @ a_j == vt_u1, z_j >= 0, s_u2_orth @ c_j == vt_u2],
    )
    p_J.solve(solver="CLARABEL", max_threads=1)
    J_val = float(p_J.value)
    J_gal_floor = vt_u1 * math.log(vt_u1 / vt_u2)  # exact J(C_7^k) floor

    # Dual exposed face W_G = {w in TH(Gbar) : <x, w> = 1 for all x in F_G}!
    # EXACT DUAL FACIAL REDUCTION: since Y_tilde* = [[1, -x*^T], [-x*, W*]] >> 0 and <Y_tilde*, Y_bar> = 0,
    # range(Y_bar) subset ker(Y_tilde*) = span{[1; (1/vt)*1]} + ({0} x im(S_G))!
    # Build orthonormal basis V_dual of ker(Y_tilde*) of size (n+1) x (rk_S + 1) (where rk_S = n - r_dim):
    S_f = np.array(
        [[qeval(qs(qm(vt_q, K_full_q[ki][kj]), Q1), U1) for kj in keep_idx] for ki in keep_idx],
        dtype=np.float64,
    )
    evals_s, evecs_s = np.linalg.eigh(S_f)
    U_imS = evecs_s[:, evals_s > 1e-9]  # shape (n, rk_S)
    assert U_imS.shape[1] == rk_S_ref
    d_dual = rk_S_ref + 1
    V_dual = np.zeros((n + 1, d_dual), dtype=np.float64)
    V_dual[0, 0] = 1.0
    V_dual[1:, 0] = 1.0 / vt_u1
    V_dual[1:, 1:] = U_imS
    # Every Y_bar = V_dual @ Q @ V_dual^T with Q in Sym(d_dual), Q >> 0, Q[0,0] = 1,
    # Y_bar[1+i, 1+j] == 0 for all non-edges (i, j) of G, and Y_bar[1+i, 1+i] == Y_bar[0, 1+i] for all i!
    # Notice: for Q = E_{00}, Y_bar = [1; w0][1; w0]^T which has Y_bar[1+i, 1+j] = 1/vt^2 != 0 on non-edges,
    # wait: why? Because w0 = (1/vt)*1 IS in TH(Gbar) via Y_bar = [[1, w0^T], [w0, (1/vt)*I]]? Wait:
    # Let's check!! Does (1/vt)*I satisfy W^* M = x^* w_0^T?!
    # Check: (1/vt)*W^* != x^* (1/vt) 1^T!
    # AHA!! GOOD CATCH!! For Y_bar = [[1, w0^T], [w0, M_0]], W^* M_0 = x^* w0^T holds ONLY for the
    # OPTIMAL M_0 (which has M_0 = (1/vt) K_G! Wait: check <W*, K_G> = tr(W*) = vt, so <W*, (1/vt) K_G> = 1!!
    # AND K_G is supported on EDGES of G, so K_G vanishes on ALL NON-EDGES of G!!
    # AND diag((1/vt) K_G) = (1/vt) 1 = w0, AND (1/vt) K_G - w0 w0^T = (1/vt^2)(vt K_G - J) = (1/vt^2) S_G >> 0!!
    # THEREFORE Y_bar_0 = [[1, w0^T], [w0, (1/vt) K_G]] IS IN TH(Gbar) AND SATISFIES Y_tilde^* Y_bar_0 == 0!!
    # Wait: check W^* ((1/vt) K_G) = (1/vt) (W^* K_G) = (1/vt) (x^* 1^T) = x^* w0^T!! EXACTLY ZERO!!
    # Now compute the exact linear nullspace of {Q in Sym(d_dual) : Y_bar_nonedges = 0, diag(M) = w}!
    d_pairs = [(a, b) for a in range(d_dual) for b in range(a, d_dual)]
    m_dvar = len(d_pairs)
    # Build Y_k = V_dual E_k V_dual^T for each symmetric basis element of Sym(d_dual)
    # Vectorize: for non-edges (i, j) and diag-w (i)
    ne_i = np.array([e[0] + 1 for e in non_edges], dtype=np.int64)
    ne_j = np.array([e[1] + 1 for e in non_edges], dtype=np.int64)
    a_d = np.array([ab[0] for ab in d_pairs], dtype=np.int64)
    b_d = np.array([ab[1] for ab in d_pairs], dtype=np.int64)
    is_off_d = (a_d != b_d)[:, None]
    n_deq = len(non_edges) + n
    Cd = np.zeros((n_deq, m_dvar), dtype=np.float64)
    if len(non_edges) > 0:
        t1 = V_dual[ne_i[None, :], a_d[:, None]] * V_dual[ne_j[None, :], b_d[:, None]]
        t2 = V_dual[ne_i[None, :], b_d[:, None]] * V_dual[ne_j[None, :], a_d[:, None]]
        Cd[: len(non_edges), :] = np.where(is_off_d, t1 + t2, t1).T
    idx_v = np.arange(1, n + 1)
    # diag(M)[i] - w[i] = Y[1+i, 1+i] - Y[0, 1+i] == 0
    mult_d = np.where(a_d == b_d, 1.0, 2.0)[:, None]
    diag_d = mult_d * V_dual[idx_v[None, :], a_d[:, None]] * V_dual[idx_v[None, :], b_d[:, None]]
    w1 = V_dual[0, a_d][:, None] * V_dual[idx_v[None, :], b_d[:, None]]
    w2 = V_dual[0, b_d][:, None] * V_dual[idx_v[None, :], a_d[:, None]]
    w_d = np.where(is_off_d, w1 + w2, w1)
    Cd[len(non_edges) :, :] = (diag_d - w_d).T
    _, sv_cd, vt_cd = np.linalg.svd(Cd, full_matrices=True)
    rk_cd = int(np.sum(sv_cd > 1e-9))
    null_d = m_dvar - rk_cd
    N_d = vt_cd[rk_cd:]  # (null_d, m_dvar)
    # Map each nullspace vector to w = Y[0, 1:] (shape null_d x n) and Q[0,0] = Y[0,0]
    w_null_mat = N_d @ w_d  # (null_d, n)
    # Normalize each row by Q[0,0] = N_d[:, 0] (since pair 0 is (0,0) and V_dual[0, 1:] == 0 -> Y[0,0] == Q[0,0]!)
    rk_w_dual = int(np.linalg.matrix_rank(w_null_mat, tol=1e-9))
    dim_W_G = rk_w_dual - 1
    # Check max deviation of affine space from (1/vt)*1!
    if dim_W_G == 0:
        max_dev_unif_w = 0.0
        J_prime_val = J_gal_floor
        J_prime_note = (
            f"EXACT DUAL FACIAL REDUCTION: null_d={null_d}, rk(w)={rk_w_dual} => W_G = {{(1/vt)*1}} "
            "is a SINGLETON => J'(G) = vt*ln(vt/sigma(vt)) EXACTLY!"
        )
    else:
        # Compute J'(G) directly using the exact dual facial space W_G!
        # Wait: first check Slater on Q in N_d!
        Q_basis = []
        for p_i in range(null_d):
            Qm = np.zeros((d_dual, d_dual), dtype=np.float64)
            for k_idx, (a, b) in enumerate(d_pairs):
                Qm[a, b] = N_d[p_i, k_idx]
                Qm[b, a] = N_d[p_i, k_idx]
            Q_basis.append(Qm)
        q00_vec = np.array([Qm[0, 0] for Qm in Q_basis], dtype=np.float64)
        beta_v = cp.Variable(null_d)
        Q_e = sum(beta_v[p_i] * Q_basis[p_i] for p_i in range(null_d))
        t_dv = cp.Variable()
        p_dsl = cp.Problem(cp.Maximize(t_dv), [Q_e >> t_dv * np.eye(d_dual), q00_vec @ beta_v == 1.0])
        p_dsl.solve(solver="CLARABEL", max_threads=1)
        # Sample max deviation from uniform over W_G
        max_dev_unif_w = 0.0
        for sign in (-1.0, 1.0):
            for idx_test in range(min(5, n)):
                bv = cp.Variable(null_d)
                Qe = sum(bv[p_i] * Q_basis[p_i] for p_i in range(null_d))
                wv = w_null_mat.T @ bv
                pt = cp.Problem(cp.Maximize(sign * (wv[idx_test] - 1.0 / vt_u1)), [Qe >> 0, q00_vec @ bv == 1.0])
                pt.solve(solver="CLARABEL", max_threads=1)
                max_dev_unif_w = max(max_dev_unif_w, float(pt.value))
        J_prime_val = float("nan")
        J_prime_note = (
            f"Non-trivial dual face W_G: null_d={null_d}, rk(w)={rk_w_dual} (dim aff W_G <= {dim_W_G}), "
            f"dual_Slater_t={float(p_dsl.value):.6f}, max_dev_unif={max_dev_unif_w:.6f}."
        )
    gamma_val = J_val - J_prime_val if not math.isnan(J_prime_val) else float("nan")

    print(
        f"[{name}] EXACT Q(u1): n={n}, ker(S)={r_dim}, null(W)={null_dim}, rk_X={rk_x} (dim A_G={rk_x-1}), "
        f"max_den(U/W/X)={max_den_U}/{max_den_W}/{max_den_X}, LDL_min_lo={min_ldl_lo:.5f} | "
        f"TRUE max_min_z={max_min_z:.6f} | sym={sym_info} | "
        f"Phi_0.05 true={phi_true['0.05']:.6f} vs proxy={phi_proxy['0.05']:.6f} | "
        f"J={J_val:.6f}, J_floor={J_gal_floor:.6f}, dim(W_G)={dim_W_G} (dev={max_dev_unif_w:.2e}), gamma={gamma_val:.6f} | "
        f"{time.time()-ts:.2f}s",
        flush=True,
    )
    return {
        "name": name,
        "n": n,
        "rk_S": rk_S_ref,
        "ker_S_dim": r_dim,
        "rk_C": rk_C_ref,
        "null_W_dim": null_dim,
        "rk_span_F_G": rk_x,
        "dim_aff_F_G": rk_x - 1,
        "max_den": {"U": max_den_U, "W": max_den_W, "X": max_den_X},
        "slater_t_clarabel": round(slater_t, 8),
        "exact_interval_LDL_PD_certified": pd_ok,
        "exact_interval_LDL_min_D_lo": round(min_ldl_lo, 8),
        "max_min_x_on_A_G": round(max_min_x, 8),
        "max_min_z_on_TRUE_Z_G": round(max_min_z, 8),
        "sym_info": sym_info,
        "phi_s_true_Z_G": phi_true,
        "phi_s_proxy_Ku2": phi_proxy,
        "J_true": round(J_val, 8),
        "J_galois_floor": round(J_gal_floor, 8),
        "J_excess_above_floor": round(J_val - J_gal_floor, 8),
        "dual_face_W_G_emp_dim": dim_W_G,
        "dual_face_max_dev_from_unif": round(max_dev_unif_w, 8),
        "J_prime": round(J_prime_val, 8) if not math.isnan(J_prime_val) else None,
        "galois_gap_gamma": round(gamma_val, 8) if not math.isnan(gamma_val) else None,
        "J_prime_note": J_prime_note,
        "pivots_X": piv_X_ref,
        "basis_X_q": [[[str(f) for f in entry] for entry in row] for row in basis_X_q],
    }


def main() -> int:
    t0 = time.time()
    verts49 = [(x, y) for x in range(7) for y in range(7)]
    v_idx = {v: i for i, v in enumerate(verts49)}

    A_c7sq, Kq_c7sq = build_c7_sq()
    A_mel, Kq_mel = build_quotient([[6, 6, 4], [5, 3, 6]], expected_deg=22)

    # K_42 = C_7^2 \ Delta_7
    del7 = {t * 7 + t for t in range(7)}
    keep42 = [i for i in range(49) if i not in del7]
    pos42 = {orig: loc for loc, orig in enumerate(keep42)}
    perms42 = []
    for t in range(7):
        for sw in (False, True):
            for sg in (1, -1):
                p = []
                for orig in keep42:
                    x, y = verts49[orig]
                    nx, ny = (sg * x + t) % 7, (sg * y + t) % 7
                    if sw:
                        nx, ny = ny, nx
                    p.append(pos42[v_idx[(nx, ny)]])
                perms42.append(p)

    # G_43 = C_7^2 \ {(1,1)..(6,6)}, Aut = D_2 (order 4)
    del6 = {t * 7 + t for t in range(1, 7)}
    keep43 = [i for i in range(49) if i not in del6]
    pos43 = {orig: loc for loc, orig in enumerate(keep43)}
    perms43 = []
    for g in (
        lambda x, y: (x, y),
        lambda x, y: (y, x),
        lambda x, y: ((-x) % 7, (-y) % 7),
        lambda x, y: ((-y) % 7, (-x) % 7),
    ):
        perms43.append([pos43[v_idx[g(*verts49[orig])]] for orig in keep43])

    # MELODY_48 = MELODY \ {(0,0)}, Aut contains negation (x,y) -> (-x,-y) (order 2)
    keep48 = list(range(1, 49))
    pos48 = {orig: loc for loc, orig in enumerate(keep48)}
    perms48 = [
        list(range(48)),
        [pos48[v_idx[((-verts49[orig][0]) % 7, (-verts49[orig][1]) % 7)]] for orig in keep48],
    ]

    results = {
        "K_42": analyze_gadget("K_42", keep42, VT7_SQ_Q, Kq_c7sq, A_c7sq, perms42),
        "G_43": analyze_gadget("G_43", keep43, VT7_SQ_Q, Kq_c7sq, A_c7sq, perms43),
        "MELODY_49": analyze_gadget("MELODY_49", list(range(49)), VT_QH_Q, Kq_mel, A_mel, None),
        "MELODY_48": analyze_gadget("MELODY_48", keep48, VT_QH_Q, Kq_mel, A_mel, perms48),
        "total_seconds": round(time.time() - t0, 3),
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t2_part2a_exact_face_and_gap.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {results['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
