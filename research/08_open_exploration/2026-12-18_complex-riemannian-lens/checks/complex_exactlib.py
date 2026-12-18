#!/usr/bin/env python3
"""Shared exact tools for the COMPLEX seat (used by complex_branches_n2.py and complex_branches_n3.py; the independent
checks in ../verify/ do not import this file).

Branch data of a support S of Z7^n, as integer polynomials in s:
  det(s)  = det W_SS(s)
  N(s)    = 1^T adj(W_SS(s)) 1 = -det [[W_SS, 1], [1^T, 0]]          (m_S = det / N)
  u_x(s)  = (adj(W_SS) 1)_x  (weight numerators, p_x = u_x / N)
  sg_y(s) = w_y^T adj(W_SS) 1 - det  (outside-slack numerators, sigma_y = sg_y / N)
Computed by evaluation at many points modulo several 31-bit primes (batched Gauss-Jordan elimination in numpy
int64 with row swaps, every product < 2^62), Newton interpolation mod p, and CRT to symmetric integer representatives. The
caller checks stability under extra primes and an exact value at a rational point.
"""
import itertools

import numpy as np
import sympy as sp

PRIMES = [2147483647, 2147483629, 2147483587, 2147483579, 2147483563, 2147483549, 2147483543, 2147483497, 2147483489,
          2147483477, 2147483423, 2147483399, 2147483353, 2147483323, 2147483269, 2147483249, 2147483237, 2147483179,
          2147483171, 2147483137, 2147483123, 2147483077, 2147483069, 2147483059, 2147483053, 2147483033]


def states(n):
    return list(itertools.product(range(7), repeat=n))


def adj_exponent_matrix(S, n):
    """a[i][j] = number of adjacent coordinates between S[i], S[j], or -1 if some coordinate differs by >= 2."""
    X = states(n)
    k = len(S)
    E = np.full((k, k), -1, dtype=np.int64)
    for i in range(k):
        for j in range(k):
            a = 0
            for u, v in zip(X[S[i]], X[S[j]]):
                d = (u - v) % 7
                if d in (1, 6):
                    a += 1
                elif d:
                    a = -1
                    break
            E[i, j] = a
    return E


def outside_rows(S, n):
    X = states(n)
    out = [y for y in range(7 ** n) if y not in set(S)]
    E = np.full((len(out), len(S)), -1, dtype=np.int64)
    for r, y in enumerate(out):
        for j, x in enumerate(S):
            a = 0
            for u, v in zip(X[y], X[x]):
                d = (u - v) % 7
                if d in (1, 6):
                    a += 1
                elif d:
                    a = -1
                    break
            E[r, j] = a
    return out, E


def powmod_vec(a, e, p):
    r = np.ones_like(a)
    b = a % p
    while e:
        if e & 1:
            r = (r * b) % p
        b = (b * b) % p
        e >>= 1
    return r


def batched_solve_det(Mats, p):
    """Mats: (B, k, k+1) augmented int64 mod p. Returns det (B,), solution (B, k), ok mask (no zero pivot without swap).
    Uses partial 'first nonzero' pivoting per batch element via a row swap."""
    M = Mats.copy() % p
    B, k, _ = M.shape
    det = np.ones(B, dtype=np.int64)
    ok = np.ones(B, dtype=bool)
    ar = np.arange(B)
    for c in range(k):
        col = M[:, c:, c]
        nz = col != 0
        has = nz.any(axis=1)
        ok &= has
        piv = np.where(has, np.argmax(nz, axis=1), 0) + c
        swap = piv != c
        if swap.any():
            rows_c = M[ar, c, :].copy()
            M[ar, c, :] = M[ar, piv, :]
            M[ar, piv, :] = rows_c
            det = np.where(swap, (-det) % p, det)
        pv = M[:, c, c]
        det = (det * pv) % p
        inv = powmod_vec(np.where(pv == 0, 1, pv), p - 2, p)
        M[:, c, :] = (M[:, c, :] * inv[:, None]) % p
        f = M[:, :, c].copy()
        f[:, c] = 0
        # M[r] -= f[r] * M[c]   for all r != c
        M = (M - (f[:, :, None] * M[:, c:c + 1, :]) % p) % p
    sol = M[:, :, k]
    return det % p, sol % p, ok


def safe_matvec(Wo, u, p):
    """(B, r, k) x (B, k) mod p without overflow: accumulate column by column."""
    B, r, k = Wo.shape
    acc = np.zeros((B, r), dtype=np.int64)
    for j in range(k):
        acc = (acc + (Wo[:, :, j] * u[:, j:j + 1]) % p) % p
    return acc


def eval_branch_modp_safe(E, Eout, pts, p):
    k = E.shape[0]
    B = len(pts)
    maxa = int(max(E.max(), Eout.max() if Eout.size else 0, 0))
    pw = [np.ones(B, dtype=np.int64)]
    for _ in range(maxa):
        pw.append((pw[-1] * (pts % p)) % p)
    PW = np.stack(pw, axis=1)
    Wm = np.zeros((B, k, k + 1), dtype=np.int64)
    for a in range(maxa + 1):
        Wm[:, :k, :k] += (E == a)[None, :, :] * PW[:, a][:, None, None]
    Wm[:, :, k] = 1
    det, z, ok = batched_solve_det(Wm, p)
    u = (z * det[:, None]) % p
    N = u.sum(axis=1) % p
    if Eout.size:
        Wo = np.zeros((B, Eout.shape[0], k), dtype=np.int64)
        for a in range(maxa + 1):
            Wo += (Eout == a)[None, :, :] * PW[:, a][:, None, None]
        sg = (safe_matvec(Wo % p, u, p) - det[:, None]) % p
    else:
        sg = np.zeros((B, 0), dtype=np.int64)
    return det, N, u, sg, ok


def newton_interp_modp(xs, ys, p):
    """Coefficients (low -> high) of the interpolating polynomial mod p (pure Python ints)."""
    n = len(xs)
    c = [int(y) % p for y in ys]
    xs = [int(x) % p for x in xs]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) * pow((xs[i] - xs[i - j]) % p, p - 2, p) % p
    poly = [0] * n
    for i in range(n - 1, -1, -1):          # Horner on the Newton basis
        # poly = poly * (x - xs[i]) + c[i]
        new = [0] * n
        for d in range(n - 1):
            if poly[d]:
                new[d + 1] = (new[d + 1] + poly[d]) % p
                new[d] = (new[d] - poly[d] * xs[i]) % p
        new[0] = (new[0] + c[i]) % p
        poly = new
    return poly


def crt_symmetric(residue_lists, primes):
    """Combine coefficient residues to integers in (-M/2, M/2]."""
    M = 1
    for q in primes:
        M *= q
    out = []
    for coeffs in zip(*residue_lists):
        x = 0
        for r, q in zip(coeffs, primes):
            Mi = M // q
            x = (x + r * Mi * pow(Mi % q, q - 2, q)) % M
        if x > M // 2:
            x -= M
        out.append(x)
    return out


def interp_poly_columns(values_per_prime, xs_per_prime, primes, deg):
    """values_per_prime[i]: array (npts, ncols) of residues mod primes[i]. Returns list of ncols coefficient lists."""
    ncols = values_per_prime[0].shape[1]
    res = []
    for col in range(ncols):
        per = []
        for vals, xs, p in zip(values_per_prime, xs_per_prime, primes):
            per.append(newton_interp_modp(xs[:deg + 1], vals[:deg + 1, col].tolist(), p))
        res.append(crt_symmetric(per, primes))
    return res


def to_sympy(coeffs_low_high, s):
    return sp.Poly(list(reversed(coeffs_low_high)), s)


def interp_columns_fast(vals, xs, p, deg):
    """Vectorised Newton interpolation mod p for many columns at once (all values < p < 2^31, products < 2^62).
    vals: int64 array (npts, ncols); xs: evaluation points (npts,). Returns int64 array (ncols, deg+1), low -> high."""
    n = deg + 1
    xs = [int(x) % p for x in xs[:n]]
    c = (np.asarray(vals[:n], dtype=np.int64) % p).copy()          # (n, ncols)
    for j in range(1, n):
        inv = np.array([pow((xs[i] - xs[i - j]) % p, p - 2, p) for i in range(j, n)], dtype=np.int64)
        c[j:] = (((c[j:] - c[j - 1:n - 1]) % p) * inv[:, None]) % p
    ncols = c.shape[1]
    poly = np.zeros((ncols, n), dtype=np.int64)
    for i in range(n - 1, -1, -1):
        # poly <- poly * (x - xs[i]) + c[i]
        shifted = np.zeros_like(poly)
        shifted[:, 1:] = poly[:, :-1]
        poly = (shifted - (poly * xs[i]) % p) % p
        poly[:, 0] = (poly[:, 0] + c[i]) % p
    return poly


def crt_matrix(polys_per_prime, primes):
    """polys_per_prime: list of int64 arrays (ncols, n) mod primes[i]; returns list of lists of Python ints (symmetric)."""
    M = 1
    for q in primes:
        M *= q
    basis = []
    for q in primes:
        Mi = M // q
        basis.append(Mi * pow(Mi % q, q - 2, q))
    ncols, n = polys_per_prime[0].shape
    out = []
    for col in range(ncols):
        row = []
        for d in range(n):
            x = 0
            for arr, b in zip(polys_per_prime, basis):
                x += int(arr[col, d]) * b
            x %= M
            if x > M // 2:
                x -= M
            row.append(x)
        out.append(row)
    return out
